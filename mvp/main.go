package main

import (
	"bytes"
	"embed"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"io/fs"
	"log"
	"math"
	"math/rand"
	"net/http"
	"os"
	"runtime"
	"sort"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"time"
)

//go:embed static/*
var embeddedStatic embed.FS

//go:embed datasets-manifest.json
var embeddedDatasetsManifest []byte

// v0.7.26 — Issue 05. Toy fixtures for the demo upload form.
//
//go:embed fixtures/upload-toy/*.csv
var uploadFixturesFS embed.FS

type SimRequest struct {
	Seed               int64   `json:"seed"`
	PopulationSize     int     `json:"population_size"`
	Markers            int     `json:"markers"`
	QTLCount           int     `json:"qtl_count"`
	Generations        int     `json:"generations"`
	SelectionPercent   float64 `json:"selection_percent"`
	Heritability       float64 `json:"heritability"`
	MutationRate       float64 `json:"mutation_rate"`
	CrisprEnabled      bool    `json:"crispr_enabled"`
	CrisprEdits        int     `json:"crispr_edits"`
	CrisprIntroPercent float64 `json:"crispr_intro_percent"`
	StrategySet        string  `json:"strategy_set"`
	Replicates         int     `json:"replicates"`
	WorkerCount        int     `json:"worker_count"`
	InbreedingLimit    float64 `json:"inbreeding_limit"`
	DiversityLossLimit float64 `json:"diversity_loss_limit"`
	// v0.7.3 constraint engine (Issue 03). All zero = no constraint applied.
	MaxInbreeding       float64 `json:"max_inbreeding"`
	MaxDiversityLoss    float64 `json:"max_diversity_loss"`
	MaxRareUsefulLoss   int     `json:"max_rare_useful_loss"`
	MinGeneticGain      float64 `json:"min_genetic_gain"`
	MinEffectiveParents int     `json:"min_effective_parents"`
	MaxCombinedRisk     float64 `json:"max_combined_risk"`
	// v0.7.4 dataset loader (Issue 04). "" or "synthetic" = generated population;
	// "arabidopsis1001" = load real Arabidopsis 1001 Genomes founders from embedded CSV.
	Dataset string `json:"dataset"`
	// v0.7.8 strategy picker for live AFS histogram. "" or "auto" = prefer "balanced",
	// else first configured strategy. A non-empty value is taken as a strategy code
	// (e.g. "aggressive"); if not present in the run's strategy set, falls back to auto.
	TrackedStrategy string `json:"tracked_strategy"`
	// v0.7.18 — Issue 13 EU NGT regulatory context for candidate-edit classification.
	// Optional: when zero-valued, the resulting classification is "unclassifiable".
	NGT NGTContext `json:"ngt,omitempty"`
	// v0.7.21 — Issue 18. Multi-trait selection. Empty/nil triggers the
	// existing single-trait code path (backward compat). When non-empty,
	// runMultiTraitSimulation is used and selection runs on a weighted
	// index of per-trait standardised phenotypes.
	Traits              []TraitConfig `json:"traits,omitempty"`
	GeneticCorrelations [][]float64   `json:"genetic_correlations,omitempty"`
	// v0.7.24 — Issue 28. Climate stress scenario applied to phenotype.
	// Nil = no climate stress (default; bit-identical to v0.7.23 behaviour).
	// When set, TraitMean and GeneticGain on every MetricPoint are scaled
	// by (1 − penalty) where penalty = climateModePenalty[mode] × severity
	// clamped to [0, 0.95].
	Climate *ClimateScenario `json:"climate,omitempty"`
	// v0.7.26 — Issue 05. Minimal upload workflow. When non-empty,
	// the simulator looks up the upload by id (in-memory cache,
	// uploadTTL=1h) and uses its genotype as the founder population.
	// Takes precedence over Dataset. Phenotype / pedigree / edit
	// tables on the same upload are parsed and surfaced but not
	// (yet) consumed by the engine — see notes in upload.go.
	Upload string `json:"upload,omitempty"`
	// v0.7.28 — Issue 30. Ancestral-allele introgression strategy.
	// AncestralIntroPercent is the % of founder population replaced by
	// synthetic "ancestral" / landrace lines at gen 0. Default 0 (the
	// strategy is opt-in via the advanced strategy set). Hard cap 25%
	// enforced in validateRequest. AncestralStressTolerance is the
	// fraction of climate penalty borne by ancestral lines (0.5 = half
	// the modern penalty); when 0 → falls back to the package default
	// `AncestralStressToleranceDefault` (also 0.5).
	AncestralIntroPercent    float64 `json:"ancestral_intro_percent,omitempty"`
	AncestralStressTolerance float64 `json:"ancestral_stress_tolerance,omitempty"`
	// v0.8.0 — linked genome. Used for the synthetic genetic map; a dataset
	// that carries marker positions uses its own chromosomes and only takes
	// ChromosomeLengthM as the average chromosome length. 0 → defaults
	// (10 chromosomes × 1 Morgan).
	Chromosomes       int     `json:"chromosomes,omitempty"`
	ChromosomeLengthM float64 `json:"chromosome_length_morgans,omitempty"`
	// v0.8.0 — accuracy (correlation with the true breeding value) of the
	// genomic-selection mock at generation 0. 0 → √h², the accuracy of
	// phenotypic selection on the same trait.
	GenomicAccuracy float64 `json:"genomic_accuracy,omitempty"`
	// v0.8.4 — Issue 35. Time axis. CycleYears is the length of one
	// breeding cycle for phenotype-based strategies; 0 keeps the
	// generations-only axis. GenomicCycleYears is the cycle of the genomic
	// strategies (default CycleYears, i.e. no assumed advantage). The
	// horizon is Generations × CycleYears years and every strategy runs as
	// many of its own cycles as fit into it.
	CycleYears        float64 `json:"cycle_years,omitempty"`
	GenomicCycleYears float64 `json:"genomic_cycle_years,omitempty"`
	// v0.8.5 — Issue 36. Target rate of inbreeding per generation for the
	// optimum-contribution strategy (ocs.go). 0 → 0.01 (FAO: ΔF ≤ 1 %,
	// Ne ≥ 50).
	TargetDeltaF float64 `json:"target_delta_f,omitempty"`
	// v0.8.8 — Issue 39. "random" (default) = one outcrossing population;
	// "ssd" / "dh" = line breeding for self-pollinating crops: selected
	// lines are crossed in pairs and each F1 becomes an inbred line by
	// SSDGenerations of single-seed descent or by one doubled-haploid step.
	MatingSystem   string `json:"mating_system,omitempty"`
	SSDGenerations int    `json:"ssd_generations,omitempty"`
	// v0.8.11. Gene pyramiding (pyramid.go): TargetLoci names gene columns
	// of the genotype table; PyramidGenes adds that many synthetic target
	// genes, each in its own donor founders (synthetic populations only).
	TargetLoci []string `json:"target_loci,omitempty"`
	// v0.8.12. Distance in cM between each target gene and the marker it
	// is selected on; 0 = the marker is the gene.
	MarkerDistanceCM float64 `json:"marker_distance_cm"`
	// v0.8.13. Marker-assisted backcrossing: number of backcrosses to the
	// recurrent parent (0 = no MABC strategy) and, optionally, its id.
	BackcrossGenerations int    `json:"backcross_generations"`
	RecurrentParent      string `json:"recurrent_parent"`
	PyramidGenes         int    `json:"pyramid_genes,omitempty"`
	// v0.8.11. Ploidy: 2 (default) or 4 (autotetraploid, e.g. potato).
	// Uploaded data carries its own ploidy; this field sets it for
	// synthetic populations and must agree with the data otherwise.
	Ploidy int `json:"ploidy,omitempty"`
	// v0.8.23 — Issue 54. FamilyCount > 0 adds half-sib family selection
	// with that many mothers per cycle (family.go).
	FamilyCount int `json:"family_count,omitempty"`
	// v0.8.23 — Issue 54. SyntheticParents > 0 builds synthetic varieties
	// from each strategy's last generation: that many clone-tested parents
	// (SyntheticTestPlots plots each) are intercrossed and the seed is
	// multiplied to Syn-SyntheticGenerations (synthetic.go).
	SyntheticParents     int `json:"synthetic_parents,omitempty"`
	SyntheticGenerations int `json:"synthetic_generations,omitempty"`
	SyntheticTestPlots   int `json:"synthetic_test_plots,omitempty"`
}

// v0.7.21 — Issue 18. Single trait's architecture within a multi-trait run.
// Heritability, QTLCount, and EffectScale are independent per trait;
// SelectionWeight is the trait's weight in the selection index.
type TraitConfig struct {
	Name            string  `json:"name"`
	Heritability    float64 `json:"heritability"`
	QTLCount        int     `json:"qtl_count"`
	EffectScale     float64 `json:"effect_scale"`
	SelectionWeight float64 `json:"selection_weight"`
}

type SimResponse struct {
	Request        SimRequest       `json:"request"`
	Decision       DecisionSummary  `json:"decision"`
	Strategies     []StrategyResult `json:"strategies"`
	CandidateEdits []EditCandidate  `json:"candidate_edits"`
	Notes          []string         `json:"notes"`
	// v0.8.0 — Issue 34. True when the selected parent pool had to be
	// floored to 2 individuals: the run completed but its report describes
	// a bottleneck the operator almost certainly did not intend.
	DegenerateRun bool `json:"degenerate_run,omitempty"`
	// v0.8.6 — Issue 37. "synthetic_qtl" or "estimated_from_phenotype";
	// the estimate's diagnostics accompany the latter.
	EffectsSource  string                 `json:"effects_source"`
	EffectEstimate *EffectEstimateSummary `json:"effect_estimate,omitempty"`
	// v0.8.9. Present when the founders are multi-allelic (SSR) data.
	Loci *ssrInfo `json:"loci,omitempty"`
	// v0.8.23 — Issue 54. Present when synthetic_parents is set.
	Synthetics *SyntheticReport `json:"synthetics,omitempty"`
}

type DecisionSummary struct {
	BestRiskAdjustedCode string       `json:"best_risk_adjusted_code"`
	BestRiskAdjustedName string       `json:"best_risk_adjusted_name"`
	BestGainCode         string       `json:"best_gain_code"`
	LowestRiskCode       string       `json:"lowest_risk_code"`
	BestFeasibleCode     string       `json:"best_feasible_code"`
	BestFeasibleName     string       `json:"best_feasible_name"`
	FeasibilityNote      string       `json:"feasibility_note"`
	ConstraintsApplied   []string     `json:"constraints_applied"`
	ParetoCodes          []string     `json:"pareto_codes"`
	Interpretation       []string     `json:"interpretation"`
	Tradeoffs            []Tradeoff   `json:"tradeoffs"`
	AvoidStrategies      []AvoidEntry `json:"avoid_strategies"`
	KeyAssumptions       []string     `json:"key_assumptions"`
	MissingDataWarnings  []string     `json:"missing_data_warnings"`
	NextAnalysis         string       `json:"next_analysis"`
	SummaryText          string       `json:"summary_text"`
	HonestyBanner        string       `json:"honesty_banner"`
	Limitations          []string     `json:"limitations"`
	WhatCouldBeWrong     []string     `json:"what_could_be_wrong"`
	// v0.7.18 — Issue 13/15. NGT regulatory classification of the planned edit
	// set. Populated only when at least one edit is planned (CrisprEnabled and
	// CrisprEdits > 0). Carries the verdict + reasons + disqualifiers +
	// "Not legal advice" disclaimer.
	NGT *NGTClassification `json:"ngt,omitempty"`
	// v0.7.27 — Issue 07. Edit-vs-cross-vs-wait aggregate across all
	// candidate edits in this run. Headline + per-class counts. Always
	// present when candidates were ranked (otherwise headline explains
	// why the table is empty).
	EditDecisions EditDecisionSummary `json:"edit_decisions"`
	// v0.7.21 — Issue 18. Headline per-trait gain for the recommended
	// (best risk-adjusted) strategy, keyed by trait name. Populated only on
	// multi-trait runs.
	PerTraitGain map[string]float64 `json:"per_trait_gain,omitempty"`
	// v0.8.21, Issue 50. How often the recommended strategy stays first when
	// the replicates are resampled.
	Confidence *RecommendationConfidence `json:"confidence,omitempty"`
}

type Tradeoff struct {
	A     string `json:"a"`
	B     string `json:"b"`
	Theme string `json:"theme"`
	Note  string `json:"note"`
}

type AvoidEntry struct {
	Code   string `json:"code"`
	Name   string `json:"name"`
	Reason string `json:"reason"`
}

type StrategyResult struct {
	Name          string        `json:"name"`
	Code          string        `json:"code"`
	Summary       string        `json:"summary"`
	Replicates    int           `json:"replicates"`
	ParetoOptimal bool          `json:"pareto_optimal"`
	Metrics       []MetricPoint `json:"metrics"`
	Final         FinalStats    `json:"final"`
	// v0.7.21 — Issue 18. Populated only by multi-trait runs.
	// PerTraitMetrics[t] holds the per-generation trajectory for trait t
	// (length == len(req.Traits)); SelectionIndex is the per-generation
	// weighted standardised index used for selection.
	PerTraitMetrics [][]MetricPoint `json:"per_trait_metrics,omitempty"`
	SelectionIndex  []float64       `json:"selection_index,omitempty"`
	// v0.8.23 — Issue 54. One replicate's synthetics; the averages are in
	// SimResponse.Synthetics.
	synthetics syntheticSample
}

type MetricPoint struct {
	Generation       int     `json:"generation"`
	TraitMean        float64 `json:"trait_mean"`
	GeneticGain      float64 `json:"genetic_gain"`
	Diversity        float64 `json:"diversity"`
	Inbreeding       float64 `json:"inbreeding"`
	AlleleDrift      float64 `json:"allele_drift"`
	RareUsefulLost   int     `json:"rare_useful_lost"`
	FixedLoci        int     `json:"fixed_loci"`
	FavorableFixed   int     `json:"favorable_fixed"`
	UnfavorableFixed int     `json:"unfavorable_fixed"`
	EffectiveParents int     `json:"effective_parents"`
	// v0.7.20 — Issue 20. Effective population size derived from the
	// per-generation increase in inbreeding F:
	//   Ne = 1 / (2 ΔF),  ΔF = F[t] - F[t-1]
	// (Falconer & Mackay ch. 5.) Capped at maxEffectiveNe when ΔF ≤ 0 or
	// numerically tiny to avoid divide-by-zero on log-scale chart. Generation
	// 0 has no preceding generation; its Ne is set to the cap.
	Ne float64 `json:"ne"`
	// v0.8.0. GainSigma is GeneticGain in units of the founder additive
	// SD (σA at generation 0). DeltaF is the rate of inbreeding
	// (F[t] − F[t−1]) / (1 − F[t−1]) that Ne is derived from.
	GainSigma float64 `json:"gain_sigma"`
	DeltaF    float64 `json:"delta_f"`
	// v0.8.4 — Issue 35. Calendar year of this generation (time axis on).
	Year float64 `json:"year,omitempty"`
	// v0.8.9. Alleles still present on multi-allelic (SSR) loci.
	AllelesRetained int `json:"alleles_retained,omitempty"`
	// v0.8.11. Gene pyramiding: share homozygous for every target gene,
	// share carrying every target gene, and each target's frequency.
	PyramidComplete float64 `json:"pyramid_complete,omitempty"`
	// v0.8.12. With a linked marker: homozygous for every marker, and
	// for every marker but not every gene.
	PyramidByMarker   float64 `json:"pyramid_by_marker,omitempty"`
	PyramidMarkerOnly float64 `json:"pyramid_marker_only,omitempty"`
	// v0.8.13. Share of the recurrent parent's genome (IBD at tracker loci).
	RecurrentGenome float64   `json:"recurrent_genome,omitempty"`
	PyramidCarriers float64   `json:"pyramid_carriers,omitempty"`
	TargetFreq      []float64 `json:"target_freq,omitempty"`
}

type FinalStats struct {
	TraitMean                    float64  `json:"trait_mean"`
	GeneticGain                  float64  `json:"genetic_gain"`
	Diversity                    float64  `json:"diversity"`
	Inbreeding                   float64  `json:"inbreeding"`
	AlleleDrift                  float64  `json:"allele_drift"`
	RareUsefulLost               int      `json:"rare_useful_lost"`
	FixedLoci                    int      `json:"fixed_loci"`
	FavorableFixed               int      `json:"favorable_fixed"`
	UnfavorableFixed             int      `json:"unfavorable_fixed"`
	EffectiveParents             int      `json:"effective_parents"`
	Replicates                   int      `json:"replicates"`
	GainStd                      float64  `json:"gain_std"`
	DiversityStd                 float64  `json:"diversity_std"`
	InbreedingStd                float64  `json:"inbreeding_std"`
	ProbabilityInbreedingBreach  float64  `json:"probability_inbreeding_breach"`
	ProbabilityDiversityCollapse float64  `json:"probability_diversity_collapse"`
	ProbabilityRareUsefulLoss    float64  `json:"probability_rare_useful_loss"`
	// v0.8.21. 95 % Wilson intervals of the three probabilities above.
	InbreedingBreachCI  [2]float64 `json:"probability_inbreeding_breach_ci"`
	DiversityCollapseCI [2]float64 `json:"probability_diversity_collapse_ci"`
	RareUsefulLossCI    [2]float64 `json:"probability_rare_useful_loss_ci"`
	RiskAdjustedScore            float64  `json:"risk_adjusted_score"`
	DecisionRank                 int      `json:"decision_rank"`
	ParetoOptimal                bool     `json:"pareto_optimal"`
	RecommendedNext              string   `json:"recommended_next"`
	Feasible                     bool     `json:"feasible"`
	FailedConstraints            []string `json:"failed_constraints"`
	// v0.8.0. Final gain in founder-σA units; mean per-generation rate of
	// inbreeding over the run, 1 − (1 − F_T)^(1/T); and the Ne it implies.
	GeneticGainSigma float64 `json:"genetic_gain_sigma"`
	MeanDeltaF       float64 `json:"mean_delta_f"`
	Ne               float64 `json:"ne"`
	// v0.8.4 — Issue 35. Populated when the time axis is on: horizon in
	// years, gain in σA per year, and the per-year rate of inbreeding.
	Years            float64 `json:"years,omitempty"`
	GainSigmaPerYear float64 `json:"gain_sigma_per_year,omitempty"`
	DeltaFPerYear    float64 `json:"delta_f_per_year,omitempty"`
	// v0.8.9. Allelic richness on multi-allelic (SSR) loci: alleles in the
	// founders and alleles still present at the end.
	AllelesAtStart  int `json:"alleles_at_start,omitempty"`
	AllelesRetained int `json:"alleles_retained,omitempty"`
	// v0.8.11. Gene pyramiding outcome: final shares, the first
	// generations with ≥ 50 % / ≥ 90 % complete homozygous pyramids (0 =
	// not reached), and target genes lost.
	PyramidComplete float64 `json:"pyramid_complete,omitempty"`
	PyramidCarriers float64 `json:"pyramid_carriers,omitempty"`
	PyramidGen50    int     `json:"pyramid_gen50,omitempty"`
	PyramidGen90    int     `json:"pyramid_gen90,omitempty"`
	TargetsLost     int     `json:"targets_lost,omitempty"`
	// Share of replicates that lost at least one target gene; the mean
	// frequency hides a gene lost in one replicate.
	ProbabilityTargetLoss float64 `json:"probability_target_loss,omitempty"`
	// v0.8.12. Linked marker: pyramid complete by marker, and marker
	// carriers lacking a gene.
	PyramidByMarker   float64 `json:"pyramid_by_marker,omitempty"`
	PyramidMarkerOnly float64 `json:"pyramid_marker_only,omitempty"`
	// v0.8.13. Recurrent parent's genome share at the end.
	RecurrentGenome float64 `json:"recurrent_genome,omitempty"`
}

type EditCandidate struct {
	Rank  int `json:"rank"`
	Locus int `json:"locus"`
	// v0.8.20. The allele the edit writes: 1 = the allele the table counts,
	// 0 = the other one. Effect is the gain per copy of that allele and
	// AlleleFrequency its founder frequency.
	TargetAllele      int     `json:"target_allele"`
	Effect            float64 `json:"effect"`
	AlleleFrequency   float64 `json:"allele_frequency"`
	ExpectedGainScore float64 `json:"expected_gain_score"`
	DiversityRisk     string  `json:"diversity_risk"`
	Decision          string  `json:"decision"`
	// v0.7.27 — Issue 07. Structured edit-vs-cross-vs-wait
	// classification. Backward-compat: the legacy `decision` string
	// above is still emitted; clients that only know about that field
	// keep working. Nil-friendly for paths that bypass the classifier.
	Classification *EditDecision `json:"classification,omitempty"`
}

// runModel holds run-level quantities shared by every strategy × replicate.
// v0.8.0: the environment is a property of the trial, not of the
// population, so the environmental variance is fixed at generation 0 from
// h² and the founder genetic variance. As selection erodes VG, realised
// heritability (and with it the accuracy of phenotypic selection) falls —
// before v0.8.0 VE was recomputed from the current VG every generation,
// which held h² constant and flattered aggressive strategies. The
// genomic-prediction error variance is fixed the same way.
type runModel struct {
	genome *genomeMap
	// v0.8.20. Marker effects were back-solved from the imported GEBVs.
	traitFromGEBV bool
	varEnv        float64
	gsErrVar      float64
	sigmaA0       float64
	// v0.8.7 — Issue 38. Environmental variance for selection on the
	// target-season value under G×E.
	varEnvTarget float64
	// v0.8.8 — Issue 39. Line derivation after each cross.
	matingSystem   string
	ssdGenerations int
	// v0.8.11. Pyramiding target markers.
	targets []int
	// v0.8.12. The genes behind the markers when they are linked loci
	// (nil = the marker is the gene).
	genes []int
	// v0.8.13. Recurrent parent for backcrossing (set with targets).
	recurrent     organism
	recurrentSet  map[uint16]bool
	recurrentID   string
	backcrossGens int
}

func newRunModel(req SimRequest, gm *genomeMap, founders []organism, effects []float64) runModel {
	_, varG0 := meanVar(geneticValues(founders, effects))
	acc := req.GenomicAccuracy
	if acc <= 0 {
		acc = math.Sqrt(req.Heritability)
	}
	return runModel{
		genome:         gm,
		varEnv:         environmentalVariance(varG0, req.Heritability),
		gsErrVar:       varG0 * (1 - acc*acc) / (acc * acc),
		sigmaA0:        math.Sqrt(varG0),
		matingSystem:   req.MatingSystem,
		ssdGenerations: req.SSDGenerations,
	}
}

// cycleYearsFor is a strategy's cycle length in years (0 = time axis off).
// Genomic strategies use GenomicCycleYears in single-trait runs; multi-trait
// runs have no distinct genomic predictor, so every strategy uses CycleYears.
func cycleYearsFor(req SimRequest, cfg strategyConfig) float64 {
	if req.CycleYears <= 0 {
		return 0
	}
	if req.GenomicCycleYears > 0 && len(req.Traits) == 0 && (cfg.Rule == "genomic" || cfg.Rule == "imported_gebv") {
		return req.GenomicCycleYears
	}
	return req.CycleYears
}

// generationsFor is how many of its own cycles a strategy runs: the request
// horizon (Generations × CycleYears years) divided by its cycle length.
func generationsFor(req SimRequest, cfg strategyConfig) int {
	cycle := cycleYearsFor(req, cfg)
	if cycle <= 0 {
		return req.Generations
	}
	g := int(math.Round(float64(req.Generations) * req.CycleYears / cycle))
	if g < 1 {
		g = 1
	}
	return g
}

// maxGenerations bounds generationsFor over every strategy; the budget and
// validation use it so the shorter genomic cycle cannot exceed the caps.
func maxGenerations(req SimRequest) int {
	if req.CycleYears > 0 && req.GenomicCycleYears > 0 && req.GenomicCycleYears < req.CycleYears && len(req.Traits) == 0 {
		return generationsFor(req, strategyConfig{Rule: "genomic"})
	}
	return req.Generations
}

func environmentalVariance(varG0, h2 float64) float64 {
	if h2 <= 0 || h2 >= 1 {
		return 0
	}
	return varG0 * (1 - h2) / h2
}

type scoredIndividual struct {
	idx     int
	trait   float64
	genomic float64
	novelty float64
	score   float64
}

type strategyConfig struct {
	Name              string
	Code              string
	Summary           string
	Rule              string
	MatingRule        string
	TraitWeight       float64
	NoveltyWeight     float64
	SimilarityPenalty float64
	ParentMultiplier  float64
	UseCrisprSeed     bool
	ConservativeEdits bool
	// v0.7.28 — Issue 30. Strategy-level flag for ancestral-allele
	// introgression. When set, the worker loop calls seedAncestralLines
	// against the strategy's local population copy at gen 0 (before any
	// metrics are computed), and aggregateReplicates discounts the
	// climate penalty by climateDiscountForStrategy.
	UseAncestralSeed bool
	// v0.7.29 — Issue 08. UseImportedGEBV: when true AND the run
	// supplies an `Upload` with a `predictions` table, the strategy
	// scores gen-0 selection by the imported GEBV instead of the
	// simulator's internal genomic signal. After gen 0 the strategy
	// falls back to internal genomic scoring (offspring identities
	// are not tracked through reproduction, so the prediction can no
	// longer be looked up).
	UseImportedGEBV bool
	// v0.8.7 — Issue 38. Select on the target mix of seasons
	// (multi-environment trials) instead of normal-season nurseries.
	SelectInTargetEnv bool
	// v0.7.29 — Issue 08. Per-organism imported GEBVs aligned with the
	// gen-0 population order (NaN means "no prediction for this index;
	// fall back to internal scoring"). Populated by runSimulation
	// after the upload is loaded; the worker loop passes the cfg by
	// value so each task carries its own copy of the pointer.
	Gen0GEBV []float64
}

type progressFunc func(percent int, message string)

// v0.7.6 live histogram: per-generation allele-frequency spectrum snapshot.
// Emitted from inside the simulation for ONE tracked strategy (one replicate)
// so the async job handler can expose AFS progression while the run is live.
// Bins are 10 fixed-width buckets over [0, 1]: bin[k] counts markers with
// allele frequency in [k/10, (k+1)/10), with the last bin closed at 1.0.
type AFSSnapshot struct {
	Generation       int     `json:"generation"`
	TotalGenerations int     `json:"total_generations"`
	StrategyCode     string  `json:"strategy_code"`
	StrategyName     string  `json:"strategy_name"`
	Bins             [10]int `json:"bins"`
}

type snapshotFunc func(AFSSnapshot)

type SimJobStartResponse struct {
	JobID string `json:"job_id"`
}

type SimJobStatus struct {
	JobID          string       `json:"job_id"`
	Percent        int          `json:"percent"`
	Message        string       `json:"message"`
	Done           bool         `json:"done"`
	Error          string       `json:"error,omitempty"`
	Result         *SimResponse `json:"result,omitempty"`
	LatestSnapshot *AFSSnapshot `json:"latest_snapshot,omitempty"`
	// v0.7.13: snapshot queue. The status endpoint accepts ?since=<n> and
	// returns Snapshots[since:] plus SnapshotSeq = len(internal store). The
	// client polls fast (cheap), accumulates snapshots, and plays them back
	// on an independent UI timer so the chart is not capped by network rate
	// and stays smooth even after the simulation finishes.
	Snapshots   []AFSSnapshot `json:"snapshots,omitempty"`
	SnapshotSeq int           `json:"snapshot_seq"`
}

type simJob struct {
	ID             string
	CreatedAt      time.Time
	UpdatedAt      time.Time
	Percent        int
	Message        string
	Done           bool
	Error          string
	Result         *SimResponse
	LatestSnapshot *AFSSnapshot
	Snapshots      []AFSSnapshot // v0.7.13: full history of emitted snapshots for ?since= replay.
}

var simJobStore = struct {
	sync.Mutex
	NextID uint64
	Jobs   map[string]*simJob
}{Jobs: make(map[string]*simJob)}

func main() {
	listen := flag.String("listen", ":8080", "HTTP listen address, for example :8080 or 127.0.0.1:8080")
	selfCheck := flag.Bool("self-check", false, "print OK and exit (used by the self-update contract)")
	acmeWebroot := flag.String("acme-webroot", "auto", "webroot whose .well-known/acme-challenge/ files are served for certificate renewal; auto = <binary dir>/../html, off = disabled")
	privateHashSpec := flag.String("private-hash", "", "print a private/auth line for user:password and exit")
	flag.Parse()
	if *privateHashSpec != "" {
		line, err := privateHashCommand(*privateHashSpec)
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(2)
		}
		fmt.Println(line)
		return
	}
	if *selfCheck {
		fmt.Println("OK")
		os.Exit(0)
	}
	staticFS, err := fs.Sub(embeddedStatic, "static")
	if err != nil {
		log.Fatalf("static fs error: %v", err)
	}
	startSelfUpdateWatcher(selfUpdateInterval)
	mux := newMux(staticFS, *acmeWebroot)
	server := &http.Server{Addr: *listen, Handler: loggingMiddleware(mux), ReadHeaderTimeout: 5 * time.Second}
	log.Printf("BreedOS MVP server listening on http://%s", normalizeListenForLog(*listen))
	log.Fatal(server.ListenAndServe())
}

// newMux registers every page and endpoint.
func newMux(staticFS fs.FS, acmeWebroot string) *http.ServeMux {
	mux := http.NewServeMux()
	mux.HandleFunc("/api/simulate", simulateHandler)
	mux.HandleFunc("/api/simulate/start", startSimulationJobHandler)
	mux.HandleFunc("/api/simulate/status", simulationJobStatusHandler)
	mux.HandleFunc("/api/datasets", datasetsAPIHandler)
	mux.HandleFunc("/api/sensitivity/start", sensitivityStartHandler)
	mux.HandleFunc("/api/sensitivity/status", sensitivityStatusHandler)
	mux.HandleFunc("/health", func(w http.ResponseWriter, r *http.Request) {
		w.Header().Set("Content-Type", "application/json")
		_, _ = w.Write([]byte(`{"ok":true}`))
	})
	// v0.7.23 — Issue C. /api/version returns the build metadata so deploy
	// verification doesn't have to grep kicker HTML. The constants are
	// updated in lockstep with the version-bump touchpoints in this file.
	mux.HandleFunc("/api/version", versionHandler)
	// v0.8.1 — certificate renewal through the reverse proxy (acme.go).
	if dir := resolveACMEDir(acmeWebroot); dir != "" {
		mux.HandleFunc(acmeChallengePrefix, acmeChallengeHandler(dir))
		log.Printf("serving ACME challenges from %s", dir)
	}
	// v0.7.26 — Issue 05. Minimal upload workflow.
	mux.HandleFunc("/api/upload", uploadHandler)
	mux.HandleFunc("/api/founder-set", founderSetHandler) // v0.8.12
	// v0.8.14. Private data room: login, table list, download.
	mux.HandleFunc("/private", privateHandler)
	mux.HandleFunc("/private/", privateHandler)
	mux.HandleFunc("/mynotes", privateHandler)
	mux.HandleFunc("/mynotes/", privateHandler) // v0.8.18
	mux.HandleFunc("/api/private/datasets", privateDatasetsHandler)
	// v0.7.26 — Issue 05. Static fixture files for the example links on
	// the demo upload form. Embedded; only the four toy CSVs are served.
	mux.HandleFunc("/upload-fixture/", uploadFixtureHandler)
	// v0.7.31 — Promptogenesis v0.1 Prompt Genome Mapper.
	// See ingest-done/handoff-dna-prompt.md.done Section 6.
	mux.HandleFunc("/api/promptbio/map", promptbioMapHandler)
	// v0.7.32 — Promptogenesis v0.2 Prompt Genome Diff.
	// See ingest-done/06-prompt-dna.md.done + handoff Section 6.4.
	mux.HandleFunc("/api/promptbio/diff", promptbioDiffHandler)
	// v0.7.33 — Issue 07 substrate abstraction: promptbio simulate.
	// Runs the same five core engine moves over the prompt substrate.
	mux.HandleFunc("/api/promptbio/simulate", promptbioSimulateHandler)
	// v0.7.34 — Issue 03 Prompt Evolution Loop. Population × niches
	// → lineage tree + niche specialists + Pareto front.
	mux.HandleFunc("/api/promptbio/evolve", promptbioEvolveHandler)
	// v0.7.35 — Issue 30 Epistemology & Truth Maintenance.
	mux.HandleFunc("/api/promptbio/epistemology/plan", promptbioEpistemologyPlanHandler)
	mux.HandleFunc("/api/promptbio/epistemology/gate", promptbioEpistemologyGateHandler)
	mux.HandleFunc("/api/promptbio/epistemology/update", promptbioEpistemologyUpdateHandler)
	// v0.7.36 — Issue 16 v1.3 Prompt Evaluation Lab.
	mux.HandleFunc("/api/promptbio/eval/run", promptbioEvalRunHandler)
	mux.HandleFunc("/api/promptbio/eval/regression", promptbioEvalRegressionHandler)
	// v0.7.37 — Issue 33 v3.0 Unified Prompt Organism Architecture.
	mux.HandleFunc("/api/promptbio/organism/build", promptbioOrganismBuildHandler)
	mux.HandleFunc("/api/promptbio/organism/validate", promptbioOrganismValidateHandler)
	mux.HandleFunc("/api/promptbio/organism/catalogues", promptbioOrganismCataloguesHandler)
	// v0.7.38 — Issue 34 v3.1 Prompt Organism Design Patterns.
	mux.HandleFunc("/api/promptbio/pattern-select", promptbioPatternSelectHandler)
	mux.HandleFunc("/api/promptbio/pattern-compose", promptbioPatternComposeHandler)
	mux.HandleFunc("/api/promptbio/anti-patterns", promptbioAntiPatternsHandler)
	mux.HandleFunc("/api/promptbio/patterns", promptbioPatternsListHandler)
	mux.HandleFunc("/", func(w http.ResponseWriter, r *http.Request) {
		path := strings.TrimPrefix(r.URL.Path, "/")
		switch path {
		case "":
			path = "index.html"
		case "demo":
			path = "demo.html"
		case "ru":
			path = "index-ru.html"
		case "es":
			path = "index-es.html"
		case "uz":
			path = "index-uz.html"
		case "datasets":
			path = "datasets.html"
		case "theory":
			path = "theory.html"
		case "promptbio":
			path = "promptbio.html"
		}
		if strings.Contains(path, "..") {
			http.Error(w, "bad path", http.StatusBadRequest)
			return
		}
		data, err := fs.ReadFile(staticFS, path)
		if err != nil {
			http.NotFound(w, r)
			return
		}
		setContentType(w, path)
		_, _ = w.Write(data)
	})
	return mux
}

func simulateHandler(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodPost {
		http.Error(w, "use POST", http.StatusMethodNotAllowed)
		return
	}
	defer r.Body.Close()
	req, err := decodeSimRequest(r.Body)
	if err != nil {
		http.Error(w, err.Error(), http.StatusBadRequest)
		return
	}
	if err := authorizePrivateDataset(r, req.Dataset); err != nil {
		http.Error(w, err.Error(), http.StatusForbidden)
		return
	}
	resp, err := runSimulation(req)
	if err != nil {
		http.Error(w, err.Error(), http.StatusBadRequest)
		return
	}
	w.Header().Set("Content-Type", "application/json")
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	if err := enc.Encode(resp); err != nil {
		log.Printf("encode response: %v", err)
	}
}

func startSimulationJobHandler(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodPost {
		http.Error(w, "use POST", http.StatusMethodNotAllowed)
		return
	}
	defer r.Body.Close()
	req, err := decodeSimRequest(r.Body)
	if err != nil {
		http.Error(w, err.Error(), http.StatusBadRequest)
		return
	}
	if err := authorizePrivateDataset(r, req.Dataset); err != nil {
		http.Error(w, err.Error(), http.StatusForbidden)
		return
	}
	normalizeRequest(&req)
	strategies := buildStrategyConfigs(req)
	if err := validateRequest(req, len(strategies)); err != nil {
		http.Error(w, err.Error(), http.StatusBadRequest)
		return
	}
	id := createSimulationJob()
	go func(jobID string, jobReq SimRequest) {
		resp, err := runSimulationWithCallbacks(jobReq,
			func(percent int, message string) { updateSimulationJob(jobID, percent, message, nil, "", false) },
			func(snap AFSSnapshot) { updateSimulationJobSnapshot(jobID, snap) })
		if err != nil {
			updateSimulationJob(jobID, 100, "failed", nil, err.Error(), true)
			return
		}
		updateSimulationJob(jobID, 100, "complete", &resp, "", true)
	}(id, req)
	writeJSON(w, SimJobStartResponse{JobID: id})
}

func simulationJobStatusHandler(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodGet {
		http.Error(w, "use GET", http.StatusMethodNotAllowed)
		return
	}
	q := r.URL.Query()
	id := q.Get("id")
	if id == "" {
		http.Error(w, "missing id", http.StatusBadRequest)
		return
	}
	since := 0
	if s := q.Get("since"); s != "" {
		if n, err := strconv.Atoi(s); err == nil && n >= 0 {
			since = n
		}
	}
	status, ok := getSimulationJobStatus(id, since)
	if !ok {
		http.Error(w, "job not found", http.StatusNotFound)
		return
	}
	writeJSON(w, status)
}

// decodeSimRequest parses a simulate request body. Missing fields take the
// defaults in normalizeRequest; an explicit "selection_percent": 0 is
// rejected instead of being defaulted to 10 (v0.8.0 — Issue 34).
func decodeSimRequest(body io.Reader) (SimRequest, error) {
	raw, err := io.ReadAll(body)
	if err != nil {
		return SimRequest{}, fmt.Errorf("read body: %w", err)
	}
	var req SimRequest
	dec := json.NewDecoder(bytes.NewReader(raw))
	dec.DisallowUnknownFields()
	if err := dec.Decode(&req); err != nil {
		return SimRequest{}, fmt.Errorf("invalid json: %w", err)
	}
	var fields map[string]json.RawMessage
	if json.Unmarshal(raw, &fields) == nil {
		if v, ok := fields["selection_percent"]; ok && req.SelectionPercent == 0 && string(v) != "null" {
			return SimRequest{}, errors.New("selection_percent must be in (0, 100] — it is a percent on a 0–100 scale (e.g. 20 for 20%); got 0")
		}
	}
	return req, nil
}

func createSimulationJob() string {
	now := time.Now()
	simJobStore.Lock()
	defer simJobStore.Unlock()
	cleanupSimulationJobsLocked(now)
	simJobStore.NextID++
	id := fmt.Sprintf("job-%d-%d", now.UnixNano(), simJobStore.NextID)
	simJobStore.Jobs[id] = &simJob{ID: id, CreatedAt: now, UpdatedAt: now, Percent: 0, Message: "queued"}
	return id
}

func updateSimulationJob(id string, percent int, message string, result *SimResponse, errText string, done bool) {
	if percent < 0 {
		percent = 0
	}
	if percent > 100 {
		percent = 100
	}
	now := time.Now()
	simJobStore.Lock()
	defer simJobStore.Unlock()
	job := simJobStore.Jobs[id]
	if job == nil {
		return
	}
	if percent < job.Percent && !done {
		percent = job.Percent
	}
	job.Percent = percent
	if message != "" {
		job.Message = message
	}
	job.Result = result
	job.Error = errText
	job.Done = done
	job.UpdatedAt = now
}

func getSimulationJobStatus(id string, since int) (SimJobStatus, bool) {
	now := time.Now()
	simJobStore.Lock()
	defer simJobStore.Unlock()
	cleanupSimulationJobsLocked(now)
	job := simJobStore.Jobs[id]
	if job == nil {
		return SimJobStatus{}, false
	}
	var snapCopy *AFSSnapshot
	if job.LatestSnapshot != nil {
		s := *job.LatestSnapshot
		snapCopy = &s
	}
	// v0.7.13: return only snapshots emitted after the client's `since` index.
	// Total count is always exposed as SnapshotSeq so the client can advance.
	totalSeq := len(job.Snapshots)
	var newSnaps []AFSSnapshot
	if since < totalSeq {
		newSnaps = make([]AFSSnapshot, totalSeq-since)
		copy(newSnaps, job.Snapshots[since:])
	}
	return SimJobStatus{
		JobID:          job.ID,
		Percent:        job.Percent,
		Message:        job.Message,
		Done:           job.Done,
		Error:          job.Error,
		Result:         job.Result,
		LatestSnapshot: snapCopy,
		Snapshots:      newSnaps,
		SnapshotSeq:    totalSeq,
	}, true
}

// updateSimulationJobSnapshot stores the latest per-generation AFS snapshot
// for the tracked strategy. Called concurrently from the worker pool, so it
// acquires the same mutex as updateSimulationJob. The pointer holds a copy
// to avoid aliasing with the caller's stack-allocated snapshot.
// v0.7.6 live histogram.
func updateSimulationJobSnapshot(id string, snap AFSSnapshot) {
	simJobStore.Lock()
	defer simJobStore.Unlock()
	job := simJobStore.Jobs[id]
	if job == nil {
		return
	}
	s := snap
	job.LatestSnapshot = &s
	// v0.7.13: append to history so /api/simulate/status?since= can replay
	// missed frames. Maximum generations is 200 (UI cap), so the slice stays
	// small.
	job.Snapshots = append(job.Snapshots, s)
	job.UpdatedAt = time.Now()
}

func cleanupSimulationJobsLocked(now time.Time) {
	for id, job := range simJobStore.Jobs {
		if now.Sub(job.UpdatedAt) > 30*time.Minute {
			delete(simJobStore.Jobs, id)
		}
	}
}
func writeJSON(w http.ResponseWriter, v any) {
	w.Header().Set("Content-Type", "application/json")
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	if err := enc.Encode(v); err != nil {
		log.Printf("encode response: %v", err)
	}
}

func runSimulation(req SimRequest) (SimResponse, error) {
	return runSimulationWithCallbacks(req, nil, nil)
}

func runSimulationWithProgress(req SimRequest, progress progressFunc) (SimResponse, error) {
	return runSimulationWithCallbacks(req, progress, nil)
}

// runSimulationWithCallbacks is the v0.7.6 entry point that adds an optional
// AFS snapshot callback alongside the existing progress callback. The snapshot
// callback is invoked at most once per generation, from a worker goroutine,
// for ONE chosen strategy (preferring "balanced") and ONE replicate (index 0).
// Both callbacks may be nil. The sync /api/simulate path passes nil for both.
func runSimulationWithCallbacks(req SimRequest, progress progressFunc, snapshot snapshotFunc) (SimResponse, error) {
	reportProgress(progress, 1, "normalizing request")
	normalizeRequest(&req)
	// v0.7.21 — Issue 18. Multi-trait branch. When req.Traits is set, the
	// run uses runMultiTraitSimulation; the single-trait path below is
	// untouched (bit-identical backward compatibility for existing payloads).
	if len(req.Traits) > 0 {
		return runMultiTraitSimulation(req, progress, snapshot)
	}
	strategies := buildStrategyConfigs(req)
	if err := validateRequest(req, len(strategies)); err != nil {
		return SimResponse{}, err
	}
	rng := rand.New(rand.NewSource(req.Seed))

	var initial []organism
	var datasetMeta *loadedDataset
	var upload *UploadedDataset
	var targetKeep []int // v0.8.11: target columns in the full dataset
	switch {
	case req.Upload != "":
		// v0.7.26 — Issue 05. Upload path: founder population comes
		// from an in-memory upload. Takes precedence over Dataset.
		up, ok := getUpload(req.Upload)
		if !ok {
			return SimResponse{}, fmt.Errorf("upload %q not found or expired (uploads live for %s)", req.Upload, uploadTTL)
		}
		if up.Genotype == nil || up.Genotype.dataset == nil {
			return SimResponse{}, fmt.Errorf("upload %q has no genotype", req.Upload)
		}
		keep, err := resolveTargets(req.TargetLoci, up.Genotype.dataset)
		if err != nil {
			return SimResponse{}, err
		}
		ds := subsampleDatasetKeeping(up.Genotype.dataset, req.PopulationSize, req.Markers, keep, rng)
		req.PopulationSize = len(ds.individuals)
		req.Markers = ds.markerCount
		datasetMeta = ds
		targetKeep = keep
		upload = up
		initial = clonePopulation(ds.individuals)
		reportProgress(progress, 3, fmt.Sprintf("loaded upload %s: N=%d, markers=%d (ephemeral, in-memory)",
			req.Upload, req.PopulationSize, req.Markers))
	case datasetSelected(req.Dataset):
		ds, err := loadDataset(req.Dataset)
		if err != nil {
			return SimResponse{}, fmt.Errorf("load dataset %q: %w", req.Dataset, err)
		}
		keep, err := resolveTargets(req.TargetLoci, ds)
		if err != nil {
			return SimResponse{}, err
		}
		targetKeep = keep
		ds = subsampleDatasetKeeping(ds, req.PopulationSize, req.Markers, keep, rng)
		req.PopulationSize = len(ds.individuals)
		req.Markers = ds.markerCount
		datasetMeta = ds
		initial = clonePopulation(ds.individuals)
		reportProgress(progress, 3, fmt.Sprintf("loaded dataset %s: N=%d, markers=%d%s",
			req.Dataset, req.PopulationSize, req.Markers, placeholderTag(ds)))
	default:
		if len(req.TargetLoci) > 0 {
			return SimResponse{}, errors.New("target_loci names gene columns of a genotype table: upload one, or use pyramid_genes for a synthetic population")
		}
		initial = makeInitialPopulationPloidy(req.PopulationSize, req.Markers, runPloidy(req, nil), rng)
	}
	// v0.8.11. Ploidy comes from the data; a request that contradicts it
	// is an error rather than a silent reinterpretation.
	ploidy := runPloidy(req, datasetMeta)
	if datasetMeta != nil && req.Ploidy != 0 && req.Ploidy != ploidy {
		return SimResponse{}, fmt.Errorf("the founder data is %s but ploidy %d was requested", ploidyName(ploidy), req.Ploidy)
	}
	if ploidy > 2 && lineBreeding(req) {
		return SimResponse{}, errors.New("SSD / doubled-haploid line breeding is modelled for diploids only; use mating_system random for tetraploid data")
	}
	req.Ploidy = ploidy
	if datasetMeta != nil && (req.PyramidGenes > 0) {
		return SimResponse{}, errors.New("pyramid_genes adds synthetic genes to a synthetic population; with uploaded or built-in data name the gene columns in target_loci")
	}

	// v0.8.9. A small dataset (e.g. a dozen SSR loci) can hold fewer
	// markers than the requested QTL count; makeEffects needs distinct
	// markers, so the count is reduced and the run notes say so.
	qtlRequested := req.QTLCount
	if req.QTLCount > req.Markers {
		req.QTLCount = req.Markers / 4
		if req.QTLCount < 1 {
			req.QTLCount = 1
		}
	}
	effects := makeEffects(req.Markers, req.QTLCount, rng)
	// v0.8.6 — Issue 37. Uploaded phenotypes replace the synthetic QTL
	// with SNP-BLUP effects at the simulation's marker columns.
	effectsSource := "synthetic_qtl"
	var effectEstimate *EffectEstimateSummary
	if upload != nil {
		est, sum, err := effectsFromUpload(upload, datasetMeta.origCols, req.Heritability, rand.New(rand.NewSource(req.Seed+effectsSeedOffset)))
		if err != nil {
			return SimResponse{}, fmt.Errorf("estimate marker effects from the uploaded phenotype: %w", err)
		}
		if est != nil {
			effects, effectEstimate, effectsSource = est, sum, "estimated_from_phenotype"
			reportProgress(progress, 4, fmt.Sprintf("marker effects estimated from %d phenotyped lines (CV predictive ability %.2f)", sum.Phenotyped, sum.CVPredictiveAbility))
		}
	}
	// v0.8.20 — Issue 49. Without usable phenotypes, imported GEBVs define
	// the trait: a random synthetic trait has nothing to do with them, and
	// selecting on them would look worthless whatever their quality.
	if upload != nil && effectEstimate == nil {
		est, sum, err := effectsFromPredictions(upload, datasetMeta.origCols, rand.New(rand.NewSource(req.Seed+effectsSeedOffset)))
		if err != nil {
			return SimResponse{}, fmt.Errorf("back-solve marker effects from the imported GEBVs: %w", err)
		}
		if est != nil {
			effects, effectEstimate, effectsSource = est, sum, "backsolved_from_gebv"
			reportProgress(progress, 4, fmt.Sprintf("marker effects back-solved from %d imported GEBVs (fit r = %.2f)", sum.Phenotyped, sum.FitCorrelation))
		}
	}
	// v0.8.11. Pyramiding targets: named gene columns of the data, or
	// synthetic genes in their own donor founders. Resistance genes do not
	// act on the selected trait, so synthetic QTL effects there are removed.
	var targets []int
	var targetNames []string
	if req.PyramidGenes > 0 {
		targets = setupSyntheticPyramid(initial, effects, req.PyramidGenes, ploidy, rand.New(rand.NewSource(req.Seed+pyramidSeedOffset)))
		for k := range targets {
			targetNames = append(targetNames, fmt.Sprintf("R%d", k+1))
		}
	} else if len(targetKeep) > 0 {
		for _, k := range targetKeep {
			for j, c := range datasetMeta.origCols {
				if c == k {
					targets = append(targets, j)
					targetNames = append(targetNames, datasetMeta.markerNames[j])
					if effectEstimate == nil {
						effects[j] = 0
					}
				}
			}
		}
	}
	// v0.8.0. Founder phase is drawn from its own stream so the QTL
	// effects above stay identical to v0.7.x for the same seed.
	gm := buildGenomeMap(req, datasetMeta)
	gm.ploidyN = ploidy
	initFounders(initial, gm, rand.New(rand.NewSource(req.Seed+founderPhaseSeedOffset)))
	// v0.8.8 — Issue 39. Line breeding starts from inbred lines.
	inbredFounders := 0
	if lineBreeding(req) {
		inbredFounders = homozygousFounders(initial, gm, 0.05, rand.New(rand.NewSource(req.Seed+founderPhaseSeedOffset+1)))
	}
	// v0.8.12. A marker some cM from its gene: the gene becomes a linked
	// locus, in coupling with the marker in the founders; MAS keeps
	// selecting on the marker, the pyramid is reported by gene.
	var genes []int
	if len(targets) > 0 && req.MarkerDistanceCM > 0 {
		genes = gm.addLinkedLoci(targets, targetNames, req.MarkerDistanceCM)
		extendLinked(initial, targets, genes, gm.markers)
		req.Markers = gm.markers
		effects = append(effects, make([]float64, len(genes))...)
	}
	model := newRunModel(req, gm, initial, effects)
	model.traitFromGEBV = effectsSource == "backsolved_from_gebv"
	model.targets = targets
	model.genes = genes
	// v0.8.13. Recurrent parent for backcrossing, and its genome share
	// for every strategy.
	if len(targets) > 0 {
		var ids []string
		if datasetMeta != nil {
			ids = datasetMeta.accessionIDs
		}
		rp, err := chooseRecurrentParent(initial, effects, targets, ids, req.RecurrentParent)
		if err != nil {
			return SimResponse{}, err
		}
		model.recurrent = clonePopulation(initial[rp : rp+1])[0]
		model.recurrentSet = recurrentLabelSet(rp, ploidy)
		model.recurrentID = fmt.Sprintf("founder #%d", rp+1)
		if rp < len(ids) {
			model.recurrentID = ids[rp]
		}
		model.backcrossGens = req.BackcrossGenerations
	}
	// v0.8.7 — Issue 38. Under a climate scenario, selection uses the
	// normal-season effects while every metric is on the target mix of
	// seasons (gxe.go).
	metricEffects := effects
	gxe := buildGxE(effects, req.Climate, rand.New(rand.NewSource(req.Seed+gxeSeedOffset)), append(append([]int(nil), targets...), genes...)...)
	if gxe != nil {
		metricEffects = gxe.target
		_, vgT := meanVar(geneticValues(initial, gxe.target))
		model.sigmaA0 = math.Sqrt(vgT)
		model.varEnvTarget = environmentalVariance(vgT, req.Heritability)
		gxe.founderRG = round4(pearson(geneticValues(initial, effects), geneticValues(initial, gxe.stress)))
	}
	baseFreq := alleleFreq(initial, req.Markers)
	baseDiversity := diversityOf(baseFreq, gm.layout)
	baseMean := meanGeneticValue(initial, metricEffects)
	rareUsefulAtStart := rareUsefulLoci(baseFreq, metricEffects, gm.layout)
	candidates := rankEditCandidates(baseFreq, withoutIndicators(editScaleEffects(metricEffects, effectEstimate != nil), gm.layout), req.CrisprEdits, baseDiversity)
	// v0.8.9. Without an edit target (e.g. SSR-only data, where alleles are
	// not edit targets) the CRISPR strategies would be balanced selection
	// under a misleading name; drop them and say so.
	crisprSkipped := false
	if req.CrisprEnabled && req.CrisprEdits > 0 && len(candidates) == 0 {
		kept := strategies[:0:0]
		for _, cfg := range strategies {
			if !cfg.UseCrisprSeed {
				kept = append(kept, cfg)
			}
		}
		strategies, crisprSkipped = kept, true
	}
	// v0.7.29 — Issue 08. Patch the imported-GEBV slice onto the
	// imported_gebv strategy entry (if present). Computed once from
	// the upload's accession IDs; aligned with the gen-0 population.
	if req.Upload != "" && datasetMeta != nil && len(datasetMeta.accessionIDs) > 0 {
		gen0 := gen0GEBVOverride(req.Upload, datasetMeta.accessionIDs)
		if gen0 != nil {
			for i := range strategies {
				if strategies[i].UseImportedGEBV {
					strategies[i].Gen0GEBV = gen0
				}
			}
		}
	}
	reportProgress(progress, 5, "initial population, candidate edits, and strategy set ready")
	results, reps := simulateStrategiesDecisionEngine(req, strategies, model, initial, metricEffects, effects, gxe, baseFreq, baseDiversity, baseMean, rareUsefulAtStart, candidates, progress, snapshot)
	annotateDecisionScores(results)
	annotateFeasibility(req, results, baseDiversity)
	confidence := recommendationConfidence(req, strategies, reps, results, baseDiversity)
	decision := buildDecisionSummary(req, results, baseDiversity, reportFacts{effectsSource: effectsSource, multiAllelic: gm.layout != nil, gxe: gxe != nil, confidence: confidence})
	// v0.7.18 — Issue 13/15. Classify the planned edit set under the EU NGT
	// regulation. Only attach when the user actually planned edits; otherwise
	// the field is omitted from the JSON (omitempty).
	if req.CrisprEnabled && req.CrisprEdits > 0 && len(candidates) > 0 {
		c := ClassifyEditSet(candidates, req.NGT)
		decision.NGT = &c
	}
	// v0.7.27 — Issue 07. Aggregate edit-vs-cross-vs-wait counts over
	// the per-candidate classifications produced by rankEditCandidates.
	decision.EditDecisions = summarizeEditDecisions(candidates)
	reportProgress(progress, 98, "building response")
	notes := buildNotes(req, len(strategies), baseDiversity, datasetMeta, gm)
	if crisprSkipped {
		notes = append(notes, "CRISPR strategies skipped: the founder data has no biallelic marker to edit (SSR alleles are not edit targets).")
	}
	if req.QTLCount != qtlRequested {
		notes = append(notes, fmt.Sprintf("qtl_count reduced from %d to %d: the founder data has only %d markers.", qtlRequested, req.QTLCount, req.Markers))
	}
	var lociInfo *ssrInfo
	if gm.layout != nil && datasetMeta != nil && datasetMeta.ssr != nil {
		info := *datasetMeta.ssr
		lociInfo = &info
		used := fmt.Sprintf("all %d", info.Loci)
		if gm.layout.loci() < info.Loci {
			used = fmt.Sprintf("%d of %d (whole loci, even stride; raise markers to use more)", gm.layout.loci(), info.Loci)
		}
		imputed := ""
		if info.ImputedCalls > 0 {
			imputed = fmt.Sprintf(" %.1f%% of locus calls were missing and were drawn from the locus allele frequencies.", 100*float64(info.ImputedCalls)/float64(info.TotalCalls))
		}
		source := "Trait effects sit on SSR alleles as proxies for linked QTL."
		if effectEstimate != nil {
			source = "Trait effects are estimated from your phenotypes on the SSR alleles."
		}
		indicators := 0
		for m := 0; m < gm.markers; m++ {
			if gm.layout.isIndicator(m) {
				indicators++
			}
		}
		notes = append(notes, fmt.Sprintf("Multi-allelic markers (%s): %s SSR loci used, %d alleles (%d–%d per locus in the file). Each allele is an indicator marker inherited as a unit with its locus. Diversity is Nei's expected heterozygosity over the SSR loci; alleles_retained counts alleles still present.%s %s", info.Format, used, indicators, info.MinAlleles, info.MaxAlleles, imputed, source))
	}
	if ploidy > 2 {
		notes = append(notes, fmt.Sprintf("Autotetraploid: four homologues per chromosome, dosage 0–4. In meiosis the homologues pair at random into two bivalents and each gamete takes one recombinant chromatid from each (random chromosome segregation; double reduction is not modelled). Heterozygosity decays more slowly than in diploids — 4N gene copies per generation instead of 2N."))
	}
	if len(targets) > 0 {
		src := "named gene columns of the genotype table"
		if req.PyramidGenes > 0 {
			src = fmt.Sprintf("synthetic genes, each carried homozygously by its own %.0f%% of founders", 100*pyramidDonorShare)
		}
		notes = append(notes, fmt.Sprintf("Gene pyramiding: %d target genes (%s) — %s. Target genes do not act on the selected trait; MAS ranks candidates by target alleles first, then by phenotype. pyramid_complete is the share of individuals homozygous for every target.", len(targets), strings.Join(targetNames, ", "), src))
		if req.BackcrossGenerations > 0 {
			notes = append(notes, fmt.Sprintf("Marker-assisted backcrossing: recurrent parent %s (%s); the F1 cross and %d backcrosses with foreground selection on the markers and background selection on the recurrent parent's genome (identity by descent at the tracker loci), then intercrossing / line derivation under the run's mating system. Expected recurrent genome without background selection: 1 − (1/2)^(n+1) = %.1f%%. recurrent_genome is reported for every strategy.", model.recurrentID, recurrentHow(req), req.BackcrossGenerations, 100*expectedRecurrentGenome(req.BackcrossGenerations)))
		}
		if len(genes) > 0 {
			notes = append(notes, fmt.Sprintf("Linked markers: each gene sits %.1f cM from the marker it is selected on (Haldane r = %.3f per meiosis). Founders carry marker and gene in coupling; recombination separates them. MAS sees the markers only; pyramid_complete counts the genes, pyramid_by_marker the markers, pyramid_marker_only the plants that pass marker screening without the full gene set.", req.MarkerDistanceCM, haldaneR(req.MarkerDistanceCM)))
		}
	}
	if lineBreeding(req) {
		how := "one doubled-haploid step (fully homozygous lines)"
		if req.MatingSystem == matingSSD {
			how = fmt.Sprintf("%d generations of single-seed descent (expected residual heterozygosity %.1f%% of the F1)", req.SSDGenerations, 100*math.Pow(0.5, float64(req.SSDGenerations)))
		}
		notes = append(notes, fmt.Sprintf("Line breeding: selected lines are crossed in pairs and each F1 becomes an inbred line by %s. h² is on an entry-mean basis among lines. Inbreeding F is coancestry among lines; homozygosity within a line is the goal and is not counted as risk. %d of %d founders were converted to homozygous lines (the rest were already inbred).", how, inbredFounders, len(initial)))
		decision.KeyAssumptions = append(decision.KeyAssumptions, "Self-pollinating line breeding (cross → SSD/DH → line); one cycle = cross + line derivation + evaluation. Set cycle_years to the program's real cycle length.")
	}
	if gxe != nil {
		notes = append(notes, fmt.Sprintf("Climate as G×E: %s in %.0f%% of seasons with a %.0f%% mean yield loss. Normal- and stress-season performance share %d QTL; %d act only in normal seasons (yield potential) and %d only under stress. Founder genetic correlation rg = %.2f (target %.2f). Strategies select in normal-season nurseries unless marked otherwise; gain is reported for the target mix of seasons.", req.Climate.Mode, 100*gxe.frequency, 100*gxe.loss, gxe.nShared, gxe.nNormal, gxe.nStress, gxe.founderRG, gxe.rg))
		decision.KeyAssumptions = append(decision.KeyAssumptions, fmt.Sprintf("Climate stress modelled as genotype × environment interaction (rg = %.2f between normal and stress seasons), not as a uniform penalty.", gxe.founderRG))
	}
	if effectEstimate != nil && effectsSource == "backsolved_from_gebv" {
		e := effectEstimate
		notes = append(notes, fmt.Sprintf("Trait architecture from your GEBVs: no usable phenotypes were uploaded, so marker effects were back-solved from %d imported breeding values × %d markers (the effects reproduce the GEBVs with r = %.2f). GEBVs are shrunken predictions: genetic variance and response are understated, and lines the predictor ranks wrongly are ranked wrongly here too. Imported-GEBV selection keeps the configured prediction accuracy instead of being treated as exact. Gain is in GEBV units.", e.Phenotyped, e.Markers, e.FitCorrelation))
		decision.KeyAssumptions = append(decision.KeyAssumptions, fmt.Sprintf("Marker effects back-solved from the imported GEBVs (fit r = %.2f), not synthetic QTL.", e.FitCorrelation))
	} else if upload != nil && upload.Predictions != nil && effectEstimate == nil {
		notes = append(notes, fmt.Sprintf("⚠ The simulated trait is synthetic: fewer than %d genotyped lines have a phenotype or an imported GEBV. The imported GEBVs do not describe this trait, so the result of imported-GEBV selection says nothing about their quality.", minPhenotypedForEffects))
	} else if effectEstimate != nil {
		e := effectEstimate
		sub := ""
		if e.SubsampledPhenotyped {
			sub = fmt.Sprintf(" (a random %d of the phenotyped lines)", maxPhenotypedForEffects)
		}
		notes = append(notes, fmt.Sprintf("Trait architecture from your data: SNP-BLUP effects for %q on %d phenotyped lines%s × %d markers (h² assumed %.2f, λ = %.4g). %d-fold cross-validated predictive ability r = %.2f, accuracy ≈ %.2f. Forward simulation treats these shrunken estimates as the true effects, so genetic variance and response are understated where accuracy is low. Gain is in the phenotype's units.", e.Trait, e.Phenotyped, sub, e.Markers, e.HeritabilityAssumed, e.Lambda, e.Folds, e.CVPredictiveAbility, e.CVAccuracyApprox))
		decision.KeyAssumptions = append(decision.KeyAssumptions, fmt.Sprintf("Marker effects estimated from the uploaded phenotype by SNP-BLUP (CV accuracy ≈ %.2f), not synthetic QTL.", e.CVAccuracyApprox))
	}
	synthetics := buildSyntheticReport(req, results, reps)
	if req.FamilyCount > 0 {
		notes = append(notes, familyNotes(req)...)
		if line := familySummaryLine(results); line != "" {
			decision.Interpretation = append(decision.Interpretation, line)
		}
	}
	if synthetics != nil {
		notes = append(notes, "Synthetic varieties: "+synthetics.Note)
		decision.Interpretation = append(decision.Interpretation, syntheticSummaryLine(synthetics, recommendedCode(decision)))
	}
	if lociInfo != nil {
		decision.Interpretation = append(decision.Interpretation, alleleRetentionLine(results))
	}
	if len(targets) > 0 {
		if line := pyramidSummaryLine(results, targetNames, req.CycleYears, req.MarkerDistanceCM); line != "" {
			decision.Interpretation = append(decision.Interpretation, line)
		}
		if line := mabcSummaryLine(results, func(r StrategyResult) float64 {
			if bc := req.BackcrossGenerations + 1; bc < len(r.Metrics) {
				return r.Metrics[bc].RecurrentGenome
			}
			return r.Final.RecurrentGenome
		}, req, model.recurrentID); line != "" {
			decision.Interpretation = append(decision.Interpretation, line)
		}
		decision.Interpretation = append(decision.Interpretation, pyramidPlanningLine(len(targets), req))
	}
	return SimResponse{Request: req, Decision: decision, Strategies: results, CandidateEdits: candidates, Notes: notes, DegenerateRun: degenerateParentPool(req), EffectsSource: effectsSource, EffectEstimate: effectEstimate, Loci: lociInfo, Synthetics: synthetics}, nil
}

// alleleRetentionLine summarises allelic richness across strategies.
func alleleRetentionLine(results []StrategyResult) string {
	best, worst := -1, -1
	for i, r := range results {
		if isBaselineStrategy(r.Code) {
			continue
		}
		if best < 0 || r.Final.AllelesRetained > results[best].Final.AllelesRetained {
			best = i
		}
		if worst < 0 || r.Final.AllelesRetained < results[worst].Final.AllelesRetained {
			worst = i
		}
	}
	if best < 0 {
		return ""
	}
	b, w := results[best], results[worst]
	return fmt.Sprintf("SSR allelic richness: %s keeps %d of %d alleles; %s keeps %d. Alleles lost from a closed population do not come back without new germplasm.", b.Name, b.Final.AllelesRetained, b.Final.AllelesAtStart, w.Name, w.Final.AllelesRetained)
}

// effectsSeedOffset separates the cross-validation fold RNG from the run
// stream (v0.8.6).
const effectsSeedOffset = 0x0e57_0860

// editScaleEffects puts estimated effects (trait units, shrunk) on the
// scale the edit-vs-cross-vs-wait thresholds expect: SD units of the
// non-zero effects, as the synthetic QTL draw is. Synthetic effects pass
// through unchanged.
func editScaleEffects(effects []float64, estimated bool) []float64 {
	if !estimated {
		return effects
	}
	nz := make([]float64, 0, len(effects))
	for _, e := range effects {
		if e != 0 {
			nz = append(nz, e)
		}
	}
	sd := stddev(nz)
	if sd <= 0 {
		return effects
	}
	out := make([]float64, len(effects))
	for i, e := range effects {
		out[i] = e / sd
	}
	return out
}

// pyramidSeedOffset separates the synthetic donor draw from the run stream.
const pyramidSeedOffset = 0x00b1_0811

// runPloidy is the ploidy of the run: the data's, else the request's
// (default 2).
func runPloidy(req SimRequest, ds *loadedDataset) int {
	if ds != nil && ds.ploidy > 2 {
		return ds.ploidy
	}
	if ds == nil && req.Ploidy == 4 {
		return 4
	}
	return 2
}

func ploidyName(p int) string {
	if p == 4 {
		return "tetraploid"
	}
	return "diploid"
}

// gxeSeedOffset separates the G×E architecture draw from the run stream.
const gxeSeedOffset = 0x06e0_0870

// founderPhaseSeedOffset separates the founder-phase RNG stream from the
// main run stream (v0.8.0).
const founderPhaseSeedOffset = 0x5eed_0800

// degenerateParentPool reports whether truncation at the requested
// selection intensity yields fewer than two parents, so selectParents has
// to floor the pool to 2 (Issue 34).
func degenerateParentPool(req SimRequest) bool {
	return int(math.Round(float64(req.PopulationSize)*req.SelectionPercent/100.0)) < 2
}

func datasetSelected(name string) bool {
	switch strings.ToLower(strings.TrimSpace(name)) {
	case "", "synthetic":
		return false
	}
	return true
}

func placeholderTag(ds *loadedDataset) string {
	if ds != nil && ds.isPlaceholder {
		return " [PLACEHOLDER fixture]"
	}
	return ""
}

func buildNotes(req SimRequest, strategyCount int, baseDiversity float64, datasetMeta *loadedDataset, gm *genomeMap) []string {
	workers := effectiveWorkerCount(req.WorkerCount, strategyCount*req.Replicates)
	notes := []string{}
	// v0.8.0 — Issue 34. A floored parent pool invalidates the whole
	// report, so it leads the notes instead of trailing them.
	if degenerateParentPool(req) {
		baseParents := float64(req.PopulationSize) * req.SelectionPercent / 100.0
		notes = append(notes, fmt.Sprintf("⚠ DEGENERATE RUN: selection_percent = %g selects %.2g of %d individuals, so every selecting strategy was forced to 2 parents. The inbreeding, diversity and feasibility figures below describe that 2-parent bottleneck, not your intended program. selection_percent is a percent on a 0–100 scale — raise it (e.g. 20 for 20%%) or increase population_size.", req.SelectionPercent, baseParents, req.PopulationSize))
	}
	notes = append(notes,
		"This MVP is a decision-layer simulator, not a wet-lab protocol and not a CRISPR guide/off-target design tool.",
		"The CRISPR part is intentionally minimal: it shows how candidate edits can be prioritized and injected into strategy simulation without providing laboratory instructions.",
		fmt.Sprintf("The engine runs %d strategies × %d replicates = %d simulation jobs through a worker pool of %d workers.", strategyCount, req.Replicates, strategyCount*req.Replicates, workers),
		fmt.Sprintf("Risk thresholds: inbreeding breach ≥ %.2f; diversity collapse means diversity loss ≥ %.2f relative to baseline diversity %.4f.", req.InbreedingLimit, req.DiversityLossLimit, baseDiversity),
	)
	if gm != nil {
		notes = append(notes, fmt.Sprintf("Genome: %s; meiosis draws Poisson crossovers per chromosome (Haldane, no interference), so linkage and LD are simulated. Inbreeding F is identity by descent relative to the founders, tracked at %d loci; diversity is expected heterozygosity on all markers.", gm.source, len(gm.trackers)))
	}
	if req.CycleYears > 0 {
		gcycle := req.CycleYears
		if req.GenomicCycleYears > 0 && len(req.Traits) == 0 {
			gcycle = req.GenomicCycleYears
		}
		notes = append(notes, fmt.Sprintf("Time axis: %g-year horizon. Phenotype-based strategies cycle every %g years (%d generations); genomic strategies every %g years (%d generations). Strategies are compared at the same calendar horizon; gain per year and ΔF per year are in the results.", float64(req.Generations)*req.CycleYears, req.CycleYears, req.Generations, gcycle, maxGenerations(req)))
	}
	notes = append(notes, fmt.Sprintf("Environmental variance is fixed at generation 0 (h² = %.2f in the founders); realised heritability falls as selection erodes genetic variance. Gain is reported both in trait units and in founder-σA units (gain_sigma).", req.Heritability))
	if req.StrategySet == "advanced" {
		acc := req.GenomicAccuracy
		accSrc := "set by genomic_accuracy"
		if acc <= 0 {
			acc = math.Sqrt(req.Heritability)
			accSrc = "default √h², the same as phenotypic selection"
		}
		edge := "Its real-world edge is a shorter breeding cycle: set cycle_years and genomic_cycle_years to compare strategies per year."
		if req.CycleYears > 0 && req.GenomicCycleYears > 0 {
			edge = "Its shorter cycle is on the time axis of this run."
		}
		notes = append(notes, fmt.Sprintf("Genomic selection mock: prediction accuracy %.2f at generation 0 (%s), decaying as genetic variance erodes. %s", acc, accSrc, edge))
	}
	if req.StrategySet == "advanced" && len(req.Traits) == 0 {
		notes = append(notes, fmt.Sprintf("Optimum contribution selection: target ΔF %.2f%% per generation (Ne ≈ %.0f). Contributions maximise c'g subject to c'Fc = θ + ΔF(1 − θ), with F the IBD coancestry among the top %d candidates by phenotype (Meuwissen 1997); realised ΔF is in the results.", 100*req.TargetDeltaF, neFromDeltaF(req.TargetDeltaF, req.Ploidy), ocsMaxCandidates))
	}
	if req.Upload != "" {
		notes = append(notes, fmt.Sprintf("Founder population came from upload %s (ephemeral, in-memory; not persisted). EARLY IMPORT path — not production integration. Pedigree and candidate-edit tables, if uploaded, are surfaced in the upload summary but NOT consumed; phenotypes drive the trait architecture when at least %d genotyped lines have one.", req.Upload, minPhenotypedForEffects))
	}
	if datasetMeta != nil {
		switch {
		case datasetMeta.isPlaceholder:
			notes = append(notes, fmt.Sprintf("⚠ Dataset '%s' is the embedded PLACEHOLDER fixture (%s) — a synthetic random matrix in the BreedOS founder-CSV format. Run tools/data/fetch_arabidopsis_1001.py to fetch real data; deploy_breedos.sh will upload it to the server alongside the binary.", req.Dataset, datasetMeta.sourceFile))
		case datasetMeta.external:
			notes = append(notes, fmt.Sprintf("Founder population loaded from external file %s (%d accessions × %d markers). Selection, recombination, and mutation remain synthetic for this run.", datasetMeta.sourceFile, len(datasetMeta.individuals), datasetMeta.markerCount))
		default:
			notes = append(notes, fmt.Sprintf("Founder population loaded from embedded dataset %s (%d accessions × %d markers). Selection, recombination, and mutation remain synthetic for this run.", datasetMeta.sourceFile, len(datasetMeta.individuals), datasetMeta.markerCount))
		}
	}
	if req.StrategySet == "advanced" {
		notes = append(notes, "Advanced strategy set enabled: includes neutral/random baselines, phenotype/genomic selection mockups, OCS-like diversity constraint, cross planning, and edit-aware introgression.")
	} else {
		notes = append(notes, "Core strategy set enabled: includes a neutral drift baseline plus aggressive, diversity-preserving, balanced, and CRISPR-aware balanced strategies when CRISPR is enabled.")
	}
	// v0.7.27 — Issue 07. Edit-vs-cross-vs-wait headline. Only added
	// when the operator actually planned edits — otherwise the
	// summary headline is "no candidates ranked" which is noisy.
	if req.CrisprEnabled && req.CrisprEdits > 0 {
		notes = append(notes, "Edit-vs-cross-vs-wait classifier (Issue 07): each candidate edit is classified by effect size, current allele frequency, and population diversity. EDIT = large-effect rare alleles where selection is too slow; CROSS = allele already segregating; WAIT = marginal effect, near fixation, or bottleneck risk. See `decision.edit_decisions` for the run's mix.")
	}
	if req.PopulationSize < 50 {
		notes = append(notes, "Small-population mode is enabled: N < 50 is intentionally allowed to expose stochastic drift, rapid fixation, and founder effects.")
	}
	if req.PopulationSize < 10 {
		notes = append(notes, "N < 10 is a stress-test regime, not a realistic breeding program. It is useful for showing why population size and diversity constraints matter.")
	}
	expectedMutations := float64(req.PopulationSize) * float64(req.Markers) * 2 * float64(req.Generations) * req.MutationRate
	if req.MutationRate == 0 {
		notes = append(notes, "Mutation rate is 0: no de novo mutations are injected; changes come only from segregation, drift, and selection.")
	} else {
		notes = append(notes, fmt.Sprintf("Mutation rate %.8g means roughly %.1f expected allele flips per strategy replicate across the whole run before selection effects.", req.MutationRate, expectedMutations))
		if expectedMutations < 1 {
			notes = append(notes, "Mutation effect may be visually invisible: expected mutation count is below one per strategy replicate. Increase generations, markers, population size, or mutation rate to see it.")
		}
	}
	if simulationBudget(req, strategyCount) > 300000000 {
		notes = append(notes, "Large simulation: v0.7.16 caps the budget at 1.5B cells (per run AND sum-over-sweep) and uses a worker pool. Production BreedOS should move heavy runs to durable queued workers.")
	}
	return notes
}
func reportProgress(progress progressFunc, percent int, message string) {
	if progress != nil {
		progress(percent, message)
	}
}

func buildStrategyConfigs(req SimRequest) []strategyConfig {
	strategies := []strategyConfig{
		{Name: "Neutral drift baseline", Code: "neutral", Summary: "No intentional selection. This baseline isolates drift, fixation, and mutation effects.", Rule: "no_selection", MatingRule: "random", ParentMultiplier: 1.0},
		{Name: "Aggressive selection", Code: "aggressive", Summary: "Maximizes short-term trait gain. Useful as a warning baseline: fast progress can consume diversity and future optionality.", Rule: "phenotype", MatingRule: "random", TraitWeight: 1.0, ParentMultiplier: 0.75},
		{Name: "Diversity-preserving selection", Code: "diversity", Summary: "Keeps more genetically unusual candidates in the parent pool. Slower gain, lower bottleneck risk.", Rule: "score", MatingRule: "random", TraitWeight: 0.55, NoveltyWeight: 1.25, ParentMultiplier: 2.25},
		{Name: "Balanced strategy", Code: "balanced", Summary: "Trades off near-term gain and long-term genetic optionality. This is the default BreedOS posture.", Rule: "score", MatingRule: "random", TraitWeight: 0.85, NoveltyWeight: 0.50, ParentMultiplier: 1.60},
	}
	// v0.8.11. Gene pyramiding with marker-assisted selection.
	if pyramidRequested(req) {
		strategies = append(strategies, strategyConfig{Name: "MAS gene pyramiding", Code: "mas_pyramid", Summary: "Marker-assisted selection: ranks candidates first by how many favourable target-gene alleles they carry, then by phenotype, to combine all target genes in one line.", Rule: "mas_pyramid", MatingRule: "random", TraitWeight: 1.0, ParentMultiplier: 1.0})
		strategies = append(strategies, strategyConfig{Name: "MAS + OCS (ΔF target)", Code: "mas_ocs", Summary: "The same target-gene ranking, with parent contributions chosen by optimum contribution selection so coancestry rises by target_delta_f per generation: the pyramid assembles more slowly, inbreeding stays controlled.", Rule: "mas_ocs", MatingRule: "allocated", TraitWeight: 1.0, ParentMultiplier: 1.0})
		if req.BackcrossGenerations > 0 {
			strategies = append(strategies, strategyConfig{Name: "Marker-assisted backcrossing (MABC)", Code: "mabc", Summary: "Backcrosses the marker carriers to the recurrent parent for backcross_generations, selecting on the markers (foreground) and on the share of the recurrent parent's genome (background), then intercrosses / selfs the carriers to fix the genes.", Rule: "mabc", MatingRule: "backcross", TraitWeight: 1.0, ParentMultiplier: 1.0})
		}
	}
	if req.CrisprEnabled && req.CrisprEdits > 0 {
		strategies = append(strategies, strategyConfig{Name: "Balanced + CRISPR seed", Code: "balanced_crispr", Summary: "Demonstrates edit-aware integration: prioritize beneficial loci, seed them into part of the founding population, then run balanced selection.", Rule: "score", MatingRule: "random", TraitWeight: 0.85, NoveltyWeight: 0.50, ParentMultiplier: 1.60, UseCrisprSeed: true})
	}
	if req.StrategySet != "advanced" {
		return append(strategies, familyStrategies(req, strategies)...)
	}
	strategies = append(strategies,
		strategyConfig{Name: "Random parent baseline", Code: "random", Summary: "Randomly selects the configured parent fraction. Useful to separate selection value from drift noise.", Rule: "random", MatingRule: "random", ParentMultiplier: 1.0},
		massSelectionStrategy(),
		strategyConfig{Name: "Genomic selection mock", Code: "genomic", Summary: "Selects by a simplified predicted breeding value. In production this is where GBLUP/Bayesian/ML models plug in.", Rule: "genomic", MatingRule: "random", TraitWeight: 1.0, ParentMultiplier: 1.0},
		strategyConfig{Name: "Optimum contribution selection (ΔF target)", Code: "ocs", Summary: "Chooses unequal parent contributions that maximise expected gain while holding the rate of inbreeding at target_delta_f per generation (Meuwissen 1997, coancestry from identity by descent).", Rule: "ocs_target", MatingRule: "allocated", TraitWeight: 1.0, ParentMultiplier: 1.0},
		strategyConfig{Name: "OCS-like constrained selection", Code: "ocs_like", Summary: "Approximates optimum contribution selection: gain is pursued under a similarity/diversity penalty.", Rule: "ocs", MatingRule: "random", TraitWeight: 0.90, NoveltyWeight: 0.25, SimilarityPenalty: 0.85, ParentMultiplier: 1.80},
		strategyConfig{Name: "Cross planner", Code: "cross_planner", Summary: "Not only who to keep, but who to cross. Uses balanced parent choice plus more distant mating pairs.", Rule: "score", MatingRule: "diverse_pairs", TraitWeight: 0.82, NoveltyWeight: 0.60, ParentMultiplier: 1.80},
	)
	if req.CrisprEnabled && req.CrisprEdits > 0 {
		strategies = append(strategies, strategyConfig{Name: "Edit-aware introgression planner", Code: "edit_introgression", Summary: "Seeds lower-risk candidate edits, then spreads them through diversity-aware parent choice and diverse mate allocation.", Rule: "ocs", MatingRule: "diverse_pairs", TraitWeight: 0.88, NoveltyWeight: 0.35, SimilarityPenalty: 0.75, ParentMultiplier: 1.90, UseCrisprSeed: true, ConservativeEdits: true})
	}
	// v0.7.29 — Issue 08. Imported-GEBV selection strategy.
	// Available only when the operator uploaded a predictions table
	// in `req.Upload`. Surfaced in the advanced set only.
	if uploadHasPredictions(req.Upload) {
		strategies = append(strategies, strategyConfig{
			Name:             "Imported GEBV selection",
			Code:             "imported_gebv",
			Summary:          "Selects gen-0 parents by externally-imported breeding values (rrBLUP / BGLR / sommer / AlphaSimR). From gen 1 onwards reverts to internal genomic scoring because offspring identities are not tracked through reproduction.",
			Rule:             "imported_gebv",
			MatingRule:       "random",
			TraitWeight:      1.0,
			ParentMultiplier: 1.0,
			UseImportedGEBV:  true,
		})
	}
	// v0.8.7 — Issue 38. With a climate scenario, compare against
	// selection in the target mix of seasons (single-trait only; the
	// multi-trait path filters it out).
	if req.Climate != nil && req.Climate.Mode != "" && req.Climate.Mode != "normal" && len(req.Traits) == 0 {
		strategies = append(strategies, strategyConfig{
			Name:              "Target-environment selection",
			Code:              "target_env",
			Summary:           "Truncation selection on performance across the target mix of normal and stress seasons (multi-environment or managed-stress trials) instead of normal-season nurseries.",
			Rule:              "phenotype",
			MatingRule:        "random",
			TraitWeight:       1.0,
			ParentMultiplier:  1.0,
			SelectInTargetEnv: true,
		})
	}
	// v0.7.28 — Issue 30. Ancestral-allele introgression strategy.
	// Available only when the operator enables the advanced strategy
	// set AND sets ancestral_intro_percent > 0. Lower trait baseline
	// (slower under no-stress) traded for reduced climate penalty
	// (better under stress).
	if req.AncestralIntroPercent > 0 {
		strategies = append(strategies, strategyConfig{
			Name:             "Ancestral introgression",
			Code:             "ancestral_introgression",
			Summary:          "Seeds landrace / wild-relative lines into the founder population at generation 0 and runs diversity-aware balanced selection. Ancestral lines carry better climate-stress tolerance but worse mean trait performance.",
			Rule:             "score",
			MatingRule:       "diverse_pairs",
			TraitWeight:      0.80,
			NoveltyWeight:    0.60,
			ParentMultiplier: 1.80,
			UseAncestralSeed: true,
		})
	}
	return append(strategies, familyStrategies(req, strategies)...)
}

type strategyTask struct {
	StrategyIndex int
	Replicate     int
	Config        strategyConfig
}
type strategyTaskResult struct {
	StrategyIndex int
	Replicate     int
	Config        strategyConfig
	Result        StrategyResult
}

func simulateStrategiesDecisionEngine(req SimRequest, strategies []strategyConfig, model runModel, initial []organism, effects, selEffects []float64, gxe *gxeModel, baseFreq []float64, baseDiversity, baseMean float64, rareUsefulAtStart []usefulAllele, candidates []EditCandidate, progress progressFunc, snapshot snapshotFunc) ([]StrategyResult, [][]StrategyResult) {
	strategyCount := len(strategies)
	jobCount := strategyCount * req.Replicates
	// By replicate number, not by arrival: the confidence bootstrap must not
	// depend on which worker finished first (v0.8.21).
	resultsByStrategy := make([][]StrategyResult, strategyCount)
	for i := range resultsByStrategy {
		resultsByStrategy[i] = make([]StrategyResult, req.Replicates)
	}
	totalSteps := 0
	for _, cfg := range strategies {
		totalSteps += req.Replicates * generationsFor(req, cfg)
	}
	if totalSteps < 1 {
		totalSteps = 1
	}
	workers := effectiveWorkerCount(req.WorkerCount, jobCount)
	reportProgress(progress, 6, fmt.Sprintf("parallel decision engine: %d strategies × %d replicates, %d workers", strategyCount, req.Replicates, workers))
	// v0.7.6 live histogram: track AFS snapshots from ONE strategy / one replicate
	// to avoid concurrent writes from multiple workers. v0.7.8 honors an explicit
	// TrackedStrategy if it matches one of the configured strategies; otherwise
	// falls back to "balanced", otherwise to the first configured strategy.
	trackIdx := -1
	if req.TrackedStrategy != "" && strings.ToLower(req.TrackedStrategy) != "auto" {
		for i, cfg := range strategies {
			if cfg.Code == req.TrackedStrategy {
				trackIdx = i
				break
			}
		}
	}
	if trackIdx == -1 {
		trackIdx = 0
		for i, cfg := range strategies {
			if cfg.Code == "balanced" {
				trackIdx = i
				break
			}
		}
	}
	// v0.7.8: emit a generation-0 snapshot of the founder population so the
	// live histogram has data to render the instant the client starts polling
	// — no perceived startup delay before the first generation completes.
	if snapshot != nil && trackIdx >= 0 && trackIdx < len(strategies) {
		trackedCfg := strategies[trackIdx]
		snapshot(AFSSnapshot{
			Generation:       0,
			TotalGenerations: generationsFor(req, trackedCfg),
			StrategyCode:     trackedCfg.Code,
			StrategyName:     trackedCfg.Name,
			Bins:             afsBinsFromPop(initial, req.Markers),
		})
	}
	tasks := make(chan strategyTask)
	out := make(chan strategyTaskResult, jobCount)
	var completedSteps int64
	var wg sync.WaitGroup
	for w := 0; w < workers; w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for task := range tasks {
				strategyPop := clonePopulation(initial)
				editSet := candidates
				if task.Config.ConservativeEdits {
					editSet = conservativeEditCandidates(candidates)
				}
				if task.Config.UseCrisprSeed {
					applyCrisprSeed(strategyPop, editSet, req.CrisprIntroPercent, rand.New(rand.NewSource(req.Seed+int64(900000+task.StrategyIndex*1009+task.Replicate*97))))
				}
				// v0.7.28 — Issue 30. Ancestral-allele seed at gen 0.
				// Re-rolls the last K founders with a low-favourable-
				// allele Bernoulli draw so the base trait mean is lower
				// (matching the issue's "lower mean trait performance"
				// premise). Per-strategy seed is independent of the
				// CRISPR seed so the two can co-exist (a hybrid strategy
				// could use both — out of scope for v0.9).
				if task.Config.UseAncestralSeed {
					ancRNG := rand.New(rand.NewSource(req.Seed + int64(700000+task.StrategyIndex*1013+task.Replicate*103)))
					if gxe != nil {
						tol := req.AncestralStressTolerance
						if tol <= 0 {
							tol = AncestralStressToleranceDefault
						}
						seedAncestralLinesGxE(strategyPop, req.AncestralIntroPercent, selEffects, gxe, baseFreq, tol, ancRNG)
					} else {
						seedAncestralLines(strategyPop, req.AncestralIntroPercent, selEffects, ancRNG)
					}
					// v0.8.9: per-marker re-rolls break one-hot SSR loci; redraw
					// them from the founder allele frequencies.
					if layout := model.genome.layout; layout != nil {
						for i := len(strategyPop) - ancestralCount(len(strategyPop), req.AncestralIntroPercent); i < len(strategyPop); i++ {
							resampleMultiallelic(&strategyPop[i], layout, baseFreq, ancRNG)
						}
					}
				}
				taskModel, taskSel := model, selEffects
				if task.Config.SelectInTargetEnv && gxe != nil {
					taskModel.varEnv, taskSel = model.varEnvTarget, effects
				}
				strategyRNG := rand.New(rand.NewSource(req.Seed + int64(1000+task.StrategyIndex*31337+task.Replicate*7919)))
				emitSnapshot := snapshot != nil && task.StrategyIndex == trackIdx && task.Replicate == 0
				var lastPop []organism
				res := simulateStrategy(req, task.Config, taskModel, strategyPop, effects, taskSel, baseFreq, baseDiversity, baseMean, rareUsefulAtStart, strategyRNG, func(gen int, currentPop []organism) {
					lastPop = currentPop
					done := atomic.AddInt64(&completedSteps, 1)
					percent := 6 + int(math.Round(float64(done)*91.0/float64(totalSteps)))
					reportProgress(progress, percent, fmt.Sprintf("parallel run: %d/%d strategy-generations complete; %s replicate %d/%d generation %d/%d", done, totalSteps, task.Config.Name, task.Replicate+1, req.Replicates, gen, generationsFor(req, task.Config)))
					if emitSnapshot {
						snapshot(AFSSnapshot{
							Generation:       gen,
							TotalGenerations: generationsFor(req, task.Config),
							StrategyCode:     task.Config.Code,
							StrategyName:     task.Config.Name,
							Bins:             afsBinsFromPop(currentPop, req.Markers),
						})
					}
				})
				if req.SyntheticParents > 0 && !isBaselineStrategy(task.Config.Code) {
					mc := metricContext{effects: effects, baseMean: baseMean, sigmaA0: model.sigmaA0, layout: model.genome.layout}
					// The same stream for every strategy: their synthetics
					// are compared with each other.
					synRNG := rand.New(rand.NewSource(req.Seed + syntheticSeedOffset + int64(task.Replicate*7919)))
					res.synthetics = buildSynthetics(req, taskModel, lastPop, taskSel, mc, synRNG)
				}
				out <- strategyTaskResult{StrategyIndex: task.StrategyIndex, Replicate: task.Replicate, Config: task.Config, Result: res}
			}
		}()
	}
	go func() {
		// v0.7.14: enqueue the tracked (strategy=trackIdx, replicate=0) task
		// FIRST so a worker picks it up immediately and snapshots start
		// flowing on poll #1. Without this, the tracked task is at queue
		// position (trackIdx * req.Replicates) and can sit unstarted for
		// 10+ seconds while the other strategies run — leaving the live
		// histogram stuck on the gen-0 snapshot until then.
		if trackIdx >= 0 && trackIdx < len(strategies) {
			tasks <- strategyTask{StrategyIndex: trackIdx, Replicate: 0, Config: strategies[trackIdx]}
		}
		for i, cfg := range strategies {
			for rep := 0; rep < req.Replicates; rep++ {
				if i == trackIdx && rep == 0 {
					continue
				}
				tasks <- strategyTask{StrategyIndex: i, Replicate: rep, Config: cfg}
			}
		}
		close(tasks)
		wg.Wait()
		close(out)
	}()
	for item := range out {
		resultsByStrategy[item.StrategyIndex][item.Replicate] = item.Result
	}
	aggregated := make([]StrategyResult, strategyCount)
	for i, cfg := range strategies {
		aggregated[i] = aggregateReplicates(req, cfg, resultsByStrategy[i], baseDiversity)
	}
	return aggregated, resultsByStrategy
}

func effectiveWorkerCount(requested, jobCount int) int {
	if jobCount < 1 {
		return 1
	}
	workers := requested
	if workers <= 0 {
		workers = runtime.NumCPU()
	}
	if workers < 1 {
		workers = 1
	}
	if workers > 64 {
		workers = 64
	}
	if workers > jobCount {
		workers = jobCount
	}
	return workers
}
func conservativeEditCandidates(edits []EditCandidate) []EditCandidate {
	out := make([]EditCandidate, 0, len(edits))
	for _, e := range edits {
		if strings.HasPrefix(e.DiversityRisk, "low") || strings.HasPrefix(e.DiversityRisk, "medium:") {
			out = append(out, e)
		}
		if len(out) >= 3 {
			break
		}
	}
	if len(out) == 0 && len(edits) > 0 {
		out = append(out, edits[0])
	}
	return out
}

func aggregateReplicates(req SimRequest, cfg strategyConfig, reps []StrategyResult, baseDiversity float64) StrategyResult {
	if len(reps) == 0 {
		return StrategyResult{Name: cfg.Name, Code: cfg.Code, Summary: cfg.Summary}
	}
	metricCount := len(reps[0].Metrics)
	metrics := make([]MetricPoint, metricCount)
	for genIdx := 0; genIdx < metricCount; genIdx++ {
		var trait, gain, gainSigma, diversity, inbreeding, drift, lost, fixed, favFixed, unfavFixed, parents, alleles, pyrComplete, pyrCarriers, pyrMarker, pyrOnly, rpShare float64
		var targetFreq []float64
		for _, rep := range reps {
			p := rep.Metrics[genIdx]
			alleles += float64(p.AllelesRetained)
			pyrComplete += p.PyramidComplete
			pyrCarriers += p.PyramidCarriers
			pyrMarker += p.PyramidByMarker
			pyrOnly += p.PyramidMarkerOnly
			rpShare += p.RecurrentGenome
			if p.TargetFreq != nil {
				if targetFreq == nil {
					targetFreq = make([]float64, len(p.TargetFreq))
				}
				for k, f := range p.TargetFreq {
					targetFreq[k] += f
				}
			}
			trait += p.TraitMean
			gain += p.GeneticGain
			gainSigma += p.GainSigma
			diversity += p.Diversity
			inbreeding += p.Inbreeding
			drift += p.AlleleDrift
			lost += float64(p.RareUsefulLost)
			fixed += float64(p.FixedLoci)
			favFixed += float64(p.FavorableFixed)
			unfavFixed += float64(p.UnfavorableFixed)
			parents += float64(p.EffectiveParents)
		}
		den := float64(len(reps))
		for k := range targetFreq {
			targetFreq[k] = round4(targetFreq[k] / den)
		}
		metrics[genIdx] = MetricPoint{Generation: reps[0].Metrics[genIdx].Generation, Year: reps[0].Metrics[genIdx].Year, AllelesRetained: int(math.Round(alleles / den)), PyramidComplete: round4(pyrComplete / den), PyramidCarriers: round4(pyrCarriers / den), PyramidByMarker: round4(pyrMarker / den), PyramidMarkerOnly: round4(pyrOnly / den), RecurrentGenome: round4(rpShare / den), TargetFreq: targetFreq, TraitMean: round4(trait / den), GeneticGain: round4(gain / den), GainSigma: round4(gainSigma / den), Diversity: round4(diversity / den), Inbreeding: round4(inbreeding / den), AlleleDrift: round4(drift / den), RareUsefulLost: int(math.Round(lost / den)), FixedLoci: int(math.Round(fixed / den)), FavorableFixed: int(math.Round(favFixed / den)), UnfavorableFixed: int(math.Round(unfavFixed / den)), EffectiveParents: int(math.Round(parents / den))}
	}
	// v0.7.20 — Issue 20. Fill in Ne[t] = 1 / (2 ΔF) over the metrics slice.
	populateNeTrajectoryPloidy(metrics, req.Ploidy)
	// v0.7.24 — Issue 28. Climate penalty applied uniformly across the
	// population. Scales TraitMean / GeneticGain on every MetricPoint by
	// (1 − penalty). No-op when req.Climate == nil (single-trait runs
	// without climate stress are bit-identical to v0.7.23).
	// v0.7.28 — Issue 30. Per-strategy climate-penalty discount.
	// Default 1.0 (no discount) reproduces v0.7.24 behaviour.
	// v0.8.7 — Issue 38. Single-trait runs model climate as G×E (gxe.go);
	// the legacy uniform penalty remains for the multi-trait path only.
	if len(req.Traits) > 0 {
		applyClimatePenaltyToMetricsWithDiscount(metrics, req.Climate, climateDiscountForStrategy(cfg, req))
	}
	gains, divs, inbr := make([]float64, 0, len(reps)), make([]float64, 0, len(reps)), make([]float64, 0, len(reps))
	rareLossEvents, inbreedingBreaches, diversityCollapses := 0, 0, 0
	for _, rep := range reps {
		f := rep.Final
		gains = append(gains, f.GeneticGain)
		divs = append(divs, f.Diversity)
		inbr = append(inbr, f.Inbreeding)
		if f.RareUsefulLost > 0 {
			rareLossEvents++
		}
		if f.Inbreeding >= req.InbreedingLimit {
			inbreedingBreaches++
		}
		diversityLoss := 0.0
		if baseDiversity > 0 {
			diversityLoss = (baseDiversity - f.Diversity) / baseDiversity
		}
		if diversityLoss >= req.DiversityLossLimit {
			diversityCollapses++
		}
	}
	finalMetric := metrics[len(metrics)-1]
	final := FinalStats{TraitMean: finalMetric.TraitMean, GeneticGain: finalMetric.GeneticGain, Diversity: finalMetric.Diversity, Inbreeding: finalMetric.Inbreeding, AlleleDrift: finalMetric.AlleleDrift, RareUsefulLost: finalMetric.RareUsefulLost, FixedLoci: finalMetric.FixedLoci, FavorableFixed: finalMetric.FavorableFixed, UnfavorableFixed: finalMetric.UnfavorableFixed, EffectiveParents: finalMetric.EffectiveParents, Replicates: len(reps), GainStd: round4(replicateSpread(gains)), DiversityStd: round4(replicateSpread(divs)), InbreedingStd: round4(replicateSpread(inbr)), ProbabilityInbreedingBreach: round4(float64(inbreedingBreaches) / float64(len(reps))), ProbabilityDiversityCollapse: round4(float64(diversityCollapses) / float64(len(reps))), ProbabilityRareUsefulLoss: round4(float64(rareLossEvents) / float64(len(reps)))}
	final.InbreedingBreachCI = wilson95(inbreedingBreaches, len(reps))
	final.DiversityCollapseCI = wilson95(diversityCollapses, len(reps))
	final.RareUsefulLossCI = wilson95(rareLossEvents, len(reps))
	final.GeneticGainSigma = finalMetric.GainSigma
	final.AllelesAtStart, final.AllelesRetained = metrics[0].AllelesRetained, finalMetric.AllelesRetained
	if finalMetric.TargetFreq != nil {
		final.PyramidComplete, final.PyramidCarriers = finalMetric.PyramidComplete, finalMetric.PyramidCarriers
		final.PyramidByMarker, final.PyramidMarkerOnly = finalMetric.PyramidByMarker, finalMetric.PyramidMarkerOnly
		final.RecurrentGenome = finalMetric.RecurrentGenome
		final.PyramidGen50, final.PyramidGen90 = pyramidMilestones(metrics)
		var lostSum, lossEvents int
		for _, rep := range reps {
			lost := targetsLost(rep.Metrics[len(rep.Metrics)-1].TargetFreq)
			lostSum += lost
			if lost > 0 {
				lossEvents++
			}
		}
		final.TargetsLost = int(math.Round(float64(lostSum) / float64(len(reps))))
		final.ProbabilityTargetLoss = round4(float64(lossEvents) / float64(len(reps)))
	}
	final.MeanDeltaF, final.Ne = meanInbreedingRate(finalMetric.Inbreeding, finalMetric.Generation, req.Ploidy)
	if finalMetric.Year > 0 {
		final.Years = finalMetric.Year
		final.GainSigmaPerYear = round4(finalMetric.GainSigma / finalMetric.Year)
		final.DeltaFPerYear = round4(1 - math.Pow(math.Max(1-finalMetric.Inbreeding, 1e-12), 1/finalMetric.Year))
	}
	final.RecommendedNext = recommendationFor(cfg.Code, final)
	return StrategyResult{Name: cfg.Name, Code: cfg.Code, Summary: cfg.Summary, Replicates: len(reps), Metrics: metrics, Final: final}
}

// meanInbreedingRate returns the per-generation rate of inbreeding that
// takes founders (F = 0) to finalF in generations steps,
// ΔF = 1 − (1 − F_T)^(1/T), and the effective size 1 / (ploidy·ΔF) it
// implies.
func meanInbreedingRate(finalF float64, generations, ploidy int) (deltaF, ne float64) {
	if generations <= 0 || finalF <= 0 {
		return 0, maxEffectiveNe
	}
	if finalF >= 1 {
		return 1, round4(neFromDeltaF(1, ploidy))
	}
	deltaF = 1 - math.Pow(1-finalF, 1/float64(generations))
	return round4(deltaF), round4(neFromDeltaF(deltaF, ploidy))
}

func annotateDecisionScores(results []StrategyResult) {
	if len(results) == 0 {
		return
	}
	gainMin, gainMax := minMaxStrategy(results, func(s StrategyResult) float64 { return s.Final.GeneticGain })
	divMin, divMax := minMaxStrategy(results, func(s StrategyResult) float64 { return s.Final.Diversity })
	inbMin, inbMax := minMaxStrategy(results, func(s StrategyResult) float64 { return s.Final.Inbreeding })
	riskMin, riskMax := minMaxStrategy(results, func(s StrategyResult) float64 { return combinedRisk(s.Final) })
	lostMin, lostMax := minMaxStrategy(results, func(s StrategyResult) float64 { return float64(s.Final.RareUsefulLost) })
	for i := range results {
		f := results[i].Final
		gain := norm(f.GeneticGain, gainMin, gainMax)
		div := norm(f.Diversity, divMin, divMax)
		lowInb := 1.0 - norm(f.Inbreeding, inbMin, inbMax)
		lowRisk := 1.0 - norm(combinedRisk(f), riskMin, riskMax)
		lowLost := 1.0 - norm(float64(f.RareUsefulLost), lostMin, lostMax)
		results[i].Final.RiskAdjustedScore = round4(0.40*gain + 0.22*div + 0.18*lowInb + 0.15*lowRisk + 0.05*lowLost)
	}
	for i := range results {
		pareto := true
		for j := range results {
			if i != j && dominates(results[j].Final, results[i].Final) {
				pareto = false
				break
			}
		}
		results[i].ParetoOptimal = pareto
		results[i].Final.ParetoOptimal = pareto
	}
	type ranked struct {
		idx   int
		score float64
	}
	ranks := make([]ranked, len(results))
	for i := range results {
		ranks[i] = ranked{i, results[i].Final.RiskAdjustedScore}
	}
	// v0.8.0: the neutral and random baselines are reference points, not
	// candidate programs — rank them after every selecting strategy so a
	// harsh scenario can never recommend "do not select".
	sort.Slice(ranks, func(i, j int) bool {
		bi, bj := isBaselineStrategy(results[ranks[i].idx].Code), isBaselineStrategy(results[ranks[j].idx].Code)
		if bi != bj {
			return bj
		}
		if ranks[i].score == ranks[j].score {
			return results[ranks[i].idx].Final.GeneticGain > results[ranks[j].idx].Final.GeneticGain
		}
		return ranks[i].score > ranks[j].score
	})
	for rank, item := range ranks {
		results[item.idx].Final.DecisionRank = rank + 1
	}
}
func isBaselineStrategy(code string) bool { return code == "neutral" || code == "random" }

func dominates(a, b FinalStats) bool {
	// v0.8.11: with pyramiding targets the complete-pyramid share is an
	// objective too (it is 0 for every strategy otherwise).
	betterOrEqual := a.GeneticGain >= b.GeneticGain && a.Diversity >= b.Diversity && a.Inbreeding <= b.Inbreeding && a.ProbabilityDiversityCollapse <= b.ProbabilityDiversityCollapse && a.ProbabilityRareUsefulLoss <= b.ProbabilityRareUsefulLoss && a.PyramidComplete >= b.PyramidComplete && a.RecurrentGenome >= b.RecurrentGenome
	strictlyBetter := a.GeneticGain > b.GeneticGain || a.Diversity > b.Diversity || a.Inbreeding < b.Inbreeding || a.ProbabilityDiversityCollapse < b.ProbabilityDiversityCollapse || a.ProbabilityRareUsefulLoss < b.ProbabilityRareUsefulLoss || a.PyramidComplete > b.PyramidComplete || a.RecurrentGenome > b.RecurrentGenome
	return betterOrEqual && strictlyBetter
}
func combinedRisk(f FinalStats) float64 {
	return 0.45*f.ProbabilityInbreedingBreach + 0.35*f.ProbabilityDiversityCollapse + 0.20*f.ProbabilityRareUsefulLoss
}

// v0.7.3 constraint engine (Issue 03).
// Each constraint field on SimRequest is "off" when zero. Evaluation compares
// the mean final outcome (FinalStats) against the user-supplied caps/floors.
// The probability-breach metrics on FinalStats remain a separate risk signal —
// they are not used as hard constraints here unless MaxCombinedRisk is set.
func evaluateConstraints(req SimRequest, f FinalStats, baseDiversity float64) (bool, []string) {
	failed := make([]string, 0)
	if req.MaxInbreeding > 0 && f.Inbreeding > req.MaxInbreeding {
		failed = append(failed, fmt.Sprintf("inbreeding %.4f > max %.4f", f.Inbreeding, req.MaxInbreeding))
	}
	if req.MaxDiversityLoss > 0 && baseDiversity > 0 {
		loss := (baseDiversity - f.Diversity) / baseDiversity
		if loss > req.MaxDiversityLoss {
			failed = append(failed, fmt.Sprintf("diversity loss %.4f > max %.4f (fraction of baseline)", loss, req.MaxDiversityLoss))
		}
	}
	if req.MaxRareUsefulLoss > 0 && f.RareUsefulLost > req.MaxRareUsefulLoss {
		failed = append(failed, fmt.Sprintf("rare-useful loci lost %d > max %d", f.RareUsefulLost, req.MaxRareUsefulLoss))
	}
	if req.MinGeneticGain > 0 && f.GeneticGain < req.MinGeneticGain {
		failed = append(failed, fmt.Sprintf("genetic gain %.4f < min %.4f", f.GeneticGain, req.MinGeneticGain))
	}
	if req.MinEffectiveParents > 0 && f.EffectiveParents < req.MinEffectiveParents {
		failed = append(failed, fmt.Sprintf("effective parents %d < min %d", f.EffectiveParents, req.MinEffectiveParents))
	}
	if req.MaxCombinedRisk > 0 && combinedRisk(f) > req.MaxCombinedRisk {
		failed = append(failed, fmt.Sprintf("combined risk %.4f > max %.4f", combinedRisk(f), req.MaxCombinedRisk))
	}
	// v0.8.11: naming target genes declares the goal of a complete pyramid.
	if pyramidRequested(req) && f.PyramidComplete < pyramidGoal {
		failed = append(failed, fmt.Sprintf("complete pyramid %.2f < min %.2f of plants", f.PyramidComplete, pyramidGoal))
	}
	return len(failed) == 0, failed
}

func annotateFeasibility(req SimRequest, results []StrategyResult, baseDiversity float64) {
	for i := range results {
		feasible, failed := evaluateConstraints(req, results[i].Final, baseDiversity)
		if failed == nil {
			failed = []string{}
		}
		results[i].Final.Feasible = feasible
		results[i].Final.FailedConstraints = failed
	}
}

func anyConstraintActive(req SimRequest) bool {
	return req.MaxInbreeding > 0 || req.MaxDiversityLoss > 0 || req.MaxRareUsefulLoss > 0 ||
		req.MinGeneticGain > 0 || req.MinEffectiveParents > 0 || req.MaxCombinedRisk > 0
}

func constraintsAppliedList(req SimRequest) []string {
	out := make([]string, 0, 6)
	if req.MaxInbreeding > 0 {
		out = append(out, fmt.Sprintf("max inbreeding ≤ %.4f", req.MaxInbreeding))
	}
	if req.MaxDiversityLoss > 0 {
		out = append(out, fmt.Sprintf("max diversity loss ≤ %.4f (fraction of baseline)", req.MaxDiversityLoss))
	}
	if req.MaxRareUsefulLoss > 0 {
		out = append(out, fmt.Sprintf("max rare-useful loci lost ≤ %d", req.MaxRareUsefulLoss))
	}
	if req.MinGeneticGain > 0 {
		out = append(out, fmt.Sprintf("min genetic gain ≥ %.4f", req.MinGeneticGain))
	}
	if req.MinEffectiveParents > 0 {
		out = append(out, fmt.Sprintf("min effective parents ≥ %d", req.MinEffectiveParents))
	}
	if req.MaxCombinedRisk > 0 {
		out = append(out, fmt.Sprintf("max combined risk ≤ %.4f", req.MaxCombinedRisk))
	}
	if pyramidRequested(req) {
		out = append(out, fmt.Sprintf("complete pyramid ≥ %.0f%% of plants (target genes set)", 100*pyramidGoal))
	}
	return out
}

func buildDecisionSummary(req SimRequest, results []StrategyResult, baseDiversity float64, facts reportFacts) DecisionSummary {
	if len(results) == 0 {
		return DecisionSummary{}
	}
	// v0.8.0: recommendations come from selecting strategies only;
	// baselines stay in the table for comparison.
	first := 0
	for first < len(results)-1 && isBaselineStrategy(results[first].Code) {
		first++
	}
	bestRiskIdx, bestGainIdx, lowestRiskIdx := first, first, first
	for i := range results {
		if isBaselineStrategy(results[i].Code) && !isBaselineStrategy(results[first].Code) {
			continue
		}
		// Equal scores go to the higher gain, as in the ranking.
		if f, b := results[i].Final, results[bestRiskIdx].Final; f.RiskAdjustedScore > b.RiskAdjustedScore || (f.RiskAdjustedScore == b.RiskAdjustedScore && f.GeneticGain > b.GeneticGain) {
			bestRiskIdx = i
		}
		if results[i].Final.GeneticGain > results[bestGainIdx].Final.GeneticGain {
			bestGainIdx = i
		}
		if combinedRisk(results[i].Final) < combinedRisk(results[lowestRiskIdx].Final) {
			lowestRiskIdx = i
		}
	}
	pareto := make([]string, 0)
	for _, s := range results {
		if s.ParetoOptimal {
			pareto = append(pareto, s.Code)
		}
	}
	best, bestGain, lowest := results[bestRiskIdx], results[bestGainIdx], results[lowestRiskIdx]
	// v0.7.3: best feasible — top risk-adjusted score among strategies that pass user constraints.
	bestFeasibleIdx := -1
	for i := range results {
		if !results[i].Final.Feasible || (isBaselineStrategy(results[i].Code) && !isBaselineStrategy(results[first].Code)) {
			continue
		}
		if bestFeasibleIdx == -1 || results[i].Final.RiskAdjustedScore > results[bestFeasibleIdx].Final.RiskAdjustedScore {
			bestFeasibleIdx = i
		}
	}
	constraintsApplied := constraintsAppliedList(req)
	feasibilityNote, bestFeasibleCode, bestFeasibleName := buildFeasibilityNote(req, results, bestFeasibleIdx, constraintsApplied)
	interpretation := []string{
		fmt.Sprintf("Recommended risk-adjusted strategy: %s (score %.4f, rank #%d).", best.Name, best.Final.RiskAdjustedScore, best.Final.DecisionRank),
		fmt.Sprintf("Maximum final gain is produced by %s, but compare its risk probabilities before treating it as deployable.", bestGain.Name),
		fmt.Sprintf("Lowest combined risk is produced by %s.", lowest.Name),
	}
	if len(constraintsApplied) > 0 {
		if bestFeasibleIdx >= 0 {
			line := fmt.Sprintf("Best strategy that satisfies your %d constraint(s): %s (risk-adjusted score %.4f).", len(constraintsApplied), bestFeasibleName, results[bestFeasibleIdx].Final.RiskAdjustedScore)
			if c := facts.confidence; c != nil && c.Resamples > 0 {
				line += fmt.Sprintf(" It stays the best feasible one in %.0f%% of resamples.", 100*c.FeasibleShare)
			}
			interpretation = append(interpretation, line)
		} else {
			interpretation = append(interpretation, fmt.Sprintf("No strategy satisfies your %d constraint(s) — relax limits or expand the strategy set.", len(constraintsApplied)))
		}
	} else {
		interpretation = append(interpretation, "No hard constraints supplied — the ranking is purely risk-adjusted. Add constraints (max inbreeding, min gain, etc.) to filter to feasible strategies only.")
	}
	// v0.8.4 — Issue 35. With a time axis, name the best gain per year.
	if req.CycleYears > 0 {
		bestRate := -1
		for i := range results {
			if isBaselineStrategy(results[i].Code) {
				continue
			}
			if bestRate < 0 || results[i].Final.GainSigmaPerYear > results[bestRate].Final.GainSigmaPerYear {
				bestRate = i
			}
		}
		if bestRate >= 0 {
			r := results[bestRate].Final
			interpretation = append(interpretation, fmt.Sprintf("Fastest progress per year: %s, %.3f σA/year over %g years (ΔF %.2f%% per year, final F %.3f).", results[bestRate].Name, r.GainSigmaPerYear, r.Years, 100*r.DeltaFPerYear, r.Inbreeding))
		}
	}
	interpretation = append(interpretation, "Use the Pareto chart to choose a trade-off, not a single metric. Real BreedOS should optimize under explicit constraints supplied by the breeding program.")
	// v0.7.20 — Issue 21. Inbreeding-cost note. Only meaningful when the
	// recommended strategy ended with a non-trivial F. The default
	// coefficient is the Holstein-literature median (~45 kg per 1% F);
	// range 20–65 kg/F reflects measure-specific differences (FPED vs
	// FROH vs FGRM). Single-trait MVP — assumes the modelled trait IS
	// milk yield; Issue 18 (multi-trait engine) will let multi-trait runs
	// pick the right trait automatically.
	// v0.8.0: only on dairy runs — a crop run must not be told its F costs
	// "kg of milk".
	if best.Final.Inbreeding > 0.01 && strings.EqualFold(req.Dataset, "holstein_synthetic") {
		costLo := inbreedingDepressionCostMilkKg(best.Final.Inbreeding, holsteinDepressionMilkLowKgPerF)
		costHi := inbreedingDepressionCostMilkKg(best.Final.Inbreeding, holsteinDepressionMilkHighKgPerF)
		costDefault := inbreedingDepressionCostMilkKg(best.Final.Inbreeding, holsteinDepressionMilkDefaultKgPerF)
		interpretation = append(interpretation, fmt.Sprintf(
			"Inbreeding cost (if treating the modelled trait as milk yield): the recommended strategy ended with F ≈ %.3f. Under published Holstein inbreeding-depression coefficients (range %g–%g kg of milk per 1%% F, default ≈ %g kg/F), this would drag yield by roughly %.0f kg (range %.0f–%.0f kg). Net forward gain = simulated genetic gain − inbreeding cost.",
			best.Final.Inbreeding,
			holsteinDepressionMilkLowKgPerF, holsteinDepressionMilkHighKgPerF, holsteinDepressionMilkDefaultKgPerF,
			costDefault, costLo, costHi,
		))
	}
	d := DecisionSummary{
		BestRiskAdjustedCode: best.Code,
		BestRiskAdjustedName: best.Name,
		BestGainCode:         bestGain.Code,
		LowestRiskCode:       lowest.Code,
		BestFeasibleCode:     bestFeasibleCode,
		BestFeasibleName:     bestFeasibleName,
		FeasibilityNote:      feasibilityNote,
		ConstraintsApplied:   constraintsApplied,
		ParetoCodes:          pareto,
		Interpretation:       interpretation,
		Confidence:           facts.confidence,
	}
	d.Tradeoffs = buildTradeoffs(results, best, bestGain, lowest, pareto)
	d.AvoidStrategies = buildAvoidList(results)
	d.KeyAssumptions = buildKeyAssumptions(req, facts)
	d.MissingDataWarnings = buildMissingDataWarnings(req, baseDiversity)
	d.NextAnalysis = buildNextAnalysis(req, best, bestGain, pareto, facts.confidence)
	d.HonestyBanner = buildHonestyBanner(req)
	d.Limitations = buildLimitations(req, facts)
	d.WhatCouldBeWrong = buildWhatCouldBeWrong(req, best, bestGain, facts.confidence)
	d.SummaryText = buildSummaryText(req, d, best, bestGain, lowest)
	return d
}

// recommendedCode is the strategy the report recommends.
func recommendedCode(d DecisionSummary) string {
	if d.BestFeasibleCode != "" {
		return d.BestFeasibleCode
	}
	return d.BestRiskAdjustedCode
}

func buildTradeoffs(results []StrategyResult, best, bestGain, lowest StrategyResult, pareto []string) []Tradeoff {
	out := make([]Tradeoff, 0, 3)
	if bestGain.Code != best.Code {
		out = append(out, Tradeoff{
			A: bestGain.Code, B: best.Code, Theme: "gain_vs_risk_adjusted",
			Note: fmt.Sprintf("%s delivers higher final gain (%.4f) but %s wins on risk-adjusted score (%.4f vs %.4f) — the %.4f gain difference costs %.4f extra combined risk.",
				bestGain.Name, bestGain.Final.GeneticGain, best.Name,
				best.Final.RiskAdjustedScore, bestGain.Final.RiskAdjustedScore,
				bestGain.Final.GeneticGain-best.Final.GeneticGain,
				combinedRisk(bestGain.Final)-combinedRisk(best.Final)),
		})
	}
	if lowest.Code != best.Code {
		out = append(out, Tradeoff{
			A: best.Code, B: lowest.Code, Theme: "risk_adjusted_vs_min_risk",
			Note: fmt.Sprintf("%s balances gain and risk (combined risk %.4f) whereas %s prioritises minimum risk (combined risk %.4f) at a cost of %.4f gain.",
				best.Name, combinedRisk(best.Final), lowest.Name,
				combinedRisk(lowest.Final), best.Final.GeneticGain-lowest.Final.GeneticGain),
		})
	}
	// v0.8.0: baselines are not choices, so they never form the Pareto pair.
	selecting := make([]string, 0, len(pareto))
	for _, code := range pareto {
		if !isBaselineStrategy(code) {
			selecting = append(selecting, code)
		}
	}
	if len(selecting) >= 2 {
		a, b := findByCode(results, selecting[0]), findByCode(results, selecting[1])
		if a != nil && b != nil {
			out = append(out, Tradeoff{
				A: a.Code, B: b.Code, Theme: "pareto_pair",
				Note: fmt.Sprintf("%s and %s are both Pareto-optimal — neither dominates. Pick by priority: %s gives gain %.4f / risk %.4f, %s gives gain %.4f / risk %.4f.",
					a.Name, b.Name, a.Name, a.Final.GeneticGain, combinedRisk(a.Final),
					b.Name, b.Final.GeneticGain, combinedRisk(b.Final)),
			})
		}
	} else {
		aggr, divers := findByCode(results, "aggressive"), findByCode(results, "diversity")
		if aggr != nil && divers != nil {
			out = append(out, Tradeoff{
				A: aggr.Code, B: divers.Code, Theme: "aggressive_vs_diversity",
				Note: fmt.Sprintf("%s pursues fast gain (%.4f) but burns diversity (collapse probability %.4f); %s preserves diversity (collapse probability %.4f) at slower gain (%.4f).",
					aggr.Name, aggr.Final.GeneticGain, aggr.Final.ProbabilityDiversityCollapse,
					divers.Name, divers.Final.ProbabilityDiversityCollapse, divers.Final.GeneticGain),
			})
		}
	}
	if len(out) > 3 {
		out = out[:3]
	}
	return out
}

func buildAvoidList(results []StrategyResult) []AvoidEntry {
	out := make([]AvoidEntry, 0)
	for _, s := range results {
		risk := combinedRisk(s.Final)
		if risk < 0.5 || s.ParetoOptimal {
			continue
		}
		reasons := make([]string, 0, 3)
		if s.Final.ProbabilityInbreedingBreach >= 0.5 {
			reasons = append(reasons, fmt.Sprintf("inbreeding-breach probability %.2f", s.Final.ProbabilityInbreedingBreach))
		}
		if s.Final.ProbabilityDiversityCollapse >= 0.5 {
			reasons = append(reasons, fmt.Sprintf("diversity-collapse probability %.2f", s.Final.ProbabilityDiversityCollapse))
		}
		if s.Final.ProbabilityRareUsefulLoss >= 0.5 {
			reasons = append(reasons, fmt.Sprintf("rare-allele-loss probability %.2f", s.Final.ProbabilityRareUsefulLoss))
		}
		if len(reasons) == 0 {
			reasons = append(reasons, fmt.Sprintf("combined risk %.2f", risk))
		}
		out = append(out, AvoidEntry{
			Code: s.Code, Name: s.Name,
			Reason: fmt.Sprintf("Not Pareto-optimal and %s.", strings.Join(reasons, "; ")),
		})
	}
	return out
}

// reportFacts is what a run did that the request alone does not show; the
// report's statements about data and model scope depend on it (v0.8.20).
type reportFacts struct {
	effectsSource string // synthetic_qtl, estimated_from_phenotype, backsolved_from_gebv
	multiAllelic  bool
	gxe           bool
	confidence    *RecommendationConfidence
}

// founderKind says where the founder genotypes came from: "upload",
// "dataset" (real genotypes) or "synthetic" (generated, including the
// synthetic Holstein-style set).
func founderKind(req SimRequest) string {
	switch {
	case req.Upload != "":
		return "upload"
	case datasetSelected(req.Dataset) && !strings.EqualFold(req.Dataset, "holstein_synthetic"):
		return "dataset"
	}
	return "synthetic"
}

func buildKeyAssumptions(req SimRequest, facts reportFacts) []string {
	founderStmt := "Synthetic population; no real genotype or phenotype data ingested."
	switch founderKind(req) {
	case "upload":
		founderStmt = "Founder genotypes come from your uploaded table; subsequent generations (selection, recombination, mutation) are simulated."
	case "dataset":
		founderStmt = fmt.Sprintf("Founder genotypes loaded from real-data dataset '%s'; subsequent generations (selection, recombination, mutation) are still simulated.", req.Dataset)
	}
	out := []string{
		founderStmt,
		"Genomic selection inside the simulation is a signal with a set accuracy, not a prediction model retrained every cycle.",
		"Additive trait architecture; no dominance or epistasis modelled.",
		fmt.Sprintf("Heritability h² = %.2f in the founders with environmental variance fixed thereafter (realised h² falls as genetic variance erodes); selection percent = %g%% every generation.", req.Heritability, req.SelectionPercent),
		"Linked genome: markers on chromosomes with a genetic map, Poisson crossovers (Haldane). Inbreeding F = identity by descent relative to the founder generation.",
		fmt.Sprintf("Risk thresholds: inbreeding ≥ %.2f flagged as breach; diversity loss ≥ %.2f relative to baseline flagged as collapse.", req.InbreedingLimit, req.DiversityLossLimit),
		"Discrete non-overlapping generations; cohort-based selection.",
	}
	if req.CrisprEnabled && req.CrisprEdits > 0 {
		out = append(out, fmt.Sprintf("CRISPR seed: %d candidate edits introduced into %g%% of the founding population.", req.CrisprEdits, req.CrisprIntroPercent))
	}
	return out
}

func buildMissingDataWarnings(req SimRequest, baseDiversity float64) []string {
	out := make([]string, 0)
	if req.Replicates < 5 {
		out = append(out, fmt.Sprintf("Only %d Monte Carlo replicates: a risk that never occurred in them can still be as high as %.0f%%. Use 10 or more for a decision.", req.Replicates, 100*wilson95(0, req.Replicates)[1]))
	}
	if req.PopulationSize < 50 {
		out = append(out, fmt.Sprintf("Small population (N=%d) amplifies drift; outcomes may be dominated by stochastic sampling rather than selection.", req.PopulationSize))
	}
	if req.PopulationSize < 10 {
		out = append(out, "N<10 is a stress-test regime, not a realistic breeding program.")
	}
	if req.Heritability < 0.1 {
		out = append(out, fmt.Sprintf("Very low heritability (h²=%.2f) — selection response will be small and noisy.", req.Heritability))
	}
	if req.Heritability > 0.9 {
		out = append(out, fmt.Sprintf("Very high heritability (h²=%.2f) — uncommon for complex agricultural traits.", req.Heritability))
	}
	if req.MutationRate == 0 {
		out = append(out, "Mutation rate is 0 — no new variation introduced; long-term response may plateau due to fixation.")
	}
	if req.Generations < 5 {
		out = append(out, fmt.Sprintf("Short horizon (%d generations); long-term diversity loss may not have surfaced yet.", req.Generations))
	}
	if baseDiversity < 0.1 {
		out = append(out, fmt.Sprintf("Starting diversity is low (%.4f); founder population may be near a bottleneck before any selection is applied.", baseDiversity))
	}
	return out
}

func buildFeasibilityNote(req SimRequest, results []StrategyResult, bestFeasibleIdx int, constraintsApplied []string) (note, code, name string) {
	if len(constraintsApplied) == 0 {
		return "No hard constraints were applied. All strategies treated as feasible; ranking is risk-adjusted only.", "", ""
	}
	feasibleCount := 0
	for _, r := range results {
		if r.Final.Feasible {
			feasibleCount++
		}
	}
	if bestFeasibleIdx >= 0 && feasibleCount > 0 {
		best := results[bestFeasibleIdx]
		return fmt.Sprintf("%d of %d strategies satisfy your constraints (%s). Best feasible: %s (risk-adjusted score %.4f, rank #%d).",
			feasibleCount, len(results), strings.Join(constraintsApplied, "; "), best.Name, best.Final.RiskAdjustedScore, best.Final.DecisionRank), best.Code, best.Name
	}
	// No feasible strategies — explain binding constraints by counting which fail most often.
	failCount := make(map[string]int)
	for _, r := range results {
		for _, fc := range r.Final.FailedConstraints {
			// FailedConstraints contain values; classify by the leading metric keyword.
			label := classifyFailure(fc)
			failCount[label]++
		}
	}
	binding := mostBinding(failCount, len(results))
	if binding == "" {
		return fmt.Sprintf("No strategy satisfies your %d constraint(s) — consider relaxing limits, expanding the strategy set, or increasing replicates to reduce noise.", len(constraintsApplied)), "", ""
	}
	return fmt.Sprintf("No strategy satisfies your %d constraint(s). Binding limit appears to be %s — relax that first, or expand the strategy set / increase replicates.", len(constraintsApplied), binding), "", ""
}

func classifyFailure(msg string) string {
	switch {
	case strings.HasPrefix(msg, "inbreeding "):
		return "max inbreeding"
	case strings.HasPrefix(msg, "diversity loss "):
		return "max diversity loss"
	case strings.HasPrefix(msg, "rare-useful "):
		return "max rare-useful loci lost"
	case strings.HasPrefix(msg, "genetic gain "):
		return "min genetic gain"
	case strings.HasPrefix(msg, "effective parents "):
		return "min effective parents"
	case strings.HasPrefix(msg, "combined risk "):
		return "max combined risk"
	case strings.HasPrefix(msg, "complete pyramid "):
		return "complete pyramid"
	}
	return msg
}

func mostBinding(counts map[string]int, total int) string {
	bestK, bestV := "", 0
	for k, v := range counts {
		if v > bestV {
			bestK, bestV = k, v
		}
	}
	if total == 0 || bestV == 0 {
		return ""
	}
	return bestK
}

func buildHonestyBanner(req SimRequest) string {
	first := "Decision-layer simulator on synthetic data"
	switch founderKind(req) {
	case "upload":
		first = "Decision-layer simulator on your uploaded founder genotypes with simulated selection/recombination/mutation"
	case "dataset":
		first = fmt.Sprintf("Decision-layer simulator on real founder genotypes (%s) with synthetic selection/recombination/mutation", req.Dataset)
	}
	parts := []string{first}
	if req.CrisprEnabled {
		parts = append(parts, "minimal CRISPR demo (not guide design, not wet-lab protocol)")
	}
	if founderKind(req) == "upload" {
		parts = append(parts, "not a deployable recommendation without validation against your program's own results and domain review")
	} else {
		parts = append(parts, "not a deployable recommendation without your own genotype/phenotype data and domain review")
	}
	return strings.Join(parts, " — ") + "."
}

func buildLimitations(req SimRequest, facts reportFacts) []string {
	germplasmStmt := "No real germplasm, pedigree, or field-trial data ingested — this run uses a generated synthetic population."
	switch founderKind(req) {
	case "upload":
		germplasmStmt = "Your genotypes are the starting generation only; selection, recombination and mutation afterwards are simulated, and an uploaded pedigree is not used."
	case "dataset":
		germplasmStmt = "Real founder genotypes are loaded for the starting generation, but selection / recombination / mutation in subsequent generations are still simulated — there is no real field-trial or pedigree data driving the trajectory."
	}
	ploidyStmt := "Diploid"
	if req.Ploidy > 2 {
		ploidyStmt = "Autotetraploid (random bivalent pairing, no double reduction)"
	}
	markerStmt := "biallelic markers"
	if facts.multiAllelic {
		markerStmt = "multi-allelic (SSR) loci"
	}
	gxeStmt := "No genotype-by-environment (GxE) interaction; trait expression treated as environment-invariant."
	switch {
	case facts.gxe:
		gxeStmt = "GxE has two season types (normal and stress) with one genetic correlation; no location or year effects, and the correlation is assumed, not estimated from your trials."
	case req.Climate != nil && len(req.Traits) > 0:
		gxeStmt = "Climate stress in multi-trait runs is a uniform yield penalty, not a genotype-by-environment (GxE) interaction: it cannot change which genotypes are best."
	}
	predictorStmt := "The trait is a random synthetic architecture and the genomic predictor a signal with a set accuracy; no prediction model (GBLUP / Bayesian / ML) was fitted to data."
	switch facts.effectsSource {
	case "estimated_from_phenotype":
		predictorStmt = "Marker effects were estimated once from your phenotypes (SNP-BLUP) and are then treated as true; the model is not retrained as the population changes."
	case "backsolved_from_gebv":
		predictorStmt = "Marker effects were back-solved once from your GEBVs and are then treated as true; the model is not retrained as the population changes."
	}
	out := []string{
		ploidyStmt + ", " + markerStmt + "; no copy-number variation, no structural variants.",
		"Recombination follows a genetic map with Poisson crossovers (Haldane, no crossover interference); without dataset positions the map is synthetic (evenly spaced markers on equal-length chromosomes).",
		programStructureLimitation(req),
		"Additive trait architecture only; no dominance, no epistasis, no pleiotropy.",
		gxeStmt,
		predictorStmt,
		germplasmStmt,
		"Risk thresholds are user-set, not learned from program history.",
	}
	// v0.8.4 — Issue 40. Dairy runs are educational: what drives Ne in a
	// real dairy population is absent from this engine.
	if strings.EqualFold(req.Dataset, "holstein_synthetic") {
		out = append(out, "Dairy runs are educational: no sexes, no overlapping generations, no bull/cow selection tiers or AI-sire concentration — the factors that drive Ne in real dairy populations. Do not use for herd decisions.")
	}
	if req.CrisprEnabled {
		out = append(out,
			"CRISPR layer ranks candidate loci by expected gain / allele frequency / diversity risk — it does not design guide RNAs, score off-targets, or model regulatory feasibility.",
			"Edits are propagated through simulation; biological validation is out of scope.",
		)
	}
	return out
}

func buildWhatCouldBeWrong(req SimRequest, best, bestGain StrategyResult, c *RecommendationConfidence) []string {
	out := make([]string, 0, 6)
	if best.Code != bestGain.Code {
		gap := bestGain.Final.GeneticGain - best.Final.GeneticGain
		out = append(out, fmt.Sprintf("Risk-adjusted leader '%s' is not the max-gain strategy. If your program tolerates higher inbreeding-breach probability than the %.2f threshold used here, '%s' (+%.4f gain) may be the right call instead.",
			best.Name, req.InbreedingLimit, bestGain.Name, gap))
	}
	if c != nil && c.Verdict != verdictClear {
		out = append(out, "The order of the leading strategies may be chance. "+c.Statement)
	}
	if c != nil && len(c.DependsOn) > 0 {
		out = append(out, fmt.Sprintf("The risk-adjusted score is scaled between the best and the worst strategy of the run. Without %s in the comparison another strategy would lead, so the recommendation also depends on what it is compared with.", joinOr(c.DependsOn)))
	}
	if req.PopulationSize < 100 {
		out = append(out, fmt.Sprintf("Small population (N=%d) means drift dominates many outcomes — real programs with N≥500 will see lower variance and the ranking may shift.", req.PopulationSize))
	}
	out = append(out,
		"If real heritability differs substantially from the assumed h²="+fmt.Sprintf("%.2f", req.Heritability)+", selection response and risk both scale — re-run with the heritability you actually estimate for the target trait.",
		"If the trait has dominance, epistasis, or pleiotropy (this MVP assumes additivity), gains may not stack as predicted and edit-driven changes may carry correlated trait effects.",
		"If population substructure (subpopulations, family clusters) is present and not modelled, effective population size is lower than nominal and diversity-loss risk is underestimated.",
		"If your selection intensity cannot be maintained in practice (logistics, budget, field capacity), the realised gain trajectory will be slower than simulated.",
	)
	if req.CrisprEnabled {
		out = append(out,
			"If candidate edits have off-target effects or regulatory hurdles (not modelled here), the CRISPR-enabled strategy may not be deployable even when it dominates in simulation.",
		)
	}
	return out
}

func buildNextAnalysis(req SimRequest, best, bestGain StrategyResult, pareto []string, c *RecommendationConfidence) string {
	if c != nil && c.SuggestedReplicates > 0 {
		return fmt.Sprintf("Re-run with replicates=%d: with %d the lead of '%s' may be chance.", c.SuggestedReplicates, c.Replicates, best.Name)
	}
	if best.Code == bestGain.Code {
		return fmt.Sprintf("Strategy '%s' wins on both maximum gain and risk-adjusted score in this run. Confirm robustness by varying random seed across 3-5 runs before treating as deployable.", best.Name)
	}
	if len(pareto) >= 3 {
		return fmt.Sprintf("%d strategies are Pareto-optimal — the recommendation is sensitive to weighting. Consider tighter constraints (lower inbreeding limit, lower diversity-loss limit) to narrow the set.", len(pareto))
	}
	if combinedRisk(bestGain.Final) >= 0.5 {
		return fmt.Sprintf("Best-gain strategy '%s' has combined risk %.2f. Either accept the risk-adjusted leader as the deployable choice or explore narrower selection intensity / added diversity constraints.", bestGain.Name, combinedRisk(bestGain.Final))
	}
	return "Confirm by re-running with a different random seed and verify strategy ranking remains stable. If stable, sweep selection_percent ±5% to inspect sensitivity."
}

func buildSummaryText(req SimRequest, d DecisionSummary, best, bestGain, lowest StrategyResult) string {
	var b strings.Builder
	source := map[string]string{"upload": "uploaded founders", "dataset": "founders from " + req.Dataset, "synthetic": "synthetic"}[founderKind(req)]
	fmt.Fprintf(&b, "BreedOS decision report (%s; N=%d, replicates=%d, generations=%d). ",
		source, req.PopulationSize, req.Replicates, req.Generations)
	fmt.Fprintf(&b, "Recommended (risk-adjusted): %s (score %.4f, rank #%d). ", best.Name, best.Final.RiskAdjustedScore, best.Final.DecisionRank)
	if d.Confidence != nil {
		fmt.Fprintf(&b, "%s ", d.Confidence.Statement)
	}
	fmt.Fprintf(&b, "Max gain: %s (%.4f). Lowest risk: %s (combined risk %.4f). ", bestGain.Name, bestGain.Final.GeneticGain, lowest.Name, combinedRisk(lowest.Final))
	if len(d.ConstraintsApplied) > 0 {
		if d.BestFeasibleCode != "" {
			fmt.Fprintf(&b, "Best feasible (under %d constraint(s)): %s. ", len(d.ConstraintsApplied), d.BestFeasibleName)
		} else {
			fmt.Fprintf(&b, "No strategy satisfies the %d user constraint(s). ", len(d.ConstraintsApplied))
		}
	}
	if len(d.ParetoCodes) > 0 {
		fmt.Fprintf(&b, "Pareto-optimal: %s. ", strings.Join(d.ParetoCodes, ", "))
	}
	if len(d.Tradeoffs) > 0 {
		fmt.Fprintf(&b, "Key trade-off — %s. ", d.Tradeoffs[0].Note)
	}
	if len(d.AvoidStrategies) > 0 {
		names := make([]string, 0, len(d.AvoidStrategies))
		for _, a := range d.AvoidStrategies {
			names = append(names, a.Name)
		}
		fmt.Fprintf(&b, "Avoid: %s. ", strings.Join(names, ", "))
	}
	if len(d.MissingDataWarnings) > 0 {
		fmt.Fprintf(&b, "Caveats: %s. ", d.MissingDataWarnings[0])
	}
	fmt.Fprintf(&b, "Next: %s", d.NextAnalysis)
	return b.String()
}

func findByCode(results []StrategyResult, code string) *StrategyResult {
	for i := range results {
		if results[i].Code == code {
			return &results[i]
		}
	}
	return nil
}
func minMaxStrategy(results []StrategyResult, fn func(StrategyResult) float64) (float64, float64) {
	minV, maxV := math.Inf(1), math.Inf(-1)
	for _, s := range results {
		v := fn(s)
		if v < minV {
			minV = v
		}
		if v > maxV {
			maxV = v
		}
	}
	return minV, maxV
}
func norm(v, minV, maxV float64) float64 {
	if math.Abs(maxV-minV) < 1e-12 {
		return 0.5
	}
	x := (v - minV) / (maxV - minV)
	if x < 0 {
		return 0
	}
	if x > 1 {
		return 1
	}
	return x
}

func normalizeRequest(req *SimRequest) {
	// v0.8.14. The pyramiding controls mean nothing without target genes;
	// a form that always sends them must not make an ordinary run fail
	// (the v0.8.13 demo did).
	if !pyramidRequested(*req) {
		req.MarkerDistanceCM, req.BackcrossGenerations, req.RecurrentParent = 0, 0, ""
	}
	if req.Seed == 0 {
		req.Seed = time.Now().UnixNano() % 1000000000
	}
	if req.PopulationSize == 0 {
		req.PopulationSize = 400
	}
	if req.Markers == 0 {
		req.Markers = 900
	}
	if req.QTLCount == 0 {
		req.QTLCount = 45
	}
	if req.Generations == 0 {
		req.Generations = 30
	}
	if req.SelectionPercent == 0 {
		req.SelectionPercent = 10
	}
	if req.Heritability == 0 {
		req.Heritability = 0.4
	}
	if req.StrategySet == "" {
		req.StrategySet = "core"
	}
	req.StrategySet = strings.ToLower(strings.TrimSpace(req.StrategySet))
	if req.InbreedingLimit == 0 {
		req.InbreedingLimit = 0.25
	}
	if req.DiversityLossLimit == 0 {
		req.DiversityLossLimit = 0.30
	}
	if req.Chromosomes == 0 {
		req.Chromosomes = defaultChromosomes
	}
	if req.ChromosomeLengthM == 0 {
		req.ChromosomeLengthM = defaultChromosomeLengthM
	}
	if req.TargetDeltaF == 0 {
		req.TargetDeltaF = defaultTargetDeltaF
	}
	if req.MatingSystem == "" {
		req.MatingSystem = matingOutcross
	}
	if req.MatingSystem == matingSSD && req.SSDGenerations == 0 {
		req.SSDGenerations = defaultSSDGenerations
	}
	normalizeSynthetics(req)
	if req.Replicates == 0 {
		// v0.8.21: 3 replicates rarely settle which strategy leads. A run too
		// large for 10 gets as many as fit, but not fewer than the former 3.
		req.Replicates = max(3, affordableReplicates(*req, len(buildStrategyConfigs(*req)), confidenceUsualRuns))
	}
}

// programStructureLimitation states which program structure the run models.
func programStructureLimitation(req SimRequest) string {
	if lineBreeding(req) {
		return "Line breeding with discrete cycles (cross → SSD/DH → line, evaluated on an entry-mean basis): no hybrids or heterosis, no multi-stage yield trials or within-cycle line selection; cycle length in years is an input (cycle_years), costs are not modelled."
	}
	if req.FamilyCount > 0 {
		return "One outcrossing population with discrete generations; the family strategies cross in a polycross with seed kept per mother, the others at random. No hybrids, sexes, overlapping generations or trial stages, and no extra year or plots for family tests. Cycle length in years is an input (cycle_years); costs are not modelled."
	}
	return "One random-mating outcrossing population with discrete generations: no hybrids, sexes, overlapping generations or trial stages (set mating_system to ssd or dh for self-pollinating line breeding). Cycle length in years is an input (cycle_years); costs are not modelled."
}

// lineBreeding reports whether the run derives inbred lines each cycle.
func lineBreeding(req SimRequest) bool {
	return req.MatingSystem == matingSSD || req.MatingSystem == matingDoubledHaploid
}
func validateRequest(req SimRequest, strategyCount int) error {
	if req.PopulationSize < 2 || req.PopulationSize > 5000 {
		return errors.New("population_size must be between 2 and 5000")
	}
	if req.Markers < 10 || req.Markers > 5000 {
		return errors.New("markers must be between 10 and 5000")
	}
	if req.QTLCount < 1 || req.QTLCount > req.Markers {
		return errors.New("qtl_count must be between 1 and markers")
	}
	if req.Generations < 1 || req.Generations > 200 {
		return errors.New("generations must be between 1 and 200")
	}
	if req.SelectionPercent <= 0 || req.SelectionPercent > 100 {
		return fmt.Errorf("selection_percent must be in (0, 100] — it is a percent on a 0–100 scale (e.g. 20 for 20%%); got %g", req.SelectionPercent)
	}
	// v0.8.0 — Issue 34. A fraction such as 0.2 ("20%") is accepted by the
	// range check above and silently selects 0.4 of 200 individuals. No
	// real program selects under 1%, so reject the whole class with the fix.
	if req.SelectionPercent < 1 {
		return fmt.Errorf("selection_percent is a percent on a 0–100 scale (e.g. 20 for 20%%). Received %g, which selects %.2g of %d individuals. If you meant %g%%, send %g", req.SelectionPercent, float64(req.PopulationSize)*req.SelectionPercent/100.0, req.PopulationSize, req.SelectionPercent*100, req.SelectionPercent*100)
	}
	// Chromosome fields: 0 means "default" (normalizeRequest fills it in).
	if req.Chromosomes < 0 || req.Chromosomes > maxChromosomes {
		return fmt.Errorf("chromosomes must be between 1 and %d", maxChromosomes)
	}
	if req.ChromosomeLengthM < 0 || req.ChromosomeLengthM > 5 {
		return errors.New("chromosome_length_morgans must be in (0, 5]")
	}
	if req.GenomicAccuracy < 0 || req.GenomicAccuracy > 1 {
		return errors.New("genomic_accuracy must be in (0, 1]; 0 or omitted means √h²")
	}
	if req.CycleYears < 0 || req.CycleYears > 30 || req.GenomicCycleYears < 0 || req.GenomicCycleYears > 30 {
		return errors.New("cycle_years and genomic_cycle_years must be between 0 and 30 years (0 = no time axis / same as cycle_years)")
	}
	if req.Ploidy != 0 && req.Ploidy != 2 && req.Ploidy != 4 {
		return errors.New("ploidy must be 2 (diploid) or 4 (autotetraploid, e.g. potato)")
	}
	if req.PyramidGenes < 0 || req.PyramidGenes > maxPyramidGenes {
		return fmt.Errorf("pyramid_genes must be between 0 and %d", maxPyramidGenes)
	}
	if len(req.TargetLoci) > maxPyramidGenes {
		return fmt.Errorf("at most %d target_loci", maxPyramidGenes)
	}
	if req.MarkerDistanceCM < 0 || req.MarkerDistanceCM > maxMarkerDistanceCM {
		return fmt.Errorf("marker_distance_cm must be between 0 (the marker is the gene) and %.0f", maxMarkerDistanceCM)
	}
	if req.MarkerDistanceCM > 0 && req.PyramidGenes == 0 && len(req.TargetLoci) == 0 {
		return errors.New("marker_distance_cm needs target genes: set pyramid_genes or target_loci")
	}
	if req.BackcrossGenerations < 0 || req.BackcrossGenerations > maxBackcrossGenerations {
		return fmt.Errorf("backcross_generations must be between 0 (no MABC) and %d", maxBackcrossGenerations)
	}
	if req.BackcrossGenerations > 0 && !pyramidRequested(req) {
		return errors.New("backcross_generations needs target genes: set pyramid_genes or target_loci")
	}
	if req.BackcrossGenerations > 0 && req.BackcrossGenerations+1 >= req.Generations {
		return errors.New("backcross_generations plus the F1 cross must be below generations, so the genes can be fixed after the backcrosses")
	}
	if req.RecurrentParent != "" && req.BackcrossGenerations == 0 {
		return errors.New("recurrent_parent needs backcross_generations above 0")
	}
	if (req.PyramidGenes > 0 || len(req.TargetLoci) > 0) && len(req.Traits) > 0 {
		return errors.New("gene pyramiding is available for single-trait runs")
	}
	switch req.MatingSystem {
	case "", matingOutcross, matingSSD, matingDoubledHaploid:
	default:
		return fmt.Errorf("mating_system must be random, ssd or dh; got %q", req.MatingSystem)
	}
	if req.SSDGenerations < 0 || req.SSDGenerations > 10 {
		return errors.New("ssd_generations must be between 1 and 10 (selfing generations from F1 to the line)")
	}
	if req.TargetDeltaF < 0 || req.TargetDeltaF > 0.2 {
		return errors.New("target_delta_f must be in (0, 0.2] (rate of inbreeding per generation, e.g. 0.01 for 1%); 0 or omitted means 0.01")
	}
	if req.GenomicCycleYears > 0 && req.CycleYears <= 0 {
		return errors.New("genomic_cycle_years needs cycle_years: set the phenotypic cycle length first")
	}
	if g := maxGenerations(req); g > 200 {
		return fmt.Errorf("the genomic cycle fits %d generations into the %g-year horizon; the limit is 200 — shorten generations or lengthen genomic_cycle_years", g, float64(req.Generations)*req.CycleYears)
	}
	if req.Heritability <= 0 || req.Heritability > 1 {
		return errors.New("heritability must be in (0, 1]")
	}
	if req.MutationRate < 0 || req.MutationRate > 0.01 {
		return errors.New("mutation_rate must be between 0 and 0.01")
	}
	if req.CrisprEdits < 0 || req.CrisprEdits > 20 {
		return errors.New("crispr_edits must be between 0 and 20")
	}
	if req.CrisprIntroPercent < 0 || req.CrisprIntroPercent > 100 {
		return errors.New("crispr_intro_percent must be between 0 and 100")
	}
	// v0.7.28 — Issue 30. Hard cap on ancestral intro percent. The
	// cap mirrors the issue's "max 25%" — the model would not be
	// honest beyond that point because the strategy-level discount is
	// a population-mean approximation, not per-individual tracking.
	if req.AncestralIntroPercent < 0 || req.AncestralIntroPercent > AncestralIntroPercentMax {
		return fmt.Errorf("ancestral_intro_percent must be between 0 and %.0f", AncestralIntroPercentMax)
	}
	if req.AncestralStressTolerance < 0 || req.AncestralStressTolerance > 1 {
		return errors.New("ancestral_stress_tolerance must be between 0 and 1")
	}
	if req.StrategySet != "core" && req.StrategySet != "advanced" {
		return errors.New("strategy_set must be core or advanced")
	}
	if req.Replicates < 1 || req.Replicates > maxReplicates {
		return errors.New("replicates must be between 1 and 100")
	}
	if req.WorkerCount < 0 || req.WorkerCount > 64 {
		return errors.New("worker_count must be between 0 and 64; 0 means auto")
	}
	if req.InbreedingLimit <= 0 || req.InbreedingLimit > 1 {
		return errors.New("inbreeding_limit must be in (0, 1]")
	}
	if req.DiversityLossLimit <= 0 || req.DiversityLossLimit > 1 {
		return errors.New("diversity_loss_limit must be in (0, 1]")
	}
	if err := validateFamilies(req); err != nil {
		return err
	}
	if err := validateSynthetics(req); err != nil {
		return err
	}
	budget := simulationBudget(req, strategyCount)
	if budget > simulationBudgetCap {
		return fmt.Errorf("simulation budget too high: population_size * markers * (generations + 1) * strategies * replicates must be <= 1,500,000,000 for the MVP; got %d", budget)
	}
	// v0.7.24 — Issue 28. Climate scenario, if set, must reference a known
	// mode and have non-negative severity. nil = no climate stress (default).
	if req.Climate != nil {
		if err := ValidateClimateScenario(req.Climate); err != nil {
			return fmt.Errorf("invalid climate scenario: %v", err)
		}
	}
	return nil
}
// simulationBudgetCap bounds one run, in cells (see simulationBudget).
const simulationBudgetCap = 1500000000

func simulationBudget(req SimRequest, strategyCount int) int64 {
	// v0.8.4: maxGenerations so a shorter genomic cycle (Issue 35) is
	// counted; conservative for the strategies on the longer cycle.
	return int64(req.PopulationSize) * int64(req.Markers) * int64(maxGenerations(req)+1+syntheticBudgetGenerations(req)) * int64(strategyCount) * int64(req.Replicates)
}

// v0.7.20 — Issue 20. Cap on effective population size used to keep the
// log-scale Ne chart well-behaved when the per-generation inbreeding
// increment is numerically zero (e.g. very early generations before drift
// has registered). FAO vulnerable threshold is 100; long-term-viability
// threshold is 50.
const maxEffectiveNe = 10000.0

// v0.7.20 — Issue 21. Inbreeding-depression coefficients on milk yield (kg
// per 1% F). Range and default were widened during the 2026-05-28 freshness
// audit to reflect Bjelland 2013 (NA), Doekes / Italian Holstein, and
// Canadian Holstein literature. Operator-facing copy reports the range AND
// the default so the breeder sees the uncertainty explicitly.
const (
	holsteinDepressionMilkLowKgPerF     = 20.0
	holsteinDepressionMilkHighKgPerF    = 65.0
	holsteinDepressionMilkDefaultKgPerF = 45.0
)

// inbreedingDepressionCostMilkKg returns the expected milk-yield drag in kg
// associated with a given inbreeding coefficient F (range 0..1) under the
// supplied coefficient (kg per 1% F). Always non-negative. Used by Issue 21
// to compose the inbreeding-cost note in the Decision Report.
func inbreedingDepressionCostMilkKg(F, coefficientKgPerF float64) float64 {
	if F <= 0 || coefficientKgPerF <= 0 {
		return 0
	}
	return F * 100.0 * coefficientKgPerF
}

// effectiveNeFromDeltaF computes Ne = 1 / (2 ΔF) with a sane cap when ΔF
// is non-positive or numerically tiny. Falconer & Mackay ch. 5.
func effectiveNeFromDeltaF(deltaF float64) float64 {
	if deltaF <= 1e-9 {
		return maxEffectiveNe
	}
	ne := 1.0 / (2.0 * deltaF)
	if ne > maxEffectiveNe {
		return maxEffectiveNe
	}
	return ne
}

// populateNeTrajectory fills in MetricPoint.Ne from the per-generation
// inbreeding values. Generation 0 has no preceding generation, so its Ne
// is set to maxEffectiveNe (chart entry point).
func populateNeTrajectory(metrics []MetricPoint) { populateNeTrajectoryPloidy(metrics, 2) }

// neFromDeltaF is Ne = 1 / (ploidy · ΔF): 2N gene copies per generation in
// a diploid, 4N in an autotetraploid (v0.8.11).
func neFromDeltaF(deltaF float64, ploidy int) float64 {
	if ploidy <= 2 {
		return effectiveNeFromDeltaF(deltaF)
	}
	ne := effectiveNeFromDeltaF(deltaF) * 2 / float64(ploidy)
	if ne > maxEffectiveNe {
		return maxEffectiveNe
	}
	return ne
}

func populateNeTrajectoryPloidy(metrics []MetricPoint, ploidy int) {
	if len(metrics) == 0 {
		return
	}
	metrics[0].Ne = maxEffectiveNe
	metrics[0].DeltaF = 0
	for i := 1; i < len(metrics); i++ {
		// v0.8.0: rate of inbreeding relative to the remaining
		// non-IBD fraction, not the raw difference.
		dF := metrics[i].Inbreeding - metrics[i-1].Inbreeding
		if prev := 1 - metrics[i-1].Inbreeding; prev > 1e-9 {
			dF /= prev
		}
		metrics[i].DeltaF = round4(dF)
		metrics[i].Ne = round4(neFromDeltaF(dF, ploidy))
	}
}

func makeEffects(markers, qtl int, rng *rand.Rand) []float64 {
	effects := make([]float64, markers)
	used := make(map[int]bool, qtl)
	for len(used) < qtl {
		idx := rng.Intn(markers)
		if used[idx] {
			continue
		}
		used[idx] = true
		v := rng.NormFloat64()
		if math.Abs(v) < 0.15 {
			if v < 0 {
				v = -0.15
			} else {
				v = 0.15
			}
		}
		effects[idx] = v
	}
	return effects
}
func makeInitialPopulation(n, markers int, rng *rand.Rand) []organism {
	return makeInitialPopulationPloidy(n, markers, 2, rng)
}

// makeInitialPopulationPloidy draws founders in Hardy–Weinberg proportions
// for the given ploidy (dosage 0..ploidy per marker).
func makeInitialPopulationPloidy(n, markers, ploidy int, rng *rand.Rand) []organism {
	freq := make([]float64, markers)
	for m := 0; m < markers; m++ {
		freq[m] = 0.03 + rng.Float64()*0.94
	}
	pop := make([]organism, n)
	for i := range pop {
		g := make([]uint8, markers)
		for m := 0; m < markers; m++ {
			var x uint8
			for c := 0; c < ploidy; c++ {
				if rng.Float64() < freq[m] {
					x++
				}
			}
			g[m] = x
		}
		pop[i] = organism{geno: g}
	}
	return pop
}
func clonePopulation(pop []organism) []organism {
	out := make([]organism, len(pop))
	for i := range pop {
		out[i] = organism{
			geno:  append([]uint8(nil), pop[i].geno...),
			phase: append([]uint64(nil), pop[i].phase...),
			ibd:   append([]uint16(nil), pop[i].ibd...),
		}
		if pop[i].strands != nil {
			out[i].strands = make([][]uint64, len(pop[i].strands))
			for s := range pop[i].strands {
				out[i].strands[s] = append([]uint64(nil), pop[i].strands[s]...)
			}
		}
	}
	return out
}

func simulateStrategy(req SimRequest, cfg strategyConfig, model runModel, pop []organism, effects, selEffects []float64, baseFreq []float64, baseDiversity, baseMean float64, rareUsefulAtStart []usefulAllele, rng *rand.Rand, progress func(gen int, pop []organism)) StrategyResult {
	metrics := make([]MetricPoint, 0, req.Generations+1)
	mc := metricContext{effects: effects, baseFreq: baseFreq, baseDiversity: baseDiversity, baseMean: baseMean, sigmaA0: model.sigmaA0, rareUsefulAtStart: rareUsefulAtStart, betweenLines: lineBreeding(req), layout: model.genome.layout, targets: model.targets, genes: model.genes, recurrent: model.recurrentSet}
	metrics = append(metrics, computeMetrics(0, pop, mc, 0))
	cycle := cycleYearsFor(req, cfg)
	for gen := 1; gen <= generationsFor(req, cfg); gen++ {
		var parents []int
		if familyRule(cfg.Rule) {
			parents = selectFamilyParents(pop, selEffects, req, cfg, model, rng, gen)
		} else {
			parents = selectParents(pop, selEffects, req, cfg, model, rng, gen)
		}
		if cfg.MatingRule == matingPolycross {
			pop = polycross(pop, parents, effectiveFamilies(req.FamilyCount, len(pop)), len(pop), model.genome, req.MutationRate, rng)
		} else if cfg.MatingRule == "backcross" && gen <= model.backcrossGens+1 {
			// v0.8.13. The F1 cross and then backcross_generations
			// backcrosses: carriers × recurrent parent, no selfing in
			// between.
			pop = backcrossGeneration(pop, parents, &model.recurrent, model.genome, req.MutationRate, rng)
		} else {
			pop = makeNextGeneration(pop, parents, model.genome, req.MutationRate, rng, cfg.MatingRule)
			deriveLines(pop, model.matingSystem, model.ssdGenerations, model.genome, req.MutationRate, rng)
		}
		m := computeMetrics(gen, pop, mc, distinctParents(parents))
		m.Year = round4(float64(gen) * cycle)
		metrics = append(metrics, m)
		if progress != nil {
			progress(gen, pop)
		}
	}
	finalMetric := metrics[len(metrics)-1]
	final := finalMetricToFinal(finalMetric)
	final.Replicates = 1
	final.RecommendedNext = recommendationFor(cfg.Code, final)
	return StrategyResult{Name: cfg.Name, Code: cfg.Code, Summary: cfg.Summary, Replicates: 1, Metrics: metrics, Final: final}
}
func finalMetricToFinal(m MetricPoint) FinalStats {
	return FinalStats{TraitMean: m.TraitMean, GeneticGain: m.GeneticGain, GeneticGainSigma: m.GainSigma, Diversity: m.Diversity, Inbreeding: m.Inbreeding, AlleleDrift: m.AlleleDrift, RareUsefulLost: m.RareUsefulLost, FixedLoci: m.FixedLoci, FavorableFixed: m.FavorableFixed, UnfavorableFixed: m.UnfavorableFixed, EffectiveParents: m.EffectiveParents}
}

// v0.7.29 — Issue 08. `gen` is the generation being entered (1-indexed
// for the first selection cycle). Used by the imported_gebv strategy
// to decide whether the gen-0 GEBV override is still meaningful
// (only at the first call; later calls operate on offspring whose
// ids are not in the predictions map).
func selectParents(pop []organism, effects []float64, req SimRequest, cfg strategyConfig, model runModel, rng *rand.Rand, gen int) []int {
	n := len(pop)
	if cfg.Rule == "no_selection" {
		parents := make([]int, n)
		for i := range parents {
			parents[i] = i
		}
		return parents
	}
	baseCount := int(math.Round(float64(n) * req.SelectionPercent / 100.0))
	parentCount := int(math.Round(float64(baseCount) * cfg.ParentMultiplier))
	if parentCount < 2 {
		parentCount = 2
	}
	if parentCount > n {
		parentCount = n
	}
	if cfg.Rule == "random" {
		perm := rng.Perm(n)
		return append([]int(nil), perm[:parentCount]...)
	}
	freq := alleleFreq(pop, req.Markers)
	ploidy := ploidyOf(pop)
	gvals := geneticValues(pop, effects)
	meanG, varG := meanVar(gvals)
	stdG := math.Sqrt(math.Max(varG, 1e-9))
	// v0.8.0: VE and the genomic-prediction error variance are fixed at
	// generation 0 (see runModel), not rescaled to the current VG.
	stdEnv := math.Sqrt(model.varEnv)
	stdGSErr := math.Sqrt(model.gsErrVar)
	phenotypes := make([]float64, n)
	for i := range phenotypes {
		phenotypes[i] = gvals[i] + rng.NormFloat64()*stdEnv
	}
	// Standardise the phenotype by its own SD so TraitWeight means the
	// same thing at every h² and every generation (it was divided by σG,
	// which inflated the trait term by 1/h relative to novelty).
	meanP, varP := meanVar(phenotypes)
	stdP := math.Sqrt(math.Max(varP, 1e-9))
	novelties := make([]float64, n)
	for i := range pop {
		var novelty float64
		for m, gv := range pop[i].geno {
			p := freq[m]
			x := float64(gv) / float64(ploidy)
			d := x - p
			novelty += d * d
		}
		novelties[i] = novelty / float64(req.Markers)
	}
	meanN, varN := meanVar(novelties)
	stdN := math.Sqrt(math.Max(varN, 1e-9))
	var targetW []float64
	if cfg.Rule == "mas_pyramid" || cfg.Rule == "mas_ocs" || cfg.Rule == "mabc" {
		targetW = targetWeights(freq, model.targets, n, ploidy)
	}
	// v0.8.13. Background selection: the recurrent parent's genome share,
	// standardised so it ranks the carriers ahead of the phenotype.
	var zRP []float64
	if cfg.Rule == "mabc" {
		shares := make([]float64, n)
		for i := range pop {
			shares[i] = recurrentShareOf(&pop[i], model.recurrentSet)
		}
		meanR, varR := meanVar(shares)
		stdR := math.Sqrt(math.Max(varR, 1e-9))
		zRP = make([]float64, n)
		for i := range shares {
			zRP[i] = (shares[i] - meanR) / stdR
		}
	}
	// v0.8.20. Imported GEBVs keep their own origin and scale (rrBLUP output
	// is centred on 0), so they are standardised by their own moments. Until
	// v0.8.19 the simulator's trait mean and SD were used, which put every
	// predicted line above, or below, every line without a prediction.
	var meanI, stdI float64
	if cfg.Rule == "imported_gebv" && gen == 1 {
		known := make([]float64, 0, n)
		for i := 0; i < n && i < len(cfg.Gen0GEBV); i++ {
			if !math.IsNaN(cfg.Gen0GEBV[i]) {
				known = append(known, cfg.Gen0GEBV[i])
			}
		}
		var varI float64
		meanI, varI = meanVar(known)
		stdI = math.Sqrt(math.Max(varI, 1e-9))
	}
	scored := make([]scoredIndividual, n)
	for i := range pop {
		phenotype := phenotypes[i]
		zTrait := (phenotype - meanP) / stdP
		zNovelty := (novelties[i] - meanN) / stdN
		genomicPred := gvals[i]
		if cfg.Rule == "genomic" {
			// Prediction = true breeding value + error with fixed
			// variance; its correlation with the truth is exactly the
			// configured accuracy at generation 0 and falls as VG erodes.
			genomicPred = gvals[i] + rng.NormFloat64()*stdGSErr
		}
		// v0.7.29 — Issue 08. Imported-GEBV selection. Only at gen 1
		// (the gen-0 selection cycle); later generations have lost
		// the id ↔ index correspondence and fall back to internal
		// genomic scoring. NaN entries also fall back per-individual.
		var importedGEBV float64
		importedAvailable := false
		if cfg.Rule == "imported_gebv" && gen == 1 && cfg.Gen0GEBV != nil && i < len(cfg.Gen0GEBV) {
			v := cfg.Gen0GEBV[i]
			if !math.IsNaN(v) {
				importedGEBV = v
				importedAvailable = true
			}
		}
		var score float64
		switch cfg.Rule {
		case "phenotype":
			score = zTrait
		case "mas_pyramid", "mas_ocs":
			score = pyramidTargetWeight*targetScore(&pop[i], model.targets, targetW, ploidy) + zTrait
		case "mabc":
			// Foreground first: no background score can lift a plant
			// past one that carries more target alleles.
			score = mabcForegroundWeight*targetScore(&pop[i], model.targets, targetW, ploidy) + mabcBackgroundWeight*zRP[i] + mabcTraitWeight*zTrait
		case "genomic":
			score = (genomicPred - meanG) / stdG
		case "imported_gebv":
			if importedAvailable {
				score = (importedGEBV - meanI) / stdI
				if model.traitFromGEBV {
					// The trait was built from these GEBVs, so they would
					// be perfectly accurate in the simulation. They are
					// not in the field: keep the configured accuracy.
					score += rng.NormFloat64() * stdGSErr / stdG
				}
			} else {
				// Gen ≥ 1 OR missing prediction for this individual:
				// fall back to internal genomic scoring (NOT phenotype,
				// to keep the strategy genuinely "genomic selection"
				// across the whole run).
				fb := gvals[i] + rng.NormFloat64()*stdGSErr
				score = (fb - meanG) / stdG
			}
		default:
			score = cfg.TraitWeight*zTrait + cfg.NoveltyWeight*zNovelty
		}
		scored[i] = scoredIndividual{idx: i, trait: phenotype, genomic: genomicPred, novelty: novelties[i], score: score}
	}
	sort.Slice(scored, func(i, j int) bool { return scored[i].score > scored[j].score })
	if cfg.Rule == "ocs" {
		return selectOCSLike(pop, scored, parentCount, cfg.SimilarityPenalty)
	}
	// v0.8.5 — Issue 36. Returns a gamete list (2 per offspring), consumed
	// by the "allocated" mating rule.
	if cfg.Rule == "ocs_target" || cfg.Rule == "mas_ocs" {
		target := req.TargetDeltaF
		if target <= 0 {
			target = defaultTargetDeltaF
		}
		return selectOCSTarget(pop, scored, target, rng)
	}
	// v0.8.13. Convergent backcrossing: every target gene keeps its share
	// of the parents, or the family of a gene that scores lower this
	// generation is dropped and the gene with it.
	if cfg.Rule == "mabc" && len(model.targets) > 1 {
		return balancedCarriers(pop, scored, model.targets, parentCount)
	}
	parents := make([]int, parentCount)
	for i := 0; i < parentCount; i++ {
		parents[i] = scored[i].idx
	}
	return parents
}
func selectOCSLike(pop []organism, scored []scoredIndividual, parentCount int, penalty float64) []int {
	if parentCount >= len(scored) {
		parents := make([]int, len(scored))
		for i := range scored {
			parents[i] = scored[i].idx
		}
		return parents
	}
	poolCount := parentCount * 5
	if poolCount < parentCount {
		poolCount = parentCount
	}
	if poolCount > len(scored) {
		poolCount = len(scored)
	}
	if poolCount > 600 {
		poolCount = 600
	}
	selected := []int{scored[0].idx}
	used := map[int]bool{scored[0].idx: true}
	// Similarity of each candidate to all selected so far, kept as a running
	// sum: v0.8.21 adds one comparison per step instead of repeating them all.
	ploidy := float64(ploidyOf(pop))
	similarity := make([]float64, poolCount)
	for len(selected) < parentCount {
		newest := pop[selected[len(selected)-1]].geno
		bestIdx, bestScore := -1, math.Inf(-1)
		for i := 0; i < poolCount; i++ {
			candidate := scored[i].idx
			if used[candidate] {
				continue
			}
			similarity[i] += genotypeSimilarityP(pop[candidate].geno, newest, ploidy)
			value := scored[i].score - penalty*(similarity[i]/float64(len(selected)))
			if value > bestScore {
				bestScore = value
				bestIdx = candidate
			}
		}
		if bestIdx < 0 {
			break
		}
		selected = append(selected, bestIdx)
		used[bestIdx] = true
	}
	return selected
}
func genotypeSimilarity(a, b []uint8) float64 { return genotypeSimilarityP(a, b, 2) }

// genotypeSimilarityP is identity-by-state similarity of dosage vectors
// for the given ploidy (v0.8.11).
func genotypeSimilarityP(a, b []uint8, ploidy float64) float64 {
	if len(a) == 0 {
		return 0
	}
	diff := 0
	b = b[:len(a)]
	for i := range a {
		diff += max(int(a[i])-int(b[i]), int(b[i])-int(a[i]))
	}
	return (float64(len(a)) - float64(diff)/ploidy) / float64(len(a))
}
func genotypeDistance(a, b []uint8) float64 { return 1.0 - genotypeSimilarity(a, b) }

// makeNextGeneration produces len(pop) offspring. v0.8.0: each parent
// contributes one recombinant gamete drawn along the genetic map
// (genomeMap.transmit), carrying phase and IBD labels with the alleles.
func makeNextGeneration(pop []organism, parents []int, gm *genomeMap, mutationRate float64, rng *rand.Rand, matingRule string) []organism {
	n := len(pop)
	next := make([]organism, n)
	xo := make([]float64, 0, 16)
	// v0.8.5 — Issue 36. "allocated": parents is an exact gamete list,
	// offspring i gets gametes 2i and 2i+1 (OCS contributions).
	allocated := matingRule == "allocated" && len(parents) == 2*n
	for i := 0; i < n; i++ {
		var p1, p2 int
		if allocated {
			p1, p2 = parents[2*i], parents[2*i+1]
		} else {
			p1 = parents[rng.Intn(len(parents))]
			p2 = chooseSecondParent(pop, parents, p1, rng, matingRule)
		}
		child := gm.newOrganism()
		if gm.ploidy() > 2 {
			gm.transmitPolyploid(&pop[p1], &child, 0, mutationRate, rng, xo)
			gm.transmitPolyploid(&pop[p2], &child, gm.ploidy()/2, mutationRate, rng, xo)
		} else {
			gm.transmit(&pop[p1], &child, 0, mutationRate, rng, xo)
			gm.transmit(&pop[p2], &child, 1, mutationRate, rng, xo)
		}
		next[i] = child
	}
	return next
}
func chooseSecondParent(pop []organism, parents []int, p1 int, rng *rand.Rand, matingRule string) int {
	if len(parents) == 1 {
		return p1
	}
	if matingRule != "diverse_pairs" {
		p2 := parents[rng.Intn(len(parents))]
		for p2 == p1 {
			p2 = parents[rng.Intn(len(parents))]
		}
		return p2
	}
	best, bestDist := -1, math.Inf(-1)
	samples := 12
	if samples > len(parents)-1 {
		samples = len(parents) - 1
	}
	for s := 0; s < samples; s++ {
		p2 := parents[rng.Intn(len(parents))]
		for p2 == p1 {
			p2 = parents[rng.Intn(len(parents))]
		}
		d := 1.0 - genotypeSimilarityP(pop[p1].geno, pop[p2].geno, float64(ploidyOf(pop)))
		if d > bestDist {
			bestDist = d
			best = p2
		}
	}
	if best >= 0 {
		return best
	}
	return parents[0]
}

// computeMetrics summarises one generation. v0.8.0: Inbreeding is IBD
// coancestry relative to the founders (ibdCoancestry), no longer
// 1 − He/He₀ — that quantity is the diversity loss, reported separately.
// metricContext is everything computeMetrics needs besides the population.
type metricContext struct {
	effects           []float64
	baseFreq          []float64
	baseDiversity     float64
	baseMean, sigmaA0 float64
	rareUsefulAtStart []usefulAllele
	betweenLines      bool            // v0.8.8: coancestry among lines (line breeding)
	layout            *locusLayout    // v0.8.9: multi-allelic loci
	targets           []int           // v0.8.11: pyramiding target markers
	genes             []int           // v0.8.12: linked genes behind the markers
	recurrent         map[uint16]bool // v0.8.13: recurrent parent's IBD labels
}

func computeMetrics(gen int, pop []organism, c metricContext, effectiveParents int) MetricPoint {
	effects, baseFreq, baseMean, sigmaA0, rareUsefulAtStart, betweenLines, layout := c.effects, c.baseFreq, c.baseMean, c.sigmaA0, c.rareUsefulAtStart, c.betweenLines, c.layout
	freq := alleleFreq(pop, len(effects))
	div := diversityOf(freq, layout)
	trait := meanGeneticValue(pop, effects)
	drift := meanAbsDiff(freq, baseFreq)
	fixed, favorableFixed, unfavorableFixed := fixationStats(freq, effects)
	inbreeding := ibdCoancestryPairs(pop, betweenLines)
	gainSigma := 0.0
	if sigmaA0 > 0 {
		gainSigma = (trait - baseMean) / sigmaA0
	}
	lost := countRareUsefulLost(freq, rareUsefulAtStart)
	genes := c.genes
	if genes == nil {
		genes = c.targets
	}
	complete, carriers, targetFreq := pyramidStatus(pop, genes)
	var byMarker, markerOnly float64
	if c.genes != nil {
		byMarker, markerOnly = markerPyramidStatus(pop, c.targets, c.genes)
	}
	rpShare := recurrentShare(pop, c.recurrent)
	return MetricPoint{PyramidComplete: complete, PyramidCarriers: carriers, PyramidByMarker: byMarker, PyramidMarkerOnly: markerOnly, RecurrentGenome: rpShare, TargetFreq: targetFreq, Generation: gen, AllelesRetained: allelesPresent(freq, layout), TraitMean: round4(trait), GeneticGain: round4(trait - baseMean), GainSigma: round4(gainSigma), Diversity: round4(div), Inbreeding: round4(inbreeding), AlleleDrift: round4(drift), RareUsefulLost: lost, FixedLoci: fixed, FavorableFixed: favorableFixed, UnfavorableFixed: unfavorableFixed, EffectiveParents: effectiveParents}
}
func fixationStats(freq []float64, effects []float64) (fixed, favorableFixed, unfavorableFixed int) {
	for i, p := range freq {
		fixedToZero, fixedToOne := p <= 0.001, p >= 0.999
		if !fixedToZero && !fixedToOne {
			continue
		}
		fixed++
		if effects[i] == 0 {
			continue
		}
		if effects[i] > 0 {
			if fixedToOne {
				favorableFixed++
			} else {
				unfavorableFixed++
			}
			continue
		}
		if fixedToZero {
			favorableFixed++
		} else {
			unfavorableFixed++
		}
	}
	return fixed, favorableFixed, unfavorableFixed
}
func geneticValues(pop []organism, effects []float64) []float64 {
	out := make([]float64, len(pop))
	for i := range pop {
		var v float64
		for m, g := range pop[i].geno {
			if effects[m] != 0 {
				v += float64(g) * effects[m]
			}
		}
		out[i] = v
	}
	return out
}
func meanGeneticValue(pop []organism, effects []float64) float64 {
	vals := geneticValues(pop, effects)
	mean, _ := meanVar(vals)
	return mean
}
func alleleFreq(pop []organism, markers int) []float64 {
	freq := make([]float64, markers)
	denom := float64(len(pop) * ploidyOf(pop))
	for i := range pop {
		for m, g := range pop[i].geno {
			freq[m] += float64(g)
		}
	}
	for m := range freq {
		freq[m] /= denom
	}
	return freq
}

// afsBinsFromPop builds the 10-bin allele-frequency spectrum for live
// visualisation. bins[k] counts markers with frequency in [k/10, (k+1)/10);
// the last bin is closed at 1.0. v0.7.6 live histogram.
func afsBinsFromPop(pop []organism, markers int) [10]int {
	var bins [10]int
	if markers <= 0 || len(pop) == 0 {
		return bins
	}
	freq := alleleFreq(pop, markers)
	for _, p := range freq {
		idx := int(p * 10)
		if idx < 0 {
			idx = 0
		}
		if idx > 9 {
			idx = 9
		}
		bins[idx]++
	}
	return bins
}
func diversityFromFreq(freq []float64) float64 {
	var s float64
	for _, p := range freq {
		s += 2.0 * p * (1.0 - p)
	}
	return s / float64(len(freq))
}
func meanAbsDiff(a, b []float64) float64 {
	var s float64
	for i := range a {
		s += math.Abs(a[i] - b[i])
	}
	return s / float64(len(a))
}
func meanVar(vals []float64) (float64, float64) {
	if len(vals) == 0 {
		return 0, 0
	}
	var sum float64
	for _, v := range vals {
		sum += v
	}
	mean := sum / float64(len(vals))
	var ss float64
	for _, v := range vals {
		d := v - mean
		ss += d * d
	}
	return mean, ss / float64(len(vals))
}

// replicateSpread is the standard deviation estimated from a sample of
// replicates (divisor n − 1). v0.8.21: the population formula used before
// showed 18 % too little spread at 3 replicates.
func replicateSpread(vals []float64) float64 {
	if len(vals) < 2 {
		return 0
	}
	_, variance := meanVar(vals)
	return math.Sqrt(variance * float64(len(vals)) / float64(len(vals)-1))
}

func stddev(vals []float64) float64 {
	_, variance := meanVar(vals)
	return math.Sqrt(math.Max(0, variance))
}

// usefulAllele names the favourable allele of a marker: the counted allele
// (1) where the effect is positive, the other one (0) where it is negative.
type usefulAllele struct {
	locus  int
	allele uint8
}

func (u usefulAllele) freq(freq []float64) float64 {
	if u.allele == 0 {
		return 1 - freq[u.locus]
	}
	return freq[u.locus]
}

// favourableAllele returns the favourable allele of marker m and the gain
// per copy of it. v0.8.20: which allele a table counts (REF or ALT) is
// arbitrary, so a marker with a negative effect has a favourable allele too
// — the uncounted one. Until v0.8.19 such markers were skipped, and the
// rare-allele risk and the edit list changed when a table was recoded. ok is
// false without an effect, and for a negative effect of an SSR allele: the
// absence of one allele among many is not an allele.
func favourableAllele(effects []float64, m int, layout *locusLayout) (u usefulAllele, gain float64, ok bool) {
	switch e := effects[m]; {
	case e > 0:
		return usefulAllele{m, 1}, e, true
	case e < 0 && !layout.isIndicator(m):
		return usefulAllele{m, 0}, -e, true
	}
	return usefulAllele{}, 0, false
}

// rareUsefulLoci lists favourable alleles at founder frequency 0.02–0.25.
func rareUsefulLoci(freq []float64, effects []float64, layout *locusLayout) []usefulAllele {
	// v0.8.6: with dense estimated effects (Issue 37) "useful" means the top
	// decile of effects, not every marker with a tiny effect.
	thr := 0.0
	gains := make([]float64, 0, len(effects))
	for m := range effects {
		if _, g, ok := favourableAllele(effects, m, layout); ok {
			gains = append(gains, g)
		}
	}
	if len(gains) > 2*len(effects)/5 {
		sort.Float64s(gains)
		thr = gains[len(gains)*9/10]
	}
	out := make([]usefulAllele, 0)
	for m := range freq {
		u, g, ok := favourableAllele(effects, m, layout)
		if !ok || g <= thr {
			continue
		}
		if q := u.freq(freq); q > 0.02 && q < 0.25 {
			out = append(out, u)
		}
	}
	return out
}
func countRareUsefulLost(freq []float64, loci []usefulAllele) int {
	lost := 0
	for _, u := range loci {
		if u.locus < len(freq) && u.freq(freq) < 0.01 {
			lost++
		}
	}
	return lost
}

// v0.7.27 — Issue 07. baseDiversity is consumed by the classifier so
// the "wait — bottleneck risk" rule has access to it. Callers all have
// baseDiversity in scope.
func rankEditCandidates(freq []float64, effects []float64, maxEdits int, baseDiversity float64) []EditCandidate {
	if maxEdits <= 0 {
		return nil
	}
	type item struct {
		target usefulAllele
		gain   float64
		score  float64
	}
	items := make([]item, 0)
	for i := range effects {
		u, gain, ok := favourableAllele(effects, i, nil)
		if !ok {
			continue
		}
		if score := gain * (1.0 - u.freq(freq)); score > 0 {
			items = append(items, item{u, gain, score})
		}
	}
	sort.Slice(items, func(i, j int) bool { return items[i].score > items[j].score })
	if len(items) > maxEdits {
		items = items[:maxEdits]
	}
	out := make([]EditCandidate, 0, len(items))
	for rank, it := range items {
		p := it.target.freq(freq)
		risk := "low"
		if p < 0.05 {
			risk = "medium: avoid single-founder bottleneck"
		}
		if it.gain > 1.4 && p < 0.10 {
			risk = "medium-high: validate pleiotropy and background effects"
		}
		decision := "seed edit into limited founders, then test under balanced selection"
		if p > 0.70 {
			decision = "prefer selection/crossing; edit adds limited marginal value"
		}
		// v0.7.27 — Issue 07. Structured class derived from the rule
		// engine. The legacy `decision` string above is kept aligned
		// so clients that only render it still get a sane summary.
		cls := classifyEditCandidate(it.gain, p, baseDiversity)
		switch cls.Class {
		case "edit":
			decision = "seed edit into limited founders, then test under balanced selection"
		case "cross":
			decision = "prefer selection/crossing; edit adds limited marginal value"
		case "wait":
			decision = "defer edit — validate effect, restore diversity, or let selection complete the lift"
		}
		out = append(out, EditCandidate{Rank: rank + 1, Locus: it.target.locus, TargetAllele: int(it.target.allele), Effect: round4(it.gain), AlleleFrequency: round4(p), ExpectedGainScore: round4(it.score), DiversityRisk: risk, Decision: decision, Classification: &cls})
	}
	return out
}

// setHomozygous makes o carry allele a on every strand at m.
func setHomozygous(o *organism, m int, a uint8) {
	if o.strands != nil {
		for s := range o.strands {
			if a == 1 {
				o.strands[s][m>>6] |= 1 << (uint(m) & 63)
			} else {
				o.strands[s][m>>6] &^= 1 << (uint(m) & 63)
			}
		}
		o.geno[m] = a * uint8(len(o.strands))
		return
	}
	o.geno[m] = 2 * a
}

func applyCrisprSeed(pop []organism, edits []EditCandidate, introPercent float64, rng *rand.Rand) {
	if introPercent <= 0 || len(edits) == 0 {
		return
	}
	count := int(math.Round(float64(len(pop)) * introPercent / 100.0))
	if count < 1 {
		count = 1
	}
	if count > len(pop) {
		count = len(pop)
	}
	perm := rng.Perm(len(pop))
	for i := 0; i < count; i++ {
		ind := perm[i]
		for _, edit := range edits {
			if edit.Locus >= 0 && edit.Locus < len(pop[ind].geno) {
				setHomozygous(&pop[ind], edit.Locus, uint8(edit.TargetAllele))
			}
		}
	}
}

func recommendationFor(code string, f FinalStats) string {
	riskText := ""
	if f.ProbabilityInbreedingBreach >= 0.5 || f.ProbabilityDiversityCollapse >= 0.5 {
		riskText = " High risk probability: treat as non-deployable without stronger constraints."
	}
	switch code {
	case "neutral":
		return "Use as a baseline only; it reveals drift without intentional gain." + riskText
	case "random":
		return "Use as a stochastic baseline; a real strategy should beat it on risk-adjusted score." + riskText
	case "phenotype":
		return "Good practical baseline; compare against genomic and OCS-like strategies under noise." + riskText
	case "genomic":
		return "Promising when marker/phenotype data support prediction; replace mock predictor with real GEBV models." + riskText
	case "target_env":
		return "Use when the target environments include stress the nursery does not see: selecting in the target mix of seasons captures stress-only alleles that normal-season selection leaves to drift." + riskText
	case "mas_pyramid":
		return "Use to assemble the target genes fastest; watch coancestry, since selecting on a few donor families raises it quickly — compare with MAS + OCS." + riskText
	case "mas_ocs":
		return "Use to assemble the target genes while holding inbreeding at target_delta_f per generation; slower than plain MAS, without the bottleneck." + riskText
	case "hs_family":
		return "Use when single plants are hard to judge (low heritability): the family mean averages their environments out. Three quarters of the additive variance lies inside half-sib families and is not used." + riskText
	case "hs_awf":
		return "Use when families are evaluated anyway: choosing plants inside the best families adds the variance a family mean cannot see." + riskText
	case "hs_awf_gs":
		return "Use when families are phenotyped and plants can be genotyped: the prediction ranks plants inside a family; its accuracy within families must be checked on your own data." + riskText
	case "mabc":
		return "Use to move the target genes into an elite line and get its genome back; F here measures convergence on the recurrent parent, the goal of backcrossing, not a risk — judge it by recurrent_genome, the pyramid and the alleles kept."
	case "ocs":
		return "Use to hold inbreeding at a chosen rate: it maximises expected gain per generation at exactly target_delta_f (1% ≈ Ne 50). Under mass selection on phenotype its gain at equal ΔF is comparable to truncation; the advantage grows with EBVs that carry family information." + riskText
	case "ocs_like":
		return "Strong early BreedOS candidate: gain is pursued under explicit diversity pressure." + riskText
	case "cross_planner":
		return "Use when mating allocation matters; next step is real pedigree and kinship-aware cross optimization." + riskText
	case "edit_introgression":
		return "Use as the CRISPR-aware decision demo: edit candidates still require biological validation and partner lab work." + riskText
	case "aggressive":
		if f.Inbreeding > 0.35 || f.Diversity < 0.20 {
			return "Use only as a short-term upper-bound baseline; add diversity constraints before real deployment." + riskText
		}
		return "Good short-term gain; still run a diversity-constrained scenario before choosing parents." + riskText
	case "diversity":
		return "Use when the program is bottlenecked, rare alleles are strategic, or future environments are uncertain." + riskText
	case "balanced_crispr":
		return "Use as a CRISPR-integration demo: validate candidate edits, seed narrowly, then propagate through balanced selection." + riskText
	default:
		return "Recommended default: preserve enough diversity while still producing visible trait gain." + riskText
	}
}
func round4(v float64) float64 { return math.Round(v*10000) / 10000 }
func setContentType(w http.ResponseWriter, path string) {
	if strings.HasSuffix(path, ".html") {
		w.Header().Set("Content-Type", "text/html; charset=utf-8")
		return
	}
	if strings.HasSuffix(path, ".css") {
		w.Header().Set("Content-Type", "text/css; charset=utf-8")
		return
	}
	if strings.HasSuffix(path, ".js") {
		w.Header().Set("Content-Type", "application/javascript; charset=utf-8")
		return
	}
	if strings.HasSuffix(path, ".ico") {
		w.Header().Set("Content-Type", "image/x-icon")
		return
	}
	w.Header().Set("Content-Type", "application/octet-stream")
}
func loggingMiddleware(next http.Handler) http.Handler {
	return http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		start := time.Now()
		next.ServeHTTP(w, r)
		log.Printf("%s %s %s", r.Method, r.URL.Path, time.Since(start).Truncate(time.Millisecond))
	})
}
func normalizeListenForLog(s string) string {
	if strings.HasPrefix(s, ":") {
		return "127.0.0.1" + s
	}
	return s
}
func _unusedFmtGuard() { fmt.Print("") }
