package main

// v0.8.20 — Issue 49. The report must describe the run that was made, and
// results must not depend on which allele a table counts.

import (
	"math"
	"math/rand"
	"strings"
	"testing"
)

func toyUpload(t *testing.T, phenotype, predictions bool) string {
	t.Helper()
	read := func(name string) []byte {
		raw, err := uploadFixturesFS.ReadFile("fixtures/upload-toy/" + name)
		if err != nil {
			t.Fatal(err)
		}
		return raw
	}
	g, err := parseUploadGenotype(read("genotype.csv"))
	if err != nil {
		t.Fatal(err)
	}
	up := &UploadedDataset{Genotype: g}
	if phenotype {
		if up.Phenotype, err = parseUploadPhenotype(read("phenotype.csv")); err != nil {
			t.Fatal(err)
		}
	}
	if predictions {
		if up.Predictions, err = parseUploadPredictions(read("predictions.csv")); err != nil {
			t.Fatal(err)
		}
	}
	return putUpload(up)
}

func smallRun() SimRequest {
	return SimRequest{Seed: 1, PopulationSize: 60, Markers: 200, QTLCount: 20, Generations: 4, SelectionPercent: 20, Heritability: 0.5, Replicates: 2}
}

func twoTraits() ([]TraitConfig, [][]float64) {
	return []TraitConfig{
		{Name: "yield", Heritability: 0.4, QTLCount: 10, EffectScale: 1, SelectionWeight: 1},
		{Name: "quality", Heritability: 0.4, QTLCount: 10, EffectScale: 1, SelectionWeight: 0.5},
	}, [][]float64{{1, 0}, {0, 1}}
}

func mustRun(t *testing.T, req SimRequest) SimResponse {
	t.Helper()
	resp, err := runSimulation(req)
	if err != nil {
		t.Fatal(err)
	}
	return resp
}

func TestReportDescribesTheRun(t *testing.T) {
	all := func(d DecisionSummary) string {
		return strings.Join(append(append([]string{d.HonestyBanner, d.SummaryText}, d.KeyAssumptions...), d.Limitations...), "\n")
	}
	check := func(name, text string, want, reject []string) {
		for _, w := range want {
			if !strings.Contains(text, w) {
				t.Errorf("%s: report should say %q", name, w)
			}
		}
		for _, r := range reject {
			if strings.Contains(text, r) {
				t.Errorf("%s: report must not say %q", name, r)
			}
		}
	}
	req := smallRun()
	check("synthetic", all(mustRun(t, req).Decision), []string{"Synthetic population", "report (synthetic;", "No genotype-by-environment"}, []string{"uploaded"})

	up := smallRun()
	up.Upload = toyUpload(t, true, false)
	check("upload", all(mustRun(t, up).Decision), []string{"your uploaded table", "report (uploaded founders;", "estimated once from your phenotypes"},
		[]string{"Synthetic population", "synthetic data", "No real germplasm", "no prediction model"})

	cl := smallRun()
	cl.Climate = &ClimateScenario{Mode: "drought_terminal", Severity: 1}
	check("climate", all(mustRun(t, cl).Decision), []string{"two season types"}, []string{"No genotype-by-environment"})

	tet := smallRun()
	tet.Ploidy = 4
	check("tetraploid", all(mustRun(t, tet).Decision), []string{"Autotetraploid"}, []string{"Diploid"})

	ssr := smallRun()
	ssr.Dataset = "sorghum_vir200"
	check("ssr", all(mustRun(t, ssr).Decision), []string{"multi-allelic (SSR) loci"}, []string{"biallelic markers"})
}

func TestMultiTraitRunUsesTheUpload(t *testing.T) {
	req := smallRun()
	req.Upload = toyUpload(t, false, false)
	req.Traits, req.GeneticCorrelations = twoTraits()
	resp := mustRun(t, req)
	if resp.Request.PopulationSize != 30 || resp.Request.Markers != 80 {
		t.Fatalf("the 30 × 80 upload was not used: ran %d × %d", resp.Request.PopulationSize, resp.Request.Markers)
	}
	req.Upload = "missing"
	if _, err := runSimulation(req); err == nil {
		t.Fatal("an expired upload must be an error, not a synthetic run")
	}
}

// Swapping the counted allele of every marker (p → 1 − p, effect → −effect)
// describes the same population.
func TestRareAllelesAndEditsIgnoreAlleleCoding(t *testing.T) {
	rng := rand.New(rand.NewSource(4))
	const m = 300
	freq, eff := make([]float64, m), makeEffects(m, 60, rng)
	freq2, eff2 := make([]float64, m), make([]float64, m)
	for i := range freq {
		freq[i] = 0.03 + 0.94*rng.Float64()
		freq2[i], eff2[i] = 1-freq[i], -eff[i]
	}
	a, b := rareUsefulLoci(freq, eff, nil), rareUsefulLoci(freq2, eff2, nil)
	if len(a) == 0 || len(a) != len(b) {
		t.Fatalf("rare useful alleles: %d, recoded %d", len(a), len(b))
	}
	ca, cb := rankEditCandidates(freq, eff, 10, 0.3), rankEditCandidates(freq2, eff2, 10, 0.3)
	zero := 0
	for i := range ca {
		if ca[i].Locus != cb[i].Locus || ca[i].TargetAllele != 1-cb[i].TargetAllele || math.Abs(ca[i].Effect-cb[i].Effect) > 1e-9 || math.Abs(ca[i].AlleleFrequency-cb[i].AlleleFrequency) > 1e-9 {
			t.Fatalf("candidate %d changes with coding: %+v vs %+v", i, ca[i], cb[i])
		}
		zero += 1 - ca[i].TargetAllele
	}
	if zero == 0 {
		t.Fatal("expected some edits towards the uncounted allele")
	}
}

func TestEditWritesTheTargetAllele(t *testing.T) {
	for _, ploidy := range []int{2, 4} {
		rng := rand.New(rand.NewSource(8))
		pop := makeInitialPopulationPloidy(20, 10, ploidy, rng)
		gm := buildSyntheticGenomeMap(10, 1, 1)
		gm.ploidyN = ploidy
		initFounders(pop, gm, rng)
		applyCrisprSeed(pop, []EditCandidate{{Locus: 3, TargetAllele: 0}, {Locus: 5, TargetAllele: 1}}, 100, rng)
		for i := range pop {
			if pop[i].geno[3] != 0 || int(pop[i].geno[5]) != ploidy {
				t.Fatalf("ploidy %d: dosages %d and %d after editing to 0 and 1", ploidy, pop[i].geno[3], pop[i].geno[5])
			}
			for s := 0; s < ploidy; s++ {
				if pop[i].allele(3, s) != 0 || pop[i].allele(5, s) != 1 {
					t.Fatalf("ploidy %d: strand %d does not carry the edit", ploidy, s)
				}
			}
		}
	}
}

func TestMultiTraitCRISPRStrategyCarriesEdits(t *testing.T) {
	req := smallRun()
	req.CrisprEnabled, req.CrisprEdits, req.CrisprIntroPercent = true, 3, 50
	req.Traits, req.GeneticCorrelations = twoTraits()
	resp := mustRun(t, req)
	s := findByCode(resp.Strategies, "balanced_crispr")
	if s == nil || s.Metrics[0].GeneticGain <= 0 {
		t.Fatalf("seeded edits should lift the founder mean of the first trait: %+v", s)
	}
}

func TestPerTraitMetricsAverageReplicates(t *testing.T) {
	req := smallRun()
	req.Replicates = 4
	req.Traits, req.GeneticCorrelations = twoTraits()
	for _, s := range mustRun(t, req).Strategies {
		last := s.PerTraitMetrics[0][len(s.PerTraitMetrics[0])-1]
		if math.Abs(last.GeneticGain-s.Final.GeneticGain) > 2e-4 {
			t.Fatalf("%s: trait 1 gain %.4f, mean over replicates %.4f", s.Code, last.GeneticGain, s.Final.GeneticGain)
		}
	}
}

func TestAncestralLinesStartBelowModernFounders(t *testing.T) {
	rng := rand.New(rand.NewSource(12))
	eff := make([]float64, 400)
	for m := 0; m < 100; m++ {
		eff[m] = 1 - 2*float64(m%2) // half of the QTL favour the uncounted allele
	}
	pop := makeInitialPopulation(100, 400, rng)
	initFounders(pop, buildSyntheticGenomeMap(400, 10, 1), rng)
	seedAncestralLines(pop, 25, eff, rng)
	g := geneticValues(pop, eff)
	modern, _ := meanVar(g[:75])
	ancestral, _ := meanVar(g[75:])
	if ancestral > modern-15 {
		t.Fatalf("ancestral mean %.1f should be well below the modern mean %.1f", ancestral, modern)
	}
}

// Lines without a prediction must not outrank every predicted line because
// GEBVs and simulated values have different origins.
func TestPartialGEBVCoverageStillSelectsPredictedLines(t *testing.T) {
	const n = 200
	rng := rand.New(rand.NewSource(21))
	pop := makeInitialPopulation(n, 200, rng)
	gm := buildSyntheticGenomeMap(200, 10, 1)
	initFounders(pop, gm, rng)
	eff := makeEffects(200, 40, rng)
	for m := range eff {
		eff[m] = math.Abs(eff[m]) // trait mean far above zero
	}
	model := newRunModel(SimRequest{Heritability: 0.5}, gm, pop, eff)
	gebv := make([]float64, n)
	g := geneticValues(pop, eff)
	mean, _ := meanVar(g)
	for i := range gebv {
		gebv[i] = g[i] - mean // centred, as rrBLUP reports it
		if i%2 == 1 {
			gebv[i] = math.NaN()
		}
	}
	req := SimRequest{Markers: 200, SelectionPercent: 20, Heritability: 0.5}
	cfg := strategyConfig{Rule: "imported_gebv", ParentMultiplier: 1, Gen0GEBV: gebv}
	predicted := 0
	for _, p := range selectParents(pop, eff, req, cfg, model, rng, 1) {
		if p%2 == 0 {
			predicted++
		}
	}
	if predicted < 8 || predicted > 32 {
		t.Fatalf("%d of 40 parents have a GEBV; half of the lines do", predicted)
	}
}

func TestImportedGEBVsDefineTheTraitWithoutPhenotypes(t *testing.T) {
	req := smallRun()
	req.StrategySet = "advanced"
	req.Upload = toyUpload(t, false, true)
	resp := mustRun(t, req)
	if resp.EffectsSource != "backsolved_from_gebv" || resp.EffectEstimate == nil || resp.EffectEstimate.FitCorrelation < 0.95 {
		t.Fatalf("effects should reproduce the GEBVs: source %q, %+v", resp.EffectsSource, resp.EffectEstimate)
	}
	req.Upload = toyUpload(t, true, true)
	if resp = mustRun(t, req); resp.EffectsSource != "estimated_from_phenotype" {
		t.Fatalf("phenotypes take precedence over GEBVs, got %q", resp.EffectsSource)
	}
}

// Ridge shrinkage must follow the variance the lines have: recoding a
// population of inbred lines from dosage 0/2 to 0/1 halves every x, so the
// fitted values stay the same.
func TestRidgeShrinkageFollowsInbredVariance(t *testing.T) {
	rng := rand.New(rand.NewSource(6))
	const n, m = 80, 60
	eff := makeEffects(m, 20, rng)
	two, one := make([][]uint8, n), make([][]uint8, n)
	y := make([]float64, n)
	for i := range two {
		two[i], one[i] = make([]uint8, m), make([]uint8, m)
		for k := range two[i] {
			a := uint8(rng.Intn(2))
			two[i][k], one[i][k] = 2*a, a
			y[i] += float64(2*a) * eff[k]
		}
		y[i] += rng.NormFloat64()
	}
	b2, _, err := estimateMarkerEffects(two, y, 0.5, rand.New(rand.NewSource(1)))
	if err != nil {
		t.Fatal(err)
	}
	b1, _, err := estimateMarkerEffects(one, y, 0.5, rand.New(rand.NewSource(1)))
	if err != nil {
		t.Fatal(err)
	}
	for k := range b2 {
		if math.Abs(2*b2[k]-b1[k]) > 1e-9 {
			t.Fatalf("marker %d: 2·β(0/2) = %v, β(0/1) = %v", k, 2*b2[k], b1[k])
		}
	}
}
