package main

import (
	"errors"
	"fmt"
	"math"
	"math/rand"
)

// Synthetic varieties (Issue 54). A synthetic is the seed of a polycross
// among a few selected parents, multiplied by open pollination for some
// generations. At the end of each strategy's run every plant is tested as a
// clone in a few plots, the best K are intercrossed, and the seed is
// multiplied. The report gives gain and inbreeding for K/2, K and 2K
// parents: fewer parents are better on average but more related.
//
// Dominance is not modelled, so the yield lost to inbreeding is not in the
// gain. The report gives the depression at which the narrow and the wide
// synthetic break even instead of naming a best number of parents.

const (
	maxSyntheticParents         = 200
	maxSyntheticGenerations     = 6
	maxSyntheticPlots           = 100
	defaultSyntheticGenerations = 2
	defaultSyntheticPlots       = 4
	syntheticSeedOffset         = 0x5ee_d054
	syntheticOptionCount        = 3
)

// SyntheticOption is a synthetic with a given number of parents, averaged
// over replicates. Inbreeding is that of the sown plants themselves, since
// it is what costs yield; the strategy metrics give the expected inbreeding
// of the next generation instead.
type SyntheticOption struct {
	Parents     int     `json:"parents"`
	GainSigma   float64 `json:"gain_sigma"`
	GainSigmaSD float64 `json:"gain_sigma_sd"`
	Inbreeding  float64 `json:"inbreeding"`
	Diversity   float64 `json:"diversity"`
}

// SyntheticStrategy holds the synthetics built from one strategy's final
// population. BreakEvenDepression is the loss, in σA per 1% of inbreeding,
// above which 2K parents beat K; omitted when the runs do not separate the
// two gains or the inbreeding does not differ.
type SyntheticStrategy struct {
	Code                string            `json:"code"`
	Name                string            `json:"name"`
	Source              SyntheticOption   `json:"source"`
	Options             []SyntheticOption `json:"options"`
	BreakEvenDepression *float64          `json:"break_even_depression,omitempty"`
}

type SyntheticReport struct {
	Parents     int                 `json:"parents"`
	Generations int                 `json:"generations"`
	TestPlots   int                 `json:"test_plots"`
	EntryMeanH2 float64             `json:"entry_mean_h2"`
	Strategies  []SyntheticStrategy `json:"strategies"`
	Note        string              `json:"note"`
}

// syntheticSample is one replicate: the source population first, then the
// options in the order of syntheticSizes.
type syntheticSample []SyntheticOption

func validateSynthetics(req SimRequest) error {
	if req.SyntheticParents == 0 {
		return nil
	}
	if req.SyntheticParents < 2 || req.SyntheticParents > maxSyntheticParents {
		return fmt.Errorf("synthetic_parents must be 0 (no synthetics) or between 2 and %d", maxSyntheticParents)
	}
	if req.SyntheticParents > req.PopulationSize {
		return fmt.Errorf("synthetic_parents %d exceeds the population of %d", req.SyntheticParents, req.PopulationSize)
	}
	if req.SyntheticGenerations < 1 || req.SyntheticGenerations > maxSyntheticGenerations {
		return fmt.Errorf("synthetic_generations must be between 1 (seed of the polycross) and %d", maxSyntheticGenerations)
	}
	if req.SyntheticTestPlots < 1 || req.SyntheticTestPlots > maxSyntheticPlots {
		return fmt.Errorf("synthetic_test_plots must be between 1 and %d", maxSyntheticPlots)
	}
	if lineBreeding(req) {
		return errors.New("synthetic varieties are bred from open-pollinated plants; use mating_system random with synthetic_parents")
	}
	if len(req.Traits) > 0 {
		return errors.New("synthetic varieties are available for single-trait runs")
	}
	return nil
}

func normalizeSynthetics(req *SimRequest) {
	if req.SyntheticParents == 0 {
		req.SyntheticGenerations, req.SyntheticTestPlots = 0, 0
		return
	}
	if req.SyntheticGenerations == 0 {
		req.SyntheticGenerations = defaultSyntheticGenerations
	}
	if req.SyntheticTestPlots == 0 {
		req.SyntheticTestPlots = defaultSyntheticPlots
	}
}

// syntheticSizes are the numbers of parents compared: K/2, K and 2K, where
// the population allows them.
func syntheticSizes(k, n int) []int {
	var out []int
	for _, v := range []int{k / 2, k, 2 * k} {
		v = min(n, max(2, v))
		if len(out) == 0 || out[len(out)-1] != v {
			out = append(out, v)
		}
	}
	return out
}

// buildSynthetics makes the synthetics of one replicate. Selection uses
// selEffects, metrics use the context's effects (they differ under a climate
// scenario).
func buildSynthetics(req SimRequest, model runModel, pop []organism, selEffects []float64, mc metricContext, rng *rand.Rand) syntheticSample {
	n := len(pop)
	g := geneticValues(pop, selEffects)
	std := math.Sqrt(model.varEnv / float64(req.SyntheticTestPlots))
	tested := make([]float64, n)
	for i := range tested {
		tested[i] = g[i] + rng.NormFloat64()*std
	}
	sizes := syntheticSizes(req.SyntheticParents, n)
	ranked := bestOf(tested, 0, n, sizes[len(sizes)-1])
	out := syntheticSample{syntheticMetrics(pop, n, mc)}
	for _, k := range sizes {
		parents := append([]int(nil), ranked[:k]...)
		rng.Shuffle(k, func(a, b int) { parents[a], parents[b] = parents[b], parents[a] })
		// Equal seed from every parent, pollen from a random other one.
		seed := polycross(pop, parents, k, n, model.genome, req.MutationRate, rng)
		all := make([]int, n)
		for i := range all {
			all[i] = i
		}
		for gen := 2; gen <= req.SyntheticGenerations; gen++ {
			seed = openPollinate(seed, all, model.genome, req.MutationRate, rng)
		}
		out = append(out, syntheticMetrics(seed, k, mc))
	}
	return out
}

// openPollinate multiplies seed in isolation: every plant gives one seed,
// the pollen comes from a random other plant.
func openPollinate(pop []organism, all []int, gm *genomeMap, mutationRate float64, rng *rand.Rand) []organism {
	return polycross(pop, all, len(pop), len(pop), gm, mutationRate, rng)
}

func syntheticMetrics(pop []organism, parents int, mc metricContext) SyntheticOption {
	gain := 0.0
	if mc.sigmaA0 > 0 {
		gain = (meanGeneticValue(pop, mc.effects) - mc.baseMean) / mc.sigmaA0
	}
	return SyntheticOption{
		Parents:    parents,
		GainSigma:  gain,
		Inbreeding: plantInbreeding(pop),
		Diversity:  diversityOf(alleleFreq(pop, len(mc.effects)), mc.layout),
	}
}

// plantInbreeding is the chance that two allele copies inside one plant are
// identical by descent from the same founder haplotype, averaged over plants
// and tracker loci.
func plantInbreeding(pop []organism) float64 {
	if len(pop) == 0 || len(pop[0].ibd) == 0 {
		return 0
	}
	ploidy := ploidyOf(pop)
	T := len(pop[0].ibd) / ploidy
	same := 0
	for i := range pop {
		ibd := pop[i].ibd
		for a := 1; a < ploidy; a++ {
			for b := 0; b < a; b++ {
				x, y := ibd[a*T:(a+1)*T], ibd[b*T:(b+1)*T]
				for t := range x {
					if x[t] == y[t] {
						same++
					}
				}
			}
		}
	}
	return float64(same) / float64(len(pop)*T*ploidy*(ploidy-1)/2)
}

func buildSyntheticReport(req SimRequest, results []StrategyResult, reps [][]StrategyResult) *SyntheticReport {
	if req.SyntheticParents == 0 {
		return nil
	}
	h2 := req.Heritability / (req.Heritability + (1-req.Heritability)/float64(req.SyntheticTestPlots))
	// A founder table can hold fewer plants than the requested parents.
	parents := min(req.SyntheticParents, req.PopulationSize)
	rep := &SyntheticReport{Parents: parents, Generations: req.SyntheticGenerations, TestPlots: req.SyntheticTestPlots, EntryMeanH2: round4(h2)}
	for i, r := range results {
		var samples []syntheticSample
		for _, one := range reps[i] {
			if one.synthetics != nil {
				samples = append(samples, one.synthetics)
			}
		}
		if len(samples) == 0 {
			continue
		}
		s := SyntheticStrategy{Code: r.Code, Name: r.Name, Source: averageOption(samples, 0)}
		at := -1
		for j := 1; j < len(samples[0]); j++ {
			o := averageOption(samples, j)
			if o.Parents == parents {
				at = j
			}
			s.Options = append(s.Options, o)
		}
		if at > 0 && at+1 < len(samples[0]) {
			s.BreakEvenDepression = breakEvenDepression(samples, at, at+1)
		}
		rep.Strategies = append(rep.Strategies, s)
	}
	if len(rep.Strategies) == 0 {
		return nil
	}
	rep.Note = fmt.Sprintf("All plants of each strategy's last generation are tested as clones in %d plots (entry-mean h² %.2f in the founders); the best are intercrossed and the seed is multiplied to Syn-%d. Yield lost to inbreeding is not in the gain, because the model has no dominance. Seed lots have %d plants, like the simulated population; a commercial seed lot is larger and drifts less.", req.SyntheticTestPlots, h2, req.SyntheticGenerations, req.PopulationSize)
	return rep
}

func averageOption(samples []syntheticSample, j int) SyntheticOption {
	gains := make([]float64, len(samples))
	out := SyntheticOption{Parents: samples[0][j].Parents}
	for i, s := range samples {
		gains[i] = s[j].GainSigma
		out.GainSigma += s[j].GainSigma
		out.Inbreeding += s[j].Inbreeding
		out.Diversity += s[j].Diversity
	}
	m := float64(len(samples))
	out.GainSigma = round4(out.GainSigma / m)
	out.Inbreeding = round4(out.Inbreeding / m)
	out.Diversity = round4(out.Diversity / m)
	out.GainSigmaSD = round4(replicateSpread(gains))
	return out
}

// breakEvenDepression compares options a (fewer parents) and b (more). The
// samples of one replicate share the source population and the test, so the
// gain difference is judged on its paired standard error.
func breakEvenDepression(samples []syntheticSample, a, b int) *float64 {
	diff := make([]float64, len(samples))
	var gain, inbreeding float64
	for i, s := range samples {
		diff[i] = s[a].GainSigma - s[b].GainSigma
		gain += diff[i]
		inbreeding += s[a].Inbreeding - s[b].Inbreeding
	}
	m := float64(len(samples))
	gain /= m
	inbreeding /= m
	if len(samples) < 3 || gain <= 2*replicateSpread(diff)/math.Sqrt(m) || inbreeding < 0.001 {
		return nil
	}
	v := round4(gain / (100 * inbreeding))
	return &v
}

// syntheticSummaryLine describes the trade-off for one strategy.
func syntheticSummaryLine(rep *SyntheticReport, code string) string {
	if rep == nil {
		return ""
	}
	s := &rep.Strategies[0]
	for i := range rep.Strategies {
		if rep.Strategies[i].Code == code {
			s = &rep.Strategies[i]
		}
	}
	at := -1
	for i, o := range s.Options {
		if o.Parents == rep.Parents {
			at = i
		}
	}
	if at < 0 {
		return ""
	}
	k := s.Options[at]
	out := fmt.Sprintf("Synthetic from %d parents of %s: gain %.2f σA, inbreeding %.3f (the population it came from: %.2f σA, %.3f).", k.Parents, s.Name, k.GainSigma, k.Inbreeding, s.Source.GainSigma, s.Source.Inbreeding)
	if at+1 >= len(s.Options) {
		return out
	}
	w := s.Options[at+1]
	out += fmt.Sprintf(" With %d parents: %.2f σA, %.3f.", w.Parents, w.GainSigma, w.Inbreeding)
	if s.BreakEvenDepression != nil {
		out += fmt.Sprintf(" The wider synthetic yields more if your crop loses over %.3f σA per 1%% of inbreeding.", *s.BreakEvenDepression)
	} else {
		out += " These runs do not separate the two."
	}
	return out
}

func syntheticBudgetGenerations(req SimRequest) int {
	if req.SyntheticParents <= 0 {
		return 0
	}
	return syntheticOptionCount * max(1, req.SyntheticGenerations)
}
