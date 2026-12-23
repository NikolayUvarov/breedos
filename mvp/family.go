package main

import (
	"errors"
	"fmt"
	"math"
	"math/rand"
	"sort"
)

// Half-sib family selection for outcrossing crops (Issue 54).
//
// Cycle: the selected plants stand together in a polycross, seed is
// harvested per mother, and the plants grown from one mother are a
// half-sib family. Every plant is phenotyped once, the same as in mass
// selection, and the same share of plants is kept, so the strategies differ
// only in how the records are used:
//
//	hs_family   the best families by family mean, all their plants
//	hs_awf      the best families, then the best plants in each
//	hs_awf_gs   the same, plants within a family ranked by prediction
//
// The founders have no family structure, so the first cycle selects them on
// their own phenotype in all three. A family is a contiguous block of the
// population, see familyBounds.

const (
	ruleFamily        = "hs_family"
	ruleFamilyWithin  = "hs_awf"
	ruleFamilyGenomic = "hs_awf_gs"

	matingPolycross = "polycross"

	maxFamilies = 500
)

func familyRule(rule string) bool {
	return rule == ruleFamily || rule == ruleFamilyWithin || rule == ruleFamilyGenomic
}

// familyStrategies are appended to the strategy set when families are
// requested. The core set has no plain mass selection at the same share of
// plants, which is what family selection is compared with, so it is added.
func familyStrategies(req SimRequest, have []strategyConfig) []strategyConfig {
	if req.FamilyCount <= 0 {
		return nil
	}
	var out []strategyConfig
	mass := false
	for _, s := range have {
		mass = mass || s.Code == "phenotype"
	}
	if !mass {
		out = append(out, massSelectionStrategy())
	}
	return append(out,
		strategyConfig{Name: "Half-sib family selection", Code: "hs_family", Summary: "Polycross with seed harvested per mother. Whole half-sib families are kept or dropped on the family mean. Useful when a single plant says little (low heritability).", Rule: ruleFamily, MatingRule: matingPolycross, TraitWeight: 1.0, ParentMultiplier: 1.0},
		strategyConfig{Name: "Among-and-within family selection", Code: "hs_awf", Summary: "Polycross with seed harvested per mother. The best half-sib families are chosen on the family mean, then the best plants inside each on their own phenotype.", Rule: ruleFamilyWithin, MatingRule: matingPolycross, TraitWeight: 1.0, ParentMultiplier: 1.0},
		strategyConfig{Name: "Among families + genomic within", Code: "hs_awf_gs", Summary: "The best half-sib families are chosen on the family mean, then plants inside each on a genomic prediction, which sees the within-family differences that a family mean cannot.", Rule: ruleFamilyGenomic, MatingRule: matingPolycross, TraitWeight: 1.0, ParentMultiplier: 1.0},
	)
}

func massSelectionStrategy() strategyConfig {
	return strategyConfig{Name: "Phenotype truncation selection", Code: "phenotype", Summary: "Classic truncation selection on noisy phenotype. Strong baseline for practical breeding programs.", Rule: "phenotype", MatingRule: "random", TraitWeight: 1.0, ParentMultiplier: 1.0}
}

// familyBounds is the block [lo, hi) of plants that forms family k of F in a
// population of n.
func familyBounds(k, F, n int) (lo, hi int) { return k * n / F, (k + 1) * n / F }

// effectiveFamilies keeps at least two plants per family when the founder
// data turned out smaller than the requested population.
func effectiveFamilies(requested, n int) int {
	return max(1, min(requested, n/2))
}

func validateFamilies(req SimRequest) error {
	if req.FamilyCount < 0 || req.FamilyCount > maxFamilies || req.FamilyCount == 1 {
		return fmt.Errorf("family_count must be 0 (no family selection) or between 2 and %d", maxFamilies)
	}
	if req.FamilyCount == 0 {
		return nil
	}
	if req.FamilyCount*2 > req.PopulationSize {
		return fmt.Errorf("family_count %d leaves fewer than 2 plants per family in a population of %d", req.FamilyCount, req.PopulationSize)
	}
	if lineBreeding(req) {
		return errors.New("half-sib families come from open pollination; use mating_system random with family_count")
	}
	if len(req.Traits) > 0 {
		return errors.New("family selection is available for single-trait runs")
	}
	return nil
}

// selectFamilyParents returns the selected plants. Within a family the order
// is random and the families take turns, so the first F entries, which
// become the mothers, are spread evenly over the selected families and are
// no better than the rest.
func selectFamilyParents(pop []organism, effects []float64, req SimRequest, cfg strategyConfig, model runModel, rng *rand.Rand, gen int) []int {
	n := len(pop)
	share := req.SelectionPercent / 100
	keep := min(n, max(2, int(math.Round(float64(n)*share))))
	g := geneticValues(pop, effects)
	stdEnv := math.Sqrt(model.varEnv)
	phen := make([]float64, n)
	for i := range phen {
		phen[i] = g[i] + rng.NormFloat64()*stdEnv
	}
	F := effectiveFamilies(req.FamilyCount, n)
	if gen == 1 || F < 2 {
		best := bestOf(phen, 0, n, keep)
		rng.Shuffle(len(best), func(a, b int) { best[a], best[b] = best[b], best[a] })
		return best
	}

	means := make([]float64, F)
	for k := range means {
		lo, hi := familyBounds(k, F, n)
		for i := lo; i < hi; i++ {
			means[k] += phen[i]
		}
		means[k] /= float64(hi - lo)
	}
	// Whole families: the share applies to families. Two stages: the share
	// is split evenly, √p of the families and √p of the plants in each.
	familyShare := share
	if cfg.Rule != ruleFamily {
		familyShare = math.Sqrt(share)
	}
	chosen := bestOf(means, 0, F, min(F, max(2, int(math.Round(float64(F)*familyShare)))))

	within := phen
	switch cfg.Rule {
	case ruleFamily:
		// A random order: which plants of a chosen family are used says
		// nothing about their own phenotype.
		within = make([]float64, n)
		for i := range within {
			within[i] = rng.Float64()
		}
	case ruleFamilyGenomic:
		stdErr := math.Sqrt(model.gsErrVar)
		within = make([]float64, n)
		for i := range within {
			within[i] = g[i] + rng.NormFloat64()*stdErr
		}
	}
	members := make([][]int, len(chosen))
	for j, k := range chosen {
		lo, hi := familyBounds(k, F, n)
		// The quota is spread so that the total is `keep` whatever the
		// rounding of the number of families.
		quota := (j+1)*keep/len(chosen) - j*keep/len(chosen)
		m := bestOf(within, lo, hi, min(hi-lo, max(1, quota)))
		rng.Shuffle(len(m), func(a, b int) { m[a], m[b] = m[b], m[a] })
		members[j] = m
	}
	parents := make([]int, 0, keep)
	for turn := 0; ; turn++ {
		added := false
		for _, m := range members {
			if turn < len(m) {
				parents = append(parents, m[turn])
				added = true
			}
		}
		if !added {
			return parents
		}
	}
}

// bestOf returns the indices of the k largest values in [lo, hi).
func bestOf(values []float64, lo, hi, k int) []int {
	idx := make([]int, hi-lo)
	for i := range idx {
		idx[i] = lo + i
	}
	sort.SliceStable(idx, func(a, b int) bool { return values[idx[a]] > values[idx[b]] })
	return idx[:min(k, len(idx))]
}

// polycross grows n plants from F mothers standing among the selected
// plants. The first F parents are the mothers (repeated in turn when fewer
// were selected); the pollen of each seed comes from a random other
// selected plant. Family k of the result is familyBounds(k, F, n).
func polycross(pop []organism, parents []int, F, n int, gm *genomeMap, mutationRate float64, rng *rand.Rand) []organism {
	next := make([]organism, n)
	xo := make([]float64, 0, 16)
	for k := 0; k < F; k++ {
		mother := k % len(parents)
		lo, hi := familyBounds(k, F, n)
		for i := lo; i < hi; i++ {
			father := mother
			if len(parents) > 1 {
				father = rng.Intn(len(parents) - 1)
				if father >= mother {
					father++
				}
			}
			next[i] = gm.cross(&pop[parents[mother]], &pop[parents[father]], mutationRate, rng, xo)
		}
	}
	return next
}

// cross makes one offspring of two plants.
func (gm *genomeMap) cross(a, b *organism, mutationRate float64, rng *rand.Rand, xo []float64) organism {
	child := gm.newOrganism()
	if gm.ploidy() > 2 {
		gm.transmitPolyploid(a, &child, 0, mutationRate, rng, xo)
		gm.transmitPolyploid(b, &child, gm.ploidy()/2, mutationRate, rng, xo)
	} else {
		gm.transmit(a, &child, 0, mutationRate, rng, xo)
		gm.transmit(b, &child, 1, mutationRate, rng, xo)
	}
	return child
}

// familyResponseRatio is the expected response to selection on half-sib
// family means divided by the response to mass selection at the same
// intensity (Falconer & Mackay 1996, ch. 13): n plants per family,
// relationship r = 1/4, phenotypic correlation of family members t = r·h².
func familyResponseRatio(n int, h2 float64) float64 {
	const r = 0.25
	t, m := r*h2, float64(n)
	return (1 + (m-1)*r) / math.Sqrt(m*(1+(m-1)*t))
}

// withinFamilyResponseRatio is the same for selection on the deviation from
// the family mean.
func withinFamilyResponseRatio(n int, h2 float64) float64 {
	const r = 0.25
	t, m := r*h2, float64(n)
	return (1 - r) * math.Sqrt((m-1)/(m*(1-t)))
}

func familyNotes(req SimRequest) []string {
	n := req.PopulationSize
	F := effectiveFamilies(req.FamilyCount, n)
	per := n / F
	return []string{
		fmt.Sprintf("Half-sib families: %d mothers per cycle, %d plants per family, pollen from a random other selected plant. Every plant is phenotyped once and %.3g%% of plants are kept, as in mass selection. The founders have no families, so the first cycle selects them on their own phenotype. Families are taken to need no extra year; if yours do, compare at your own cycle length.", F, per, req.SelectionPercent),
		fmt.Sprintf("Theory for one cycle at equal selection intensity and h² = %.2f (Falconer & Mackay 1996, ch. 13): selection on family means gives %.2f of the mass-selection response, selection inside families %.2f.", req.Heritability, familyResponseRatio(per, req.Heritability), withinFamilyResponseRatio(per, req.Heritability)),
	}
}

// familySummaryLine compares the family strategies with mass selection. The
// spread is between replicates, so a difference inside two standard errors
// is reported as not resolved.
func familySummaryLine(results []StrategyResult) string {
	mass := findByCode(results, "phenotype")
	if mass == nil {
		return ""
	}
	out := ""
	for _, code := range []string{"hs_family", "hs_awf", "hs_awf_gs"} {
		r := findByCode(results, code)
		if r == nil {
			continue
		}
		diff := r.Final.GeneticGain - mass.Final.GeneticGain
		reps := float64(max(1, r.Replicates))
		se := math.Sqrt((r.Final.GainStd*r.Final.GainStd + mass.Final.GainStd*mass.Final.GainStd) / reps)
		verdict := "not separated from it by these runs"
		if r.Replicates > 1 && math.Abs(diff) > 2*se {
			verdict = "ahead"
			if diff < 0 {
				verdict = "behind"
			}
		}
		if out != "" {
			out += "; "
		}
		out += fmt.Sprintf("%s %.2f σA with F %.2f (%s)", r.Name, r.Final.GeneticGainSigma, r.Final.Inbreeding, verdict)
	}
	if out == "" {
		return ""
	}
	return fmt.Sprintf("Family selection against mass selection (%.2f σA, F %.2f): %s.", mass.Final.GeneticGainSigma, mass.Final.Inbreeding, out)
}
