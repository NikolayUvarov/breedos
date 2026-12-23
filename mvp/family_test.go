package main

import (
	"fmt"
	"math"
	"math/rand"
	"strings"
	"testing"
)

// halfSibPopulation is one polycross of unselected founders: F families of
// n plants under a purely polygenic trait.
func halfSibPopulation(F, n, ploidy int, seed int64) ([]organism, []float64, *genomeMap) {
	rng := rand.New(rand.NewSource(seed))
	const markers = 400
	gm := buildSyntheticGenomeMap(markers, 10, 1.0)
	gm.ploidyN = ploidy
	founders := makeInitialPopulationPloidy(max(F, 300), markers, ploidy, rng)
	initFounders(founders, gm, rng)
	effects := makeEffects(markers, markers/2, rng)
	return polycross(founders, rng.Perm(len(founders)), F, F*n, gm, 0, rng), effects, gm
}

func familyRunModel(gm *genomeMap, pop []organism, effects []float64, h2 float64) runModel {
	return newRunModel(SimRequest{Heritability: h2}, gm, pop, effects)
}

// The selection response of family and within-family selection relative to
// mass selection must follow Falconer & Mackay (1996), ch. 13. The response
// is the mean breeding value of the selected plants, both sexes being
// selected.
func TestFamilyResponseMatchesFalconer(t *testing.T) {
	t.Parallel()
	const F, n, reps = 100, 20, 24
	for _, h2 := range []float64{0.1, 0.5} {
		var mass, among, both, genomic float64
		for r := int64(0); r < reps; r++ {
			pop, effects, gm := halfSibPopulation(F, n, 2, 100+r)
			model := familyRunModel(gm, pop, effects, h2)
			g := geneticValues(pop, effects)
			mean, _ := meanVar(g)
			rng := rand.New(rand.NewSource(900 + r))
			response := func(rule string, gen int) float64 {
				req := SimRequest{SelectionPercent: 20, FamilyCount: F}
				var s float64
				parents := selectFamilyParents(pop, effects, req, strategyConfig{Rule: rule}, model, rng, gen)
				if len(parents) != F*n/5 {
					t.Fatalf("%s kept %d plants, want %d", rule, len(parents), F*n/5)
				}
				for _, i := range parents {
					s += g[i] - mean
				}
				return s / float64(len(parents)) / model.sigmaA0
			}
			mass += response(ruleFamily, 1) / reps // the first cycle is mass selection
			among += response(ruleFamily, 2) / reps
			both += response(ruleFamilyWithin, 2) / reps
			genomic += response(ruleFamilyGenomic, 2) / reps
		}
		if want := familyResponseRatio(n, h2); math.Abs(among/mass-want) > 0.07*want {
			t.Errorf("h² %.1f: family / mass response %.3f, theory %.3f", h2, among/mass, want)
		}
		// Two stages at √p each: intensities add with their own ratios.
		// i(0.2) = 1.400, i(√0.2) = 0.885.
		want := 0.885 / 1.400 * (familyResponseRatio(n, h2) + withinFamilyResponseRatio(n, h2))
		if math.Abs(both/mass-want) > 0.07*want {
			t.Errorf("h² %.1f: among-and-within / mass response %.3f, theory %.3f", h2, both/mass, want)
		}
		if genomic < 0.9*both {
			t.Errorf("h² %.1f: a prediction as accurate as the phenotype gives %.3f, phenotype within families %.3f", h2, genomic, both)
		}
	}
}

// Plants of one family share a mother: their coancestry is 1/8 above that of
// plants from different families, for diploids and autotetraploids alike.
func TestHalfSibCoancestry(t *testing.T) {
	t.Parallel()
	const F, n = 60, 10
	pop, _, _ := halfSibPopulation(F, n, 2, 5)
	T := len(pop[0].ibd) / 2
	between := func(a, b organism) float64 {
		same := 0
		for tr := 0; tr < T; tr++ {
			for s := 0; s < 2; s++ {
				for u := 0; u < 2; u++ {
					if a.ibd[s*T+tr] == b.ibd[u*T+tr] {
						same++
					}
				}
			}
		}
		return float64(same) / float64(4*T)
	}
	var within, across float64
	var nw, na int
	for k := 0; k < F; k++ {
		lo, hi := familyBounds(k, F, len(pop))
		for i := lo; i < hi; i++ {
			for j := i + 1; j < hi; j++ {
				within += between(pop[i], pop[j])
				nw++
			}
			other := (i + n) % len(pop)
			across += between(pop[i], pop[other])
			na++
		}
	}
	if d := within/float64(nw) - across/float64(na); math.Abs(d-0.125) > 0.01 {
		t.Fatalf("half-sib coancestry %.4f above unrelated plants, want 0.125", d)
	}
}

func TestPolycrossMothersAndPollen(t *testing.T) {
	const F = 7
	pop, _, gm := halfSibPopulation(20, 5, 4, 3)
	rng := rand.New(rand.NewSource(1))
	parents := rng.Perm(len(pop))[:12]
	next := polycross(pop, parents, F, 40, gm, 0, rng)
	T := len(pop[0].ibd) / 4
	from := func(child organism, first int, p organism) bool {
		for tr := 0; tr < T; tr++ {
			for s := first; s < first+2; s++ {
				lab, ok := child.ibd[s*T+tr], false
				for u := 0; u < 4; u++ {
					ok = ok || p.ibd[u*T+tr] == lab
				}
				if !ok {
					return false
				}
			}
		}
		return true
	}
	covered := 0
	for k := 0; k < F; k++ {
		lo, hi := familyBounds(k, F, len(next))
		covered += hi - lo
		for i := lo; i < hi; i++ {
			if !from(next[i], 0, pop[parents[k]]) {
				t.Fatalf("plant %d does not descend from the mother of family %d", i, k)
			}
			if from(next[i], 2, pop[parents[k]]) {
				t.Fatalf("plant %d is selfed", i)
			}
		}
	}
	if covered != len(next) {
		t.Fatalf("families cover %d of %d plants", covered, len(next))
	}
}

// Syn-2 of K unrelated parents that are not inbred has F = 1/(2K): two
// gametes of Syn-1 come from one parent with chance 1/K and then carry the
// same copy with chance 1/2 (Busbice 1969). Syn-1 is not inbred at all.
func TestSyntheticInbreedingMatchesTheory(t *testing.T) {
	t.Parallel()
	rng := rand.New(rand.NewSource(11))
	const markers, n = 300, 400
	gm := buildSyntheticGenomeMap(markers, 10, 1.0)
	pop := makeInitialPopulation(n, markers, rng)
	initFounders(pop, gm, rng)
	effects := makeEffects(markers, 100, rng)
	mc := metricContext{effects: effects, sigmaA0: 1}
	model := familyRunModel(gm, pop, effects, 0.4)
	for _, gen := range []int{1, 2} {
		req := SimRequest{SyntheticParents: 8, SyntheticGenerations: gen, SyntheticTestPlots: 4}
		sum := make([]float64, 4)
		const reps = 30
		for r := 0; r < reps; r++ {
			for j, o := range buildSynthetics(req, model, pop, effects, mc, rng) {
				sum[j] += o.Inbreeding / reps
			}
		}
		for j, k := range []int{4, 8, 16} {
			want := 0.0
			if gen == 2 {
				want = 1 / float64(2*k)
			}
			// Drift in the finite seed lot adds up to 1/(2n) per generation.
			if math.Abs(sum[j+1]-want) > 0.06*want+0.002 {
				t.Errorf("Syn-%d of %d parents: F %.4f, want %.4f", gen, k, sum[j+1], want)
			}
		}
	}
}

// Response to choosing the best K of n clones: i·h·σA with the entry-mean
// heritability, and fewer parents mean more gain and more inbreeding.
func TestSyntheticGainFollowsClonalTest(t *testing.T) {
	t.Parallel()
	rng := rand.New(rand.NewSource(21))
	const markers, n, h2, plots = 300, 400, 0.2, 4
	gm := buildSyntheticGenomeMap(markers, 10, 1.0)
	pop := makeInitialPopulation(n, markers, rng)
	initFounders(pop, gm, rng)
	effects := makeEffects(markers, 100, rng)
	model := familyRunModel(gm, pop, effects, h2)
	mc := metricContext{effects: effects, sigmaA0: model.sigmaA0, baseMean: meanGeneticValue(pop, effects)}
	req := SimRequest{SyntheticParents: 20, SyntheticGenerations: 1, SyntheticTestPlots: plots}
	var got [4]float64
	const reps = 60
	for r := 0; r < reps; r++ {
		for j, o := range buildSynthetics(req, model, pop, effects, mc, rng) {
			got[j] += o.GainSigma / reps
		}
	}
	h := math.Sqrt(h2 / (h2 + (1-h2)/plots))
	// Selection intensity for the best 10, 20 and 40 of 400.
	for j, i := range []float64{2.32, 2.05, 1.75} {
		if want := i * h; math.Abs(got[j+1]-want) > 0.08*want {
			t.Errorf("best %d of %d: gain %.3f σA, want %.3f", 10<<j, n, got[j+1], want)
		}
	}
}

func familyRequest() SimRequest {
	return SimRequest{Seed: 5, PopulationSize: 120, Markers: 200, QTLCount: 60, Generations: 5, SelectionPercent: 20, Heritability: 0.2, Replicates: 4, StrategySet: "core", FamilyCount: 12, SyntheticParents: 6}
}

func TestFamilyAndSyntheticRun(t *testing.T) {
	resp, err := runSimulation(familyRequest())
	if err != nil {
		t.Fatal(err)
	}
	for _, code := range []string{"phenotype", "hs_family", "hs_awf", "hs_awf_gs"} {
		if findByCode(resp.Strategies, code) == nil {
			t.Fatalf("strategy %s is missing", code)
		}
	}
	syn := resp.Synthetics
	if syn == nil || syn.Generations != 2 || syn.TestPlots != 4 {
		t.Fatalf("synthetic report with defaults expected, got %+v", syn)
	}
	if len(syn.Strategies) != len(resp.Strategies)-1 {
		t.Fatalf("every strategy but the drift baseline gives synthetics, got %d of %d", len(syn.Strategies), len(resp.Strategies))
	}
	for _, s := range syn.Strategies {
		if len(s.Options) != 3 || s.Options[1].Parents != 6 {
			t.Fatalf("%s: options %+v", s.Code, s.Options)
		}
		if s.Options[0].Inbreeding <= s.Options[2].Inbreeding {
			t.Errorf("%s: 3 parents must be more related than 12", s.Code)
		}
	}
	for _, n := range resp.Notes {
		if len(n) > 600 {
			t.Errorf("note of %d characters: %.80q", len(n), n)
		}
	}
	text := strings.Join(append(append([]string{}, resp.Notes...), resp.Decision.Interpretation...), "\n")
	for _, want := range []string{"Half-sib families: 12 mothers", "Family selection against mass selection", "Synthetic from 6 parents", "no dominance"} {
		if !strings.Contains(text, want) {
			t.Errorf("the report does not say %q", want)
		}
	}
}

// The new fields must not disturb anything else: the strategies of an
// ordinary run are the same with and without them.
func TestFamiliesLeaveOtherStrategiesAlone(t *testing.T) {
	t.Parallel()
	with := familyRequest()
	without := with
	without.FamilyCount, without.SyntheticParents = 0, 0
	a, err := runSimulation(with)
	if err != nil {
		t.Fatal(err)
	}
	b, err := runSimulation(without)
	if err != nil {
		t.Fatal(err)
	}
	if b.Synthetics != nil || findByCode(b.Strategies, "hs_family") != nil {
		t.Fatal("families or synthetics without being requested")
	}
	for i, r := range b.Strategies {
		if fmt.Sprint(r.Metrics) != fmt.Sprint(a.Strategies[i].Metrics) {
			t.Errorf("%s changed when families were added", r.Code)
		}
	}
}

func TestFamilyAndSyntheticValidation(t *testing.T) {
	cases := map[string]func(*SimRequest){
		"family_count must be 0": func(r *SimRequest) { r.FamilyCount = 1 },
		"fewer than 2 plants":    func(r *SimRequest) { r.FamilyCount = 61 },
		"open pollination":       func(r *SimRequest) { r.MatingSystem = matingDoubledHaploid; r.SyntheticParents = 0 },
		"open-pollinated":        func(r *SimRequest) { r.MatingSystem = matingDoubledHaploid; r.FamilyCount = 0 },
		"synthetic_parents must": func(r *SimRequest) { r.SyntheticParents = 1 },
		"exceeds the population": func(r *SimRequest) { r.SyntheticParents = 150 },
		"synthetic_generations":  func(r *SimRequest) { r.SyntheticGenerations = 7 },
		"synthetic_test_plots":   func(r *SimRequest) { r.SyntheticTestPlots = 101 },
		"single-trait": func(r *SimRequest) {
			r.GeneticCorrelations = [][]float64{{1, 0}, {0, 1}}
			r.Traits = []TraitConfig{{Name: "a", SelectionWeight: 1, Heritability: 0.3, QTLCount: 20, EffectScale: 1}, {Name: "b", SelectionWeight: 1, Heritability: 0.3, QTLCount: 20, EffectScale: 1}}
		},
	}
	for want, change := range cases {
		req := familyRequest()
		change(&req)
		if _, err := runSimulation(req); err == nil || !strings.Contains(err.Error(), want) {
			t.Errorf("want an error with %q, got %v", want, err)
		}
	}
}

// A founder table smaller than the request must not break the report.
func TestSyntheticReportOnSmallFounderTable(t *testing.T) {
	req := SimRequest{Seed: 3, Dataset: "sorghum_vir200", PopulationSize: 400, Markers: 400, QTLCount: 10, Generations: 1, SelectionPercent: 20, Heritability: 0.4, Replicates: 2, StrategySet: "core", FamilyCount: 150, SyntheticParents: 200}
	resp, err := runSimulation(req)
	if err != nil {
		t.Fatal(err)
	}
	if n := resp.Request.PopulationSize; n != 200 || resp.Synthetics.Parents != 200 {
		t.Fatalf("population %d, synthetic from %d parents", n, resp.Synthetics.Parents)
	}
	for _, line := range resp.Decision.Interpretation {
		if strings.TrimSpace(line) == "" {
			t.Fatal("empty line in the report")
		}
	}
}

func TestSyntheticSizes(t *testing.T) {
	for _, c := range []struct {
		k, n int
		want string
	}{{8, 400, "[4 8 16]"}, {2, 400, "[2 4]"}, {3, 400, "[2 3 6]"}, {40, 60, "[20 40 60]"}, {60, 60, "[30 60]"}} {
		if got := fmt.Sprint(syntheticSizes(c.k, c.n)); got != c.want {
			t.Errorf("K %d of %d plants: %s, want %s", c.k, c.n, got, c.want)
		}
	}
}

func TestFamilyRunOnTetraploids(t *testing.T) {
	req := familyRequest()
	req.Ploidy, req.Replicates, req.Generations = 4, 2, 3
	resp, err := runSimulation(req)
	if err != nil {
		t.Fatal(err)
	}
	if g := findByCode(resp.Strategies, "hs_awf").Final.GeneticGainSigma; g <= 0 {
		t.Errorf("no response to family selection in a tetraploid: %.2f σA", g)
	}
}

// coancestryTrackerByTracker is the code used until v0.8.22, kept as the
// reference for the blocked version.
func coancestryTrackerByTracker(pop []organism, betweenOnly bool) float64 {
	if len(pop) == 0 || len(pop[0].ibd) == 0 {
		return 0
	}
	ploidy := ploidyOf(pop)
	T := len(pop[0].ibd) / ploidy
	copies := ploidy * len(pop)
	counts := make([]int32, copies)
	touched := make([]uint16, 0, copies)
	var sum float64
	for t := 0; t < T; t++ {
		for i := range pop {
			for s := 0; s < ploidy; s++ {
				lab := pop[i].ibd[s*T+t]
				if int(lab) >= len(counts) {
					grown := make([]int32, int(lab)+1)
					copy(grown, counts)
					counts = grown
				}
				if counts[lab] == 0 {
					touched = append(touched, lab)
				}
				counts[lab]++
			}
		}
		var pairs float64
		for _, lab := range touched {
			c := float64(counts[lab])
			pairs += c * (c - 1)
			counts[lab] = 0
		}
		touched = touched[:0]
		if betweenOnly {
			var within float64
			for i := range pop {
				for s := 0; s < ploidy; s++ {
					for u := 0; u < ploidy; u++ {
						if s != u && pop[i].ibd[s*T+t] == pop[i].ibd[u*T+t] {
							within++
						}
					}
				}
			}
			sum += (pairs - within) / (float64(copies)*float64(copies-1) - float64(len(pop)*ploidy*(ploidy-1)))
			continue
		}
		sum += pairs / (float64(copies) * float64(copies-1))
	}
	return sum / float64(T)
}

func TestBlockedCoancestryEqualsReference(t *testing.T) {
	rng := rand.New(rand.NewSource(4))
	for _, c := range []struct{ n, T, ploidy, labels int }{{30, 40, 2, 60}, {30, 40, 4, 9}, {7, 3, 2, 65535}, {500, 90, 2, 3000}, {2, 1, 4, 2}} {
		pop := make([]organism, c.n)
		for i := range pop {
			pop[i].ibd = make([]uint16, c.ploidy*c.T)
			for j := range pop[i].ibd {
				pop[i].ibd[j] = uint16(rng.Intn(c.labels))
			}
			if c.ploidy > 2 {
				pop[i].strands = make([][]uint64, c.ploidy)
			}
		}
		for _, betweenOnly := range []bool{false, true} {
			if got, want := ibdCoancestryPairs(pop, betweenOnly), coancestryTrackerByTracker(pop, betweenOnly); got != want {
				t.Errorf("%+v betweenOnly=%v: %v, want %v", c, betweenOnly, got, want)
			}
		}
	}
}

func BenchmarkCoancestry(b *testing.B) {
	pop, _, _ := halfSibPopulation(40, 10, 2, 1)
	for name, f := range map[string]func([]organism, bool) float64{"blocked": ibdCoancestryPairs, "reference": coancestryTrackerByTracker} {
		b.Run(name, func(b *testing.B) {
			for i := 0; i < b.N; i++ {
				f(pop, false)
			}
		})
	}
}
