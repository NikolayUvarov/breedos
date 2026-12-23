package main

import (
	"math"
	"reflect"
	"strings"
	"testing"
)

func confidenceRun(t *testing.T, seed int64, set string, replicates int, extra func(*SimRequest)) SimResponse {
	t.Helper()
	req := SimRequest{Seed: seed, PopulationSize: 100, Markers: 300, QTLCount: 40, Generations: 12, SelectionPercent: 20, Heritability: 0.4, StrategySet: set, Replicates: replicates}
	if extra != nil {
		extra(&req)
	}
	resp, err := runSimulationWithCallbacks(req, nil, nil)
	if err != nil {
		t.Fatal(err)
	}
	if resp.Decision.Confidence == nil {
		t.Fatal("the report has no confidence block")
	}
	return resp
}

// fakeStrategy gives a strategy whose replicates end with the listed gains
// and share every other result.
func fakeStrategy(code string, gains ...float64) (strategyConfig, []StrategyResult) {
	reps := make([]StrategyResult, len(gains))
	for i, g := range gains {
		p := MetricPoint{Generation: 10, GeneticGain: g, Diversity: 0.2, Inbreeding: 0.1}
		reps[i] = StrategyResult{Code: code, Name: code, Metrics: []MetricPoint{p}, Final: FinalStats{GeneticGain: g, Diversity: 0.2, Inbreeding: 0.1}}
	}
	return strategyConfig{Code: code, Name: code}, reps
}

func fakeConfidence(req SimRequest, sets ...[]float64) *RecommendationConfidence {
	var strategies []strategyConfig
	var reps [][]StrategyResult
	for i, gains := range sets {
		cfg, r := fakeStrategy(string(rune('a'+i)), gains...)
		strategies, reps = append(strategies, cfg), append(reps, r)
	}
	results := make([]StrategyResult, len(strategies))
	for i := range strategies {
		results[i] = aggregateReplicates(req, strategies[i], reps[i], 0.3)
	}
	annotateDecisionScores(results)
	return recommendationConfidence(req, strategies, reps, results, 0.3)
}

func fakeRequest() SimRequest {
	req := SimRequest{Seed: 3}
	normalizeRequest(&req)
	return req
}

func TestConfidenceIsReproducible(t *testing.T) {
	// Eight workers finish in a different order on every run.
	many := func(r *SimRequest) { r.WorkerCount = 8 }
	a := confidenceRun(t, 5, "advanced", 6, many).Decision.Confidence
	b := confidenceRun(t, 5, "advanced", 6, func(r *SimRequest) { r.WorkerCount = 1 }).Decision.Confidence
	if !reflect.DeepEqual(a, b) {
		t.Fatalf("same seed, different confidence:\n%+v\n%+v", a, b)
	}
}

func TestConfidenceVerdicts(t *testing.T) {
	req := fakeRequest()
	apart := fakeConfidence(req, []float64{2, 2.1, 1.9, 2, 2.1, 1.9}, []float64{1, 1.1, 0.9, 1, 1.1, 0.9})
	if apart.Verdict != verdictClear || apart.FirstShare != 1 || apart.SuggestedReplicates != 0 {
		t.Fatalf("separated strategies must be a clear lead: %+v", apart)
	}
	// The same distance, but only three replicates: the spread is unknown.
	few := fakeConfidence(req, []float64{2, 2.1, 1.9}, []float64{1, 1.1, 0.9})
	if few.Verdict != verdictUnresolved || few.SuggestedReplicates != confidenceUsualRuns {
		t.Fatalf("three replicates never settle the lead: %+v", few)
	}
	noisy := fakeConfidence(req, []float64{1, 3, 0.5, 2.8, 1.2, 2.6}, []float64{2.5, 0.9, 2.9, 0.7, 2.2, 1.5})
	if noisy.Verdict != verdictClose || noisy.RunnerUpCode == "" || noisy.SuggestedReplicates <= 6 {
		t.Fatalf("overlapping strategies must be a close call with a next step: %+v", noisy)
	}
	one := fakeConfidence(req, []float64{2}, []float64{1})
	if one.Verdict != verdictUnresolved || one.Resamples != 0 || one.SuggestedReplicates != confidenceUsualRuns {
		t.Fatalf("one replicate has no spread to resample: %+v", one)
	}
}

func TestEqualStrategiesAreCalledEqualOnlyWithEnoughReplicates(t *testing.T) {
	req := fakeRequest()
	var a, b []float64
	for i := 0; i < 30; i++ {
		x := float64(i%6) / 5
		a, b = append(a, 1+x), append(b, 2.001-x)
	}
	many := fakeConfidence(req, b, a)
	if many.Verdict == verdictClear || !strings.Contains(many.Statement, "treat them as equal") {
		t.Fatalf("30 replicates of equal strategies: %+v", many)
	}
	if few := fakeConfidence(req, b[:6], a[:6]); strings.Contains(few.Statement, "treat them as equal") || few.SuggestedReplicates == 0 {
		t.Fatalf("6 replicates cannot show equality: %+v", few)
	}
}

// The verdict must not overstate: three replicates are never "clear", and at
// twenty the lead is either clear or the report names the rival.
func TestConfidenceOnRealRuns(t *testing.T) {
	for seed := int64(1); seed <= 4; seed++ {
		if c := confidenceRun(t, seed, "advanced", 3, nil).Decision.Confidence; c.Verdict != verdictUnresolved {
			t.Errorf("seed %d, 3 replicates: %+v", seed, c)
		}
		resp := confidenceRun(t, seed, "advanced", 20, nil)
		c := resp.Decision.Confidence
		if c.Verdict != verdictClear && (c.Verdict != verdictClose || c.RunnerUpName == "" || !strings.Contains(c.Statement, c.RunnerUpName)) {
			t.Errorf("seed %d, 20 replicates: %+v", seed, c)
		}
		total := 0.0
		for _, s := range c.Shares {
			total += s.Share
		}
		if math.Abs(total-1) > 1e-6 {
			t.Errorf("shares add up to %v", total)
		}
		if !strings.Contains(resp.Decision.SummaryText, c.Statement) {
			t.Error("the summary text does not carry the statement")
		}
	}
}

func TestConfidenceFollowsConstraints(t *testing.T) {
	resp := confidenceRun(t, 2, "advanced", 8, func(r *SimRequest) { r.MaxInbreeding = 0.12 })
	d := resp.Decision
	if d.BestFeasibleCode == "" {
		t.Skip("no feasible strategy in this run")
	}
	if d.Confidence.FeasibleShare <= 0 || !strings.Contains(strings.Join(d.Interpretation, " "), "stays the best feasible one") {
		t.Fatalf("feasible share missing: %+v", d.Confidence)
	}
}

func TestWilsonInterval(t *testing.T) {
	for _, c := range []struct {
		k, n   int
		lo, hi float64
	}{{0, 3, 0, 0.5615}, {0, 20, 0, 0.1611}, {10, 20, 0.2993, 0.7007}, {5, 5, 0.5655, 1}, {0, 0, 0, 1}} {
		got := wilson95(c.k, c.n)
		if math.Abs(got[0]-c.lo) > 2e-4 || math.Abs(got[1]-c.hi) > 2e-4 {
			t.Errorf("wilson95(%d, %d) = %v, want %v-%v", c.k, c.n, got, c.lo, c.hi)
		}
	}
	f := confidenceRun(t, 1, "core", 3, nil).Strategies[0].Final
	if f.InbreedingBreachCI[1]-f.InbreedingBreachCI[0] < 0.4 {
		t.Errorf("three replicates give a wide interval, got %v", f.InbreedingBreachCI)
	}
}

func TestReplicateSpreadUsesSampleDivisor(t *testing.T) {
	if got := replicateSpread([]float64{1, 2, 3}); math.Abs(got-1) > 1e-12 {
		t.Fatalf("spread of 1, 2, 3 = %v, want 1", got)
	}
	if replicateSpread([]float64{4}) != 0 {
		t.Fatal("one replicate has no spread")
	}
}

func TestDefaultReplicatesFitTheBudget(t *testing.T) {
	small := SimRequest{}
	normalizeRequest(&small)
	if small.Replicates != confidenceUsualRuns {
		t.Fatalf("default replicates = %d", small.Replicates)
	}
	big := SimRequest{PopulationSize: 2500, Markers: 800, Generations: 35}
	normalizeRequest(&big)
	if err := validateRequest(big, len(buildStrategyConfigs(big))); err != nil || big.Replicates < 3 || big.Replicates >= confidenceUsualRuns {
		t.Fatalf("default for a large run = %d, %v", big.Replicates, err)
	}
}

func TestSweepMarksUnsettledSwitches(t *testing.T) {
	req := SensitivityRequest{Axis: "heritability", Values: []float64{0.2, 0.4}, Base: SimRequest{Heritability: 0.4, Replicates: 3}}
	settled := []SensitivityScenario{{AxisValue: 0.2, BestFeasibleCode: "ocs", LeadResolved: true}, {AxisValue: 0.4, BestFeasibleCode: "balanced", LeadResolved: true}}
	if notes := strings.Join(assembleSensitivityResult(req, settled).Summary.Notes, " "); strings.Contains(notes, "may be chance") {
		t.Fatalf("settled switch reported as chance: %s", notes)
	}
	settled[0].LeadResolved = false
	if notes := strings.Join(assembleSensitivityResult(req, settled).Summary.Notes, " "); !strings.Contains(notes, "1 of the 1 changes may be chance") {
		t.Fatalf("unsettled switch not reported: %s", notes)
	}
}
