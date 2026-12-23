package main

// v0.8.21, Issue 50. How sure is the recommendation?
//
// A report names one strategy, but the ranking rests on a few Monte Carlo
// replicates. Two things are added: the share of bootstrap resamples in which
// the recommended strategy still comes first, and a 95 % interval for every
// breach probability (0 events in 3 replicates is not "no risk").
//
// The bootstrap reuses aggregateReplicates and annotateDecisionScores, so a
// resample is scored by the same code as the report. All replicates of a run
// share one founder population and one trait architecture: the result covers
// the chance inside the run, not other founders, seeds or traits.

import (
	"fmt"
	"math"
	"math/rand"
	"sort"
)

const (
	confidenceResamples     = 500
	confidenceSeedOffset    = 5050505
	confidenceMinReplicates = 5    // below this the spread itself is unknown
	confidenceClearShare    = 0.95 // the leader comes first this often
	confidencePairShare     = 0.90 // the leader and one rival share the rest
	confidenceUsualRuns     = 10
	confidenceEqualRuns     = 20 // fewer never prove two strategies equal
	maxReplicates           = 100
	z95OneSided             = 1.645
	z95TwoSided             = 1.96
)

const (
	verdictClear      = "clear"
	verdictClose      = "close"
	verdictUnresolved = "unresolved"
)

// RecommendationConfidence says how often the recommended strategy stays
// first when the replicates of the run are resampled.
type RecommendationConfidence struct {
	Verdict       string          `json:"verdict"` // clear, close, unresolved
	FirstShare    float64         `json:"first_share"`
	RunnerUpCode  string          `json:"runner_up_code,omitempty"`
	RunnerUpName  string          `json:"runner_up_name,omitempty"`
	RunnerUpShare float64         `json:"runner_up_share"`
	Shares        []StrategyShare `json:"shares"`
	Resamples     int             `json:"resamples"`
	Replicates    int             `json:"replicates"`
	// Replicates that would probably separate the first two; 0 = the verdict
	// is already clear or no allowed number would do it.
	SuggestedReplicates int `json:"suggested_replicates,omitempty"`
	// With constraints: how often the best feasible strategy stays the best
	// feasible one.
	FeasibleShare float64 `json:"feasible_share,omitempty"`
	// The score is scaled over the strategies in the run. These are the ones
	// whose removal would put another strategy first.
	DependsOn []string `json:"depends_on,omitempty"`
	Statement string   `json:"statement"`
	Scope     string   `json:"scope"`
}

// StrategyShare is the share of resamples in which a strategy comes first.
type StrategyShare struct {
	Code  string  `json:"code"`
	Name  string  `json:"name"`
	Share float64 `json:"share"`
}

// leader returns the strategy that annotateDecisionScores ranked first, or
// the best-ranked feasible one.
func leader(results []StrategyResult, feasibleOnly bool) int {
	best := -1
	for i := range results {
		if feasibleOnly && (!results[i].Final.Feasible || isBaselineStrategy(results[i].Code)) {
			continue
		}
		if best < 0 || results[i].Final.DecisionRank < results[best].Final.DecisionRank {
			best = i
		}
	}
	return best
}

// recommendationConfidence resamples the replicates of every strategy.
// Replicates of different strategies use independent random streams, so each
// strategy is resampled on its own. A resample draws R−1 of R replicates:
// drawing R understates the variance of the mean by (R−1)/R, which matters at
// R = 3-10.
func recommendationConfidence(req SimRequest, strategies []strategyConfig, reps [][]StrategyResult, results []StrategyResult, baseDiversity float64) *RecommendationConfidence {
	first := leader(results, false)
	if first < 0 || len(reps) != len(results) || len(reps[first]) == 0 {
		return nil
	}
	R := len(reps[first])
	c := &RecommendationConfidence{Replicates: R, Scope: confidenceScope(req)}
	candidates := 0
	for i := range results {
		if !isBaselineStrategy(results[i].Code) {
			candidates++
		}
	}
	if R < 2 || candidates < 2 {
		c.Verdict = verdictUnresolved
		if R < 2 {
			if n := affordableReplicates(req, len(strategies), confidenceUsualRuns); n > R {
				c.SuggestedReplicates = n
			}
		}
		c.Statement = confidenceStatement(c, results[first].Name, candidates, false)
		return c
	}
	finals := make([][]StrategyResult, len(reps))
	for i := range reps {
		finals[i] = make([]StrategyResult, len(reps[i]))
		for r, rep := range reps[i] {
			rep.Metrics = rep.Metrics[len(rep.Metrics)-1:]
			rep.PerTraitMetrics, rep.SelectionIndex = nil, nil
			finals[i][r] = rep
		}
	}
	feasible := -1
	if len(constraintsAppliedList(req)) > 0 {
		feasible = leader(results, true)
	}
	rng := rand.New(rand.NewSource(req.Seed + confidenceSeedOffset))
	wins := make([]int, len(results))
	scores := make([][]float64, len(results))
	feasibleWins := 0
	drawn := make([]StrategyResult, R-1)
	sample := make([]StrategyResult, len(results))
	for b := 0; b < confidenceResamples; b++ {
		for i, cfg := range strategies {
			for k := range drawn {
				drawn[k] = finals[i][rng.Intn(R)]
			}
			sample[i] = aggregateReplicates(req, cfg, drawn, baseDiversity)
		}
		annotateDecisionScores(sample)
		wins[leader(sample, false)]++
		for i := range sample {
			scores[i] = append(scores[i], sample[i].Final.RiskAdjustedScore)
		}
		if feasible >= 0 {
			annotateFeasibility(req, sample, baseDiversity)
			if leader(sample, true) == feasible {
				feasibleWins++
			}
		}
	}
	c.Resamples = confidenceResamples
	for i := range results {
		if wins[i] > 0 || i == first {
			c.Shares = append(c.Shares, StrategyShare{results[i].Code, results[i].Name, round4(float64(wins[i]) / confidenceResamples)})
		}
	}
	sort.SliceStable(c.Shares, func(i, j int) bool { return c.Shares[i].Share > c.Shares[j].Share })
	c.FirstShare = round4(float64(wins[first]) / confidenceResamples)
	if feasible >= 0 {
		c.FeasibleShare = round4(float64(feasibleWins) / confidenceResamples)
	}
	rival := runnerUp(results, wins, first)
	c.RunnerUpCode, c.RunnerUpName = results[rival].Code, results[rival].Name
	c.RunnerUpShare = round4(float64(wins[rival]) / confidenceResamples)
	switch {
	case R >= confidenceMinReplicates && c.FirstShare >= confidenceClearShare:
		c.Verdict = verdictClear
	case R >= confidenceMinReplicates && c.FirstShare+c.RunnerUpShare >= confidencePairShare:
		c.Verdict = verdictClose
	default:
		c.Verdict = verdictUnresolved
	}
	separable := false
	if c.Verdict != verdictClear {
		need := replicatesToSeparate(scores[first], scores[rival], results[first].Final.RiskAdjustedScore-results[rival].Final.RiskAdjustedScore, R)
		separable = need > 0
		if !separable && R < confidenceEqualRuns {
			// Too early to call them equal: ask for half the standard error.
			need = max(confidenceUsualRuns, 5*((4*R+4)/5))
		}
		if fits := affordableReplicates(req, len(strategies), need); fits < need {
			// The work limit does not allow enough replicates to settle it. With
			// few replicates so far, running as many as fit is still worth it
			// if that adds a half; otherwise the two count as equal.
			need, separable = 5*(fits/5), false
			if R >= confidenceEqualRuns || 2*need < 3*R {
				need = 0
			}
		}
		if need > R {
			c.SuggestedReplicates = need
		}
	}
	c.DependsOn = strategiesThatDecide(results, first)
	c.Statement = confidenceStatement(c, results[first].Name, candidates, separable)
	return c
}

// runnerUp is the strategy that most often replaces the leader; without one,
// the next in rank.
func runnerUp(results []StrategyResult, wins []int, first int) int {
	rival := -1
	for i := range results {
		if i == first || isBaselineStrategy(results[i].Code) {
			continue
		}
		if rival < 0 || wins[i] > wins[rival] || (wins[i] == wins[rival] && results[i].Final.DecisionRank < results[rival].Final.DecisionRank) {
			rival = i
		}
	}
	return rival
}

// replicatesToSeparate estimates how many replicates put the observed score
// difference 1.645 standard errors above zero (one-sided 95 %), rounded up to
// a multiple of 5. 0 means more than maxReplicates.
func replicatesToSeparate(a, b []float64, diff float64, R int) int {
	d := make([]float64, len(a))
	for i := range a {
		d[i] = a[i] - b[i]
	}
	need := float64(confidenceUsualRuns)
	if se := stddev(d); se > 0 {
		if diff <= 0 {
			return 0
		}
		need = math.Max(need, float64(R)*math.Pow(z95OneSided*se/diff, 2))
	}
	need = 5 * math.Ceil(math.Max(need, float64(R)+1)/5)
	if need > maxReplicates {
		return 0
	}
	return int(need)
}

// affordableReplicates lowers n to what the work budget allows.
func affordableReplicates(req SimRequest, strategyCount, n int) int {
	req.Replicates = 1
	if per := simulationBudget(req, strategyCount); per > 0 {
		n = min(n, int(simulationBudgetCap/per))
	}
	return n
}

// strategiesThatDecide repeats the ranking without each other strategy.
func strategiesThatDecide(results []StrategyResult, first int) []string {
	var out []string
	for skip := range results {
		if skip == first {
			continue
		}
		rest := make([]StrategyResult, 0, len(results)-1)
		for i := range results {
			if i != skip {
				rest = append(rest, results[i])
			}
		}
		annotateDecisionScores(rest)
		if rest[leader(rest, false)].Code != results[first].Code {
			out = append(out, results[skip].Name)
		}
	}
	return out
}

func confidenceScope(req SimRequest) string {
	s := "This covers chance inside the run only: all replicates start from the same founders and the same marker effects."
	if req.Upload == "" {
		s += " Another seed draws a different trait and can change the answer."
	}
	return s
}

func confidenceStatement(c *RecommendationConfidence, name string, candidates int, separable bool) string {
	pct := func(x float64) string { return fmt.Sprintf("%.0f%%", 100*x) }
	if candidates < 2 {
		return fmt.Sprintf("Only one selecting strategy was run, so %s has nothing to be compared with.", name)
	}
	if c.Replicates < 2 {
		return "Not resolved: one replicate shows no spread, so the order of the strategies may be chance." + moreReplicates(c, separable)
	}
	counts := fmt.Sprintf("%s comes first in %s of %d resamples of the %d replicates, %s in %s", name, pct(c.FirstShare), c.Resamples, c.Replicates, c.RunnerUpName, pct(c.RunnerUpShare))
	var s string
	switch c.Verdict {
	case verdictClear:
		s = "Clear lead: " + counts + "."
	case verdictClose:
		s = "Close call: " + counts + "." + moreReplicates(c, separable)
	default:
		reason := "several strategies share the lead"
		if c.Replicates < confidenceMinReplicates {
			reason = fmt.Sprintf("%d replicates are too few to know the spread", c.Replicates)
		}
		s = "Not resolved: " + reason + ". " + counts + "." + moreReplicates(c, separable)
	}
	return s
}

func moreReplicates(c *RecommendationConfidence, separable bool) string {
	switch {
	case c.SuggestedReplicates > 0 && separable:
		return fmt.Sprintf(" About %d replicates should separate them.", c.SuggestedReplicates)
	case c.SuggestedReplicates > 0:
		return fmt.Sprintf(" Run %d replicates before choosing.", c.SuggestedReplicates)
	case c.Replicates < confidenceEqualRuns:
		return " This run is at the work limit: use fewer markers, plants or generations to afford more replicates."
	}
	return " More replicates are unlikely to separate them: treat them as equal on this score and choose by gain, diversity or cost."
}

func joinOr(names []string) string {
	if len(names) == 1 {
		return names[0]
	}
	s := names[0]
	for _, n := range names[1 : len(names)-1] {
		s += ", " + n
	}
	return s + " or " + names[len(names)-1]
}

// wilson95 is the 95 % Wilson score interval for k events in n replicates.
func wilson95(k, n int) [2]float64 {
	if n <= 0 {
		return [2]float64{0, 1}
	}
	z2 := z95TwoSided * z95TwoSided
	N, p := float64(n), float64(k)/float64(n)
	mid := (p + z2/(2*N)) / (1 + z2/N)
	half := z95TwoSided / (1 + z2/N) * math.Sqrt(p*(1-p)/N+z2/(4*N*N))
	return [2]float64{round4(math.Max(0, mid-half)), round4(math.Min(1, mid+half))}
}
