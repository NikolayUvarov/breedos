package main

import (
	"math"
	"math/rand"
	"reflect"
	"sort"
	"testing"
)

// v0.8.22 — the piecewise gamete code against the marker-by-marker code it
// replaced (kept here as the reference).

// transmitPerMarker writes one recombinant gamete from parent into strand s of child.
// Crossovers per chromosome ~ Poisson(length in Morgans), positions uniform.
func (gm *genomeMap) transmitPerMarker(parent, child *organism, s int, mutationRate float64, rng *rand.Rand, xo []float64) {
	T := len(gm.trackers)
	for c := 0; c+1 < len(gm.chromStart); c++ {
		strand := rng.Intn(2)
		strand0 := strand
		k := poisson(gm.lengthM[c], rng)
		xo = xo[:0]
		for j := 0; j < k; j++ {
			xo = append(xo, rng.Float64()*gm.lengthM[c])
		}
		sort.Float64s(xo)
		next := 0
		for j, l := range gm.linked {
			if l.chrom != c {
				continue
			}
			m := gm.linkedIndex(j)
			a := parent.allele(m, strand0^(sort.SearchFloat64s(xo, l.posM)&1))
			child.geno[m] += a
			if s == 1 && a == 1 {
				child.setPhaseBit(m)
			}
		}
		for m := gm.chromStart[c]; m < gm.chromStart[c+1]; m++ {
			for next < len(xo) && xo[next] < gm.posM[m] {
				strand ^= 1
				next++
			}
			a := parent.allele(m, strand)
			if mutationRate > 0 && !gm.layout.isIndicator(m) && rng.Float64() < mutationRate {
				a = 1 - a
			}
			child.geno[m] += a
			if s == 1 && a == 1 {
				child.setPhaseBit(m)
			}
			if slot := gm.trackerOf[m]; slot >= 0 && len(parent.ibd) == 2*T {
				child.ibd[s*T+int(slot)] = parent.ibd[strand*T+int(slot)]
			}
		}
	}
}

// transmitPolyploidPerMarker writes one diploid gamete of an autotetraploid parent
// into homologues first and first+1 of child. Per chromosome the four
// homologues pair at random into two bivalents (random chromosome
// segregation); within each bivalent crossovers fall as in a diploid
// meiosis and the gamete takes one recombinant chromatid from each. Double
// reduction (both sister chromatids of one homologue in a gamete) is not
// modelled.
func (gm *genomeMap) transmitPolyploidPerMarker(parent, child *organism, first int, mutationRate float64, rng *rand.Rand, xo []float64) {
	ploidy := len(parent.strands)
	T := len(gm.trackers)
	for c := 0; c+1 < len(gm.chromStart); c++ {
		perm := rng.Perm(ploidy)
		for b := 0; b < 2; b++ {
			pair := [2]int{perm[2*b], perm[2*b+1]}
			side := rng.Intn(2)
			side0 := side
			k := poisson(gm.lengthM[c], rng)
			xo = xo[:0]
			for j := 0; j < k; j++ {
				xo = append(xo, rng.Float64()*gm.lengthM[c])
			}
			sort.Float64s(xo)
			next := 0
			target := first + b
			for j, l := range gm.linked {
				if l.chrom != c {
					continue
				}
				m := gm.linkedIndex(j)
				child.setAllele(m, target, parent.allele(m, pair[side0^(sort.SearchFloat64s(xo, l.posM)&1)]))
			}
			for m := gm.chromStart[c]; m < gm.chromStart[c+1]; m++ {
				for next < len(xo) && xo[next] < gm.posM[m] {
					side ^= 1
					next++
				}
				h := pair[side]
				a := parent.allele(m, h)
				if mutationRate > 0 && !gm.layout.isIndicator(m) && rng.Float64() < mutationRate {
					a = 1 - a
				}
				child.setAllele(m, target, a)
				if slot := gm.trackerOf[m]; slot >= 0 && len(parent.ibd) == ploidy*T {
					child.ibd[target*T+int(slot)] = parent.ibd[h*T+int(slot)]
				}
			}
		}
	}
}

// gameteCases are genomes that exercise every branch of recombine.
func gameteCases(t *testing.T, rng *rand.Rand) map[string]struct {
	gm  *genomeMap
	pop []organism
} {
	t.Helper()
	out := map[string]struct {
		gm  *genomeMap
		pop []organism
	}{}
	add := func(name string, gm *genomeMap, pop []organism) {
		initFounders(pop, gm, rng)
		// Two rounds of mating give every parent mixed strands and labels.
		parents := make([]int, len(pop))
		for i := range parents {
			parents[i] = i
		}
		for g := 0; g < 2; g++ {
			pop = makeNextGeneration(pop, parents, gm, 0.01, rng, "random")
		}
		out[name] = struct {
			gm  *genomeMap
			pop []organism
		}{gm, pop}
	}
	add("diploid, 10 chromosomes", buildSyntheticGenomeMap(937, 10, 1.0), makeInitialPopulation(12, 937, rng))
	add("long chromosomes, few markers", buildSyntheticGenomeMap(70, 3, 4.5), makeInitialPopulation(12, 70, rng))
	add("one marker per chromosome", buildSyntheticGenomeMap(5, 5, 1.0), makeInitialPopulation(12, 5, rng))

	sites := make([]markerSite, 200)
	for m := range sites {
		sites[m] = markerSite{chrom: string(rune('A' + m/70)), pos: int64(m / 3 * 1000)} // ties in position
	}
	add("positions with ties", buildGenomeMapFromSites(sites, 1.5), makeInitialPopulation(12, 200, rng))

	linked := buildSyntheticGenomeMap(300, 4, 1.0)
	pop := makeInitialPopulation(12, 300, rng)
	initFounders(pop, linked, rng)
	markers := []int{10, 80, 299}
	genes := linked.addLinkedLoci(markers, []string{"a", "b", "c"}, 5)
	extendLinked(pop, markers, genes, linked.markers)
	add("linked genes", linked, pop)

	tetra := buildSyntheticGenomeMap(333, 6, 1.2)
	tetra.ploidyN = 4
	pop = make([]organism, 12)
	for i := range pop {
		pop[i].geno = make([]uint8, 333)
		for m := range pop[i].geno {
			pop[i].geno[m] = uint8(rng.Intn(5))
		}
	}
	add("autotetraploid", tetra, pop)
	return out
}

// Without mutation both versions draw the same random numbers, so every
// gamete must be identical: dosage, strands and founder labels.
func TestPiecewiseGametesEqualMarkerByMarker(t *testing.T) {
	for name, c := range gameteCases(t, rand.New(rand.NewSource(21))) {
		a, b := rand.New(rand.NewSource(5)), rand.New(rand.NewSource(5))
		for i := 0; i < 300; i++ {
			p, q := &c.pop[i%len(c.pop)], &c.pop[(i*7+3)%len(c.pop)]
			got, want := c.gm.newOrganism(), c.gm.newOrganism()
			if c.gm.ploidy() > 2 {
				c.gm.transmitPolyploid(p, &got, 0, 0, a, nil)
				c.gm.transmitPolyploid(q, &got, 2, 0, a, nil)
				c.gm.transmitPolyploidPerMarker(p, &want, 0, 0, b, nil)
				c.gm.transmitPolyploidPerMarker(q, &want, 2, 0, b, nil)
			} else {
				c.gm.transmit(p, &got, 0, 0, a, nil)
				c.gm.transmit(q, &got, 1, 0, a, nil)
				c.gm.transmitPerMarker(p, &want, 0, 0, b, nil)
				c.gm.transmitPerMarker(q, &want, 1, 0, b, nil)
			}
			if !reflect.DeepEqual(got, want) {
				t.Fatalf("%s: gamete pair %d differs from the marker-by-marker reference", name, i)
			}
		}
	}
}

// Mutations are independent with the given rate at every marker, on every
// strand, and leave dosage and strands consistent.
func TestMutationsFollowTheRate(t *testing.T) {
	const markers, gametes, rate = 400, 20000, 0.004
	for _, ploidy := range []int{2, 4} {
		gm := buildSyntheticGenomeMap(markers, 4, 1.0)
		if ploidy > 2 {
			gm.ploidyN = ploidy
		}
		rng := rand.New(rand.NewSource(int64(30 + ploidy)))
		perMarker := make([]float64, markers)
		var sum, sumSq float64
		for g := 0; g < gametes; g++ {
			s := g % ploidy
			child := gm.newOrganism()
			if g%2 == 1 { // half of the gametes mutate from allele 1 to 0
				for m := 0; m < markers; m++ {
					child.setAllele(m, s, 1)
				}
			}
			gm.mutate(&child, s, rate, rng)
			var n float64
			for m := 0; m < markers; m++ {
				a := child.geno[m]
				if a > 1 || (s > 0 || ploidy > 2) && child.allele(m, s) != a {
					t.Fatalf("ploidy %d strand %d: dosage %d, strand allele %d", ploidy, s, a, child.allele(m, s))
				}
				if int(a) != g%2 {
					n++
					perMarker[m]++
				}
			}
			sum += n
			sumSq += n * n
		}
		mean := sum / gametes
		variance := sumSq/gametes - mean*mean
		wantMean, wantVar := markers*rate, markers*rate*(1-rate)
		if math.Abs(mean-wantMean) > 4*math.Sqrt(wantVar/gametes) {
			t.Fatalf("ploidy %d: %.4f mutations per gamete, want %.4f", ploidy, mean, wantMean)
		}
		if math.Abs(variance-wantVar)/wantVar > 0.06 {
			t.Fatalf("ploidy %d: variance %.4f, want %.4f (binomial)", ploidy, variance, wantVar)
		}
		// Uniform over markers: chi-square with 399 degrees of freedom.
		var chi float64
		expected := sum / markers
		for _, n := range perMarker {
			chi += (n - expected) * (n - expected) / expected
		}
		if chi < 300 || chi > 515 { // about ±4 standard deviations
			t.Fatalf("ploidy %d: mutations are not uniform over markers, chi-square %.0f", ploidy, chi)
		}
	}
}

func TestMutationEdgeRates(t *testing.T) {
	gm := buildSyntheticGenomeMap(130, 2, 1.0)
	rng := rand.New(rand.NewSource(1))
	for _, c := range []struct {
		rate float64
		want int
	}{{0, 0}, {1, 130}} {
		child := gm.newOrganism()
		gm.mutate(&child, 0, c.rate, rng)
		n := 0
		for _, g := range child.geno {
			n += int(g)
		}
		if n != c.want {
			t.Fatalf("rate %v: %d mutations, want %d", c.rate, n, c.want)
		}
	}
	// Indicators of a multi-allelic locus never mutate.
	layout := &locusLayout{names: []string{"L1", "S"}, start: []int{0, 3}, alleles: [][]string{{"100", "102", "104"}, {"x"}}, locusOf: []int{0, 0, 0, 1}}
	ssr := buildLocusGenomeMap(layout, 1, 1.0)
	child := ssr.newOrganism()
	ssr.mutate(&child, 0, 1, rng)
	if !reflect.DeepEqual(child.geno, []uint8{0, 0, 0, 1}) {
		t.Fatalf("only the single-allele locus may mutate, got %v", child.geno)
	}
}

func BenchmarkGamete(b *testing.B) {
	rng := rand.New(rand.NewSource(1))
	gm := buildSyntheticGenomeMap(900, 10, 1.0)
	pop := makeInitialPopulation(2, 900, rng)
	initFounders(pop, gm, rng)
	xo := make([]float64, 0, 16)
	for i := 0; i < b.N; i++ {
		child := gm.newOrganism()
		gm.transmit(&pop[0], &child, 0, 0.0005, rng, xo)
		gm.transmit(&pop[1], &child, 1, 0.0005, rng, xo)
	}
}
