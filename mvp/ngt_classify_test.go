package main

import (
	"reflect"
	"strings"
	"testing"
)

// Helper: minimal EditCandidate slice of given length.
func nEdits(n int) []EditCandidate {
	out := make([]EditCandidate, n)
	for i := range out {
		out[i] = EditCandidate{Rank: i + 1, Locus: i, Effect: 1.0}
	}
	return out
}

func TestClassifyEditSet_NoEdits(t *testing.T) {
	got := ClassifyEditSet(nil, NGTContext{TargetTraitClass: "productivity", DonorSource: "none"})
	if got.Category != "unclassifiable" {
		t.Errorf("empty edits should be unclassifiable, got %q", got.Category)
	}
	if !strings.Contains(strings.Join(got.Reasons, " "), "No edits") {
		t.Errorf("reasons should mention no edits")
	}
}

func TestClassifyEditSet_MissingTraitClass(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "", DonorSource: "none"})
	if got.Category != "unclassifiable" {
		t.Errorf("missing trait class should be unclassifiable, got %q", got.Category)
	}
	if !strings.Contains(strings.Join(got.Disqualifiers, " "), "target_trait_class") {
		t.Errorf("disqualifier should mention target_trait_class")
	}
}

func TestClassifyEditSet_InvalidTraitClass(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "yield_boost", DonorSource: "none"})
	if got.Category != "unclassifiable" {
		t.Errorf("invalid trait class should be unclassifiable, got %q", got.Category)
	}
}

func TestClassifyEditSet_MissingDonorSource(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "productivity", DonorSource: ""})
	if got.Category != "unclassifiable" {
		t.Errorf("missing donor_source should be unclassifiable, got %q", got.Category)
	}
}

func TestClassifyEditSet_InvalidDonorSource(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "productivity", DonorSource: "outer-space"})
	if got.Category != "unclassifiable" {
		t.Errorf("invalid donor_source should be unclassifiable, got %q", got.Category)
	}
}

func TestClassifyEditSet_NGT1Happy(t *testing.T) {
	got := ClassifyEditSet(nEdits(5), NGTContext{TargetTraitClass: "productivity", DonorSource: "none", MaxEditsPerCodingSequence: intPtr(1)})
	if got.Category != "NGT-1" {
		t.Fatalf("5 edits, productivity, none donor — should be NGT-1; got %q (disq=%v)", got.Category, got.Disqualifiers)
	}
	if len(got.Disqualifiers) != 0 {
		t.Errorf("NGT-1 should have no disqualifiers, got %v", got.Disqualifiers)
	}
	if !strings.Contains(got.ConfidenceNote, "Not legal advice") {
		t.Errorf("ConfidenceNote must contain 'Not legal advice' literal")
	}
}

func TestClassifyEditSet_NGT1AtCountBoundary(t *testing.T) {
	// Exactly 20 — allowed.
	got := ClassifyEditSet(nEdits(20), NGTContext{TargetTraitClass: "quality", DonorSource: "same_species", MaxEditsPerCodingSequence: intPtr(3)})
	if got.Category != "NGT-1" {
		t.Errorf("exactly 20 edits should be NGT-1, got %q (disq=%v)", got.Category, got.Disqualifiers)
	}
}

func TestClassifyEditSet_NGT2CountOver(t *testing.T) {
	got := ClassifyEditSet(nEdits(21), NGTContext{TargetTraitClass: "productivity", DonorSource: "none"})
	if got.Category != "NGT-2" {
		t.Fatalf("21 edits should be NGT-2, got %q", got.Category)
	}
	found := false
	for _, d := range got.Disqualifiers {
		if strings.Contains(d, "limit of 20 modifications per monoploid genome") {
			found = true
			break
		}
	}
	if !found {
		t.Errorf("disqualifiers should mention the limit of 20 per monoploid genome, got %v", got.Disqualifiers)
	}
}

func TestClassifyEditSet_NGT2HerbicideTolerance(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "herbicide_tolerance", DonorSource: "none"})
	if got.Category != "NGT-2" {
		t.Errorf("herbicide_tolerance should force NGT-2, got %q", got.Category)
	}
}

func TestClassifyEditSet_NGT2Insecticidal(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "insecticidal", DonorSource: "none"})
	if got.Category != "NGT-2" {
		t.Errorf("insecticidal should force NGT-2, got %q", got.Category)
	}
}

func TestClassifyEditSet_CrossSpeciesIsOutsideTheRegulation(t *testing.T) {
	got := ClassifyEditSet(nEdits(3), NGTContext{TargetTraitClass: "productivity", DonorSource: "cross_species"})
	if got.Category != "outside-NGT" {
		t.Errorf("DNA from outside the gene pool is not covered by the NGT regulation; got %q", got.Category)
	}
	found := false
	for _, d := range got.Disqualifiers {
		if strings.Contains(d, "foreign DNA") {
			found = true
			break
		}
	}
	if !found {
		t.Errorf("disqualifier should mention foreign DNA, got %v", got.Disqualifiers)
	}
}

func TestClassifyEditSet_MultipleDisqualifiersAreAllListed(t *testing.T) {
	// 25 edits + insecticidal + cross_species — should accumulate all 3 disqualifiers.
	got := ClassifyEditSet(nEdits(25), NGTContext{TargetTraitClass: "insecticidal", DonorSource: "cross_species"})
	if got.Category != "outside-NGT" {
		t.Errorf("cross_species should decide the category, got %q", got.Category)
	}
	if len(got.Disqualifiers) < 3 {
		t.Errorf("expected ≥3 disqualifiers, got %d: %v", len(got.Disqualifiers), got.Disqualifiers)
	}
}

func TestClassifyEditSet_ConfidenceNoteAlwaysPresent(t *testing.T) {
	cases := []struct {
		edits int
		ctx   NGTContext
	}{
		{0, NGTContext{TargetTraitClass: "productivity", DonorSource: "none"}},
		{5, NGTContext{TargetTraitClass: "productivity", DonorSource: "none"}},
		{5, NGTContext{TargetTraitClass: "insecticidal", DonorSource: "none"}},
		{25, NGTContext{TargetTraitClass: "productivity", DonorSource: "cross_species"}},
		{5, NGTContext{TargetTraitClass: "", DonorSource: ""}},
	}
	for i, c := range cases {
		got := ClassifyEditSet(nEdits(c.edits), c.ctx)
		if !strings.Contains(got.ConfidenceNote, "Not legal advice") {
			t.Errorf("case %d: ConfidenceNote missing 'Not legal advice' literal: %q", i, got.ConfidenceNote)
		}
	}
}

// Go has no literal *bool or *int.
func boolPtr(b bool) *bool { return &b }
func intPtr(i int) *int    { return &i }

func TestClassifyEditSet_DisclaimerCitesTheAdoptedRegulation(t *testing.T) {
	got := ClassifyEditSet(nEdits(5), NGTContext{TargetTraitClass: "productivity", DonorSource: "none"})
	for _, want := range []string{"2026/1388", "17 June 2026", "17 July 2028"} {
		if !strings.Contains(got.ConfidenceNote, want) {
			t.Errorf("disclaimer must cite %q; got %q", want, got.ConfidenceNote)
		}
	}
}

func TestClassifyEditSet_VariantTypeDefaultsToSnvOrSmall(t *testing.T) {
	ctx := NGTContext{TargetTraitClass: "productivity", DonorSource: "none"}
	omitted := ClassifyEditSet(nEdits(3), ctx)
	ctx.VariantType = "snv_or_small"
	named := ClassifyEditSet(nEdits(3), ctx)
	if omitted.Category != "NGT-1" || !reflect.DeepEqual(omitted, named) {
		t.Fatalf("omitted variant_type must mean snv_or_small:\n%+v\n%+v", omitted, named)
	}
	if !strings.Contains(strings.Join(omitted.Reasons, " "), "Annex I, point 1") {
		t.Errorf("expected a reason citing Annex I, point 1; got %v", omitted.Reasons)
	}
}

// Annex I, point 1: at most three modifications per protein-coding sequence.
func TestClassifyEditSet_LimitPerCodingSequence(t *testing.T) {
	cases := []struct {
		name    string
		n       int
		variant string
		max     *int
		want    string
	}{
		{"three edits cannot exceed it", 3, "", nil, "NGT-1"},
		{"four edits, not declared", 4, "", nil, "unclassifiable"},
		{"four edits, one per sequence", 4, "", intPtr(1), "NGT-1"},
		{"all in introns and regulatory sequences", 12, "deletion", intPtr(0), "NGT-1"},
		{"exactly three", 8, "deletion", intPtr(3), "NGT-1"},
		{"four in one sequence", 8, "deletion", intPtr(4), "NGT-2"},
		{"negative number", 8, "", intPtr(-1), "unclassifiable"},
		{"over 20 decides even when not declared", 21, "", nil, "NGT-2"},
	}
	for _, c := range cases {
		got := ClassifyEditSet(nEdits(c.n), NGTContext{TargetTraitClass: "quality", DonorSource: "none", VariantType: c.variant, MaxEditsPerCodingSequence: c.max})
		if got.Category != c.want {
			t.Errorf("%s: want %s, got %s (%v)", c.name, c.want, got.Category, got.Disqualifiers)
		}
	}
	// Point 1 does not bind cisgenesis.
	got := ClassifyEditSet(nEdits(8), NGTContext{TargetTraitClass: "quality", DonorSource: "same_species", VariantType: "gene_pool_insertion", EndogenousGeneInterrupted: boolPtr(false)})
	if got.Category != "NGT-1" {
		t.Errorf("the limit per coding sequence is for targeted mutagenesis only; got %s (%v)", got.Category, got.Disqualifiers)
	}
}

// Annex I, point 2: one of two conditions is enough, for insertions,
// inversions and translocations alike.
func TestClassifyEditSet_CisgenesisConditions(t *testing.T) {
	cases := []struct {
		cut, inPool *bool
		want        string
	}{
		{nil, nil, "unclassifiable"},
		{boolPtr(false), nil, "NGT-1"},
		{nil, boolPtr(true), "NGT-1"},
		{boolPtr(true), boolPtr(true), "NGT-1"},
		{boolPtr(false), boolPtr(false), "NGT-1"},
		{boolPtr(true), boolPtr(false), "NGT-2"},
		{boolPtr(true), nil, "unclassifiable"},
		{nil, boolPtr(false), "unclassifiable"},
	}
	for _, v := range []string{"gene_pool_insertion", "inversion", "translocation"} {
		for i, c := range cases {
			got := ClassifyEditSet(nEdits(5), NGTContext{TargetTraitClass: "quality", DonorSource: "same_species", VariantType: v, EndogenousGeneInterrupted: c.cut, CombinationInGenePool: c.inPool})
			if got.Category != c.want {
				t.Errorf("%s, case %d: want %s, got %s (%v)", v, i, c.want, got.Category, got.Disqualifiers)
			}
		}
	}
}

func TestClassifyEditSet_InvalidVariantTypeIsUnclassifiable(t *testing.T) {
	got := ClassifyEditSet(nEdits(5), NGTContext{
		TargetTraitClass: "productivity",
		DonorSource:      "none",
		VariantType:      "frankenedit",
	})
	if got.Category != "unclassifiable" {
		t.Fatalf("invalid variant_type should be unclassifiable; got %q", got.Category)
	}
}

func TestClassifyEditSet_GenePoolRequiresGenePoolDonor(t *testing.T) {
	// donor_source=none is contradictory here — gene_pool_insertion
	// implies gene-pool provenance. Should be NGT-2 (disqualified) not silently
	// accepted.
	got := ClassifyEditSet(nEdits(5), NGTContext{
		TargetTraitClass:          "productivity",
		DonorSource:               "none",
		VariantType:               "gene_pool_insertion",
		EndogenousGeneInterrupted: boolPtr(false),
	})
	if got.Category != "NGT-2" {
		t.Fatalf("gene_pool_insertion with donor_source=none should be NGT-2; got %q", got.Category)
	}
	found := false
	for _, d := range got.Disqualifiers {
		if strings.Contains(d, "gene-pool insertion requires donor_source") {
			found = true
			break
		}
	}
	if !found {
		t.Errorf("disqualifier should explain the donor requirement; got %v", got.Disqualifiers)
	}
}

func TestClassifyEditSet_GenePoolWithCrossSpeciesDonorFails(t *testing.T) {
	// gene_pool_insertion + cross_species donor: TWO disqualifiers — cross_species
	// is foreign DNA AND donor is not gene-pool. Both should fire.
	got := ClassifyEditSet(nEdits(5), NGTContext{
		TargetTraitClass:          "productivity",
		DonorSource:               "cross_species",
		VariantType:               "gene_pool_insertion",
		EndogenousGeneInterrupted: boolPtr(false),
	})
	if got.Category != "outside-NGT" {
		t.Fatalf("gene_pool_insertion + cross_species should be outside-NGT; got %q", got.Category)
	}
	if len(got.Disqualifiers) < 2 {
		t.Errorf("expected ≥2 disqualifiers (cross_species AND the donor requirement), got %d: %v", len(got.Disqualifiers), got.Disqualifiers)
	}
}
