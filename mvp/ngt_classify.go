package main

// v0.7.18 — Issue 13: NGT-1 vs NGT-2 classification engine.
// v0.8.21 — Issue 51: brought in line with the adopted text.
//
// Applies the equivalence criteria of Annex I and the excluded traits of
// Annex II of Regulation (EU) 2026/1388 to a planned edit set. Returns:
//
//   NGT-1          — equivalent to conventional plants; exempt from GMO law
//                    after a verification procedure.
//   NGT-2          — any other NGT plant; GMO law applies with adaptations.
//   outside-NGT    — carries genetic material from outside the gene pool for
//                    conventional breeding; the regulation does not cover it
//                    and ordinary GMO law applies.
//   unclassifiable — an input that decides the category is missing.
//
// The classifier is intentionally pure: no I/O, no globals, easy to test.
// Final regulatory category in the real world is decided by competent
// authorities; this is a *planning aid*. The ConfidenceNote on every result
// carries that disclaimer verbatim.
//
// Annex I, shortened:
//   (1) Targeted mutagenesis: substitution or insertion of no more than 20
//       nucleotides, or deletion of any length; at most three modifications
//       for each protein-coding sequence (introns and regulatory sequences
//       are not subject to that limit).
//   (2) Cisgenesis: insertion of, or substitution with, continuous sequences
//       of the gene pool for conventional breeding; inversion or translocation
//       of continuous endogenous sequences. At least one condition must hold:
//       (i) the result is a combination that occurs in that gene pool, or
//       (ii) no endogenous gene is interrupted, chimeric proteins included.
//   (3) Points 1 and 2 together: at most 20 modifications per monoploid genome.

import (
	"fmt"
	"strings"
)

const (
	maxModificationsNGT1 = 20
	// maxPerCodingSequenceNGT1 applies to targeted mutagenesis only.
	maxPerCodingSequenceNGT1 = 3
	ngtDisclaimer            = "Not legal advice. Classification is a planning aid based on Annexes I and II of Regulation (EU) 2026/1388 of 17 June 2026 (applies from 17 July 2028). Final regulatory category is determined by competent authorities."
)

// NGTContext holds the run-level user inputs the classifier needs.
// All zero-values are explicit "unset" and force an unclassifiable result —
// the product must never silently guess in this domain.
type NGTContext struct {
	// TargetTraitClass categorises what the edits intend to achieve.
	// One of: "productivity" | "quality" | "disease_resistance" |
	// "herbicide_tolerance" | "insecticidal" | "" (unset).
	TargetTraitClass string `json:"target_trait_class"`

	// DonorSource describes the origin of edited alleles.
	// One of: "none" | "same_species" | "same_gene_pool" | "cross_species" |
	// "" (unset). "cross_species" means DNA from outside the gene pool: the
	// plant falls outside the NGT regulation and ordinary GMO law applies.
	DonorSource string `json:"donor_source"`

	// VariantType selects the point of Annex I:
	//   "" or "snv_or_small"  → point 1: substitution/insertion ≤ 20 nt.
	//   "deletion"            → point 1: deletion of any length.
	//   "gene_pool_insertion" → point 2: continuous DNA from the gene pool.
	//   "inversion"           → point 2: endogenous sequence turned round.
	//   "translocation"       → point 2: endogenous sequence moved.
	VariantType string `json:"variant_type,omitempty"`

	// MaxEditsPerCodingSequence (point 1) is the largest number of planned
	// modifications inside one protein-coding sequence, not counting introns
	// and regulatory sequences. Only needed when more than three edits are
	// planned: the model knows loci, not genes. nil = not declared.
	MaxEditsPerCodingSequence *int `json:"max_edits_per_coding_sequence,omitempty"`

	// EndogenousGeneInterrupted and CombinationInGenePool are the two
	// conditions of point 2; one of them is enough. nil = not declared.
	EndogenousGeneInterrupted *bool `json:"endogenous_gene_interrupted,omitempty"`
	CombinationInGenePool     *bool `json:"combination_in_gene_pool,omitempty"`

	// Issue 16 — optional, informational. EU NGT-1 registration requires
	// declaring patent rights; these fields propagate into the JSON export so
	// they don't get lost between planning and filing. The classifier itself
	// does not act on these values; the frontend uses PatentID to decide
	// whether to render a "NGT-1 needs patent declaration" warning.
	PatentID        string `json:"patent_id,omitempty"`
	LicensingStatus string `json:"licensing_status,omitempty"`
	Notes           string `json:"notes,omitempty"`
}

// NGTClassification is the engine's verdict + supporting info.
type NGTClassification struct {
	Category       string   `json:"category"`
	Reasons        []string `json:"reasons"`
	Disqualifiers  []string `json:"disqualifiers,omitempty"`
	ConfidenceNote string   `json:"confidence_note"`
}

// validNGTTraitClasses and validNGTDonorSources are checked explicitly so
// the user can't smuggle in unknown values and have them silently default
// to "passes".
var validNGTTraitClasses = map[string]bool{
	"productivity":        true,
	"quality":             true,
	"disease_resistance":  true,
	"herbicide_tolerance": true,
	"insecticidal":        true,
}
var validNGTDonorSources = map[string]bool{
	"none":           true,
	"same_species":   true,
	"same_gene_pool": true,
	"cross_species":  true,
}

// v0.7.19 — Issue 32. Recognised variant_type values.
var validNGTVariantTypes = map[string]bool{
	"snv_or_small":        true,
	"deletion":            true,
	"gene_pool_insertion": true,
	"inversion":           true,
	"translocation":       true,
}

// genePoolDonorSources are the donor_source values consistent with a
// gene_pool_insertion: DNA of the same species or of a species that can be
// crossed with it.
var genePoolDonorSources = map[string]bool{
	"same_species":   true,
	"same_gene_pool": true,
}

// ngtTraitClassExclusions maps trait-class values that disqualify NGT-1
// even when Annex I is satisfied (Annex II).
var ngtTraitClassExclusions = map[string]string{
	"herbicide_tolerance": "target trait class 'herbicide_tolerance' is excluded from NGT-1 by Annex II",
	"insecticidal":        "target trait class 'insecticidal' is excluded from NGT-1 by Annex II",
}

// ClassifyEditSet evaluates the planned edit set. It is pure: same inputs →
// same output. An edited locus counts as one modification of the monoploid
// genome. Whatever the category depends on and the operator has not declared
// gives "unclassifiable": the classifier must never silently guess.
func ClassifyEditSet(edits []EditCandidate, ctx NGTContext) NGTClassification {
	var disq []string
	var reasons []string
	outside := false // genetic material from outside the gene pool

	// Edge case: no edits.
	n := len(edits)
	if n == 0 {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        []string{"No edits planned — classification does not apply."},
			ConfidenceNote: ngtDisclaimer,
		}
	}

	// Annex I point 3: count ≤ 20 per monoploid genome.
	if n > maxModificationsNGT1 {
		disq = append(disq, fmt.Sprintf("%d edits exceed the limit of %d modifications per monoploid genome (Annex I, point 3)", n, maxModificationsNGT1))
	} else {
		reasons = append(reasons, fmt.Sprintf("%d edits — within the limit of %d modifications per monoploid genome (Annex I, point 3)", n, maxModificationsNGT1))
	}

	// Variant type. Empty defaults to "snv_or_small", as it always has.
	variantType := ctx.VariantType
	if variantType == "" {
		variantType = "snv_or_small"
	}
	if !validNGTVariantTypes[variantType] {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        reasons,
			Disqualifiers:  append(disq, fmt.Sprintf("variant_type %q is not a recognised value (use one of snv_or_small, deletion, gene_pool_insertion, inversion, translocation)", ctx.VariantType)),
			ConfidenceNote: ngtDisclaimer,
		}
	}

	// Annex II: trait class. Must be set; certain values exclude NGT-1.
	if ctx.TargetTraitClass == "" {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        reasons,
			Disqualifiers:  append(disq, "missing target_trait_class — set it to one of {productivity, quality, disease_resistance, herbicide_tolerance, insecticidal} to classify"),
			ConfidenceNote: ngtDisclaimer,
		}
	}
	if !validNGTTraitClasses[ctx.TargetTraitClass] {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        reasons,
			Disqualifiers:  append(disq, fmt.Sprintf("target_trait_class %q is not a recognised value", ctx.TargetTraitClass)),
			ConfidenceNote: ngtDisclaimer,
		}
	}
	if excl, ok := ngtTraitClassExclusions[ctx.TargetTraitClass]; ok {
		disq = append(disq, excl)
	} else {
		reasons = append(reasons, fmt.Sprintf("trait class %q is not on the NGT-1 exclusion list", ctx.TargetTraitClass))
	}

	// Donor source. Must be set; cross_species leaves the regulation.
	if ctx.DonorSource == "" {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        reasons,
			Disqualifiers:  append(disq, "missing donor_source — set it to one of {none, same_species, same_gene_pool, cross_species} to classify"),
			ConfidenceNote: ngtDisclaimer,
		}
	}
	if !validNGTDonorSources[ctx.DonorSource] {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        reasons,
			Disqualifiers:  append(disq, fmt.Sprintf("donor_source %q is not a recognised value", ctx.DonorSource)),
			ConfidenceNote: ngtDisclaimer,
		}
	}
	if ctx.DonorSource == "cross_species" {
		outside = true
		disq = append(disq, "donor_source 'cross_species' brings in foreign DNA from outside the gene pool for conventional breeding: such a plant is not an NGT plant under the regulation, and ordinary GMO law applies. If a change of up to 20 nucleotides only copies an idea from another species and no DNA is transferred, set donor_source to 'none'")
	} else {
		reasons = append(reasons, fmt.Sprintf("donor_source %q is within the scope of the NGT regulation", ctx.DonorSource))
	}

	var missing string
	switch variantType {
	case "snv_or_small", "deletion":
		if variantType == "deletion" {
			reasons = append(reasons, "Targeted mutagenesis: deletions of any length are allowed (Annex I, point 1).")
		} else {
			reasons = append(reasons, "Targeted mutagenesis: substitutions and insertions of up to 20 nucleotides are allowed (Annex I, point 1); the model edits single markers, so the size is yours to confirm.")
		}
		m := ctx.MaxEditsPerCodingSequence
		switch {
		case n <= maxPerCodingSequenceNGT1:
			reasons = append(reasons, fmt.Sprintf("%d edits cannot exceed the limit of %d per protein-coding sequence.", n, maxPerCodingSequenceNGT1))
		case m == nil:
			missing = fmt.Sprintf("missing max_edits_per_coding_sequence — Annex I allows at most %d modifications in one protein-coding sequence (introns and regulatory sequences are not counted). The model knows loci, not genes: state the largest number planned within one coding sequence", maxPerCodingSequenceNGT1)
		case *m < 0:
			missing = "max_edits_per_coding_sequence must not be negative"
		case *m > maxPerCodingSequenceNGT1:
			disq = append(disq, fmt.Sprintf("%d modifications in one protein-coding sequence exceed the limit of %d (Annex I, point 1)", *m, maxPerCodingSequenceNGT1))
		default:
			reasons = append(reasons, fmt.Sprintf("You declared at most %d modification(s) per protein-coding sequence; the limit is %d.", *m, maxPerCodingSequenceNGT1))
		}
	default: // gene_pool_insertion, inversion, translocation: Annex I point 2
		if variantType == "gene_pool_insertion" {
			if !genePoolDonorSources[ctx.DonorSource] {
				disq = append(disq, fmt.Sprintf("a gene-pool insertion requires donor_source 'same_species' or 'same_gene_pool'; got %q", ctx.DonorSource))
			}
			reasons = append(reasons, "Cisgenesis: continuous DNA from the gene pool, of any length (Annex I, point 2).")
		} else {
			reasons = append(reasons, fmt.Sprintf("%s of a continuous endogenous sequence, of any length (Annex I, point 2).", strings.ToUpper(variantType[:1])+variantType[1:]))
		}
		cut, inPool := ctx.EndogenousGeneInterrupted, ctx.CombinationInGenePool
		switch {
		case cut != nil && !*cut:
			reasons = append(reasons, "You declared that no endogenous gene is interrupted; this satisfies the condition of point 2.")
		case inPool != nil && *inPool:
			reasons = append(reasons, "You declared that the resulting combination of sequences already occurs in the gene pool; this satisfies the condition of point 2.")
		case cut != nil && inPool != nil:
			disq = append(disq, "an endogenous gene is interrupted and the resulting combination does not occur in the gene pool: neither condition of Annex I, point 2, holds")
		default:
			missing = "Annex I, point 2, needs one of two conditions: no endogenous gene is interrupted (endogenous_gene_interrupted = false), or the resulting combination already occurs in the gene pool (combination_in_gene_pool = true). Declare them to classify"
		}
	}

	if outside {
		return NGTClassification{
			Category:       "outside-NGT",
			Reasons:        reasons,
			Disqualifiers:  disq,
			ConfidenceNote: ngtDisclaimer,
		}
	}
	// A definite failure decides the category even if something else is unknown.
	if len(disq) == 0 && missing != "" {
		return NGTClassification{
			Category:       "unclassifiable",
			Reasons:        reasons,
			Disqualifiers:  []string{missing},
			ConfidenceNote: ngtDisclaimer,
		}
	}
	if len(disq) > 0 {
		return NGTClassification{
			Category:       "NGT-2",
			Reasons:        reasons,
			Disqualifiers:  disq,
			ConfidenceNote: ngtDisclaimer,
		}
	}
	return NGTClassification{
		Category:       "NGT-1",
		Reasons:        reasons,
		ConfidenceNote: ngtDisclaimer,
	}
}
