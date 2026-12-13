# Ewing sarcoma neoantigen discovery from EWSR1–FLI1 fusions

This repository evaluates peptides spanning the EWSR1–FLI1 fusion junction in Ewing sarcoma. It compares predicted HLA binding of each fusion peptide with the corresponding wild-type sequences from EWSR1 and FLI1, where available.

## Starting point

The analysis begins with a supplied list of EWSR1–FLI1 junction peptides. This repository contains only **scripts 07 and 10**. Their numbering follows the [Ewing_Sarcoma_nsSNVs workflow](https://github.com/kluong4/Ewing_Sarcoma_nsSNVs#readme), which describes the shared project setup and software requirements. Steps 00–06 do not apply because the peptide sequences were provided.

## 07 · Compare predicted HLA binding

Evaluate class I and class II predictions separately. For each fusion peptide, compare its percentile rank with each available parental peptide of the same length for the same HLA allele. Lower ranks indicate stronger predicted binding.

### Class I

Screen the junction-spanning 9-mer and both 14-mer windows from each 15-mer against `HLA-A*02:01` using NetMHCpan 4.1 binding affinity predictions. Generate the two windows by removing one residue from either the N-terminus or the C-terminus. No fusion peptide met the percentile rank cutoff of <2%, so the class I analysis ended at the sequence screen.

### Class II

Keep the full 15-mers for NetMHCIIpan predictions and structural modeling. Compare predictions separately for each of the seven HLA-DR alleles.

- `HLA-DRB1*03:01`, `HLA-DRB1*07:01`, `HLA-DRB1*15:01`
- `HLA-DRB3*01:01`, `HLA-DRB3*02:02`
- `HLA-DRB4*01:01`, `HLA-DRB5*01:01`

### Structural analysis (steps 08–09 in the companion workflow)

For AlphaFold 3 and HADDOCK procedures, see [steps 08 and 09](https://github.com/kluong4/Ewing_Sarcoma_nsSNVs#08-alphafold-3-structure-analysis) in the companion repository. For class II, keep the full 15-mer and use AlphaFold 3 `model_0`. Compare the NetMHCIIpan binding core with the register observed in the AlphaFold 3 model. Record whether the junction falls within P1–P9 or in a flanking region. Use mhcii3dweb for class II binding predictions. The companion workflow’s 3pHLA-score applies to class I complexes.

### Interpreting the comparisons

A fusion peptide can rank substantially better than its EWSR1 counterpart while ranking similarly to FLI1. Report both comparisons separately and flag missing parental matches. A missing match provides no evidence of weak binding.

These predictions prioritize candidates for follow-up. Natural presentation by tumor cells and recognition by T cells require experimental confirmation.

## 10 · Explore mRNA designs

For selected fusion peptides, verify that the reconstructed coding sequence translates to the supplied junction peptide. Compare the reference and optimized designs using the [GEMORNA workflow](https://github.com/kluong4/Ewing_Sarcoma_nsSNVs#10-gemorna-mrna-design).
