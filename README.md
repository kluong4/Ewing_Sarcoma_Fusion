# Ewing sarcoma neoantigen discovery from EWSR1–FLI1 fusions

This repository evaluates peptides spanning the EWSR1–FLI1 fusion junction in Ewing sarcoma. It compares predicted HLA binding of each fusion peptide with the corresponding wild-type sequences from EWSR1 and FLI1, where available.

## Shared workflow

Start with the [Ewing_Sarcoma_nsSNVs workflow](https://github.com/kluong4/Ewing_Sarcoma_nsSNVs#readme) for project setup, software requirements, and the numbered analysis stages. Use the fusion scripts and inputs in this repository for the steps below. The stage numbers refer to the companion README.

Run scripts from the project root. Keep original inputs in `source_data/`, analysis scripts in `scripts/`, and generated files in `processed_data/`. Check local paths before running scripts, particularly the AlphaFold 3 model directory and HADDOCK output directory.

## Fusion workflow

| Companion stage | Fusion analysis |
| --- | --- |
| 00–06 · Prepare peptides | Start with fusion records and breakpoint coordinates. Map each junction to the parental transcripts and retain the fusion record ID alongside each peptide and its available parental matches. |
| 07 · Predict HLA binding | Screen HLA class I and class II separately. Compare each fusion peptide with each parent for the same allele and peptide length. |
| 08 · Analyze AlphaFold 3 models | Use `model_0` for each modeled complex. Align class II peptides by the nine-residue binding core (P1–P9) and retain flanking residues in contact and solvent exposure plots. |
| 09 · Prepare HADDOCK inputs | Run `scripts/09a_prepare_haddock_fusions_pymol.py` in PyMOL. Use `processed_data/E_Structure_Based_Prediction/HADDOCK/inputs/` for the prepared structures. |
| 10 · Explore mRNA designs | For selected candidates, verify that the reconstructed fusion coding sequence translates to the intended junction peptide before comparing reference and optimized designs. |

## HLA binding analysis

### Class I

Screen the junction-spanning 9-mer and both 14-mer windows from each 15-mer against `HLA-A*02:01` using NetMHCpan 4.1 binding affinity predictions. Generate the two windows by removing one residue from either the N-terminus or the C-terminus. No fusion peptide met the percentile rank cutoff of <2%, so the class I analysis ended at the sequence screen.

### Class II

Keep the full 15-mers for NetMHCIIpan predictions and structural modeling. Compare predictions separately for each of the seven HLA-DR alleles.

- `HLA-DRB1*03:01`, `HLA-DRB1*07:01`, `HLA-DRB1*15:01`
- `HLA-DRB3*01:01`, `HLA-DRB3*02:02`
- `HLA-DRB4*01:01`, `HLA-DRB5*01:01`

Compare the NetMHCIIpan binding core with the register observed in the AlphaFold 3 model. Record whether the junction falls within P1–P9 or in a flanking region. Use mhcii3dweb for class II binding predictions. The companion workflow’s 3pHLA-score applies to class I complexes.

## Interpreting the comparisons

A fusion peptide can rank substantially better than its EWSR1 counterpart while ranking similarly to FLI1. Report both comparisons separately and flag missing parental matches. A missing match provides no evidence of weak binding.

These predictions prioritize candidates for follow-up. Natural presentation by tumor cells and recognition by T cells require experimental confirmation.
