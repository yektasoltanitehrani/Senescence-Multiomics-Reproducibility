# Cross-Omic Reproducibility and Measurement-Protocol Dependence in Human Fibroblast Replicative Senescence

**Author:** Yekta Soltani Tehrani

**Project type:** Independent Computational Biology Research

**Date:** December 2026

**Status:** Completed secondary analysis; unpublished research portfolio.

## Project Overview

This project integrates transcriptomic and quantitative proteomic
data from two independent human lung fibroblast studies, WI-38
and IMR90, to investigate RNA-protein concordance and discordance
during replicative senescence.

## Scientific Motivation

Transcript abundance does not directly determine protein abundance.
Translation, protein turnover and measurement procedures may
influence their relationship.

Cross-study comparisons require careful identifier harmonization
and measurement-context assessment. First-in-field novelty is
not claimed.

## Research Questions

1. Are numerical RNA-protein discordance classes reproducible
   across WI-38 and IMR90?
2. Is directional agreement retained despite unequal effect scales?
3. How sensitive are findings to thresholds, mapping, ranks and
   alternative proteomics?
4. Do pathway median reversals persist after global median-centering?

## Source Datasets and References

### WI-38

- Contrast: PDL50 versus PDL20.
- Novel insights from a multiomics dissection of the Hayflick limit.
- eLife, 2022.
- DOI: https://doi.org/10.7554/eLife.70283
- GEO: GSE175533.

### IMR90

- Contrast: Age4 versus Age1.
- Quantitative proteomics reveals coordinated changes in the
  proteome during replicative senescence.
- Registered DOI: https://doi.org/10.1038/s41467-026-77686-8
- Standard proteomics: TMT-based DDA, equal total protein.
- Alternative proteomics: label-free DIA, equal cell numbers.

The alternative experiment is a protocol sensitivity comparison,
not a third independent study.

Final IMR90 source-file licensing and citation review remain pending.

### Annotation Resources

- HGNC: https://www.genenames.org/
- Reactome release 99: https://reactome.org/
- Ensembl and UniProt identifiers where available.

## Analytical Workflow

1. Source registration and checksum verification.
2. Experimental design and measurement comparability assessment.
3. Conservative identifier harmonization.
4. WI-38 endpoint mean TPM filtering.
5. Locked numerical RNA-protein classification.
6. Cross-study molecular comparison.
7. Threshold, mapping, direction and rank sensitivity analyses.
8. Alternative proteomics comparison.
9. Descriptive Reactome pathway profiling.
10. Global median-centering sensitivity.
11. Scientific claim auditing and computational verification.

The primary WI-38 RNA filter required mean TPM of at least one
in both endpoint groups.

The numerical classification cutoff was log2(1.25).
Cutoff crossing does not establish statistical significance or
equivalent biological fold changes across datasets.

## Main Findings

| Result | Value |
|---|---:|
| Primary shared genes | 2,744 |
| Matched alternative-proteomics genes | 2,649 |
| Initial discordant candidates | 145 |
| Exact discordant retention | 0/145 |
| Exact concordant retention | 14/1,157 |
| Standard directional retention | 63/145 |
| Alternative measurements available | 137/145 |
| Alternative directional retention | 72/137 |
| Both-protocol directional retention | 52/137 |
| Small-effect sensitivity subset | 18/52 |
| Alternative exact retention | 4/137 |
| Protocol-dependent statistical evidence | 2 candidates |
| Candidates meeting all IMR90 evidence criteria | 0 |
| Raw pathway median reversals | 6/6 |
| Centered pathway median reversals | 0/6 |

The 52- and 18-gene subsets remain exploratory.

Median-centering is a descriptive sensitivity analysis,
not a definitive normalization correction.

## Visual Summary

![Aggregate cross-study retention results](figures/Principal_Findings.png)

The figure summarizes existing project-level results.
Directional comparisons are exploratory.

## Negative Findings

- No initial discordant candidate retained its exact numerical class
  in standard IMR90.
- No statistically validated discordant signature.
- No validated biomarker or causal mechanism.
- No formal joint statistical replication test.
- No established first-in-field novelty.

The negative primary result does not prove biological non-replication.

## Scientific Limitations

- Only two independent source studies.
- Unequal processed molecular effect scales.
- Descriptive WI-38 RNA endpoint TPM ratios.
- Limited WI-38 protein endpoint uncertainty information.
- Multiple experimental factors differ between proteomics protocols.
- Gene-level observations are not independent biological replicates.
- Exploratory candidate subsets lack independent validation.
- Complete source transformation lineage remains partial.
- Pathway medians do not establish pathway activity.

## Repository Structure

- notebooks/: portable results verification notebook.
- scripts/: processed-data verification script.
- results/: registered aggregate results.
- documentation/: scientific and release boundaries.
- metadata/: environment, input manifests and verification records.
- figures/: scientific figure release information.

## Reproduction Instructions

Install the required verifier dependencies:

    python -m pip install -r requirements.txt

Open notebooks/01_Portable_Results_Verification.ipynb in Jupyter.

The notebook displays registered aggregate results without
requiring restricted input data.

Optional processed-data verification requires five exact
harmonized input files listed in metadata/portable_input_manifest.json.

These files are not included in the public package.

If obtained separately, place the exact files in local_inputs/
and execute:

    python scripts/verify_results.py

## Reproducibility Scope

The portable notebook code was tested in a separate Python
process using the existing installed environment.

Missing-input behavior was verified.

All 14 principal numerical results were recomputed using
the exact harmonized inputs in a temporary private workspace.

Full source-workbook-to-results reproduction and reproduction
in a fresh software environment have not been established.

## Software and Dependencies

Python 3.11, NumPy and Pandas.

Pinned verifier dependencies are provided in requirements.txt.

Historical package versions are recorded in
metadata/computational_environment.json.

## Scientific Documentation and Figures

Seven scientific figures, a comprehensive scientific report,
an unpublished manuscript draft and an A0 research poster
have been prepared locally.

Public redistribution and original-resolution visual review
remain pending.

See documentation/Scientific_and_Release_Boundaries.md.

## Data Redistribution

Original workbooks, harmonized gene-level tables, historical
development notebooks and private career documents are excluded.

Third-party data and publications remain subject to their
original licensing terms.

## AI-assisted Workflow Disclosure

Generative AI assisted project planning, code drafting,
debugging, interpretation and documentation.

Analyses were executed locally and outputs were reviewed
during project development.

Project execution does not establish independent mastery
of every method.

## Author Information

Yekta Soltani Tehrani

B.Sc. Microbiology, Shahid Beheshti University, Tehran, Iran.

Research interests: Computational biology, transcriptomics,
multi-omics integration and molecular life sciences.

GitHub: https://github.com/yektasoltanitehrani

## Research Status

Unpublished secondary research prepared as a research
portfolio contribution.

No journal submission, peer review, validated biomarker
or established publication novelty is claimed.


## Additional Documentation

- [Analytical methods](documentation/Analytical_Methods_Summary.md)
- [Data provenance](documentation/Data_Provenance.md)
- [Licensing boundaries](documentation/Licensing_and_Third_Party_Data.md)
- [Principal results](results/principal_results.csv)
- [Portable notebook](notebooks/01_Portable_Results_Verification.ipynb)

The aggregate summary figure is distinct from the original
scientific figure package, which remains under release review.


## License

Original project code that the author has the right to
license is provided under the [MIT License](LICENSE).

Third-party datasets, publications, annotations and other
excluded materials are not relicensed.

See [Licensing and Third-Party Data](documentation/Licensing_and_Third_Party_Data.md)
for the applicable boundaries.
