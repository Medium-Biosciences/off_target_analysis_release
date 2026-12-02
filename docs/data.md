# Data and output guide

The data are keyed by antibody and assayed construct. Where a target has a distinct library name, the score input preserves that name and the analysis creates the normalized join key. In FoldDisco the ociperlimab PVRL4 row is reassigned to the NECTIN4 off-target before background calculations. Its UniProt accession is Q96NY8.

## Source data

- [Publisher manifest](../data/publisher_sources.json) lists the public Dai supplemental files with SHA-256 hashes and worksheet names. Workbooks retain the publisher's byte representation in the download cache. Dai's supplementary figures are available through the manifest.
- `reap_pairs.tsv` contains cohort decisions, assay cell references, intended target annotation, and the status of reported cognate detection. Dai reports 143 hits in Data S5, 141 of which have identities in Data S3/S4. The one mapped GP1BA fragment without a verified construct sequence was excluded from this analysis. This leaves 140 pairs and 126 constructs.
- `global_sequence.tsv`, `local_sequence.tsv`, and `local_sequence_inputs.tsv` retain independent global identities and local alignment observations and nulls. The two sets have distinct reference definitions.
- `tm_align.tsv`, `tm_preparations.tsv`, `tm_jobs.tsv`, `tm_coordinate_sources.tsv`, and `tm_coordinates.zip` provide the 108 primary comparisons and the 128 original unfiltered comparisons. The manifest identifies the PDB chain or AlphaFold model for each prepared coordinate file.
- `folddisco.tsv.gz` and `dmasif.tsv.gz` contain frozen library scores for all 5 Å reference queries and both target policies. They also contain the remaining filtered cutoffs for the primary 16-query cohort. Each row keeps its query, target, preparation, eligibility status, score, rank and relevant geometry or match counts.
- `antigen_formats.tsv` and `antigen_format_scores.tsv` support the Table S3 mean and site-recovery comparison between bound, independent antigen-alone, and AlphaFold coordinate formats.
- `surface_examples.json.gz` records the seven 5 Å surface placements, with matched point indices, distances, cosines and rigid transforms. `structural_protocol.json` identifies the structural settings and experimental query references.
- [Source checksums](../data/source_manifest.json) pin the small extracts and archived inputs used by the replay.

A REAP nonhit is a reported measurement below 2. Library-background status is a label used for a structural comparison. Missing measurements remain missing. A scorable structural comparison can have score zero when there is no accepted match. Blank values in the outputs signify unavailable data. The cutoff-specific libraries and background denominators differ across methods.

## Figures

Figures 1, 3 and 5 are redrawn from analysis inputs. Figures 2 and 4 are assembled from the archived molecular panels with labels computed from the source tables. Figures 6 and S1 use the original frozen composite renders. The numerical panel data and annotation scores can be checked independently from the per-target tables and placement extracts.

## Tables

The generated `table_s1.tsv` through `table_s8.tsv` correspond to the tables in the standalone SI. In `pair_metrics.tsv`, `p_any` is the within-pair correction for choosing among scorable methods. `q_pair` is the Benjamini–Hochberg correction across 28 pairs. Descriptive percentiles use half credit for ties. The upper-tail tests count ties as at least as extreme.

`polyreactivity_by_antibody.tsv` reports the underlying PSR and HIC values for the high-assay subset. The cutoffs are strictly greater than 0.46 and 11.5, respectively. The 79 pair count includes every off-target pair belonging to an antibody above either cutoff.

## Attribution

REAP workbooks and their figures remain available from the publisher. [Dai et al., Structure](https://doi.org/10.1016/j.str.2026.02.012)

The TM-align package contains prepared crops derived from the Protein Data Bank experimental coordinate archive under CC0 1.0 and from AlphaFold DB models under CC BY 4.0. Crops and residue numbering were modified during preparation. Please cite the individual PDB accessions in the coordinate manifest, Jumper et al. (Nature, 2021) for AlphaFold, and the corresponding AlphaFold DB publication. [PDB usage policy](https://www.rcsb.org/pages/usage-policy) · [AlphaFold DB license and attribution](https://alphafold.ebi.ac.uk/download)
