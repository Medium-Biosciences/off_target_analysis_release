# Do Clinical Antibody Off-Targets Resemble Their Intended Targets?

*A Multiscale Sequence, Structure, and Surface Analysis*

Adil Yusuf and Hassan Kane · GEM Workshop, NeurIPS 2026

Antibodies can bind selectively to unintended antigens. We asked how often those antigens resemble the intended target in sequence, overall structure, or local surface features. We analyzed **140 off-target interactions across 46 clinical-stage or FDA-approved antibodies** from Dai et al.’s rapid extracellular antigen profiling (REAP) yeast-display screen against human extracellular proteins. [Original REAP study](https://doi.org/10.1016/j.str.2026.02.012)

Most pairs showed limited global resemblance. Median sequence identity was 5.1%, and the median TM-score, normalized by intended-target length, was 0.084. The local epitope comparisons showed little evidence of consistent enrichment over the library background. The availability of suitable structures and the sensitivity of the comparisons to their input coordinates limit the interpretation.

## What we compared

We compared entire antigens as well as local regions. For the epitope analyses, we used the region contacted by the antibody in an experimental structure of its intended target and searched for similar regions on other antigens.

| Analysis | What we measured | Off-target pairs analyzed |
| --- | --- | ---: |
| Amino acid sequence | Global identity across the assayed regions and local similarity by Smith–Waterman alignment | 128 global, 140 local |
| Overall structure | Agreement between three-dimensional antigen structures using TM-align | 108 |
| Local epitope structure | Similar arrangements of residues using FoldDisco | 25 |
| Local epitope surface | Similar surface geometry and chemistry using dMaSIF | 28 |

## Where to start

| Location | What you’ll find |
| --- | --- |
| [`supplement/`](supplement/) | The [standalone supplementary information](supplement/supplementary_information.pdf), [Tables S1–S8](supplement/tables/), and the [pair-by-pair results](supplement/tables/pair_metrics.tsv). |
| [`analysis/`](analysis/) | The main reproduction script and separate entry points for sequence, structure, and surface checks. |
| [`data/`](data/) | The analyzed interactions, archived scores, prepared structures, molecular views, and a manifest of the publisher’s workbooks. |
| [`docs/`](docs/) | A [guide to the data and outputs](docs/data.md) and the [structural methods](docs/structural_methods.md), including the inputs required for a fresh search. |

## Reproduce the figures and tables

From the repository root, use Python 3.11 or 3.12 and `curl`.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python analysis/reproduce.py
```

The first run downloads and verifies the five publisher workbooks. It builds Figures 1–6 and S1 in `build/figures/`, writes the supplementary and pair-level tables to `build/tables/`, and records the numerical checks in `build/checks.json`. It runs on a CPU, recalculates the statistics from archived scores, and uses the saved molecular views for the structural examples.

Use `--tables-only` to skip figure rendering, `--offline` to use cached workbooks, or `--publisher-dir PATH` to use a different workbook cache.

### Run individual checks

| Command | What it runs |
| --- | --- |
| `python analysis/sequence.py --smoke` | Recomputes the 128 global sequence identities and exercises the local permutation code on one pair. |
| `python analysis/sequence.py --workers 4` | Repeats both 9,999-shuffle tests for each of the 202 unique ordered sequence pairs. |
| `python analysis/tm_align.py --binary TMalign` | Reruns 236 comparisons using the prepared structures and TM-align version 20210520. |
| `python analysis/structural_examples.py` | Checks the geometry and scores of seven saved dMaSIF placements. |

Fresh whole-library searches require prepared target libraries and, for dMaSIF, regenerated surface descriptors.

## Note on Figure 6

Carlumab–CCL11 ranked second among the 6,107 constructs in the unfiltered dMaSIF library. The paper describes CCL11 as a REAP nonhit. The public score workbooks leave the carlumab–CCL11 measurement unreported, and the release records it as a library comparator.

## Citation

If you use the analysis, please cite the workshop paper and the original REAP study. [Citation metadata](CITATION.cff)
