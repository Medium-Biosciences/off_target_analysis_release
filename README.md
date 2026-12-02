# Do Clinical Antibody Off-Targets Resemble Their Intended Targets?

This repository accompanies *Do Clinical Antibody Off-Targets Resemble Their Intended Targets? A Multiscale Sequence, Structure, and Surface Analysis* by Adil Yusuf and Hassan Kane, GEM workshop at NeurIPS 2026. It analyzes 140 off-target interactions across 46 clinical-stage or FDA-approved antibodies using the REAP study by Dai et al. [Original REAP study](https://doi.org/10.1016/j.str.2026.02.012)

## Reproduce the analysis

Use Python 3.11 or 3.12 and `curl`. The default run uses a CPU. It downloads and verifies the five publisher workbooks, checks the independently selected cohort, calculates the epitope background tests from frozen scores, and generates Figures 1–6, Figure S1, Tables S1–S8, and the pair-level results under `build/`.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python analysis/reproduce.py
```

To reuse downloaded workbooks offline, run `python analysis/reproduce.py --offline`. Pass `--publisher-dir PATH` for a separate workbook cache and `--tables-only` to skip figure rendering. The numerical plots are drawn from the archived scores. The molecular panels use archived visual evidence. See the [data and output guide](docs/data.md) for the figure sources and original data.

The [standalone supplementary information](supplement/supplementary_information.pdf) contains Appendices A–E. The [machine-readable supplementary tables](supplement/tables) include Tables S1–S8 and supporting pair-level data.

## Rerun individual methods

```sh
python analysis/sequence.py --smoke
python analysis/sequence.py --workers 4
python analysis/tm_align.py --binary TMalign
python analysis/structural_examples.py
```

The sequence command checks all 128 global identities and the full command repeats the two 9,999-shuffle local tests for all 202 unique ordered pairs. The TM-align command uses version 20210520 and the exact prepared coordinate crops for 236 comparisons across the two preparation policies. The structural example command checks the geometry and score of seven saved dMaSIF placements.

Whole-library FoldDisco completion and dMaSIF descriptor generation are currently covered by the archived-score replay. The [structural methods](docs/structural_methods.md) identify the upstream sources, exact FoldDisco patch, surface registration implementation, and prepared inputs needed for a fresh search.

## Figure 6 assay annotation

The carlumab–CCL11 surface example has rank 2 among the 6,107 unfiltered library constructs. The original caption calls CCL11 a REAP nonhit. The public Dai score workbooks do not supply an antibody–construct measurement for this pair. This release records its assay status as unreported in those workbooks and its structural role as a library comparator.
