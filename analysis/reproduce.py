#!/usr/bin/env python3
"""Regenerate the paper's statistics and tables from the frozen score inputs."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from publisher import fetch, verify
from figures import render
from structural_examples import verify as verify_surface_examples

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/source'
KEYS = ['antibody', 'construct']
EPITOPE_EXCLUSIONS = {'aducanumab', 'gantenerumab', 'solanezumab'}
AMYLOID = EPITOPE_EXCLUSIONS | {'anselamimab', 'donanemab', 'lecanemab'}
CLASSES = ['Amyloid-directed', 'Main similarity group', 'Short-fragment matches only',
           'No qualifying similarity']
FOLD_MISSING = {
    ('atezolizumab', 'HCST_Epitope-1-N'): 'Fewer than 10 residues after filtering',
    ('nipocalimab', 'GPC5D_Epitope-1-N'): 'Below 90% coordinate coverage',
    ('nipocalimab', 'TMM44_Epitope-1-N'): 'Fewer than 10 residues after filtering',
    ('nivolumab', 'STRA6_Epitope-2-N'): 'Fewer than 10 residues after filtering',
    ('rozanolixizumab', 'IBSP'): 'Fewer than 10 residues after filtering',
}


def read(name, **kwargs):
    return pd.read_csv(DATA / name, sep='\t', **kwargs)


def save(frame, where):
    frame.to_csv(where, sep='\t', index=False, float_format='%.12g')


def bh(p_values):
    """Return Benjamini–Hochberg adjusted values in the input order."""
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values, kind='stable')
    ordered = p_values[order] * len(order) / np.arange(1, len(order) + 1)
    result = np.empty(len(order))
    result[order] = np.minimum(1, np.minimum.accumulate(ordered[::-1])[::-1])
    return result


def library_results():
    fold = read('folddisco.tsv.gz')
    fold['construct'] = fold.antigen.replace({'PVRL4': 'NECTIN4', 'BY55': 'CD160'})
    alias = fold.antibody.eq('ociperlimab') & fold.antigen.eq('PVRL4')
    assert fold.loc[alias, 'target_uniprot'].eq('Q96NY8').all() and alias.any()
    fold.loc[alias, 'group'] = 'off_target'
    fold['available'] = fold.input_status.eq('searchable')
    fold['background'] = fold.group.eq('background')
    fold['coverage'] = fold.matched_fraction

    surface = read('dmasif.tsv.gz')
    surface['construct'] = surface.target.str.split('__', n=1).str[0].replace(
        {'PVRL4': 'NECTIN4', 'BY55': 'CD160'})
    surface['available'] = surface.status.isin(['ok', 'no_match']) & surface.score.notna()
    surface['background'] = surface.library_background
    return fold, surface


def primary(frame):
    return frame[frame.policy.eq('filtered') & ~frame.antibody.isin(EPITOPE_EXCLUSIONS)]


def tail(observed, background):
    lower = (background < observed).sum()
    equal = (background == observed).sum()
    n = len(background)
    ge = n - lower
    return n, int(ge), (ge + 1) / (n + 1), 100 * (lower + equal / 2) / n


def focal_metrics(frame, size_matched):
    """Compute exact background tails for every scorable foreground row."""
    records = []
    for _, block in frame.groupby(['policy', 'antibody', 'cutoff'], sort=False):
        focal = block[block.group.isin(['off_target', 'cognate'])].copy()
        background = block[block.background & block.available]
        for row in focal.itertuples(index=False):
            n = ge = p = percentile = np.nan
            if row.available:
                peers = background
                if size_matched:
                    # The saved analysis used ±0.3 in log10 target sample count.
                    peers = peers[np.abs(np.log10(peers.target_samples / row.target_samples)) <= 0.3]
                if len(peers) >= (5 if size_matched else 1):
                    n, ge, p, percentile = tail(row.score, peers.score.to_numpy())
            records.append({'policy': row.policy, 'antibody': row.antibody, 'cutoff': row.cutoff,
                            'construct': row.construct, 'group': row.group, 'available': row.available,
                            'background_n': n, 'background_ge': ge, 'p': p,
                            'background_percentile': percentile})
    return pd.DataFrame(records)


def focal_table(cohort, frame, tails, surface):
    frame = primary(frame)
    frame = frame[frame.cutoff.eq(5)]
    cognate = frame[frame.group.eq('cognate')].set_index('antibody').score
    off = frame[frame.group.eq('off_target') & frame.available]
    raw_fields = (['score', 'rms', 'matched', 'query_samples', 'coverage',
                   'library_rank_best', 'library_rank_worst', 'library_scorable'] if surface else
                  ['score', 'rmsd', 'matched_count', 'query_size', 'coverage',
                   'rank_best', 'rank_worst', 'rank_denominator'])
    names = ['score', 'rmsd_angstrom', 'matches', 'query_size', 'coverage',
             'rank_best', 'rank_worst', 'rank_denominator']
    off = off[KEYS + raw_fields].rename(columns=dict(zip(raw_fields, names)))
    selected = cohort[cohort.antibody.isin(cognate.index)][KEYS + ['intended_target']]
    out = selected.merge(off, how='left', validate='one_to_one', on=KEYS)
    out['cognate_score'] = out.antibody.map(cognate)
    tests = tails[tails.cutoff.eq(5) & tails.group.eq('off_target') & tails.available]
    out = out.merge(tests[KEYS + ['background_percentile', 'background_n', 'background_ge', 'p']],
                    how='left', on=KEYS, validate='one_to_one')
    out['status'] = 'scored'
    for row in out[out.score.isna()].itertuples():
        out.loc[row.Index, 'status'] = (
            'No scorable filtered surface' if surface else FOLD_MISSING[(row.antibody, row.construct)])
    return out.sort_values(['score', 'antibody', 'construct'], ascending=[False, True, True])


def surface_sensitivity(frame):
    sub = frame[frame.policy.eq('unfiltered') & frame.cutoff.eq(5)]
    metrics = ['score', 'coverage', 'size_matched_percentile', 'top100']
    columns = {}
    for label in ['cognate', 'off_target', 'background']:
        group = sub[sub.background if label == 'background' else sub.group.eq(label)]
        scores = group.groupby('antibody')[['score', 'coverage', 'background_percentile', 'top100']].mean()
        columns[label] = scores.mean().to_numpy()
    values = pd.DataFrame(columns, index=metrics)
    values.loc['size_matched_percentile', 'background'] = 50
    return values.rename_axis('metric').reset_index()


def cross_method(cohort, global_seq, tm, seq, fold, surface):
    metrics = cohort.merge(global_seq[KEYS + ['global_identity']], on=KEYS, how='left')
    metrics = metrics.merge(tm[KEYS + ['tm_on', 'tm_off', 'aligned_pairs']], on=KEYS, how='left')
    metrics = metrics.merge(seq.groupby(KEYS, as_index=False).q_bh_all_unique_tests.min().rename(
        columns={'q_bh_all_unique_tests': 'local_q'}), on=KEYS, how='left')
    detail = ['score', 'background_percentile', 'background_n', 'background_ge', 'p']
    for method, frame in [('folddisco', fold), ('dmasif', surface)]:
        metrics = metrics.merge(frame[KEYS + detail].rename(
            columns={name: f'{method}_{name}' for name in detail}),
            on=KEYS, how='left', validate='one_to_one')
    method_p = metrics[['folddisco_p', 'dmasif_p']]
    metrics['epitope_methods'] = method_p.notna().sum(axis=1)
    metrics['p_any'] = (method_p.min(axis=1) * metrics.epitope_methods).clip(upper=1)
    tested = metrics.p_any.notna()
    metrics.loc[tested, 'q_pair'] = bh(metrics.loc[tested, 'p_any'])

    primary_hit = (metrics.tm_on.ge(.5) | metrics.global_identity.ge(.2)
                   | metrics.local_q.lt(.05) | metrics.q_pair.lt(.05))
    metrics['class'] = np.select(
        [metrics.antibody.isin(AMYLOID), primary_hit, metrics.tm_off.ge(.5)],
        CLASSES[:3], default=CLASSES[3])
    metrics['epitope_scored'] = tested
    precedence = {name: index for index, name in enumerate(CLASSES)}
    metrics['precedence'] = metrics['class'].map(precedence)
    ordered = metrics.sort_values(['precedence', 'epitope_scored'], ascending=[True, False])
    antibody_classes = ordered.drop_duplicates('antibody')[['antibody', 'class', 'epitope_scored']]
    return metrics.drop(columns='precedence'), antibody_classes


def class_summary(pairs, antibodies):
    def counts(frame):
        cls = frame['class']
        none = cls.eq(CLASSES[3])
        return [
            cls.isin(CLASSES[1:3]).sum(), cls.eq(CLASSES[1]).sum(), cls.eq(CLASSES[2]).sum(),
            none.sum(), (none & frame.epitope_scored).sum(), (none & ~frame.epitope_scored).sum(),
            cls.eq(CLASSES[0]).sum(), len(frame),
        ]

    classes = ['Any resemblance criterion', *CLASSES[1:],
               'With epitope score', 'Without epitope score', CLASSES[0], 'Total']
    table = pd.DataFrame({'class': classes, 'antibodies': counts(antibodies), 'pairs': counts(pairs)})
    table['antibody_percent'] = 100 * table.antibodies / len(antibodies)
    table['pair_percent'] = 100 * table.pairs / len(pairs)
    return table


def polyreactivity(workbook, pairs, antibodies):
    assay = pd.read_excel(workbook, sheet_name='Supplementary Data 5', usecols=['INN', 'PSR', 'HIC'])
    assay['antibody'] = assay.INN.str.strip().str.lower().str.replace(' ', '-', regex=False)
    assay = antibodies.merge(assay[['antibody', 'PSR', 'HIC']], on='antibody', validate='one_to_one')
    assert len(assay) == len(antibodies)
    assay['pair_count'] = assay.antibody.map(pairs.groupby('antibody').size())
    assay['high_psr'] = pd.to_numeric(assay.PSR, errors='coerce').gt(.46)
    assay['high_hic'] = pd.to_numeric(assay.HIC, errors='coerce').gt(11.5)
    high = assay[assay.high_psr | assay.high_hic]
    table = high.groupby('class').agg(antibodies=('antibody', 'size'),
                                      pairs=('pair_count', 'sum'),
                                      antibodies_list=('antibody', lambda x: '; '.join(sorted(x))))
    table = table.reindex(CLASSES[1:] + CLASSES[:1], fill_value=0)
    table.loc[CLASSES[2], 'antibodies_list'] = ''
    table.loc['Total'] = [len(high), high.pair_count.sum(), '']
    return table.rename_axis('class').reset_index(), high


def verify_cohort(publisher_dir, cohort):
    from openpyxl import load_workbook
    from publisher import SOURCES

    books = {n: load_workbook(publisher_dir / item['name'], read_only=True, data_only=True)
             for n, item in SOURCES.items() if n > 1}
    try:
        hits = set()
        for n, start in [(4, 20), (5, 3)]:
            rows = books[n][f'Supplementary Data {n - 1}'].values
            names = next(rows)
            for i, row in enumerate(rows, 2):
                if i >= start and row[0]:
                    for antibody, value in zip(names[1:], row[1:]):
                        if isinstance(value, (int, float)) and value >= 2:
                            construct = {'PVRL4': 'NECTIN4', 'BY55': 'CD160'}.get(row[0], row[0])
                            hits.add((antibody.strip().lower().replace(' ', '-'), construct, value))
        expected = set(cohort[['antibody', 'construct', 'reap_score']].itertuples(index=False, name=None))
        assert len(hits) == 141 and expected <= hits
        assert {(a, c) for a, c, _ in hits - expected} == {('felzartamab', 'GP1BA_Domain-8-10-N')}
        antigens = books[2]['Supplementary Data 1-REAP Ag']
        assays = books[3]['Supplementary Data 2']
        assert sum(1 for row in antigens.values if row[0]) == 6173
        assert sum(1 for row in assays.values if row[0]) == 175
    finally:
        for book in books.values():
            book.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--publisher-dir', type=Path, default=ROOT / 'build/publisher')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'build')
    parser.add_argument('--offline', action='store_true', help='Use already downloaded publisher files.')
    parser.add_argument('--tables-only', action='store_true')
    args = parser.parse_args()
    manifest = json.loads((ROOT / 'data/source_manifest.json').read_text())
    for name, record in manifest['files'].items():
        with (ROOT / name).open('rb') as handle:
            if hashlib.file_digest(handle, 'sha256').hexdigest() != record['sha256']:
                raise ValueError(f'Checksum mismatch in the release input: {name}')
    output = args.output_dir
    tables = output / 'tables'
    tables.mkdir(parents=True, exist_ok=True)
    publisher = args.publisher_dir
    for number in range(2, 7):
        (verify if args.offline else fetch)(number, publisher)

    cohort = read('reap_pairs.tsv')
    verify_cohort(publisher, cohort)
    seq = read('local_sequence.tsv')
    global_seq = read('global_sequence.tsv')
    tm = read('tm_align.tsv')
    fold, surface = library_results()
    f_primary, d_primary = primary(fold), primary(surface)
    f_tails = focal_metrics(f_primary, size_matched=False)
    d_tails = focal_metrics(d_primary, size_matched=True)
    s5 = focal_table(cohort, fold, f_tails, surface=False)
    s6 = focal_table(cohort, surface, d_tails, surface=True)
    coverage = []
    for name, frame in [('Global sequence similarity', global_seq), ('Local sequence similarity', seq),
                        ('Global structural similarity', tm), ('FoldDisco', s5[s5.score.notna()]),
                        ('dMaSIF', s6[s6.score.notna()])]:
        coverage.append((name, len(frame.drop_duplicates(KEYS)), frame.antibody.nunique()))
    s1 = pd.DataFrame(coverage, columns=['method', 'pairs', 'antibodies'])
    s2 = surface_sensitivity(surface)
    s3 = read('antigen_formats.tsv')
    format_scores = read('antigen_format_scores.tsv')
    control = format_scores[~format_scores.amyloid]
    antibodies_with_antigen_alone = set(control.loc[control.category.eq('unbound_alone'), 'antibody'])
    paired = control[control.antibody.isin(antibodies_with_antigen_alone)]
    means = paired.groupby(['category', 'antibody'])[['score', 'correct_site_recovery']].mean()
    np.testing.assert_allclose(means.groupby('category').mean().sort_index(),
                               s3.set_index('category')[['score', 'correct_site_recovery']].sort_index())
    s4 = tm[tm.tm_on.gt(.5)].merge(global_seq[KEYS + ['global_identity']], on=KEYS)
    s4 = s4.merge(s5[KEYS + ['score', 'matches', 'query_size']].rename(
        columns={'score': 'folddisco_score', 'matches': 'folddisco_matches',
                 'query_size': 'folddisco_query_size'}), on=KEYS, how='left')
    s4 = s4.merge(s6[KEYS + ['score', 'rank_best', 'rank_worst']].rename(
        columns={'score': 'dmasif_score', 'rank_best': 'dmasif_rank_best',
                 'rank_worst': 'dmasif_rank_worst'}), on=KEYS, how='left')
    metrics, antibody_classes = cross_method(cohort, global_seq, tm, seq, s5, s6)
    s7 = class_summary(metrics, antibody_classes)
    s8, high = polyreactivity(publisher / 'mmc6.xlsx', metrics, antibody_classes)
    for number, table in enumerate([s1, s2, s3, s4, s5, s6, s7, s8], 1):
        save(table, tables / f'table_s{number}.tsv')
    save(metrics, tables / 'pair_metrics.tsv')
    save(high, tables / 'polyreactivity_by_antibody.tsv')
    save(f_tails, tables / 'folddisco_focal_background_tests.tsv')
    save(d_tails, tables / 'dmasif_focal_background_tests.tsv')

    significant = metrics[metrics.q_pair.lt(.05)]
    assert seq.job_key.nunique() == 202
    assert metrics.q_pair.notna().sum() == 28
    assert s5.p.notna().sum() == 25 and s6.p.notna().sum() == 28
    fold5 = f_primary[f_primary.cutoff.eq(5) & f_primary.available]
    surface5 = d_primary[d_primary.cutoff.eq(5) & d_primary.available]
    assert fold5.background.sum() == 89461
    assert fold5.group.eq('cognate').sum() == 16
    assert surface5.group.eq('cognate').sum() == 16
    assert surface5.groupby('antibody').size().eq(5971).all()
    found = f_primary[f_primary.available & f_primary.found]
    np.testing.assert_allclose(found.score, found.coverage / (1 + (found.rmsd / 2) ** 2),
                               rtol=1e-10, atol=1e-12)
    observed_cognate = surface5[surface5.group.eq('cognate')].score.median()
    assert np.isclose(observed_cognate, 0.678, atol=.0005)
    assert np.isclose(s6.score.median(), 0.274, atol=.0005)
    assert np.isclose(tm.tm_on.median(), .08424)
    assert tm.tm_on.gt(.5).sum() == 6
    assert (tm.tm_on.gt(.5) & tm.tm_off.gt(.5)).sum() == 3
    assert np.isclose(s2.loc[s2.metric.eq('score'), 'off_target'].iloc[0], .302, atol=.0005)
    verify_surface_examples()
    assert coverage == [('Global sequence similarity', 128, 45),
                        ('Local sequence similarity', 140, 46),
                        ('Global structural similarity', 108, 44), ('FoldDisco', 25, 15), ('dMaSIF', 28, 15)]
    assert len(s5) == len(s6) == 30
    assert significant[KEYS].values.tolist() == [['ociperlimab', 'NECTIN4']]
    assert np.isclose(significant.q_pair.iloc[0], .010, atol=.0005)
    assert s7[['antibodies', 'pairs']].values.tolist() == [
        [8, 9], [5, 6], [3, 3], [32, 52], [10, 22], [22, 30], [6, 79], [46, 140]]
    assert (len(high), high.pair_count.sum(), high.high_psr.sum(), high.high_hic.sum()) == (16, 79, 12, 6)
    fold_p, surface_p = (float(wilcoxon(table.groupby('antibody').background_percentile.mean() - 50).pvalue)
                         for table in [s5[s5.score.notna()], s6[s6.score.notna()]])
    assert round(fold_p, 2) == .25 and round(surface_p, 2) == .76
    summary = {'pairs': len(metrics), 'antibodies': metrics.antibody.nunique(),
               'epitope_pairs_tested': int(metrics.q_pair.notna().sum()),
               'epitope_significant': significant[KEYS + ['folddisco_p', 'dmasif_p', 'q_pair']].to_dict('records'),
               'fold_wilcoxon_p': fold_p, 'surface_wilcoxon_p': surface_p}
    (output / 'checks.json').write_text(json.dumps(summary, indent=2) + '\n')
    if not args.tables_only:
        render(output / 'figures', tm, global_seq, f_primary, d_primary, d_tails, s5)
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
