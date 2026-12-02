"""Generate quantitative panels and assemble the frozen visual examples."""

from pathlib import Path
import shutil

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Patch
import numpy as np

ASSETS = Path(__file__).resolve().parents[1] / 'data/figures'
GROUPS = ('cognate', 'off_target', 'background')
LABELS = ('Cognate', 'REAP off-target', 'Library background')
COLORS = ('#31679a', '#ce7343', '#858990')
TM_COLORS = ('#16805b', '#7555a5', '#eac768')
CUTOFFS = list(range(3, 9))


def figure_one(path, tm, seq):
    values = tm.merge(seq[['antibody', 'construct', 'global_identity']],
                      on=['antibody', 'construct'], validate='one_to_one')
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout='constrained')
    high = values.tm_on.gt(.5)
    a.scatter(values.loc[~high, 'global_identity'], values.loc[~high, 'tm_on'],
              color='#bbc7d0', s=14)
    a.scatter(values.loc[high, 'global_identity'], values.loc[high, 'tm_on'],
              color='#31679a', s=22)
    points = b.scatter(values.tm_on, values.tm_off, c=values.off_length,
                       cmap='viridis', norm=LogNorm(vmin=10, vmax=1000), s=20)
    fig.colorbar(points, ax=b, label='Off-target coordinate length')
    x_offsets = {('ociperlimab', 'NECTIN4'): (8, 16), ('fletikumab', 'IL19'): (0, 22),
                 ('carlumab', 'CCL8'): (8, 17), ('tralokinumab', 'IL4'): (6, -14),
                 ('otelixizumab', 'IFNGR1'): (18, 3), ('ociperlimab', 'SGCA'): (14, -19)}
    y_offsets = {('ociperlimab', 'NECTIN4'): (4, 13), ('fletikumab', 'IL19'): (2, 13),
                 ('carlumab', 'CCL8'): (-14, -16), ('tralokinumab', 'IL4'): (-12, -13),
                 ('otelixizumab', 'IFNGR1'): (0, 14), ('ociperlimab', 'SGCA'): (-14, -19)}
    for row in values[high].itertuples():
        key = row.antibody, row.construct
        text = row.query_structure_id.split('__', 1)[0] + ' → ' + row.construct
        for axis, xy, offsets in [(a, (row.global_identity, row.tm_on), x_offsets),
                                  (b, (row.tm_on, row.tm_off), y_offsets)]:
            axis.annotate(text, xy, xytext=offsets[key], textcoords='offset points',
                          fontsize=7.5, ha='left' if offsets[key][0] >= 0 else 'right',
                          arrowprops={'arrowstyle': '-', 'lw': .65, 'color': '#526572'})
    a.set(xlabel='Global sequence identity (including gaps)', ylabel='On-target TM-score')
    b.set(xlabel='On-target TM-score', ylabel='Off-target TM-score')
    a.set_title('A   Sequence identity versus on-target TM', loc='left', fontsize=11)
    b.set_title('B   Both length normalizations', loc='left', fontsize=11)
    for axis in (a, b):
        axis.axhline(.5, color='#8c949b', linestyle=':', linewidth=1)
        axis.set(xlim=(-.02, 1.04), ylim=(-.02, 1.04))
    b.axvline(.5, color='#8c949b', linestyle=':', linewidth=1)
    fig.suptitle('Sequence and structural similarity between intended and off-target antigens',
                 fontsize=13, fontweight='bold')
    fig.savefig(path)
    plt.close(fig)


def saved_panels(path, number, tm, fold):
    configs = {
        2: [('carlumab', 'CCL2', 'CCL8'), ('tralokinumab', 'IL13', 'IL4'),
            ('codrituzumab', 'GPC3', 'BDKBR1'), ('oleclumab', 'NT5E', 'TMG2_Epitope-1')],
        4: [('carlumab', 'CCL2', 'CCL8'), ('ociperlimab', 'TIGIT', 'NECTIN4'),
            ('ustekinumab', 'IL12B', 'AGRN'), ('garadacimab', 'F12', 'GHRHR')],
    }
    legend = (('Intended target', 'Off-target', 'Mapped cognate epitope (5 Å)') if number == 2 else
              ('Matched reference epitope', 'Matched off-target', 'Unmatched epitope residues'))
    tm = tm.set_index(['antibody', 'construct'])
    fold = fold.set_index(['antibody', 'construct'])
    fig, axes = plt.subplots(1, 4, figsize=(12, 4.1))
    fig.suptitle('Full-fold and partial structural matches' if number == 2
                 else 'Selected off-target epitope alignments', fontsize=14, fontweight='bold')
    fig.legend([Patch(color=color) for color in TM_COLORS], legend,
               loc='upper center', bbox_to_anchor=(.5, .91), ncol=3, frameon=False)
    for ax, (antibody, intended, construct), letter in zip(axes, configs[number], 'ABCD'):
        key = antibody, construct
        t = tm.loc[key]
        ax.axis('off')
        panel = ax.inset_axes([.02, .22, .96, .64])
        panel.imshow(plt.imread(ASSETS / f'figure{number}{letter}.png'))
        panel.axis('off')
        ax.text(.5, .98, f'{letter}  {antibody.capitalize()}\n{intended} → {construct}',
                transform=ax.transAxes, ha='center', va='top', fontsize=10)
        if number == 2:
            text = (f'TM (on/off) = {t.tm_on:.3f}/{t.tm_off:.3f}\n'
                    f'Length (on/off) = {t.on_length}/{t.off_length}\n'
                    f'Aligned residues = {t.aligned_pairs}')
        else:
            f = fold.loc[key]
            text = (f'Score = {f.score:.3f}\n'
                    f'RMSD = {f.rmsd_angstrom:.2f} Å · Matched = {int(f.matches)}/{int(f.query_size)}\n'
                    f'Background percentile = {f.background_percentile:.2f}\n'
                    f'TM (on/off) = {t.tm_on:.3f}/{t.tm_off:.3f}')
        ax.text(.5, .15, text, transform=ax.transAxes, ha='center', va='top', fontsize=8.6)
    fig.subplots_adjust(left=.045, right=.965, top=.82, bottom=.07, wspace=.18)
    fig.savefig(path, bbox_inches='tight', pad_inches=.19)
    plt.close(fig)


def distribution_panels(path, frame, method, tails=None):
    frame = frame[frame.available].copy()
    frame.loc[frame.background, 'group'] = 'background'
    frame = frame[frame.group.isin(GROUPS)]
    if method == 'FoldDisco':
        metrics = [('rmsd', 'Matched Cα+Cβ RMSD (Å)'), ('coverage', 'Epitope coverage'),
                   ('matched_count', 'Matched residue count'), ('found', 'Fraction with a match')]
    else:
        focal = tails[tails.group.isin(['cognate', 'off_target'])][
            ['antibody', 'construct', 'cutoff', 'background_percentile']]
        frame = frame.drop(columns='background_percentile').merge(
            focal, on=['antibody', 'construct', 'cutoff'], how='left', validate='many_to_one')
        frame.loc[frame.background, 'background_percentile'] = np.nan
        metrics = [('score', 'Whole-epitope similarity'), ('coverage', 'Query surface coverage'),
                   ('background_percentile', 'Size-matched background percentile'),
                   ('top100', 'Fraction retrieved in the top 100')]

    plot_groups = {
        (label, cutoff): block for (label, cutoff), block in frame.groupby(['group', 'cutoff'])
    }
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.3), layout='constrained')
    for ax, (metric, ylabel), letter in zip(axes.flat, metrics, 'ABCD'):
        for index, (group, color) in enumerate(zip(GROUPS, COLORS)):
            positions = np.array(CUTOFFS) + (index - 1) * .24
            values = [plot_groups[(group, cutoff)][metric].dropna().to_numpy(dtype=float)
                      for cutoff in CUTOFFS]
            if letter == 'D':
                ax.bar(positions, [values_at_cutoff.mean() for values_at_cutoff in values],
                       width=.19, color=color, alpha=.8)
            elif any(len(x) for x in values):
                ax.boxplot(values, positions=positions, widths=.17, showfliers=False, whis=(0, 100),
                           manage_ticks=False, patch_artist=True,
                           boxprops={'facecolor': color, 'edgecolor': color, 'alpha': .28},
                           capprops={'color': color}, whiskerprops={'color': color},
                           medianprops={'color': color, 'linewidth': 1.5})
                if group != 'background':
                    for position, sample in zip(positions, values):
                        jitter = np.linspace(-.06, .06, len(sample))
                        ax.scatter(position + jitter, sample, color=color, s=8, alpha=.6, linewidths=0)
        if metric == 'background_percentile':
            ax.axhline(50, color=COLORS[-1], linestyle=':', linewidth=1)
        ax.set(xticks=CUTOFFS, xlim=(2.6, 8.4), xlabel='Epitope contact cutoff (Å)', ylabel=ylabel)
        ax.set_title(letter, loc='left', fontweight='bold')
    axes[0, 0].legend([Patch(facecolor=color) for color in COLORS], LABELS,
                      loc='best', frameon=False, fontsize=9)
    title = 'structural' if method == 'FoldDisco' else 'surface'
    fig.suptitle(f'Epitope {title} similarity across contact cutoffs', fontsize=16, fontweight='bold')
    fig.savefig(path)
    plt.close(fig)


def render(output, tm, seq, fold, surface, surface_tails, fold_table):
    output.mkdir(parents=True, exist_ok=True)
    figure_one(output / 'figure1.pdf', tm, seq)
    saved_panels(output / 'figure2.pdf', 2, tm, fold_table)
    distribution_panels(output / 'figure3.pdf', fold, 'FoldDisco')
    saved_panels(output / 'figure4.pdf', 4, tm, fold_table)
    distribution_panels(output / 'figure5.pdf', surface, 'dMaSIF', surface_tails)
    for name in ['figure6.png', 'figureS1.png']:
        shutil.copyfile(ASSETS / name, output / name)
