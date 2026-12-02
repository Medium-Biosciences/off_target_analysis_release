"""Recompute BLOSUM62 global identity and the two local nulls from saved sequence inputs."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
from pathlib import Path
import random

import pandas as pd
import Bio
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/source"


# Alignment, shuffling, and correction routines from the original analysis.
def digest(data):
    return hashlib.sha256(data).hexdigest()

def make_aligner(matrix="BLOSUM62"):
    aligner = PairwiseAligner(mode="local")
    aligner.substitution_matrix = substitution_matrices.load(matrix)
    # Biopython: gap(k) = open + (k-1)*extend. PAM30 therefore reproduces
    # NCBI's 9+1*k convention with open=-10, extend=-1.
    aligner.open_gap_score = -11 if matrix == "BLOSUM62" else -10
    aligner.extend_gap_score = -1
    aligner.epsilon = 1e-6
    return aligner

def alignment_details(on, off, matrix="BLOSUM62"):
    aligner = make_aligner(matrix)
    alignments = iter(aligner.align(on, off))
    alignment = next(alignments, None)
    if alignment is None:
        return {"score": 0.0, "alignment_columns": 0, "residue_pairs": 0,
                "identities": 0, "positive_substitutions": 0, "gap_columns": 0,
                "gap_runs": 0, "identity_percent": 0.0, "similarity_percent": 0.0,
                "on_start": None, "on_end": None, "off_start": None, "off_end": None,
                "on_coverage_percent": 0.0, "off_coverage_percent": 0.0,
                "on_residue_pair_coverage_percent": 0.0, "off_residue_pair_coverage_percent": 0.0,
                "on_aligned": "", "off_aligned": "", "match_line": "", "tied_optimum": False}
    coordinates = alignment.coordinates.tolist()
    a, b = [], []
    for i in range(len(coordinates[0]) - 1):
        x, xx = coordinates[0][i:i + 2]
        y, yy = coordinates[1][i:i + 2]
        if xx > x and yy > y:
            assert xx - x == yy - y
            a.append(on[x:xx]); b.append(off[y:yy])
        elif xx > x:
            a.append(on[x:xx]); b.append("-" * (xx - x))
        else:
            a.append("-" * (yy - y)); b.append(off[y:yy])
    a, b = "".join(a), "".join(b)
    matrix_data = aligner.substitution_matrix
    paired = [(x, y) for x, y in zip(a, b) if "-" not in (x, y)]
    identities = sum(x == y for x, y in paired)
    positive = sum(matrix_data[x, y] > 0 for x, y in paired)
    score, gap_runs, previous_gap = 0.0, 0, None
    for x, y in zip(a, b):
        gap = "on" if x == "-" else "off" if y == "-" else None
        if gap:
            score += aligner.extend_gap_score if gap == previous_gap else aligner.open_gap_score
            gap_runs += gap != previous_gap
        else:
            score += matrix_data[x, y]
        previous_gap = gap
    assert abs(score - alignment.score) < 1e-6, "Independent score reconstruction failed"
    on_start, on_end = coordinates[0][0], coordinates[0][-1]
    off_start, off_end = coordinates[1][0], coordinates[1][-1]
    assert a.replace("-", "") == on[on_start:on_end]
    assert b.replace("-", "") == off[off_start:off_end]
    return {"score": float(alignment.score), "alignment_columns": len(a),
            "residue_pairs": len(paired), "identities": identities,
            "positive_substitutions": positive, "gap_columns": len(a) - len(paired),
            "gap_runs": gap_runs, "identity_percent": 100 * identities / len(a),
            "similarity_percent": 100 * positive / len(a),
            "on_start": on_start + 1, "on_end": on_end,
            "off_start": off_start + 1, "off_end": off_end,
            "on_coverage_percent": 100 * (on_end - on_start) / len(on),
            "off_coverage_percent": 100 * (off_end - off_start) / len(off),
            "on_residue_pair_coverage_percent": 100 * len(paired) / len(on),
            "off_residue_pair_coverage_percent": 100 * len(paired) / len(off),
            "on_aligned": a, "off_aligned": b,
            "match_line": "".join("|" if x == y else ":" if "-" not in (x, y) and matrix_data[x, y] > 0 else " " for x, y in zip(a, b)),
            "tied_optimum": next(alignments, None) is not None}

def shuffled(sequence, rng, window=0):
    chars = list(sequence)
    if not window:
        rng.shuffle(chars)
        return "".join(chars)
    for start in range(0, len(chars), window):
        block = chars[start:start + window]
        rng.shuffle(block)
        chars[start:start + window] = block
    return "".join(chars)

def job_key(on, off):
    return digest((on + "\n" + off).encode())

def compute_job(job):
    key, on, off, repeats, seed = job
    result = alignment_details(on, off)
    aligner = make_aligner()
    nulls = {}
    for label, window in [("global_shuffle", 0), ("window10_shuffle", 10)]:
        rng = random.Random(int(digest(f"{seed}:{key}:{label}".encode())[:16], 16))
        counts = Counter(aligner.score(on, shuffled(off, rng, window)) for _ in range(repeats))
        exceed = sum(n for score, n in counts.items() if score >= result["score"] - 1e-6)
        nulls[label] = {"exceedances": exceed, "replicates": repeats,
                       "p_value": (1 + exceed) / (1 + repeats),
                       "score_histogram": [[score, counts[score]] for score in sorted(counts)]}
    result["p_global_shuffle"] = nulls["global_shuffle"]["p_value"]
    result["p_window10_shuffle"] = nulls["window10_shuffle"]["p_value"]
    result["p_conservative"] = max(result["p_global_shuffle"], result["p_window10_shuffle"])
    return key, result, nulls

def bh_adjust(p_values):
    ordered = sorted(p_values, key=lambda k: (p_values[k], k))
    adjusted, running = {}, 1.0
    for rank in range(len(ordered), 0, -1):
        key = ordered[rank - 1]
        running = min(running, p_values[key] * len(ordered) / rank)
        adjusted[key] = running
    return adjusted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'build/sequence')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--smoke', action='store_true',
                        help='Use one pair and 19 shuffles to exercise the permutation code.')
    args = parser.parse_args()
    if Bio.__version__ != '1.86':
        raise RuntimeError('Biopython 1.86 is required for the saved alignment contract.')
    args.output_dir.mkdir(parents=True, exist_ok=True)
    global_pairs = pd.read_csv(DATA / 'global_sequence.tsv', sep='\t')
    aligner = make_aligner()
    aligner.mode = 'global'
    for row in global_pairs.itertuples(index=False):
        alignment = aligner.align(row.on_crop_sequence, row.off_crop_sequence)[0]
        identities = alignment.counts().identities
        assert (identities, alignment.shape[1]) == (row.identical_residues, row.alignment_columns)
    global_pairs.drop(columns=['on_crop_sequence', 'off_crop_sequence']).to_csv(
        args.output_dir / 'global_identity.tsv', sep='\t', index=False)

    local = pd.read_csv(DATA / 'local_sequence_inputs.tsv', sep='\t')
    expected = pd.read_csv(DATA / 'local_sequence.tsv', sep='\t').drop_duplicates('job_key').set_index('job_key')
    assert len(local) == len(expected) == 202
    jobs = []
    for row in (local.head(1) if args.smoke else local).itertuples(index=False):
        assert row.job_key == job_key(row.on_sequence, row.off_sequence)
        jobs.append((row.job_key, row.on_sequence, row.off_sequence, 19 if args.smoke else 9999, 20261117))
    if args.smoke:
        results = [compute_job(jobs[0])]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(compute_job, jobs))
    adjusted = bh_adjust({key: result['p_conservative'] for key, result, _ in results})
    output = []
    for key, result, _ in results:
        result['job_key'] = key
        result['q_bh_all_unique_tests'] = adjusted[key]
        reference = expected.loc[key]
        metrics = ['score', 'alignment_columns', 'identities', 'residue_pairs']
        if not args.smoke:
            metrics += ['p_global_shuffle', 'p_window10_shuffle', 'p_conservative', 'q_bh_all_unique_tests']
        assert all(abs(result[name] - reference[name]) < 1e-9 for name in metrics), key
        output.append(result)
    pd.DataFrame(output).to_csv(args.output_dir / 'local_alignment.tsv', sep='\t', index=False)
    print(f'Verified {len(global_pairs)} global alignments and ran {len(results)} local jobs.')


if __name__ == '__main__':
    main()
