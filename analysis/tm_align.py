"""Rerun the saved global structural alignment cohorts with TM-align 20210520."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import re
import subprocess
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/source'


def align(job, directory, binary):
    result = subprocess.run([binary, str(directory / job['on_file']), str(directory / job['off_file'])],
                            check=True, capture_output=True, text=True).stdout
    if 'Version 20210520' not in result:
        raise ValueError('The reference results use TM-align 20210520.')
    scores = [float(value) for value in re.findall(r'^TM-score=\s*(\d+\.\d+)', result, re.M)]
    pairs = re.search(r'^Aligned length=\s*(\d+)', result, re.M)
    if len(scores) != 2 or pairs is None:
        raise RuntimeError(f'TM-align output was incomplete for {job["antibody"]}–{job["construct"]}')
    for index, side in enumerate(['tm_on', 'tm_off']):
        if abs(scores[index] - float(job[side])) > 1e-4:
            raise ValueError(f'{job["policy"]} {job["antibody"]}–{job["construct"]}: '
                             f'{side} was {scores[index]}, expected {job[side]}')
    if int(pairs.group(1)) != int(job['aligned_pairs']):
        raise ValueError(f'Matched residue count changed for {job["antibody"]}–{job["construct"]}')
    return {'policy': job['policy'], 'antibody': job['antibody'], 'construct': job['construct'],
            'tm_on': scores[0], 'tm_off': scores[1], 'aligned_pairs': int(pairs.group(1))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', default='TMalign')
    parser.add_argument('--output', type=Path, default=ROOT / 'build/tm_align.tsv')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--smoke', action='store_true', help='Run only the two carlumab–CCL8 pairs.')
    args = parser.parse_args()
    with (DATA / 'tm_jobs.tsv').open() as stream:
        jobs = list(csv.DictReader(stream, delimiter='\t'))
    if args.smoke:
        jobs = [row for row in jobs if (row['antibody'], row['construct']) == ('carlumab', 'CCL8')]

    with tempfile.TemporaryDirectory(prefix='reap-tm-') as temp, ZipFile(DATA / 'tm_coordinates.zip') as archive:
        directory = Path(temp).resolve()
        for name in sorted({job[column] for job in jobs for column in ['on_file', 'off_file']}):
            path = directory / name
            if not path.resolve().is_relative_to(directory):
                raise ValueError(f'Illegal coordinate archive path: {name}')
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(archive.read(name))
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(lambda job: align(job, directory, args.binary), jobs))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, list(results[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    print(f'Verified {len(results)} TM-align comparisons.')


if __name__ == '__main__':
    main()
