"""Fetch and verify the public Dai et al. publisher supplements."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {int(key): value for key, value in
           json.loads((ROOT / 'data/publisher_sources.json').read_text()).items()}


def verify(number, directory):
    record = SOURCES[number]
    path = directory / record['name']
    sha = hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None
    if sha != record['sha256']:
        raise ValueError(f'Missing or incorrect publisher file: {path}')
    return path


def fetch(number, directory):
    record = SOURCES[number]
    destination = directory / record['name']
    if destination.is_file():
        return verify(number, directory)
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.publisher-', dir=directory) as temp:
        temp = Path(temp)
        subprocess.run(['curl', '--fail', '--silent', '--show-error', '--location',
                        '--proto', '=https', '--retry', '2', '--max-time', '60',
                        '--output', str(temp / record['name']), record['url']], check=True)
        verify(number, temp).replace(destination)
    return destination


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'build/publisher')
    parser.add_argument('--include-supplementary-figures', action='store_true')
    args = parser.parse_args()
    for number in range(1 if args.include_supplementary_figures else 2, 7):
        print(fetch(number, args.output_dir))
