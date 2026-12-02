"""Check the geometry and score identities of the seven published dMaSIF examples."""

import gzip
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / 'data/source'


def verify():
    with gzip.open(DATA / 'surface_examples.json.gz', 'rt') as handle:
        cases = json.load(handle)
    for case in cases:
        row = case['result']
        distances = np.asarray(row['distances'])
        cosines = np.asarray(row['cosines'])
        normal_cosines = np.asarray(row['normal_cosines'])
        assert len(set(row['qi'])) == len(set(row['tj'])) == len(distances) == row['matched']
        assert distances.max() <= 2.0 + 1e-8
        assert normal_cosines.min() >= .5 - 1e-8
        assert np.allclose(np.asarray(row['rotation']) @ np.asarray(row['rotation']).T, np.eye(3))
        np.testing.assert_allclose(np.sqrt(np.mean(distances**2)), row['rms'], atol=1e-8)
        np.testing.assert_allclose(row['matched'] / row['query_samples'], row['coverage'], atol=1e-8)
        np.testing.assert_allclose(cosines.sum() / row['query_samples'], row['score'], atol=1e-8)
    carlumab = {case['target'].split('__')[0]: case for case in cases if case['antibody'] == 'carlumab'}
    assert carlumab['CCL11']['group'] == 'background'
    assert carlumab['CCL11']['library_rank_best'] == 2
    assert carlumab['CCL8']['library_rank_best'] == 8
    print(f'Verified {len(cases)} frozen dMaSIF placements.')


if __name__ == '__main__':
    verify()
