import json
import math
from pathlib import Path

import pytest

from msa_features import MSA, compute_feature_dict, compute_features, default_config, feature_names, StatsOutput
from msa_features.scoring.matrices import load_matrix

TESTS_DIR = Path(__file__).resolve().parent
EXAMPLE_DIR = TESTS_DIR / 'data'
# Full-precision features of the two MSAs in tests/data, calculated with the original sp_alternative code
# (MSA.calc_and_print_stats) before it was extracted into this package.
EXPECTED_FILE = TESTS_DIR / 'fixtures' / 'msa_features_expected.json'


def load_expected() -> dict[str, dict[str, float]]:
    with open(EXPECTED_FILE) as in_file:
        return json.load(in_file)


def test_feature_names_default_config():
    names = feature_names()
    assert len(names) == 153
    assert len(set(names)) == 153
    assert names[:3] == ['taxa_num', 'msa_length', 'constant_sites_pct']
    assert names[-1] == 'sp_CLUSTAL_WEIGHTS_diff_sum_PAM250_GO_-6_GE_-0.2'


def test_feature_names_follow_config():
    config = default_config()
    config.stats_output = {StatsOutput.ENTROPY, StatsOutput.GAPS}
    assert len(feature_names(config)) == 2 + 7 + 29


def test_features_match_pre_package_code():
    for msa_path, expected in load_expected().items():
        msa = MSA.from_fasta(EXAMPLE_DIR / msa_path)
        features = compute_feature_dict(msa, round_digits=None)
        assert list(features.keys()) == list(expected.keys())
        for name, expected_value in expected.items():
            assert float(features[name]) == pytest.approx(expected_value, rel=1e-12, abs=1e-12), (msa_path, name)


def test_compute_features_vectors():
    expected = load_expected()
    msas = [MSA.from_fasta(EXAMPLE_DIR / msa_path) for msa_path in expected]
    vectors = compute_features(msas)
    assert len(vectors) == len(msas)
    for vector, expected_values in zip(vectors, expected.values()):
        assert len(vector) == 153
        assert all(isinstance(value, float) for value in vector)
        for value, expected_value in zip(vector, expected_values.values()):
            # the default round_digits=3 matches the pipeline's CSV files
            assert value == pytest.approx(expected_value, abs=0.0005 + 1e-9)


def test_compute_features_parallel_matches_serial():
    msas = [MSA.from_fasta(EXAMPLE_DIR / msa_path) for msa_path in load_expected()]
    assert compute_features(msas, n_jobs=2) == compute_features(msas)


def test_msa_from_sequences():
    msa = MSA.from_sequences('toy', ['AC-GT-AC', 'ACAGTTAC', 'A--GTTAC', 'ACAG--AC'], ['a', 'b', 'c', 'd'])
    vector = compute_features([msa])[0]
    assert len(vector) == 153
    assert not any(math.isnan(value) for value in vector[:2])
    assert vector[:2] == [4.0, 8.0]


def test_load_matrix_is_case_insensitive():
    assert load_matrix('BLOSUM62') == load_matrix('Blosum62')
    with pytest.raises(FileNotFoundError):
        load_matrix('NO_SUCH_MATRIX')
