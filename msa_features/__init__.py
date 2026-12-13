"""Calculates MSA features (basic, entropy, gaps, k-mer, NJ tree, SP and weighted SP) as vectors.

    from msa_features import MSA, compute_features, feature_names

    msas = [MSA.from_fasta(path) for path in paths]
    vectors = compute_features(msas)   # one list of 153 values per MSA
    names = feature_names()            # the 153 feature names, in vector order
"""
from msa_features.api import (
    DEFAULT_MODELS,
    FeatureGroup,
    build_sp_models,
    compute_feature_dict,
    compute_feature_groups,
    compute_features,
    default_config,
    feature_names,
)
from msa_features.config import Configuration
from msa_features.enums import StatsOutput, WeightMethods
from msa_features.evo_model import EvoModel
from msa_features.msa import MSA

__all__ = [
    'MSA', 'EvoModel', 'Configuration', 'StatsOutput', 'WeightMethods', 'DEFAULT_MODELS', 'FeatureGroup',
    'default_config', 'build_sp_models', 'feature_names', 'compute_features', 'compute_feature_dict',
    'compute_feature_groups',
]
