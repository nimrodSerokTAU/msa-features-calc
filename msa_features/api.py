"""Feature extraction for MSAs: the 153 features that the sp_alternative pipeline writes to its stats CSVs
(basic, entropy, gaps, k-mer, NJ tree, SP and weighted SP), returned as one vector per MSA."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from typing import Iterable

from msa_features.config import Configuration
from msa_features.enums import StatsOutput, WeightMethods, SopCalcTypes
from msa_features.evo_model import EvoModel
from msa_features.msa import MSA
from msa_features.scoring.sp_score import SPScore
from msa_features.stats.basic import BasicStats, round_feature_value
from msa_features.stats.entropy import EntropyStats
from msa_features.stats.gaps import GapStats
from msa_features.stats.kmer import KMerStats
from msa_features.stats.sop import SopStats
from msa_features.stats.tree import TreeStats
from msa_features.stats.w_sop import WSopStats

BASIC_COL_NAMES = ['code', 'taxa_num', 'msa_length']

DEFAULT_MODELS: tuple[tuple[int, float, str], ...] = (
    (-10, -0.5, 'BLOSUM62'), (-6, -0.5, 'BLOSUM62'),
    (-10, -1, 'BLOSUM62'), (-6, -1, 'BLOSUM62'),
    (-10, -0.2, 'BLOSUM62'), (-6, -0.2, 'BLOSUM62'),
    (-10, -0.5, 'PAM250'), (-6, -0.5, 'PAM250'),
    (-10, -1, 'PAM250'), (-6, -1, 'PAM250'),
    (-10, -0.2, 'PAM250'), (-6, -0.2, 'PAM250'),
)


def default_config() -> Configuration:
    """The configuration used by test_calc_all_features: 12 scoring models, 4 sequence weightings and K = 5, 10, 20."""
    return Configuration(
        models_list=[EvoModel(go, ge, matrix) for go, ge, matrix in DEFAULT_MODELS],
        sop_clac_type=SopCalcTypes.EFFICIENT,
        additional_weights={
            WeightMethods.HENIKOFF_WG,
            WeightMethods.HENIKOFF_WOG,
            WeightMethods.CLUSTAL_MID_ROOT,
            WeightMethods.CLUSTAL_DIFFERENTIAL_SUM,
        },
        k_values=[5, 10, 20],
        stats_output={StatsOutput.ALL},
    )


@dataclass
class FeatureGroup:
    """One block of features, matching one CSV file of the sp_alternative pipeline.
    values are unrounded and start with the MSA code, like col_names."""
    name: str
    col_names: list[str]
    values: list | None
    model_name: str | None = None
    go_cost: float | None = None
    ge_cost: float | None = None
    k_value: int | None = None

    def get_values(self, round_digits: int | None = 3) -> list:
        return [round_feature_value(value, round_digits) for value in self.values]


def build_sp_models(config: Configuration) -> list[SPScore]:
    return [SPScore(evo_model) for evo_model in config.models]


def _is_wanted(config: Configuration, stats_output: StatsOutput) -> bool:
    return len({StatsOutput.ALL, stats_output}.intersection(config.stats_output)) > 0


def _build_groups(msa: MSA | None, config: Configuration, sp_models: list[SPScore]) -> list[FeatureGroup]:
    """Builds the feature groups in output order. With msa=None only the column names are filled in."""
    compute = msa is not None
    code, taxa_num, msa_length = (msa.dataset_name, msa.get_taxa_num(), msa.get_msa_len()) if compute else ('', 0, 0)
    sequences = msa.sequences if compute else []
    groups: list[FeatureGroup] = []

    basic_stats = BasicStats(code, taxa_num, msa_length, BASIC_COL_NAMES)
    groups.append(FeatureGroup('basic_stats', basic_stats.get_ordered_col_names(),
                               basic_stats.get_my_features_as_list(None) if compute else None))

    if _is_wanted(config, StatsOutput.ENTROPY):
        entropy_stats = EntropyStats(code, taxa_num, msa_length)
        if compute:
            entropy_stats.calc_entropy(sequences)
        groups.append(FeatureGroup(StatsOutput.ENTROPY.value, entropy_stats.get_ordered_col_names(),
                                   entropy_stats.get_my_features_as_list(None) if compute else None))

    if _is_wanted(config, StatsOutput.GAPS):
        gaps_stats = GapStats(code, taxa_num, msa_length)
        if compute:
            gaps_stats.calc_gaps_values(sequences)
        groups.append(FeatureGroup(StatsOutput.GAPS.value, gaps_stats.get_ordered_col_names(),
                                   gaps_stats.get_my_features_as_list(None) if compute else None))

    if _is_wanted(config, StatsOutput.K_MER):
        for k_value in list(config.k_values):
            k_mer_stats = KMerStats(code, taxa_num, msa_length, k_value)
            if compute:
                k_mer_stats.set_k_mer_features(sequences)
            groups.append(FeatureGroup(StatsOutput.K_MER.value, k_mer_stats.get_ordered_col_names_with_k_value(),
                                       k_mer_stats.get_my_features_as_list(None) if compute else None,
                                       k_value=k_value))

    if _is_wanted(config, StatsOutput.TREE):
        tree_stats = TreeStats(code, taxa_num, msa_length)
        if compute:
            msa.build_nj_tree()
            tree_stats.set_tree_stats(msa.tree.get_branches_lengths_list(), msa.tree, msa.sequences, msa.seq_names)
        groups.append(FeatureGroup(StatsOutput.TREE.value, tree_stats.get_ordered_col_names(),
                                   tree_stats.get_my_features_as_list(None) if compute else None))

    if _is_wanted(config, StatsOutput.SP):
        for sp in sp_models:
            sop_stats = SopStats(code, taxa_num, msa_length)
            if compute:
                sop_stats.set_my_sop_score_parts(sp, sequences)
            groups.append(FeatureGroup(
                StatsOutput.SP.value,
                sop_stats.get_ordered_col_names_with_model(sp.model_name, sp.go_cost, sp.ge_cost),
                sop_stats.get_my_features_as_list(None) if compute else None,
                model_name=sp.model_name, go_cost=sp.go_cost, ge_cost=sp.ge_cost))

    if _is_wanted(config, StatsOutput.W_SP):
        w_sop_stats = WSopStats(code, taxa_num, msa_length)
        if compute:
            if not _is_wanted(config, StatsOutput.TREE):
                msa.build_nj_tree()
            # Sequence weights don't depend on the scoring model, so they are calculated once per MSA.
            w_sop_stats.calc_seq_weights(config.additional_weights, msa.sequences, msa.seq_names, msa.tree)
        for sp in sp_models:
            if compute:
                w_sop_stats.calc_w_sp(sequences, sp)
            groups.append(FeatureGroup(
                StatsOutput.W_SP.value,
                w_sop_stats.get_ordered_col_names_with_model(sp.model_name, sp.go_cost, sp.ge_cost),
                w_sop_stats.get_my_features_as_list(None) if compute else None,
                model_name=sp.model_name, go_cost=sp.go_cost, ge_cost=sp.ge_cost))
    return groups


def compute_feature_groups(msa: MSA, config: Configuration | None = None,
                           sp_models: list[SPScore] | None = None) -> list[FeatureGroup]:
    """Calculates the features of one MSA, grouped as the pipeline's CSV files.
    When tree or weighted-SP features are requested this also sets msa.tree to the MSA's NJ tree."""
    config = config if config is not None else default_config()
    sp_models = sp_models if sp_models is not None else build_sp_models(config)
    return _build_groups(msa, config, sp_models)


def _merge_groups(groups: list[FeatureGroup], round_digits: int | None) -> dict[str, object]:
    # Each group starts with the MSA code (named 'code', 'code_K5', 'code_BLOSUM62_GO_-10_GE_-0.5', ...), which is
    # skipped. Columns that repeat across groups (the model-agnostic SP counts) are kept once, at their first position.
    merged: dict[str, object] = {}
    for group in groups:
        values = group.get_values(round_digits) if group.values is not None else [None] * len(group.col_names)
        for col_name, value in list(zip(group.col_names, values))[1:]:
            if col_name not in merged:
                merged[col_name] = value
    return merged


def feature_names(config: Configuration | None = None) -> list[str]:
    """The feature names in vector order (153 names for the default configuration)."""
    config = config if config is not None else default_config()
    sp_models = [_NamesOnlyModel(evo_model) for evo_model in config.models]
    return list(_merge_groups(_build_groups(None, config, sp_models), None).keys())


def compute_feature_dict(msa: MSA, config: Configuration | None = None, sp_models: list[SPScore] | None = None,
                         round_digits: int | None = 3) -> dict[str, object]:
    """{feature name: value} for one MSA, in feature_names() order.
    round_digits=3 matches the pipeline's CSV output; None keeps full precision."""
    return _merge_groups(compute_feature_groups(msa, config, sp_models), round_digits)


def _compute_vector(args) -> list[float]:
    msa, config, round_digits = args
    feature_dict = compute_feature_dict(msa, config, build_sp_models(config), round_digits)
    return [float(value) for value in feature_dict.values()]


def compute_features(msas: Iterable[MSA], config: Configuration | None = None, round_digits: int | None = 3,
                     n_jobs: int = 1) -> list[list[float]]:
    """One feature vector per MSA, ordered as feature_names(config).
    n_jobs > 1 calculates MSAs in parallel processes; on Windows call it under `if __name__ == '__main__':`."""
    config = config if config is not None else default_config()
    msas = list(msas)
    if n_jobs == 1:
        sp_models = build_sp_models(config)
        return [[float(value) for value in compute_feature_dict(msa, config, sp_models, round_digits).values()]
                for msa in msas]
    with ProcessPoolExecutor(max_workers=n_jobs) as executor:
        return list(executor.map(_compute_vector, [(msa, config, round_digits) for msa in msas]))


class _NamesOnlyModel:
    """Stands in for SPScore when only column names are needed, so no matrix is loaded."""

    def __init__(self, evo_model: EvoModel):
        self.model_name = evo_model.name
        self.go_cost = evo_model.go_cost
        self.ge_cost = evo_model.ge_cost
