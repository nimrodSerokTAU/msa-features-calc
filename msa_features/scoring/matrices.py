from functools import lru_cache
from importlib import resources

from msa_features.utils import parse_matching_matrix


def available_matrices() -> list[str]:
    data_dir = resources.files('msa_features') / 'data'
    return sorted(entry.name[:-len('.txt')] for entry in data_dir.iterdir() if entry.name.endswith('.txt'))


@lru_cache(maxsize=None)
def load_matrix(matrix_name: str) -> tuple[list[list[int]], dict[str, int]]:
    """Load a substitution matrix shipped in msa_features/data, e.g. 'BLOSUM62' or 'PAM250'.
    The name is matched case-insensitively so 'BLOSUM62' and 'Blosum62' both find Blosum62.txt on any OS.
    Results are cached; callers must not modify the returned matrix or dict."""
    wanted = f'{matrix_name}.txt'.lower()
    data_dir = resources.files('msa_features') / 'data'
    for entry in data_dir.iterdir():
        if entry.name.lower() == wanted:
            with entry.open('r') as in_file:
                return parse_matching_matrix(in_file)
    raise FileNotFoundError(f"Unknown substitution matrix '{matrix_name}'. Available: {available_matrices()}")
