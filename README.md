# msa-features

Calculates the MSA features of the sp_alternative project as one vector per MSA. With the default configuration (the one in `test_calc_all_features`) each vector has 153 values:

| Group | Features |
|---|---|
| Basic | `taxa_num`, `msa_length` |
| Entropy | 7 |
| Gaps | 29 |
| k-mer, K = 5, 10, 20 | 5 per K |
| NJ tree (branch lengths, parsimony) | 12 |
| SP, 12 models (BLOSUM62 / PAM250 × GO -10, -6 × GE -0.5, -1, -0.2) | 8 shared counts, 4 per matrix, 2 per model |
| Weighted SP (Henikoff with / without gaps, Clustal mid-root / differential-sum root) | 4 per model |

Labels that need the true MSA (distances, RF) are not part of the package.

## Install

```
pip install "git+https://github.com/nimrodSerokTAU/msa-features-calc.git"
# or from a local clone
pip install .
```

## Test

```
pip install -e ".[test]"
pytest
```

## Use

```python
from msa_features import MSA, compute_features, feature_names

msas = [MSA.from_fasta(path) for path in paths]
# or MSA.from_sequences('name', sequences, seq_names)

vectors = compute_features(msas)   # list of 153-value lists
names = feature_names()            # the 153 names, in vector order
```

- `round_digits=3` (default) rounds the values as the pipeline's CSV files do. Pass `None` for full precision.
- `n_jobs=4` calculates MSAs in parallel processes. On Windows, call it under `if __name__ == '__main__':`.
- `compute_feature_dict(msa)` returns `{name: value}` for one MSA.
- To change models, K values, weightings or feature groups, change `default_config()` and pass it as `config=`.
