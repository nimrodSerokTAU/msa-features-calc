def round_feature_value(value, round_digits: int | None = 3):
    # Only plain Python floats are rounded; ints and numpy scalars are returned as they are.
    if round_digits is not None and type(value) == float:
        return round(value, round_digits)
    return value


class BasicStats:
    code: str
    taxa_num: int
    msa_length: int
    ordered_col_names: list[str]

    def __init__(self, code: str, taxa_num: int, msa_length: int, ordered_col_names: list[str]):
        self.code = code
        self.taxa_num = taxa_num
        self.msa_length = msa_length
        self.ordered_col_names = ordered_col_names

    def get_my_features_as_list(self, round_digits: int | None = 3) -> list:
        attrs = vars(self)
        return [round_feature_value(attrs[col_name], round_digits) for col_name in self.ordered_col_names]

    def get_ordered_col_names(self) -> list[str]:
        return self.ordered_col_names
