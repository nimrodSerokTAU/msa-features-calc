from pathlib import Path

from msa_features.trees.neighbor_joining import NeighborJoining
from msa_features.trees.node import Node
from msa_features.trees.unrooted_tree import UnrootedTree
from msa_features.utils import calc_kimura_distance_from_other


class MSA:
    dataset_name: str
    sequences: list[str]
    seq_names: list[str]
    tree: UnrootedTree

    def __init__(self, dataset_name: str):
        self.dataset_name = dataset_name
        self.sequences = []
        self.seq_names = []

    @classmethod
    def from_fasta(cls, file_path: Path | str, dataset_name: str | None = None):
        file_path = Path(file_path)
        msa = cls(dataset_name if dataset_name is not None else file_path.name)
        msa.read_me_from_fasta(file_path)
        return msa

    @classmethod
    def from_sequences(cls, dataset_name: str, sequences: list[str], seq_names: list[str]):
        msa = cls(dataset_name)
        msa.set_sequences_to_me(sequences, seq_names)
        return msa

    def add_sequence_to_me(self, sequence: str, seq_name: str):
        self.sequences.append(sequence)
        self.seq_names.append(seq_name)

    def set_sequences_to_me(self, sequences: list[str], seq_names: list[str]):
        self.sequences = sequences.copy()
        self.seq_names = seq_names.copy()

    def read_me_from_fasta(self, file_path: Path):
        seq: str = ''
        seq_name: str = ''
        with open(file_path, 'r') as in_file:
            for line in in_file:
                line = line.strip()
                if len(line) == 0:
                    self.add_sequence_to_me(seq, seq_name)
                    return
                if line[0] == '>':
                    if len(seq) > 0:
                        self.add_sequence_to_me(seq, seq_name)
                        seq = ''
                    seq_name = line[1:]
                else:
                    seq += line
        if len(seq) > 0:
            self.add_sequence_to_me(seq, seq_name)

    def order_sequences(self, ordered_seq_names: list[str]):
        names_dict: dict[str, int] = {}
        for index, name in enumerate(self.seq_names):
            names_dict[name] = index
        ordered_seq: list[str] = []
        for seq_name in ordered_seq_names:
            current_index: int = names_dict[seq_name]
            ordered_seq.append(self.sequences[current_index])
        if len(ordered_seq) != len(self.sequences):
            print('we have a problem')  # TODO: throw error later
        else:
            self.sequences = ordered_seq
            self.seq_names = ordered_seq_names

    def build_nj_tree(self):
        distance_matrix: list[list[float]] = [[0] * len(self.sequences) for i in range(len(self.sequences))]
        nodes: list[Node] = []
        for i in range(len(self.sequences)):
            node = Node(i, {self.seq_names[i]}, [], 0)
            node.fill_newick()
            nodes.append(node)
            for j in range(i, len(self.sequences)):
                kimura_distance: float = calc_kimura_distance_from_other(self.sequences[i], self.sequences[j])
                distance_matrix[i][j] = kimura_distance
                distance_matrix[j][i] = kimura_distance
        nj = NeighborJoining(distance_matrix, nodes)
        self.tree = nj.tree_res

    def set_tree(self, tree: UnrootedTree):
        self.tree = tree

    def get_msa_len(self) -> int:
        return len(self.sequences[0])

    def get_taxa_num(self) -> int:
        return len(self.sequences)
