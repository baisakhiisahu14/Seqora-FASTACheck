
from io import StringIO

from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor
)
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def create_alignment(aligned_sequences):
    if not isinstance(aligned_sequences, dict) or len(aligned_sequences) < 3:
        raise ValueError("At least three aligned sequences are required.")

    records = []
    lengths = set()

    for name, sequence in aligned_sequences.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Sequence names cannot be empty.")

        sequence = "".join(sequence.split()).upper()

        if not sequence:
            raise ValueError(f"Sequence {name} cannot be empty.")

        invalid = set(sequence) - set("ACGT-")

        if invalid:
            raise ValueError(f"Invalid characters in {name}: {sorted(invalid)}")

        records.append(SeqRecord(Seq(sequence), id=name, description=""))
        lengths.add(len(sequence))

    if len(lengths) != 1:
        raise ValueError("All aligned sequences must have equal lengths.")

    return MultipleSeqAlignment(records)


def calculate_distance_matrix(msa, model="identity"):
    if model not in {"identity", "blastn", "trans"}:
        raise ValueError("Unsupported distance model.")

    calculator = DistanceCalculator(model)
    return calculator.get_distance(msa)


def build_phylogenetic_tree(msa, method="nj", model="identity"):
    distance_matrix = calculate_distance_matrix(msa, model)
    constructor = DistanceTreeConstructor()

    method = method.lower()

    if method == "nj":
        tree = constructor.nj(distance_matrix)
    elif method == "upgma":
        tree = constructor.upgma(distance_matrix)
    else:
        raise ValueError("Method must be 'nj' or 'upgma'.")

    tree.rooted = method == "upgma"

    return tree, distance_matrix


def export_newick(tree):
    output = StringIO()
    Phylo.write(tree, output, "newick")
    return output.getvalue().strip()


def get_tree_statistics(tree):
    terminals = tree.get_terminals()
    internal_nodes = tree.get_nonterminals()

    branch_lengths = [
        clade.branch_length or 0
        for clade in tree.find_clades()
    ]

    terminal_depths = [
        tree.distance(terminal)
        for terminal in terminals
    ]

    return {
        "number_of_taxa": len(terminals),
        "number_of_internal_nodes": len(internal_nodes),
        "total_branch_length": round(sum(branch_lengths), 6),
        "maximum_depth": round(max(terminal_depths, default=0), 6),
        "terminal_names": [clade.name for clade in terminals]
    }


def analyze_phylogeny(aligned_sequences, method="nj", model="identity"):
    msa = create_alignment(aligned_sequences)

    tree, distance_matrix = build_phylogenetic_tree(
        msa, method=method, model=model
    )

    return {
        "method": method.upper(),
        "distance_model": model,
        "distance_matrix": str(distance_matrix),
        "newick_tree": export_newick(tree),
        "tree_statistics": get_tree_statistics(tree)
    }
