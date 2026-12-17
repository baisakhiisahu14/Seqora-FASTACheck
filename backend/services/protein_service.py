
from Bio.SeqUtils.ProtParam import ProteinAnalysis

STANDARD_AMINO_ACIDS = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def normalize_protein(sequence):
    """
    Normalize and validate a protein sequence.

    A single terminal stop symbol is permitted and removed.
    Ambiguous amino acids are rejected for physicochemical
    calculations that require standard amino acid parameters.
    """

    sequence = "".join(sequence.split()).upper()

    if not sequence:
        raise ValueError("Protein sequence cannot be empty.")

    if sequence.endswith("*"):
        sequence = sequence[:-1]

    if "*" in sequence:
        raise ValueError(
            "Stop symbol is only permitted at the end."
        )

    invalid = sorted(set(sequence) - STANDARD_AMINO_ACIDS)

    if invalid:
        raise ValueError(
            "Unsupported amino acid symbols: "
            + ", ".join(invalid)
            + ". Physicochemical analysis requires the "
              "20 standard amino acids."
        )

    if not sequence:
        raise ValueError("Protein sequence contains no amino acids.")

    return sequence


def amino_acid_composition(sequence):
    """Calculate amino acid counts and percentages."""

    sequence = normalize_protein(sequence)

    analysis = ProteinAnalysis(sequence)

    counts = analysis.count_amino_acids()
    total = len(sequence)
    percentages = {
        aa: (count / total) if total else 0.0
        for aa, count in counts.items()
    }

    return {
        "counts": counts,
        "percentages": {
            aa: round(value * 100, 2)
            for aa, value in percentages.items()
        }
    }


def calculate_molecular_weight(sequence):
    """Calculate protein molecular weight in Daltons."""

    sequence = normalize_protein(sequence)

    return round(
        ProteinAnalysis(sequence).molecular_weight(),
        3
    )


def calculate_isoelectric_point(sequence):
    """Calculate theoretical isoelectric point."""

    sequence = normalize_protein(sequence)

    return round(
        ProteinAnalysis(sequence).isoelectric_point(),
        3
    )


def calculate_aromaticity(sequence):
    """Calculate aromatic amino acid fraction."""

    sequence = normalize_protein(sequence)

    return round(
        ProteinAnalysis(sequence).aromaticity(),
        4
    )


def calculate_instability_index(sequence):
    """
    Calculate the Guruprasad instability index.

    Values below 40 are conventionally interpreted as
    potentially stable; this is a heuristic, not an
    experimental stability measurement.
    """

    sequence = normalize_protein(sequence)

    return round(
        ProteinAnalysis(sequence).instability_index(),
        3
    )


def calculate_gravy(sequence):
    """
    Calculate Grand Average of Hydropathicity.

    Positive values indicate greater average hydrophobicity.
    Negative values indicate greater average hydrophilicity.
    """

    sequence = normalize_protein(sequence)

    return round(
        ProteinAnalysis(sequence).gravy(),
        4
    )


def calculate_extinction_coefficient(sequence):
    """
    Estimate molar extinction coefficients at 280 nm.

    Returns coefficients for:
    - Cysteines forming disulfide bonds.
    - Reduced cysteines.
    """

    sequence = normalize_protein(sequence)

    return ProteinAnalysis(
        sequence
    ).molar_extinction_coefficient()


def calculate_secondary_structure_fraction(sequence):
    """
    Estimate fractions of amino acids associated with:
    - Alpha helices
    - Beta sheets
    - Turns

    These are sequence-based propensities, not
    experimentally determined structural content.
    """

    sequence = normalize_protein(sequence)

    fractions = ProteinAnalysis(
        sequence
    ).secondary_structure_fraction()

    return {
        "helix_fraction": round(fractions[0], 4),
        "turn_fraction": round(fractions[1], 4),
        "sheet_fraction": round(fractions[2], 4)
    }


def analyze_protein(sequence):
    """
    Generate a comprehensive protein analysis report.
    """

    sequence = normalize_protein(sequence)

    composition = amino_acid_composition(sequence)

    return {
        "sequence_length": len(sequence),

        "molecular_weight_da":
            calculate_molecular_weight(sequence),

        "isoelectric_point":
            calculate_isoelectric_point(sequence),

        "aromaticity":
            calculate_aromaticity(sequence),

        "instability_index":
            calculate_instability_index(sequence),

        "gravy":
            calculate_gravy(sequence),

        "extinction_coefficient":
            calculate_extinction_coefficient(sequence),

        "secondary_structure_fraction":
            calculate_secondary_structure_fraction(sequence),

        "amino_acid_composition":
            composition
    }
