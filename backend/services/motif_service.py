
import re
from Bio.Seq import Seq
from Bio.Restriction import (
    EcoRI, BamHI, HindIII, HaeIII, PstI,
    SmaI, NotI, XhoI, KpnI, SacI
)

# IUPAC nucleotide ambiguity codes
IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]"
}

DNA_ALPHABET = set(IUPAC.keys())

RESTRICTION_ENZYMES = {
    enzyme.__name__: enzyme
    for enzyme in [
        EcoRI, BamHI, HindIII, HaeIII, PstI,
        SmaI, NotI, XhoI, KpnI, SacI
    ]
}


def validate_dna(sequence):
    """Validate a DNA sequence."""

    sequence = "".join(sequence.split()).upper()

    if not sequence:
        raise ValueError("DNA sequence cannot be empty.")

    invalid = sorted(set(sequence) - DNA_ALPHABET)

    if invalid:
        raise ValueError(
            "Invalid DNA characters: " + ", ".join(invalid)
        )

    return sequence


def iupac_to_regex(motif):
    """Convert an IUPAC DNA motif into a regular expression."""

    motif = motif.upper()

    if not motif:
        raise ValueError("Motif cannot be empty.")

    invalid = sorted(set(motif) - DNA_ALPHABET)

    if invalid:
        raise ValueError(
            "Invalid motif characters: " + ", ".join(invalid)
        )

    return "".join(IUPAC[base] for base in motif)


def reverse_complement_motif(motif):
    """Generate the reverse complement of an IUPAC motif."""

    complement = {
        "A": "T", "T": "A", "C": "G", "G": "C",
        "R": "Y", "Y": "R", "S": "S", "W": "W",
        "K": "M", "M": "K", "B": "V", "V": "B",
        "D": "H", "H": "D", "N": "N"
    }

    return "".join(
        complement[base] for base in reversed(motif.upper())
    )


def search_motif(sequence, motif, both_strands=True):
    """
    Search for an IUPAC motif in a DNA sequence.

    Coordinates are 1-based and inclusive.
    Overlapping matches are retained.
    """

    sequence = validate_dna(sequence)
    motif = motif.upper()

    forward_regex = re.compile(
        "(?=(" + iupac_to_regex(motif) + "))"
    )

    reverse_motif = reverse_complement_motif(motif)

    patterns = [("+", forward_regex)]

    if both_strands:
        reverse_regex = re.compile(
            "(?=(" + iupac_to_regex(reverse_motif) + "))"
        )

        # Avoid duplicate results for palindromic motifs.
        if reverse_motif != motif:
            patterns.append(("-", reverse_regex))

    results = []

    for strand, pattern in patterns:
        for match in pattern.finditer(sequence):

            start = match.start() + 1
            end = match.start() + len(motif)

            results.append({
                "motif": motif,
                "matched_sequence": sequence[match.start():match.start()+len(motif)],
                "strand": strand,
                "start": start,
                "end": end,
                "length": len(motif)
            })

    results.sort(
        key=lambda item: (item["start"], item["strand"])
    )

    return {
        "motif": motif,
        "reverse_complement": reverse_motif,
        "total_matches": len(results),
        "matches": results
    }


def search_multiple_motifs(sequence, motifs):
    """Search several motifs in one DNA sequence."""

    results = {}

    for motif in motifs:
        results[motif] = search_motif(sequence, motif)

    return results


def restriction_analysis(sequence, enzyme_names=None):
    """
    Analyze restriction enzyme recognition and cleavage.

    Uses Biopython's restriction enzyme database.
    Cleavage coordinates are reported as 1-based cut
    positions: a cut position k means the cut occurs
    between bases k and k+1.

    This function models linear, double-stranded DNA.
    """

    sequence = validate_dna(sequence)

    # Biopython restriction searching requires unambiguous DNA.
    if not set(sequence).issubset(set("ATGC")):
        raise ValueError(
            "Restriction analysis requires unambiguous A, T, G and C."
        )

    if enzyme_names is None:
        enzyme_names = list(RESTRICTION_ENZYMES.keys())

    results = []

    for name in enzyme_names:

        if name not in RESTRICTION_ENZYMES:
            raise ValueError(
                f"Unsupported restriction enzyme: {name}"
            )

        enzyme = RESTRICTION_ENZYMES[name]

        recognition_site = str(enzyme.site)

        cut_positions = [
            int(position)
            for position in enzyme.search(
                Seq(sequence),
                linear=True
            )
        ]

        boundaries = [0] + sorted(cut_positions) + [len(sequence)]

        fragment_lengths = [
            boundaries[i+1] - boundaries[i]
            for i in range(len(boundaries)-1)
        ]

        results.append({
            "enzyme": name,
            "recognition_site": recognition_site,
            "cut_positions": cut_positions,
            "number_of_cuts": len(cut_positions),
            "fragment_lengths": fragment_lengths,
            "number_of_fragments": len(fragment_lengths)
        })

    return {
        "sequence_length": len(sequence),
        "topology": "linear",
        "enzymes_analyzed": len(results),
        "results": results
    }
