
from collections import Counter, defaultdict
from Bio.Seq import Seq
from Bio.Data import CodonTable

DNA_ALPHABET = set("ACGTRYSWKMBDHVN")
RNA_ALPHABET = set("ACGURYSWKMBDHVN")


def normalize_sequence(sequence, sequence_type="DNA"):
    """Normalize and validate a DNA or RNA sequence."""

    sequence = "".join(sequence.split()).upper()
    sequence_type = sequence_type.upper()

    if sequence_type == "DNA":
        allowed = DNA_ALPHABET
    elif sequence_type == "RNA":
        allowed = RNA_ALPHABET
    else:
        raise ValueError("Sequence type must be DNA or RNA.")

    if not sequence:
        raise ValueError("Sequence cannot be empty.")

    invalid = sorted(set(sequence) - allowed)

    if invalid:
        raise ValueError(
            "Invalid characters: " + ", ".join(invalid)
        )

    return sequence


def get_genetic_code(table_id=1):
    """Retrieve an NCBI genetic code table."""

    try:
        return CodonTable.unambiguous_dna_by_id[int(table_id)]
    except (KeyError, ValueError):
        raise ValueError("Unknown NCBI genetic code table.")


def translate_sequence(sequence, sequence_type="DNA",
                       table_id=1, to_stop=False):
    """
    Translate DNA/RNA into a protein sequence.

    Incomplete terminal codons are ignored.
    Ambiguous codons are translated as X by Biopython.
    """

    sequence = normalize_sequence(sequence, sequence_type)

    if sequence_type.upper() == "RNA":
        sequence = sequence.replace("U", "T")

    sequence = sequence[:len(sequence) // 3 * 3]

    if not sequence:
        return ""

    return str(
        Seq(sequence).translate(
            table=int(table_id),
            to_stop=to_stop
        )
    )


def codon_usage(sequence, sequence_type="DNA"):
    """
    Calculate codon counts, frequencies and RSCU.

    Incomplete terminal codons are excluded.
    Ambiguous codons are excluded from codon statistics.
    """

    sequence = normalize_sequence(sequence, sequence_type)

    if sequence_type.upper() == "RNA":
        sequence = sequence.replace("U", "T")

    codons = [
        sequence[i:i+3]
        for i in range(0, len(sequence)-2, 3)
    ]

    valid_codons = [
        codon for codon in codons
        if set(codon).issubset(set("ATGC"))
    ]

    counts = Counter(valid_codons)
    table = get_genetic_code(1)

    amino_acid_groups = defaultdict(list)

    for codon, amino_acid in table.forward_table.items():
        amino_acid_groups[amino_acid].append(codon)

    rows = []

    for codon in sorted(table.forward_table):

        amino_acid = table.forward_table[codon]
        count = counts[codon]

        synonymous_codons = amino_acid_groups[amino_acid]
        total_for_amino_acid = sum(
            counts[c] for c in synonymous_codons
        )

        expected = total_for_amino_acid / len(synonymous_codons)

        rscu = count / expected if expected else 0

        rows.append({
            "codon": codon,
            "amino_acid": amino_acid,
            "count": count,
            "frequency_per_thousand": round(
                count / len(valid_codons) * 1000, 2
            ) if valid_codons else 0,
            "RSCU": round(rscu, 3)
        })

    return {
        "total_complete_codons": len(codons),
        "valid_codons": len(valid_codons),
        "ambiguous_codons": len(codons) - len(valid_codons),
        "codon_counts": dict(counts),
        "results": rows
    }


def reverse_complement_dna(sequence):
    """Return reverse complement of an unambiguous DNA sequence."""

    sequence = normalize_sequence(sequence, "DNA")

    if not set(sequence).issubset(set("ATGC")):
        raise ValueError(
            "ORF detection requires unambiguous A, T, G and C bases."
        )

    return str(Seq(sequence).reverse_complement())


def detect_orfs(sequence, minimum_amino_acids=30, table_id=1):
    """
    Detect complete ORFs in all six reading frames.

    Uses start and stop codons from the selected NCBI genetic code.

    Coordinates:
    - Original DNA coordinates are 1-based and inclusive.
    - Frame numbers are 1, 2 and 3 on each strand.
    - Reverse-strand coordinates refer to the original sequence.
    """

    sequence = normalize_sequence(sequence, "DNA")

    if not set(sequence).issubset(set("ATGC")):
        raise ValueError(
            "ORF detection requires unambiguous DNA sequence."
        )

    if minimum_amino_acids < 1:
        raise ValueError("Minimum ORF length must be positive.")

    table = get_genetic_code(table_id)

    start_codons = set(table.start_codons)
    stop_codons = set(table.stop_codons)

    reverse_sequence = reverse_complement_dna(sequence)

    results = []

    def scan_strand(seq, strand):

        for frame in range(3):

            active_starts = []

            for position in range(frame, len(seq) - 2, 3):

                codon = seq[position:position+3]

                if codon in start_codons:
                    active_starts.append(position)

                if codon in stop_codons:

                    for start in active_starts:

                        amino_acid_length = (
                            position - start
                        ) // 3

                        if amino_acid_length < minimum_amino_acids:
                            continue

                        coding_sequence = seq[start:position]

                        protein = str(
                            Seq(coding_sequence).translate(
                                table=int(table_id)
                            )
                        )

                        # Convert coordinates to original DNA reference.
                        if strand == "+":
                            original_start = start + 1
                            original_end = position + 3
                        else:
                            original_start = len(sequence) - (position + 3) + 1
                            original_end = len(sequence) - start

                        results.append({
                            "strand": strand,
                            "frame": frame + 1,
                            "start": original_start,
                            "end": original_end,
                            "length_aa": amino_acid_length,
                            "start_codon": seq[start:start+3],
                            "stop_codon": codon,
                            "protein_sequence": protein
                        })

                    # Stop codon terminates these ORFs.
                    active_starts = []

    scan_strand(sequence, "+")
    scan_strand(reverse_sequence, "-")

    results.sort(
        key=lambda item: (
            item["start"],
            item["end"],
            item["strand"]
        )
    )

    return {
        "sequence_length": len(sequence),
        "minimum_amino_acids": minimum_amino_acids,
        "total_orfs": len(results),
        "orfs": results
    }
