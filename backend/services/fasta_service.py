
from collections import Counter

# Supported biological alphabets
DNA_ALPHABET = set("ACGTRYSWKMBDHVN")
RNA_ALPHABET = set("ACGURYSWKMBDHVN")

PROTEIN_ALPHABET = set(
    "ACDEFGHIKLMNPQRSTVWYBXZJUO"
)

def parse_fasta(text):
    """
    Parse FASTA-formatted text.

    Returns a list of records containing:
    - id
    - description
    - sequence
    """

    records = []
    current_header = None
    current_sequence = []

    for line_number, raw_line in enumerate(text.splitlines(), 1):

        line = raw_line.strip()

        if not line:
            continue

        if line.startswith(">"):

            if current_header is not None:
                records.append({
                    "header": current_header,
                    "sequence": "".join(current_sequence)
                })

            current_header = line[1:].strip()

            if not current_header:
                raise ValueError(
                    f"Empty FASTA header at line {line_number}."
                )

            current_sequence = []

        else:

            if current_header is None:
                raise ValueError(
                    f"Sequence data found before FASTA header "
                    f"at line {line_number}."
                )

            current_sequence.append(
                "".join(line.split()).upper()
            )

    if current_header is not None:
        records.append({
            "header": current_header,
            "sequence": "".join(current_sequence)
        })

    if not records:
        raise ValueError("No FASTA records found.")

    return records


def get_alphabet(sequence_type):
    """Return the permitted alphabet for a sequence type."""

    sequence_type = sequence_type.upper()

    alphabets = {
        "DNA": DNA_ALPHABET,
        "RNA": RNA_ALPHABET,
        "PROTEIN": PROTEIN_ALPHABET
    }

    if sequence_type not in alphabets:
        raise ValueError(
            "Sequence type must be DNA, RNA or PROTEIN."
        )

    return alphabets[sequence_type]


def analyze_fasta(text, sequence_type="DNA"):
    """
    Validate and analyze all FASTA records.

    Returns a dictionary with summary statistics
    and individual sequence results.
    """

    sequence_type = sequence_type.upper()
    alphabet = get_alphabet(sequence_type)

    records = parse_fasta(text)

    seen_ids = set()
    results = []

    for record in records:

        header = record["header"]
        sequence = record["sequence"]

        sequence_id = header.split()[0]
        description = header

        issues = []

        # Duplicate identifier detection
        if sequence_id in seen_ids:
            issues.append("Duplicate sequence ID")

        seen_ids.add(sequence_id)

        # Empty sequence detection
        if not sequence:
            issues.append("Empty sequence")

        # Character validation
        invalid_characters = sorted(
            set(sequence) - alphabet - (
                {"*"} if sequence_type == "PROTEIN" else set()
            )
        )

        if invalid_characters:
            issues.append(
                "Invalid characters: "
                + ", ".join(invalid_characters)
            )

        # Protein stop-symbol validation
        if sequence_type == "PROTEIN" and "*" in sequence:
            if sequence.count("*") > 1 or not sequence.endswith("*"):
                issues.append(
                    "Stop symbol must occur only once at the end."
                )

        # Composition
        composition = dict(Counter(sequence))

        # GC percentage
        gc_percentage = None

        if sequence_type in ("DNA", "RNA") and sequence:
            gc_count = sequence.count("G") + sequence.count("C")

            gc_percentage = round(
                (gc_count / len(sequence)) * 100, 2
            )

        # Canonical nucleotide counts
        nucleotide_counts = {}

        if sequence_type == "DNA":
            for base in "ATGC":
                nucleotide_counts[base] = sequence.count(base)

        elif sequence_type == "RNA":
            for base in "AUGC":
                nucleotide_counts[base] = sequence.count(base)

        # Protein amino acid counts
        amino_acid_counts = {}

        if sequence_type == "PROTEIN":
            for amino_acid in "ACDEFGHIKLMNPQRSTVWY":
                amino_acid_counts[amino_acid] = (
                    sequence.count(amino_acid)
                )

        results.append({
            "sequence_id": sequence_id,
            "description": description,
            "sequence_type": sequence_type,
            "length": len(sequence),
            "gc_percentage": gc_percentage,
            "composition": composition,
            "nucleotide_counts": nucleotide_counts,
            "amino_acid_counts": amino_acid_counts,
            "invalid_characters": invalid_characters,
            "issues": issues,
            "status": "Valid" if not issues else "Issues Found"
        })

    valid_count = sum(
        item["status"] == "Valid" for item in results
    )

    return {
        "sequence_type": sequence_type,
        "total_sequences": len(results),
        "valid_sequences": valid_count,
        "sequences_with_issues": len(results) - valid_count,
        "results": results
    }
