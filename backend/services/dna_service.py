
from services.fasta_service import analyze_fasta

# IUPAC complement mappings
DNA_COMPLEMENT = str.maketrans(
    "ATGCRYSWKMBDHVN",
    "TACGYRSWMKVHDBN"
)

RNA_COMPLEMENT = str.maketrans(
    "AUGCRYSWKMBDHVN",
    "UACGYRSWMKVHDBN"
)


def _validate_sequence(sequence, sequence_type):
    """Validate a DNA or RNA sequence before analysis."""

    sequence = sequence.upper().replace(" ", "").replace("\n", "")

    result = analyze_fasta(
        f">input\n{sequence}",
        sequence_type
    )

    record = result["results"][0]

    if record["issues"]:
        raise ValueError("; ".join(record["issues"]))

    return sequence


def nucleotide_composition(sequence, sequence_type="DNA"):
    """Calculate nucleotide counts and percentages."""

    sequence = _validate_sequence(sequence, sequence_type)

    bases = "ATGC" if sequence_type == "DNA" else "AUGC"

    counts = {
        base: sequence.count(base)
        for base in bases
    }

    total = len(sequence)

    percentages = {
        base: round(count / total * 100, 2) if total else 0
        for base, count in counts.items()
    }

    return {
        "sequence_length": total,
        "counts": counts,
        "percentages": percentages
    }


def calculate_gc_content(sequence, sequence_type="DNA"):
    """Calculate GC content as a percentage of total sequence length."""

    sequence = _validate_sequence(sequence, sequence_type)

    if not sequence:
        return 0.0

    gc_count = sequence.count("G") + sequence.count("C")

    return round(gc_count / len(sequence) * 100, 2)


def calculate_gc_skew(sequence, sequence_type="DNA"):
    """
    Calculate GC skew:

    (G - C) / (G + C)

    Returns None if the sequence contains no G or C.
    """

    sequence = _validate_sequence(sequence, sequence_type)

    g_count = sequence.count("G")
    c_count = sequence.count("C")

    denominator = g_count + c_count

    if denominator == 0:
        return None

    return round((g_count - c_count) / denominator, 4)


def reverse_complement(sequence, sequence_type="DNA"):
    """Generate the reverse complement of DNA or RNA."""

    sequence = _validate_sequence(sequence, sequence_type)

    if sequence_type == "DNA":
        return sequence.translate(DNA_COMPLEMENT)[::-1]

    return sequence.translate(RNA_COMPLEMENT)[::-1]


def transcribe_dna_to_rna(sequence):
    """Convert a DNA sequence into its RNA equivalent."""

    sequence = _validate_sequence(sequence, "DNA")

    return sequence.replace("T", "U")


def convert_rna_to_dna(sequence):
    """Convert an RNA sequence into its DNA equivalent."""

    sequence = _validate_sequence(sequence, "RNA")

    return sequence.replace("U", "T")


def sliding_window_gc(sequence, window_size=100, step_size=25,
                      sequence_type="DNA"):
    """
    Calculate GC percentage across sliding windows.

    The final incomplete window is excluded.
    """

    sequence = _validate_sequence(sequence, sequence_type)

    if window_size <= 0 or step_size <= 0:
        raise ValueError("Window and step sizes must be positive.")

    if window_size > len(sequence):
        raise ValueError("Window size exceeds sequence length.")

    results = []

    for start in range(0, len(sequence) - window_size + 1, step_size):

        window = sequence[start:start + window_size]

        gc_count = window.count("G") + window.count("C")

        gc_percentage = gc_count / window_size * 100

        results.append({
            "start": start + 1,
            "end": start + window_size,
            "gc_percentage": round(gc_percentage, 2)
        })

    return results


def analyze_dna_rna(sequence, sequence_type="DNA"):
    """Generate a comprehensive DNA/RNA analysis report."""

    sequence = _validate_sequence(sequence, sequence_type)

    composition = nucleotide_composition(sequence, sequence_type)

    return {
        "sequence_type": sequence_type,
        "sequence_length": len(sequence),
        "gc_content": calculate_gc_content(sequence, sequence_type),
        "gc_skew": calculate_gc_skew(sequence, sequence_type),
        "composition": composition,
        "reverse_complement": reverse_complement(
            sequence, sequence_type
        ),
        "transcription": (
            transcribe_dna_to_rna(sequence)
            if sequence_type == "DNA"
            else None
        ),
        "window_analysis": (
            sliding_window_gc(
                sequence,
                window_size=10,
                step_size=5,
                sequence_type=sequence_type
            )
            if len(sequence) >= 10
            else []
        )
    }
