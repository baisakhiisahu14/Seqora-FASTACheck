
from Bio.SeqUtils import MeltingTemp as mt

DNA_ALPHABET = set("ACGT")


def validate_primer(primer):
    primer = "".join(primer.split()).upper()

    if not primer:
        raise ValueError("Primer sequence cannot be empty.")

    invalid = set(primer) - DNA_ALPHABET

    if invalid:
        raise ValueError(
            f"Invalid primer characters: {sorted(invalid)}. "
            "Only A, C, G and T are supported."
        )

    return primer


def calculate_gc_content(primer):
    primer = validate_primer(primer)
    return (
        (primer.count("G") + primer.count("C"))
        / len(primer) * 100
    )


def calculate_tm(primer):
    primer = validate_primer(primer)

    # Nearest-neighbor melting temperature calculation.
    return mt.Tm_NN(primer)


def reverse_complement(primer):
    primer = validate_primer(primer)
    return primer.translate(
        str.maketrans("ATGC", "TACG")
    )[::-1]


def longest_homopolymer(primer):
    primer = validate_primer(primer)

    longest = 1
    current = 1

    for i in range(1, len(primer)):
        if primer[i] == primer[i - 1]:
            current += 1
            longest = max(longest, current)
        else:
            current = 1

    return longest


def calculate_gc_clamp(primer):
    primer = validate_primer(primer)

    return len(primer) - len(primer.rstrip("GC"))


def calculate_self_complementarity(primer):
    """
    Estimate the longest contiguous complementary run
    between a primer and its reverse complement.

    This is a screening metric, not a thermodynamic
    hairpin or dimer free-energy calculation.
    """
    primer = validate_primer(primer)
    reverse = reverse_complement(primer)

    longest = 0

    for offset in range(-len(primer) + 1, len(primer)):
        run = 0

        for i in range(len(primer)):
            j = i - offset

            if 0 <= j < len(reverse):
                if primer[i] == reverse[j]:
                    run += 1
                    longest = max(longest, run)
                else:
                    run = 0

    return longest


def analyze_primer(primer):
    primer = validate_primer(primer)

    length = len(primer)
    gc = calculate_gc_content(primer)
    tm = calculate_tm(primer)
    clamp = calculate_gc_clamp(primer)
    homopolymer = longest_homopolymer(primer)
    self_complementarity = calculate_self_complementarity(primer)

    warnings = []

    if not 18 <= length <= 25:
        warnings.append("Primer length is outside the typical 18–25 nt range.")

    if not 40 <= gc <= 60:
        warnings.append("GC content is outside the typical 40–60% range.")

    if not 55 <= tm <= 65:
        warnings.append("Melting temperature is outside the typical 55–65°C range.")

    if homopolymer >= 5:
        warnings.append("Long homopolymer detected.")

    if clamp > 3:
        warnings.append("Strong GC clamp: more than 3 terminal G/C bases.")

    if self_complementarity >= 5:
        warnings.append("Potential self-complementarity detected.")

    return {
        "sequence": primer,
        "length": length,
        "gc_content_percent": round(gc, 2),
        "melting_temperature_celsius": round(tm, 2),
        "gc_clamp": clamp,
        "longest_homopolymer": homopolymer,
        "self_complementarity_score": self_complementarity,
        "reverse_complement": reverse_complement(primer),
        "warnings": warnings,
        "screening_status": "REVIEW" if warnings else "PASS"
    }


def analyze_primer_pair(forward_primer, reverse_primer):
    forward = analyze_primer(forward_primer)
    reverse = analyze_primer(reverse_primer)

    tm_difference = abs(
        forward["melting_temperature_celsius"]
        - reverse["melting_temperature_celsius"]
    )

    warnings = []

    if tm_difference > 5:
        warnings.append(
            "Forward and reverse primer Tm values differ by more than 5°C."
        )

    if tm_difference > 3:
        warnings.append(
            "Consider optimizing the primer pair for closer Tm values."
        )

    if forward["length"] == reverse["length"] and tm_difference <= 3:
        compatibility = "GOOD_TEMPERATURE_MATCH"
    else:
        compatibility = "REVIEW"

    return {
        "forward_primer": forward,
        "reverse_primer": reverse,
        "tm_difference_celsius": round(tm_difference, 2),
        "temperature_compatibility": compatibility,
        "warnings": warnings
    }
