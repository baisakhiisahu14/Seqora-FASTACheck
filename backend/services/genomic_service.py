
from collections import Counter
from Bio.Align import PairwiseAligner


DNA_ALPHABET = set("ACGT")


def validate_dna(sequence):
    sequence = "".join(sequence.split()).upper()

    if not sequence:
        raise ValueError("DNA sequence cannot be empty.")

    invalid = set(sequence) - DNA_ALPHABET

    if invalid:
        raise ValueError(
            f"Invalid DNA characters: {sorted(invalid)}. "
            "Only A, C, G and T are supported."
        )

    return sequence


def _build_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    return aligner


def detect_variants(reference, query):
    """
    Compare query against reference using global alignment.

    Coordinates are 1-based for substitutions and deleted bases.
    Insertions are reported at the reference boundary after which
    they occur (0 means before the first reference base).
    """
    reference = validate_dna(reference)
    query = validate_dna(query)

    aligner = _build_aligner()
    alignment = aligner.align(reference, query)[0]

    aligned_reference = []
    aligned_query = []

    coordinates = alignment.coordinates

    for i in range(len(coordinates[0]) - 1):
        ref_start, ref_end = coordinates[0][i:i + 2]
        query_start, query_end = coordinates[1][i:i + 2]

        ref_length = ref_end - ref_start
        query_length = query_end - query_start

        if ref_length and query_length:
            if ref_length != query_length:
                raise RuntimeError("Unexpected alignment block.")

            aligned_reference.extend(reference[ref_start:ref_end])
            aligned_query.extend(query[query_start:query_end])

        elif ref_length:
            aligned_reference.extend(reference[ref_start:ref_end])
            aligned_query.extend("-" * ref_length)

        elif query_length:
            aligned_reference.extend("-" * query_length)
            aligned_query.extend(query[query_start:query_end])

    aligned_reference = "".join(aligned_reference)
    aligned_query = "".join(aligned_query)

    variants = []
    transitions = 0
    transversions = 0

    ref_position = 0
    query_position = 0
    i = 0

    while i < len(aligned_reference):
        ref_base = aligned_reference[i]
        query_base = aligned_query[i]

        if ref_base != "-" and query_base != "-":
            if ref_base != query_base:
                if {ref_base, query_base} in (
                    {"A", "G"}, {"C", "T"}
                ):
                    variant_type = "transition"
                    transitions += 1
                else:
                    variant_type = "transversion"
                    transversions += 1

                variants.append({
                    "type": "SNP",
                    "reference_position": ref_position + 1,
                    "query_position": query_position + 1,
                    "reference_allele": ref_base,
                    "alternate_allele": query_base,
                    "substitution_class": variant_type
                })

            ref_position += 1
            query_position += 1
            i += 1

        elif ref_base != "-" and query_base == "-":
            start = i
            deleted = []

            while (
                i < len(aligned_reference)
                and aligned_reference[i] != "-"
                and aligned_query[i] == "-"
            ):
                deleted.append(aligned_reference[i])
                ref_position += 1
                i += 1

            variants.append({
                "type": "DELETION",
                "reference_start": ref_position - len(deleted) + 1,
                "reference_end": ref_position,
                "deleted_sequence": "".join(deleted),
                "query_position": query_position
            })

        else:
            inserted = []

            while (
                i < len(aligned_reference)
                and aligned_reference[i] == "-"
                and aligned_query[i] != "-"
            ):
                inserted.append(aligned_query[i])
                query_position += 1
                i += 1

            variants.append({
                "type": "INSERTION",
                "reference_position": ref_position,
                "inserted_sequence": "".join(inserted),
                "query_start": query_position - len(inserted) + 1,
                "query_end": query_position
            })

    return {
        "reference_length": len(reference),
        "query_length": len(query),
        "aligned_reference": aligned_reference,
        "aligned_query": aligned_query,
        "variants": variants,
        "total_variants": len(variants),
        "snp_count": sum(v["type"] == "SNP" for v in variants),
        "insertion_count": sum(v["type"] == "INSERTION" for v in variants),
        "deletion_count": sum(v["type"] == "DELETION" for v in variants),
        "transitions": transitions,
        "transversions": transversions,
        "transition_transversion_ratio": (
            transitions / transversions if transversions else None
        )
    }


def calculate_kmer_frequency(sequence, k=3):
    sequence = validate_dna(sequence)

    if not isinstance(k, int) or isinstance(k, bool) or k < 1:
        raise ValueError("k must be a positive integer.")

    if k > len(sequence):
        raise ValueError("k cannot exceed the sequence length.")

    kmers = [
        sequence[i:i + k]
        for i in range(len(sequence) - k + 1)
    ]

    counts = Counter(kmers)
    total = len(kmers)

    return {
        "k": k,
        "total_kmers": total,
        "frequencies": dict(sorted(counts.items())),
        "relative_frequencies": {
            key: value / total
            for key, value in sorted(counts.items())
        }
    }


def detect_tandem_repeats(sequence, min_repeat_length=2,
                          min_repeats=3, max_unit_length=6):
    sequence = validate_dna(sequence)

    if min_repeat_length < 1 or min_repeats < 2:
        raise ValueError("Invalid repeat detection parameters.")

    if max_unit_length < 1:
        raise ValueError("max_unit_length must be positive.")

    repeats = []
    sequence_length = len(sequence)

    for unit_length in range(1, max_unit_length + 1):
        if unit_length * min_repeats > sequence_length:
            break

        i = 0

        while i <= sequence_length - unit_length * min_repeats:
            unit = sequence[i:i + unit_length]

            if len(unit) < min_repeat_length:
                i += 1
                continue

            count = 1
            j = i + unit_length

            while (
                j + unit_length <= sequence_length
                and sequence[j:j + unit_length] == unit
            ):
                count += 1
                j += unit_length

            if count >= min_repeats:
                repeats.append({
                    "repeat_unit": unit,
                    "repeat_count": count,
                    "start": i + 1,
                    "end": j,
                    "repeat_length": j - i
                })
                i = j
            else:
                i += 1

    return repeats


def analyze_genomic_sequence(sequence, k=3):
    sequence = validate_dna(sequence)

    return {
        "sequence_length": len(sequence),
        "gc_content": (
            (sequence.count("G") + sequence.count("C"))
            / len(sequence) * 100
        ),
        "nucleotide_counts": dict(
            sorted(Counter(sequence).items())
        ),
        "kmer_analysis": calculate_kmer_frequency(sequence, k),
        "tandem_repeats": detect_tandem_repeats(sequence)
    }
