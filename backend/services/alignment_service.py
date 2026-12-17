
from Bio.Align import PairwiseAligner, substitution_matrices


DNA_ALPHABET = set("ACGTRYSWKMBDHVN")
PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")


def validate_sequence(sequence, sequence_type):
    """Validate and normalize DNA or protein sequences."""

    sequence = "".join(sequence.split()).upper()
    sequence_type = sequence_type.upper()

    if not sequence:
        raise ValueError("Sequence cannot be empty.")

    if sequence_type == "DNA":
        allowed = DNA_ALPHABET
    elif sequence_type == "PROTEIN":
        allowed = PROTEIN_ALPHABET
    else:
        raise ValueError("Choose DNA or PROTEIN.")

    invalid = sorted(set(sequence) - allowed)

    if invalid:
        raise ValueError(
            "Invalid sequence characters: "
            + ", ".join(invalid)
        )

    return sequence


def create_aligner(sequence_type="DNA", mode="global",
                   match_score=2, mismatch_score=-1,
                   gap_open=-5, gap_extend=-1):
    """Configure a global or local pairwise aligner."""

    sequence_type = sequence_type.upper()
    mode = mode.lower()

    if mode not in ("global", "local"):
        raise ValueError("Mode must be global or local.")

    aligner = PairwiseAligner()
    aligner.mode = mode

    aligner.open_gap_score = gap_open
    aligner.extend_gap_score = gap_extend

    if sequence_type == "DNA":
        aligner.match_score = match_score
        aligner.mismatch_score = mismatch_score

    elif sequence_type == "PROTEIN":
        aligner.substitution_matrix = (
            substitution_matrices.load("BLOSUM62")
        )

    else:
        raise ValueError("Choose DNA or PROTEIN.")

    return aligner


def reconstruct_alignment(alignment):
    """
    Reconstruct aligned sequences from alignment coordinates.

    Returns two strings with gaps represented by '-'.
    """

    coordinates = alignment.coordinates

    aligned_a = []
    aligned_b = []

    for i in range(coordinates.shape[1] - 1):

        start_a = int(coordinates[0, i])
        end_a = int(coordinates[0, i + 1])

        start_b = int(coordinates[1, i])
        end_b = int(coordinates[1, i + 1])

        delta_a = end_a - start_a
        delta_b = end_b - start_b

        if delta_a and delta_b:
            aligned_a.append(
                alignment.target[start_a:end_a]
            )
            aligned_b.append(
                alignment.query[start_b:end_b]
            )

        elif delta_a:
            aligned_a.append(
                alignment.target[start_a:end_a]
            )
            aligned_b.append("-" * delta_a)

        elif delta_b:
            aligned_a.append("-" * delta_b)
            aligned_b.append(
                alignment.query[start_b:end_b]
            )

    return "".join(aligned_a), "".join(aligned_b)


def analyze_alignment(aligned_a, aligned_b, sequence_type="DNA"):
    """Calculate identity, similarity, gaps and mismatches."""

    if len(aligned_a) != len(aligned_b):
        raise ValueError("Aligned sequences must have equal lengths.")

    columns = len(aligned_a)

    matches = 0
    mismatches = 0
    gaps = 0
    positive_substitutions = 0
    conserved_regions = []

    if sequence_type == "PROTEIN":
        matrix = substitution_matrices.load("BLOSUM62")
    else:
        matrix = None

    current_region_start = None

    for i, (a, b) in enumerate(zip(aligned_a, aligned_b)):

        if a == "-" or b == "-":
            gaps += 1

            if current_region_start is not None:
                conserved_regions.append({
                    "start": current_region_start + 1,
                    "end": i
                })
                current_region_start = None

            continue

        if a == b:
            matches += 1

            if current_region_start is None:
                current_region_start = i

        else:
            mismatches += 1

            if current_region_start is not None:
                conserved_regions.append({
                    "start": current_region_start + 1,
                    "end": i
                })
                current_region_start = None

        if sequence_type == "PROTEIN":
            if matrix[a, b] > 0:
                positive_substitutions += 1

    if current_region_start is not None:
        conserved_regions.append({
            "start": current_region_start + 1,
            "end": columns
        })

    identity = (
        matches / columns * 100 if columns else 0
    )

    similarity = (
        (matches + positive_substitutions) / columns * 100
        if columns and sequence_type == "PROTEIN"
        else identity
    )

    return {
        "alignment_length": columns,
        "identical_positions": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "identity_percentage": round(identity, 2),
        "similarity_percentage": round(similarity, 2),
        "conserved_regions": conserved_regions
    }


def pairwise_alignment(sequence_a, sequence_b,
                       sequence_type="DNA",
                       mode="global",
                       match_score=2,
                       mismatch_score=-1,
                       gap_open=-5,
                       gap_extend=-1):
    """
    Perform global or local pairwise alignment.

    DNA uses match/mismatch scores.
    Protein uses BLOSUM62.
    """

    sequence_type = sequence_type.upper()

    sequence_a = validate_sequence(sequence_a, sequence_type)
    sequence_b = validate_sequence(sequence_b, sequence_type)

    aligner = create_aligner(
        sequence_type=sequence_type,
        mode=mode,
        match_score=match_score,
        mismatch_score=mismatch_score,
        gap_open=gap_open,
        gap_extend=gap_extend
    )

    alignments = aligner.align(sequence_a, sequence_b)

    if len(alignments) == 0:
        raise ValueError("No alignment could be generated.")

    alignment = alignments[0]

    aligned_a, aligned_b = reconstruct_alignment(alignment)

    statistics = analyze_alignment(
        aligned_a,
        aligned_b,
        sequence_type
    )

    return {
        "sequence_type": sequence_type,
        "mode": mode,
        "score": round(float(alignment.score), 3),
        "aligned_sequence_1": aligned_a,
        "aligned_sequence_2": aligned_b,
        "statistics": statistics,
        "alignment_visualization": (
            aligned_a + "\n" +
            "".join(
                "|" if a == b and a != "-" else " "
                for a, b in zip(aligned_a, aligned_b)
            ) + "\n" +
            aligned_b
        )
    }
