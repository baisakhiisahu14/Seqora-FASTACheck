
from collections import Counter
from Bio.Align import PairwiseAligner
from Bio.Align import substitution_matrices
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def validate_sequences(sequences, sequence_type="DNA"):
    sequence_type = sequence_type.upper()

    if sequence_type not in {"DNA", "PROTEIN"}:
        raise ValueError("sequence_type must be DNA or PROTEIN.")

    if not isinstance(sequences, dict) or len(sequences) < 2:
        raise ValueError("Provide at least two named sequences.")

    alphabet = (
        set("ACGT")
        if sequence_type == "DNA"
        else set("ACDEFGHIKLMNPQRSTVWY")
    )

    cleaned = {}

    for name, sequence in sequences.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Every sequence must have a valid name.")

        sequence = "".join(sequence.split()).upper()

        if not sequence:
            raise ValueError(f"Sequence {name} is empty.")

        invalid = set(sequence) - alphabet

        if invalid:
            raise ValueError(
                f"Invalid characters in {name}: {sorted(invalid)}"
            )

        cleaned[name] = sequence

    return cleaned, sequence_type


def create_aligner(sequence_type="DNA"):
    aligner = PairwiseAligner()
    aligner.mode = "global"

    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    if sequence_type == "DNA":
        aligner.match_score = 2
        aligner.mismatch_score = -1
    else:
        aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")

    return aligner


def align_to_reference(reference, sequence, aligner):
    """
    Align one sequence to a reference and reconstruct
    the two aligned strings from alignment coordinates.
    """
    alignment = aligner.align(reference, sequence)[0]

    aligned_reference = []
    aligned_sequence = []

    coordinates = alignment.coordinates

    for i in range(len(coordinates[0]) - 1):
        r_start, r_end = coordinates[0][i:i + 2]
        s_start, s_end = coordinates[1][i:i + 2]

        r_length = r_end - r_start
        s_length = s_end - s_start

        if r_length and s_length:
            if r_length != s_length:
                raise RuntimeError("Unexpected alignment block.")

            aligned_reference.extend(reference[r_start:r_end])
            aligned_sequence.extend(sequence[s_start:s_end])

        elif r_length:
            aligned_reference.extend(reference[r_start:r_end])
            aligned_sequence.extend("-" * r_length)

        elif s_length:
            aligned_reference.extend("-" * s_length)
            aligned_sequence.extend(sequence[s_start:s_end])

    return "".join(aligned_reference), "".join(aligned_sequence)


def build_star_alignment(sequences, sequence_type="DNA"):
    """
    Build a reference-centred star alignment.
    """
    cleaned, sequence_type = validate_sequences(
        sequences, sequence_type
    )

    names = list(cleaned.keys())
    reference_name = names[0]
    reference = cleaned[reference_name]

    aligner = create_aligner(sequence_type)

    pairwise_results = {}
    max_insertions = [0] * (len(reference) + 1)

    for name in names:
        if name == reference_name:
            continue

        aligned_ref, aligned_seq = align_to_reference(
            reference, cleaned[name], aligner
        )
        pairwise_results[name] = (aligned_ref, aligned_seq)

        # Map insertion lengths at each reference index
        ref_idx = 0
        i = 0
        while i < len(aligned_ref):
            if aligned_ref[i] == "-":
                start = i
                while i < len(aligned_ref) and aligned_ref[i] == "-":
                    i += 1
                ins_len = i - start
                if max_insertions[ref_idx] < ins_len:
                    max_insertions[ref_idx] = ins_len
            else:
                ref_idx += 1
                i += 1

    final_alignment = {name: [] for name in names}

    for name in names:
        if name == reference_name:
            # Reference has no insertions relative to itself
            for ref_idx in range(len(reference) + 1):
                slot_size = max_insertions[ref_idx]
                if slot_size > 0:
                    final_alignment[reference_name].extend(["-"] * slot_size)
                if ref_idx < len(reference):
                    final_alignment[reference_name].append(reference[ref_idx])
        else:
            aligned_ref, aligned_seq = pairwise_results[name]
            ref_idx = 0
            i = 0
            while ref_idx <= len(reference):
                slot_size = max_insertions[ref_idx]
                if slot_size > 0:
                    ins_seq = []
                    if i < len(aligned_ref) and aligned_ref[i] == "-":
                        start = i
                        while i < len(aligned_ref) and aligned_ref[i] == "-":
                            i += 1
                        ins_seq = list(aligned_seq[start:i])
                    final_alignment[name].extend(ins_seq)
                    final_alignment[name].extend(["-"] * (slot_size - len(ins_seq)))

                if ref_idx < len(reference):
                    # Skip any reference gap symbols in the pairwise alignment
                    while i < len(aligned_ref) and aligned_ref[i] == "-":
                        i += 1
                    if i < len(aligned_ref):
                        final_alignment[name].append(aligned_seq[i])
                        i += 1
                    else:
                        final_alignment[name].append("-")
                ref_idx += 1

    # Ensure all aligned strings have uniform length by padding any trailing mismatches
    max_len = max(len(final_alignment[name]) for name in names)
    for name in names:
        curr_len = len(final_alignment[name])
        if curr_len < max_len:
            final_alignment[name].extend(["-"] * (max_len - curr_len))

    aligned_records = [
        SeqRecord(
            Seq("".join(final_alignment[name])),
            id=name,
            description=""
        )
        for name in names
    ]

    # Validate and build MSA
    msa = MultipleSeqAlignment(aligned_records)
    return msa


def calculate_conservation(msa):
    if len(msa) == 0:
        raise ValueError("Alignment cannot be empty.")

    conservation = []

    for position in range(msa.get_alignment_length()):
        column = [
            record.seq[position]
            for record in msa
        ]

        counts = Counter(
            residue for residue in column
            if residue != "-"
        )

        total = sum(counts.values())

        if total == 0:
            conservation.append({
                "position": position + 1,
                "consensus": "-",
                "conservation_percent": 0.0
            })
            continue

        consensus, count = counts.most_common(1)[0]

        conservation.append({
            "position": position + 1,
            "consensus": consensus,
            "conservation_percent": round(
                count / total * 100, 2
            )
        })

    return conservation


def get_consensus_sequence(msa):
    conservation = calculate_conservation(msa)

    return "".join(
        item["consensus"]
        for item in conservation
    )


def analyze_msa(sequences, sequence_type="DNA"):
    msa = build_star_alignment(sequences, sequence_type)

    conservation = calculate_conservation(msa)

    alignment_length = msa.get_alignment_length()

    conserved_positions = sum( 
        item["conservation_percent"] == 100
        for item in conservation
    )

    gap_counts = []

    for position in range(alignment_length):
        gaps = sum(
            record.seq[position] == "-"
            for record in msa
        )
        gap_counts.append(gaps)

    return {
        "sequence_type": sequence_type.upper(),
        "number_of_sequences": len(msa),
        "alignment_length": alignment_length,
        "aligned_sequences": {
            record.id: str(record.seq)
            for record in msa
        },
        "consensus_sequence": get_consensus_sequence(msa),
        "conservation": conservation,
        "fully_conserved_positions": conserved_positions,
        "fully_conserved_percent": round(
            conserved_positions / alignment_length * 100, 2
        ) if alignment_length else 0,
        "gap_counts_per_position": gap_counts
    }
