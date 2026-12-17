
import csv
import json
import statistics
from io import StringIO

from services.fasta_service import analyze_fasta


def calculate_assembly_statistics(lengths):
    if not lengths:
        raise ValueError("At least one sequence length is required.")

    if any(not isinstance(length, int) or length <= 0 for length in lengths):
        raise ValueError("Sequence lengths must be positive integers.")

    sorted_lengths = sorted(lengths, reverse=True)
    total_length = sum(sorted_lengths)
    half_length = total_length / 2

    cumulative = 0
    n50 = 0
    l50 = 0

    for length in sorted_lengths:
        cumulative += length
        l50 += 1

        if cumulative >= half_length:
            n50 = length
            break

    return {
        "total_length": total_length,
        "minimum_length": min(lengths),
        "maximum_length": max(lengths),
        "mean_length": round(statistics.mean(lengths), 2),
        "median_length": statistics.median(lengths),
        "n50": n50,
        "l50": l50,
        "sequence_count": len(lengths)
    }


def analyze_batch(fasta_text, sequence_type="DNA"):
    result = analyze_fasta(fasta_text, sequence_type)

    # FIXED: Retrieve 'results' key from fasta_service instead of 'records'
    records = result.get("results", [])

    if not records:
        raise ValueError("No valid FASTA records found.")

    lengths = [
        record["length"]
        for record in records
    ]

    assembly_stats = calculate_assembly_statistics(lengths)

    # FIXED: Use correct 'gc_percentage' key from fasta_service instead of 'gc_content_percent'
    gc_values = [
        record["gc_percentage"]
        for record in records
        if record.get("gc_percentage") is not None
    ]

    gc_summary = {
        "mean_gc_content": (
            round(statistics.mean(gc_values), 2)
            if gc_values else None
        ),
        "minimum_gc_content": (
            round(min(gc_values), 2)
            if gc_values else None
        ),
        "maximum_gc_content": (
            round(max(gc_values), 2)
            if gc_values else None
        )
    }

    return {
        "sequence_type": sequence_type.upper(),
        "assembly_statistics": assembly_stats,
        "gc_summary": gc_summary,
        "records": records
    }


def export_batch_csv(batch_result):
    output = StringIO()

    records = batch_result["records"]

    if not records:
        raise ValueError("No records available for CSV export.")

    fieldnames = list(records[0].keys())

    writer = csv.DictWriter(
        output,
        fieldnames=fieldnames
    )

    writer.writeheader()

    for record in records:
        writer.writerow(record)

    return output.getvalue()


def export_batch_json(batch_result):
    return json.dumps(
        batch_result,
        indent=4,
        ensure_ascii=False
    )


def analyze_multiple_batches(fasta_files, sequence_type="DNA"):
    """
    fasta_files: dictionary of filename -> FASTA text.
    """
    if not isinstance(fasta_files, dict) or not fasta_files:
        raise ValueError("Provide a non-empty dictionary of FASTA files.")

    results = {}

    for filename, fasta_text in fasta_files.items():
        if not isinstance(fasta_text, str):
            raise ValueError(f"Invalid FASTA content for {filename}.")

        results[filename] = analyze_batch(
            fasta_text,
            sequence_type
        )

    return results
