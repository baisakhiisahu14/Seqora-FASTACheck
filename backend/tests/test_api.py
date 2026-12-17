
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fastapi.testclient import TestClient
from main import app

client = TestClient(app)


def test_home():
    response = client.get("/")
    assert response.status_code == 200
    assert response.json()["status"] == "running"


def test_health():
    response = client.get("/health")
    assert response.status_code == 200
    assert response.json()["status"] == "healthy"


def test_fasta_validation():
    response = client.post(
        "/api/fasta/validate",
        json={
            "sequence": ">seq1\nATGCGTACGTAG",
            "sequence_type": "DNA"
        }
    )
    assert response.status_code == 200


def test_dna_analysis():
    response = client.post(
        "/api/dna/analyze",
        json={
            "sequence": "ATGCGTACGTAG",
            "sequence_type": "DNA"
        }
    )
    assert response.status_code == 200


def test_translation():
    response = client.post(
        "/api/translation",
        json={
            "sequence": "ATGGCTTAA",
            "genetic_code": 1
        }
    )
    assert response.status_code == 200


def test_protein_analysis():
    response = client.post(
        "/api/protein/analyze",
        json={
            "sequence": "MKWVTFISLL",
            "sequence_type": "PROTEIN"
        }
    )
    assert response.status_code == 200


def test_primer_analysis():
    response = client.post(
        "/api/primer/analyze",
        json={
            "primer": "ATGCGTACGTAGCTAGCTGC"
        }
    )
    assert response.status_code == 200


def test_genomic_analysis():
    response = client.post(
        "/api/genomic/analyze",
        json={
            "sequence": "ATGCGCGATATATATGGG",
            "k": 3
        }
    )
    assert response.status_code == 200


def test_msa():
    response = client.post(
        "/api/msa",
        json={
            "sequence_type": "DNA",
            "sequences": {
                "A": "ATGCCGTTAACG",
                "B": "ATGCCGTTAACG",
                "C": "ATGCCGTTACG"
            }
        }
    )
    assert response.status_code == 200


def test_phylogeny():
    response = client.post(
        "/api/phylogeny",
        json={
            "method": "nj",
            "model": "identity",
            "aligned_sequences": {
                "A": "ATGCCGTTAACG",
                "B": "ATGCCGTTAACG",
                "C": "ATGCCGTTACGA"
            }
        }
    )
    assert response.status_code == 200


def test_invalid_primer():
    response = client.post(
        "/api/primer/analyze",
        json={"primer": "ATGCXYZ"}
    )
    assert response.status_code == 400
