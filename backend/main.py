
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, Field

from services.fasta_service import analyze_fasta
from services.dna_service import analyze_dna_rna

from services.translation_service import (
    translate_sequence,
    codon_usage,
    detect_orfs
)

from services.protein_service import analyze_protein

from services.motif_service import (
    search_motif,
    search_multiple_motifs,
    restriction_analysis
)

from services.alignment_service import pairwise_alignment

from services.genomic_service import (
    analyze_genomic_sequence,
    detect_variants
)

from services.primer_service import (
    analyze_primer,
    analyze_primer_pair
)

from services.msa_service import analyze_msa
from services.phylogeny_service import analyze_phylogeny

from services.batch_service import (
    analyze_batch,
    analyze_multiple_batches
)


app = FastAPI(
    title="FASTAcheck API",
    description="A modular bioinformatics sequence analysis platform.",
    version="1.0.0"
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=False,
    allow_methods=["*"],
    allow_headers=["*"]
)


class SequenceRequest(BaseModel):
    sequence: str
    sequence_type: str = "DNA"


class TranslationRequest(BaseModel):
    sequence: str
    genetic_code: int = 1


class MotifRequest(BaseModel):
    sequence: str
    motif: str
    both_strands: bool = True


class MultipleMotifRequest(BaseModel):
    sequence: str
    motifs: list[str]
    both_strands: bool = True


class RestrictionRequest(BaseModel):
    sequence: str
    enzymes: list[str] = Field(default_factory=list)


class AlignmentRequest(BaseModel):
    sequence_a: str
    sequence_b: str
    sequence_type: str = "DNA"
    mode: str = "global"


class VariantRequest(BaseModel):
    reference: str
    query: str


class KmerRequest(BaseModel):
    sequence: str
    k: int = 3


class PrimerRequest(BaseModel):
    primer: str


class PrimerPairRequest(BaseModel):
    forward_primer: str
    reverse_primer: str


class MSARequest(BaseModel):
    sequences: dict[str, str]
    sequence_type: str = "DNA"


class PhylogenyRequest(BaseModel):
    aligned_sequences: dict[str, str]
    method: str = "nj"
    model: str = "identity"


class BatchRequest(BaseModel):
    fasta_text: str
    sequence_type: str = "DNA"


class MultipleBatchRequest(BaseModel):
    fasta_files: dict[str, str]
    sequence_type: str = "DNA"


def execute_analysis(function, *args, **kwargs):
    try:
        return function(*args, **kwargs)
    except (ValueError, KeyError) as error:
        raise HTTPException(status_code=400, detail=str(error))
    except Exception as error:
        raise HTTPException(
            status_code=500,
            detail=f"Analysis failed: {str(error)}"
        )


@app.get("/")
def home():
    return {
        "message": "Welcome to FASTAcheck API",
        "status": "running",
        "version": "1.0.0"
    }


@app.get("/health")
def health():
    return {"status": "healthy"}


@app.post("/api/fasta/validate")
def fasta_validation(request: SequenceRequest):
    return execute_analysis(
        analyze_fasta, request.sequence, request.sequence_type
    )


@app.post("/api/dna/analyze")
def dna_analysis(request: SequenceRequest):
    return execute_analysis(
        analyze_dna_rna, request.sequence, request.sequence_type
    )


@app.post("/api/translation")
def translation(request: TranslationRequest):
    kwargs = {'table_id': request.genetic_code}

    return execute_analysis(
        translate_sequence,
        request.sequence,
        **kwargs
    )


@app.post("/api/codon-usage")
def codon_usage_analysis(request: TranslationRequest):
    return execute_analysis(codon_usage, request.sequence)


@app.post("/api/orfs")
def orf_analysis(request: TranslationRequest):
    return execute_analysis(
        detect_orfs, request.sequence, request.genetic_code
    )


@app.post("/api/protein/analyze")
def protein_analysis(request: SequenceRequest):
    return execute_analysis(analyze_protein, request.sequence)


@app.post("/api/motif/search")
def motif_search(request: MotifRequest):
    return execute_analysis(
        search_motif,
        request.sequence,
        request.motif,
        request.both_strands
    )


@app.post("/api/motif/search-multiple")
def multiple_motif_search(request: MultipleMotifRequest):
    return execute_analysis(
        search_multiple_motifs,
        request.sequence,
        request.motifs
    )


@app.post("/api/restriction")
def restriction_search(request: RestrictionRequest):
    return execute_analysis(
        restriction_analysis,
        request.sequence,
        request.enzymes
    )


@app.post("/api/alignment")
def alignment(request: AlignmentRequest):
    return execute_analysis(
        pairwise_alignment,
        request.sequence_a,
        request.sequence_b,
        request.sequence_type,
        request.mode
    )


@app.post("/api/genomic/analyze")
def genomic_analysis(request: KmerRequest):
    return execute_analysis(
        analyze_genomic_sequence,
        request.sequence,
        request.k
    )


@app.post("/api/genomic/variants")
def genomic_variants(request: VariantRequest):
    return execute_analysis(
        detect_variants,
        request.reference,
        request.query
    )


@app.post("/api/primer/analyze")
def primer_analysis(request: PrimerRequest):
    return execute_analysis(analyze_primer, request.primer)


@app.post("/api/primer/pair")
def primer_pair_analysis(request: PrimerPairRequest):
    return execute_analysis(
        analyze_primer_pair,
        request.forward_primer,
        request.reverse_primer
    )


@app.post("/api/msa")
def multiple_sequence_alignment(request: MSARequest):
    return execute_analysis(
        analyze_msa,
        request.sequences,
        request.sequence_type
    )


@app.post("/api/phylogeny")
def phylogenetic_analysis(request: PhylogenyRequest):
    return execute_analysis(
        analyze_phylogeny,
        request.aligned_sequences,
        request.method,
        request.model
    )


@app.post("/api/batch/analyze")
def batch_analysis(request: BatchRequest):
    return execute_analysis(
        analyze_batch,
        request.fasta_text,
        request.sequence_type
    )


@app.post("/api/batch/multiple")
def multiple_batch_analysis(request: MultipleBatchRequest):
    return execute_analysis(
        analyze_multiple_batches,
        request.fasta_files,
        request.sequence_type
    )
