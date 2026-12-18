const API_BASE_URL = "https://seqora-backend.onrender.com";

const TOOLS = {
    validate: {
        label: "FASTA Validation",
        endpoint: "/api/fasta/validate",
        kind: "validate"
    },
    dna: {
        label: "DNA / RNA Analysis",
        endpoint: "/api/dna/analyze",
        kind: "dna"
    },
    protein: {
        label: "Protein Analysis",
        endpoint: "/api/protein/analyze",
        kind: "protein"
    },
    translation: {
        label: "DNA / RNA Translation",
        endpoint: "/api/translation",
        kind: "translation"
    },
    codon_usage: {
        label: "Codon Usage Analysis",
        endpoint: "/api/codon-usage",
        kind: "codon_usage"
    },
    orfs: {
        label: "ORF Detection",
        endpoint: "/api/orfs",
        kind: "orfs"
    },
    motif: {
        label: "Motif Search",
        endpoint: "/api/motif/search",
        kind: "motif"
    },
    multiple_motifs: {
        label: "Multiple Motif Search",
        endpoint: "/api/motif/search-multiple",
        kind: "multiple_motifs"
    },
    restriction: {
        label: "Restriction Enzyme Analysis",
        endpoint: "/api/restriction",
        kind: "restriction"
    },
    alignment: {
        label: "Pairwise Sequence Alignment",
        endpoint: "/api/alignment",
        kind: "alignment"
    },
    genomic: {
        label: "Genomic Analysis",
        endpoint: "/api/genomic/analyze",
        kind: "genomic"
    },
    variants: {
        label: "SNP / Indel Detection",
        endpoint: "/api/genomic/variants",
        kind: "variants"
    },
    primer: {
        label: "Primer Analysis",
        endpoint: "/api/primer/analyze",
        kind: "primer"
    },
    primer_pair: {
        label: "Primer Pair Analysis",
        endpoint: "/api/primer/pair",
        kind: "primer_pair"
    },
    msa: {
        label: "Multiple Sequence Alignment",
        endpoint: "/api/msa",
        kind: "msa"
    },
    phylogeny: {
        label: "Phylogenetic Analysis",
        endpoint: "/api/phylogeny",
        kind: "phylogeny"
    },
    batch: {
        label: "Batch FASTA Analysis",
        endpoint: "/api/batch/analyze",
        kind: "batch"
    },
    multiple_batch: {
        label: "Multiple Batch Analysis",
        endpoint: "/api/batch/multiple",
        kind: "multiple_batch"
    }
};

document.addEventListener("DOMContentLoaded", () => {
    const input = document.getElementById("sequenceInput");
    const sequenceType = document.getElementById("sequenceType");
    const analysisType = document.getElementById("analysisType");
    const analyzeButton = document.getElementById("analyzeButton");
    const clearButton = document.getElementById("clearButton");
    const resultsContainer = document.getElementById("resultsContainer");
    const sequenceCount = document.getElementById("sequenceCount");

    if (
        !input ||
        !sequenceType ||
        !analysisType ||
        !analyzeButton ||
        !resultsContainer
    ) {
        console.error("FASTAcheck: Required HTML elements are missing.");
        return;
    }

    const originalValue = analysisType.value;

    Object.entries(TOOLS).forEach(([value, tool]) => {
        if (!Array.from(analysisType.options).some(option => option.value === value)) {
            const option = document.createElement("option");
            option.value = value;
            option.textContent = tool.label;
            analysisType.appendChild(option);
        }
    });

    if (TOOLS[originalValue]) {
        analysisType.value = originalValue;
    }

    const extraPanel = document.createElement("div");
    extraPanel.id = "advancedAnalysisInputs";
    extraPanel.style.cssText = "display:grid;gap:14px;margin:18px 0;";
    input.parentElement.insertAdjacentElement("afterend", extraPanel);

    const FIELD_CONFIG = {
        translation: [
            {
                id: "genetic_code",
                label: "Genetic code",
                type: "number",
                value: "1"
            }
        ],
        codon_usage: [
            {
                id: "genetic_code",
                label: "Genetic code",
                type: "number",
                value: "1"
            }
        ],
        orfs: [
            {
                id: "genetic_code",
                label: "Genetic code",
                type: "number",
                value: "1"
            }
        ],
        motif: [
            {
                id: "motif",
                label: "Motif sequence",
                placeholder: "Example: ATGCGT"
            }
        ],
        multiple_motifs: [
            {
                id: "motifs",
                label: "Motifs (comma separated)",
                placeholder: "ATG, TATA, GCG"
            }
        ],
        restriction: [
            {
                id: "enzymes",
                label: "Restriction enzymes (comma separated)",
                placeholder: "EcoRI, BamHI, HindIII"
            }
        ],
        alignment: [
            {
                id: "sequence_b",
                label: "Second sequence",
                type: "textarea",
                placeholder: "Enter the second sequence"
            },
            {
                id: "mode",
                label: "Alignment mode",
                type: "select",
                options: ["global", "local"],
                value: "global"
            }
        ],
        genomic: [
            {
                id: "k",
                label: "K-mer size",
                type: "number",
                value: "3"
            }
        ],
        variants: [
            {
                id: "reference",
                label: "Reference sequence",
                type: "textarea",
                placeholder: "Enter reference DNA"
            },
            {
                id: "query",
                label: "Query sequence",
                type: "textarea",
                placeholder: "Enter query DNA"
            }
        ],
        primer: [
            {
                id: "primer",
                label: "Primer sequence",
                placeholder: "Enter primer sequence"
            }
        ],
        primer_pair: [
            {
                id: "forward_primer",
                label: "Forward primer",
                placeholder: "Enter forward primer"
            },
            {
                id: "reverse_primer",
                label: "Reverse primer",
                placeholder: "Enter reverse primer"
            }
        ],
        phylogeny: [
            {
                id: "method",
                label: "Tree construction method",
                type: "select",
                options: ["nj", "upgma"],
                value: "nj"
            },
            {
                id: "model",
                label: "Distance model",
                type: "select",
                options: ["identity", "blastn", "trans"],
                value: "identity"
            }
        ],
        multiple_batch: [
            {
                id: "fasta_files",
                label: "FASTA files (separate each file with a line containing ---)",
                type: "textarea",
                placeholder: "Paste multiple FASTA files here"
            }
        ]
    };

    function createField(field) {
        const wrapper = document.createElement("div");
        wrapper.style.cssText = "display:grid;gap:7px;";

        const label = document.createElement("label");
        label.textContent = field.label;
        label.htmlFor = "fasta_" + field.id;
        label.style.cssText = "font-size:13px;font-weight:600;";

        let element;

        if (field.type === "textarea") {
            element = document.createElement("textarea");
            element.rows = 3;
        } else if (field.type === "select") {
            element = document.createElement("select");

            field.options.forEach(value => {
                const option = document.createElement("option");
                option.value = value;
                option.textContent = value.toUpperCase();
                element.appendChild(option);
            });
        } else {
            element = document.createElement("input");
            element.type = field.type || "text";
        }

        element.id = "fasta_" + field.id;
        element.placeholder = field.placeholder || "";
        element.style.cssText =
            "width:100%;box-sizing:border-box;padding:12px;" +
            "border:1px solid #ddd;border-radius:10px;" +
            "font:inherit;background:white;";

        if (field.value !== undefined) {
            element.value = field.value;
        }

        wrapper.append(label, element);
        extraPanel.appendChild(wrapper);
    }

    function updateFields() {
        extraPanel.replaceChildren();

        const tool = TOOLS[analysisType.value];
        if (!tool) return;

        const fields = FIELD_CONFIG[tool.kind] || [];
        fields.forEach(createField);

        const helper = document.createElement("p");
        helper.style.cssText = "font-size:12px;color:#888;margin:0;";

        if (tool.kind === "msa") {
            helper.textContent =
                "Enter at least two FASTA records. Different sequence lengths are allowed.";
        } else if (tool.kind === "phylogeny") {
            helper.textContent =
                "Enter at least three pre-aligned DNA FASTA sequences of equal length.";
        } else if (tool.kind === "multiple_batch") {
            helper.textContent =
                "Separate individual FASTA files with a line containing three hyphens (---).";
        } else if (tool.kind === "variants" || tool.kind === "alignment") {
            helper.textContent =
                "Enter both sequences in the additional fields above.";
        } else if (tool.kind === "primer_pair") {
            helper.textContent =
                "Enter both forward and reverse primer sequences.";
        } else if (tool.kind === "primer") {
            helper.textContent =
                "Enter the primer sequence in the additional field above.";
        } else {
            helper.textContent =
                "Enter the primary sequence in the main sequence input box.";
        }

        extraPanel.appendChild(helper);
    }

    analysisType.addEventListener("change", updateFields);
    updateFields();

    function getField(id) {
        const element = document.getElementById("fasta_" + id);
        return element ? element.value.trim() : "";
    }

    function getRawSequence(text) {
        return text
            .split(/\r?\n/)
            .filter(line => !line.trim().startsWith(">"))
            .join("")
            .replace(/\s+/g, "")
            .toUpperCase();
    }

    function parseFastaMap(text) {
        const records = {};
        let currentHeader = null;
        let currentSequence = [];

        function saveRecord() {
            if (currentHeader === null) return;

            const sequence = currentSequence.join("").toUpperCase();

            if (!sequence) {
                throw new Error(
                    "FASTA record " + currentHeader + " has no sequence."
                );
            }

            let name = currentHeader.split(/\s+/)[0];

            if (!name) {
                name = "Sequence_" + (Object.keys(records).length + 1);
            }

            let uniqueName = name;
            let counter = 2;

            while (Object.prototype.hasOwnProperty.call(records, uniqueName)) {
                uniqueName = name + "_" + counter;
                counter++;
            }

            records[uniqueName] = sequence;
        }

        text.split(/\r?\n/).forEach(line => {
            const value = line.trim();
            if (!value) return;

            if (value.startsWith(">")) {
                saveRecord();

                currentHeader = value.substring(1).trim();

                if (!currentHeader) {
                    throw new Error("A FASTA header cannot be empty.");
                }

                currentSequence = [];
            } else {
                if (currentHeader === null) {
                    currentHeader = "Sequence_1";
                }

                currentSequence.push(value.replace(/\s+/g, ""));
            }
        });

        saveRecord();

        if (Object.keys(records).length === 0) {
            throw new Error("No FASTA sequences were found.");
        }

        return records;
    }

    function parseMultipleFastaFiles(text) {
        const blocks = text
            .split(/^\s*---\s*$/m)
            .map(block => block.trim())
            .filter(Boolean);

        if (blocks.length === 0) {
            throw new Error("Please provide at least one FASTA file.");
        }

        const files = {};

        blocks.forEach((block, index) => {
            const filename = "batch_" + (index + 1) + ".fasta";

            if (!block.includes(">")) {
                throw new Error(
                    "Each FASTA file must contain a FASTA header beginning with >."
                );
            }

            files[filename] = block;
        });

        return files;
    }

    function getSequenceType() {
        return sequenceType.value.toUpperCase();
    }

    function requireSequence(sequence, message) {
        if (!sequence) {
            throw new Error(message || "Please enter a sequence.");
        }

        return sequence;
    }

    function buildPayload(kind) {
        const text = input.value.trim();
        const raw = getRawSequence(text);
        const type = getSequenceType();

        switch (kind) {
            case "validate":
                requireSequence(raw);

                return {
                    sequence: text.startsWith(">")
                        ? text
                        : ">FASTAcheck_Sequence\n" + text,
                    sequence_type: type
                };

            case "dna":
                requireSequence(raw);

                if (!["DNA", "RNA"].includes(type)) {
                    throw new Error(
                        "DNA / RNA analysis requires DNA or RNA sequence type."
                    );
                }

                return {
                    sequence: text.startsWith(">")
                        ? text
                        : ">FASTAcheck_Sequence\n" + text,
                    sequence_type: type
                };

            case "protein":
                requireSequence(raw);

                return {
                    sequence: raw,
                    sequence_type: "PROTEIN"
                };

            case "translation":
            case "codon_usage":
            case "orfs":
                requireSequence(raw);

                if (!["DNA", "RNA"].includes(type)) {
                    throw new Error(
                        "Translation, codon usage and ORF detection require DNA or RNA."
                    );
                }

                return {
                    sequence: raw,
                    genetic_code: Number(getField("genetic_code") || 1)
                };

            case "motif":
                requireSequence(raw);

                if (!getField("motif")) {
                    throw new Error("Enter a motif sequence.");
                }

                return {
                    sequence: raw,
                    motif: getField("motif").toUpperCase(),
                    both_strands: true
                };

            case "multiple_motifs": {
                requireSequence(raw);

                const motifs = getField("motifs")
                    .split(",")
                    .map(value => value.trim().toUpperCase())
                    .filter(Boolean);

                if (motifs.length === 0) {
                    throw new Error("Enter at least one motif.");
                }

                return {
                    sequence: raw,
                    motifs: motifs,
                    both_strands: true
                };
            }

            case "restriction": {
                requireSequence(raw);

                const enzymes = getField("enzymes")
                    .split(",")
                    .map(value => value.trim())
                    .filter(Boolean);

                if (enzymes.length === 0) {
                    throw new Error(
                        "Enter at least one restriction enzyme."
                    );
                }

                return {
                    sequence: raw,
                    enzymes: enzymes
                };
            }

            case "alignment": {
                requireSequence(raw);

                const sequenceB = getRawSequence(
                    getField("sequence_b")
                );

                requireSequence(
                    sequenceB,
                    "Enter the second sequence."
                );

                return {
                    sequence_a: raw,
                    sequence_b: sequenceB,
                    sequence_type: type,
                    mode: getField("mode") || "global"
                };
            }

            case "genomic":
                requireSequence(raw);

                return {
                    sequence: raw,
                    k: Number(getField("k") || 3)
                };

            case "variants": {
                const reference = getRawSequence(
                    getField("reference")
                );

                const query = getRawSequence(
                    getField("query")
                );

                requireSequence(
                    reference,
                    "Enter the reference sequence."
                );

                requireSequence(
                    query,
                    "Enter the query sequence."
                );

                return {
                    reference: reference,
                    query: query
                };
            }

            case "primer": {
                const primer = getRawSequence(
                    getField("primer") || text
                );

                requireSequence(primer, "Enter a primer sequence.");

                return {
                    primer: primer
                };
            }

            case "primer_pair": {
                const forwardPrimer = getField("forward_primer");
                const reversePrimer = getField("reverse_primer");

                requireSequence(
                    forwardPrimer,
                    "Enter the forward primer."
                );

                requireSequence(
                    reversePrimer,
                    "Enter the reverse primer."
                );

                return {
                    forward_primer: forwardPrimer.toUpperCase(),
                    reverse_primer: reversePrimer.toUpperCase()
                };
            }

            case "msa": {
                requireSequence(text);

                const sequences = parseFastaMap(text);

                if (Object.keys(sequences).length < 2) {
                    throw new Error(
                        "Please provide at least two named FASTA sequences for MSA."
                    );
                }

                return {
                    sequences: sequences,
                    sequence_type: type
                };
            }

            case "phylogeny": {
                requireSequence(text);

                if (type !== "DNA") {
                    throw new Error(
                        "The current phylogeny backend supports DNA sequences only."
                    );
                }

                const alignedSequences = parseFastaMap(text);
                const names = Object.keys(alignedSequences);

                if (names.length < 3) {
                    throw new Error(
                        "Phylogenetic analysis requires at least three sequences."
                    );
                }

                const lengths = names.map(
                    name => alignedSequences[name].length
                );

                if (new Set(lengths).size !== 1) {
                    throw new Error(
                        "Phylogenetic analysis requires pre-aligned sequences of equal length."
                    );
                }

                return {
                    aligned_sequences: alignedSequences,
                    method: getField("method") || "nj",
                    model: getField("model") || "identity"
                };
            }

            case "batch":
                requireSequence(text);

                return {
                    fasta_text: text.startsWith(">")
                        ? text
                        : ">FASTAcheck_Sequence\n" + text,
                    sequence_type: type
                };

            case "multiple_batch": {
                const fastaText = getField("fasta_files");

                requireSequence(
                    fastaText,
                    "Paste your FASTA files into the multiple-batch input."
                );

                const fastaFiles = parseMultipleFastaFiles(fastaText);

                return {
                    fasta_files: fastaFiles,
                    sequence_type: type
                };
            }

            default:
                throw new Error(
                    "Unsupported analysis type: " + kind
                );
        }
    }

    function showMessage(message, color) {
        resultsContainer.replaceChildren();

        const box = document.createElement("div");

        box.style.cssText =
            "padding:18px;border:1px solid #ddd;" +
            "border-radius:14px;color:" + (color || "#555") + ";" +
            "white-space:pre-wrap;";

        box.textContent = message;
        resultsContainer.appendChild(box);
    }

    function renderResults(data) {
        resultsContainer.replaceChildren();

        const wrapper = document.createElement("div");
        wrapper.style.cssText = "display:grid;gap:20px;";

        const heading = document.createElement("div");
        const title = document.createElement("h2");

        title.textContent = "Analysis Results";

        title.style.cssText =
            "font-size:28px;letter-spacing:-1px;margin:0 0 8px;";

        const subtitle = document.createElement("p");

        subtitle.textContent =
            "FASTAcheck analysis completed successfully.";

        subtitle.style.cssText = "color:#777;margin:0;";

        heading.append(title, subtitle);
        wrapper.appendChild(heading);

        const result = Array.isArray(data.results)
            ? (data.results[0] || data)
            : data;

        const metrics = [];

        function addMetric(label, value) {
            if (
                value !== undefined &&
                value !== null &&
                typeof value !== "object"
            ) {
                metrics.push([label, value]);
            }
        }

        addMetric("Sequence length", result.length);
        addMetric("Sequence length", data.sequence_length);

        addMetric(
            "GC content",
            result.gc_percentage !== undefined
                ? result.gc_percentage + "%"
                : undefined
        );

        addMetric(
            "GC content",
            data.gc_content !== undefined
                ? data.gc_content + "%"
                : undefined
        );

        addMetric("Status", result.status);
        addMetric("Total sequences", data.total_sequences);
        addMetric("Valid sequences", data.valid_sequences);
        addMetric("Sequences with issues", data.sequences_with_issues);
        addMetric("Number of sequences", data.number_of_sequences);
        addMetric("Alignment length", data.alignment_length);
        addMetric("Total ORFs", data.total_orfs);
        addMetric("Total motif matches", data.total_matches);
        addMetric(
            "Number of taxa",
            data.tree_statistics?.number_of_taxa
        );

        if (metrics.length > 0) {
            const grid = document.createElement("div");

            grid.style.cssText =
                "display:grid;" +
                "grid-template-columns:repeat(auto-fit,minmax(140px,1fr));" +
                "gap:12px;";

            metrics.forEach(([label, value]) => {
                const card = document.createElement("div");

                card.style.cssText =
                    "padding:20px;border:1px solid #e8e8e8;" +
                    "border-radius:15px;background:white;";

                const small = document.createElement("p");
                small.textContent = label;

                small.style.cssText =
                    "font-size:12px;color:#777;margin:0 0 10px;";

                const large = document.createElement("h3");
                large.textContent = String(value);

                large.style.cssText =
                    "font-size:25px;margin:0;overflow-wrap:anywhere;";

                card.append(small, large);
                grid.appendChild(card);
            });

            wrapper.appendChild(grid);
        }

        let composition =
            result.composition ||
            result.nucleotide_counts ||
            result.amino_acid_counts;

        if (data.composition && data.composition.counts) {
            composition = data.composition.counts;
        }

        if (composition && typeof composition === "object") {
            const numericEntries = Object.entries(composition)
                .filter(([, value]) => typeof value === "number");

            if (numericEntries.length > 0) {
                const section = document.createElement("section");

                section.style.cssText =
                    "padding:22px;border:1px solid #e8e8e8;" +
                    "border-radius:15px;background:white;";

                const h3 = document.createElement("h3");
                h3.textContent = "Sequence composition";

                section.appendChild(h3);

                const total = numericEntries.reduce(
                    (sum, [, value]) => sum + value,
                    0
                );

                numericEntries.forEach(([key, value]) => {
                    const row = document.createElement("div");

                    row.style.cssText =
                        "display:grid;" +
                        "grid-template-columns:30px 1fr 75px;" +
                        "gap:10px;align-items:center;margin:12px 0;";

                    const name = document.createElement("strong");
                    name.textContent = key;

                    const track = document.createElement("div");

                    track.style.cssText =
                        "height:9px;background:#eee;" +
                        "border-radius:20px;overflow:hidden;";

                    const bar = document.createElement("div");

                    bar.style.cssText =
                        "height:100%;background:#2775e8;width:" +
                        (total ? value / total * 100 : 0) +
                        "%;";

                    track.appendChild(bar);

                    const count = document.createElement("span");
                    count.textContent = String(value);

                    count.style.cssText =
                        "font-size:12px;text-align:right;color:#777;";

                    row.append(name, track, count);
                    section.appendChild(row);
                });

                wrapper.appendChild(section);
            }
        }

        const details = document.createElement("details");

        details.style.cssText =
            "padding:20px;border:1px solid #e8e8e8;" +
            "border-radius:15px;background:white;";

        const summary = document.createElement("summary");
        summary.textContent = "View complete analysis data";
        summary.style.cursor = "pointer";

        const pre = document.createElement("pre");
        pre.textContent = JSON.stringify(data, null, 2);

        pre.style.cssText =
            "white-space:pre-wrap;overflow-wrap:anywhere;" +
            "font-size:12px;overflow-x:auto;";

        details.append(summary, pre);
        wrapper.appendChild(details);

        const download = document.createElement("button");

        download.className = "button button-secondary";
        download.textContent = "Download JSON Report";

        download.addEventListener("click", () => {
            const blob = new Blob(
                [JSON.stringify(data, null, 2)],
                { type: "application/json" }
            );

            const url = URL.createObjectURL(blob);
            const link = document.createElement("a");

            link.href = url;
            link.download = "FASTAcheck_report.json";

            document.body.appendChild(link);
            link.click();
            link.remove();

            URL.revokeObjectURL(url);
        });

        wrapper.appendChild(download);
        resultsContainer.appendChild(wrapper);
    }

    analyzeButton.addEventListener("click", async () => {
        const tool = TOOLS[analysisType.value];

        if (!tool) {
            showMessage(
                "Select an analysis tool first.",
                "#b45309"
            );
            return;
        }

        let payload;

        try {
            payload = buildPayload(tool.kind);
        } catch (error) {
            showMessage(error.message, "#b45309");
            return;
        }

        analyzeButton.disabled = true;
        analyzeButton.textContent = "Analyzing...";

        showMessage("FASTAcheck is processing your request...");

        try {
            const response = await fetch(
                API_BASE_URL + tool.endpoint,
                {
                    method: "POST",
                    headers: {
                        "Content-Type": "application/json"
                    },
                    body: JSON.stringify(payload)
                }
            );

            const responseText = await response.text();

            let data;

            try {
                data = JSON.parse(responseText);
            } catch {
                throw new Error(
                    "The backend returned an unreadable response. Check the Render deployment logs."
                );
            }

            if (!response.ok) {
                const detail = data.detail;

                throw new Error(
                    typeof detail === "string"
                        ? detail
                        : JSON.stringify(detail || data)
                );
            }

            renderResults(data);

        } catch (error) {
            console.error("FASTAcheck error:", error);

            let message = error.message;

            if (
                error instanceof TypeError &&
                message.toLowerCase().includes("fetch")
            ) {
                message =
                    "Could not connect to the backend. Check whether the Render service is live, and verify the API URL and CORS settings.";
            }

            showMessage(
                "Analysis failed:\n" + message,
                "#b91c1c"
            );

        } finally {
            analyzeButton.disabled = false;
            analyzeButton.textContent = "Run Analysis →";
        }
    });

    clearButton?.addEventListener("click", () => {
        input.value = "";

        extraPanel
            .querySelectorAll("input, textarea")
            .forEach(element => {
                element.value = "";
            });

        resultsContainer.replaceChildren();

        if (sequenceCount) {
            sequenceCount.textContent = "0 characters";
        }
    });

    input.addEventListener("input", () => {
        if (sequenceCount) {
            sequenceCount.textContent =
                input.value.length + " characters";
        }
    });

    console.log("FASTAcheck initialized.");
    console.log(
        "Available analysis tools:",
        Object.keys(TOOLS).length
    );
});
