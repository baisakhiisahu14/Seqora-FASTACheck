const API_BASE_URL = "https://ken-where-later-lid.trycloudflare.com";

const TOOLS = {
    validate: {
        label: "FASTA Validation",
        endpoint: "/api/fasta/validate",
        kind: "sequence"
    },
    dna: {
        label: "DNA / RNA Analysis",
        endpoint: "/api/dna/analyze",
        kind: "sequence"
    },
    protein: {
        label: "Protein Analysis",
        endpoint: "/api/protein/analyze",
        kind: "sequence"
    },
    translation: {
        label: "DNA / RNA Translation",
        endpoint: "/api/translation",
        kind: "translation"
    },
    codon_usage: {
        label: "Codon Usage Analysis",
        endpoint: "/api/codon-usage",
        kind: "translation"
    },
    orfs: {
        label: "ORF Detection",
        endpoint: "/api/orfs",
        kind: "translation"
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

    if (!input || !sequenceType || !analysisType ||
        !analyzeButton || !resultsContainer) {
        console.error("FASTAcheck: Required HTML elements are missing.");
        return;
    }

    // Add all analysis tools to the existing dropdown.
    const originalValue = analysisType.value;

    Object.entries(TOOLS).forEach(([value, tool]) => {
        if (!Array.from(analysisType.options).some(o => o.value === value)) {
            const option = document.createElement("option");
            option.value = value;
            option.textContent = tool.label;
            analysisType.appendChild(option);
        }
    });

    if (TOOLS[originalValue]) {
        analysisType.value = originalValue;
    }

    // Additional input fields for specialized analyses.
    const extraPanel = document.createElement("div");
    extraPanel.id = "advancedAnalysisInputs";
    extraPanel.style.cssText = "display:grid;gap:14px;margin:18px 0;";

    input.parentElement.insertAdjacentElement("afterend", extraPanel);

    const FIELD_CONFIG = {
        translation: [
            {id:"genetic_code",label:"Genetic code",type:"number",value:"1"}
        ],
        codon_usage: [
            {id:"genetic_code",label:"Genetic code",type:"number",value:"1"}
        ],
        orfs: [
            {id:"genetic_code",label:"Genetic code",type:"number",value:"1"}
        ],
        motif: [
            {id:"motif",label:"Motif sequence",placeholder:"Example: ATGCGT"}
        ],
        multiple_motifs: [
            {id:"motifs",label:"Motifs (comma separated)",placeholder:"ATG, TATA, GCG"}
        ],
        restriction: [
            {id:"enzymes",label:"Restriction enzymes (comma separated)",placeholder:"EcoRI, BamHI, HindIII"}
        ],
        alignment: [
            {id:"sequence_b",label:"Second sequence",type:"textarea",placeholder:"Enter the second sequence"},
            {id:"mode",label:"Alignment mode",type:"select",options:["global","local"],value:"global"}
        ],
        genomic: [
            {id:"k",label:"K-mer size",type:"number",value:"3"}
        ],
        variants: [
            {id:"reference",label:"Reference sequence",type:"textarea",placeholder:"Enter reference DNA"},
            {id:"query",label:"Query sequence",type:"textarea",placeholder:"Enter query DNA"}
        ],
        primer: [
            {id:"primer",label:"Primer sequence",placeholder:"Enter primer sequence"}
        ],
        primer_pair: [
            {id:"forward_primer",label:"Forward primer",placeholder:"Enter forward primer"},
            {id:"reverse_primer",label:"Reverse primer",placeholder:"Enter reverse primer"}
        ],
        phylogeny: [
            {id:"method",label:"Tree construction method",type:"select",options:["nj","upgma"],value:"nj"},
            {id:"model",label:"Distance model",type:"select",options:["identity","blastn","trans"],value:"identity"}
        ],
        multiple_batch: [
            {id:"fasta_files",label:"FASTA files (separate each file with a line containing ---)",type:"textarea",placeholder:"Paste FASTA file contents here"}
        ]
    };

    function createField(field) { 
        const wrapper = document.createElement("div");
        wrapper.style.cssText = "display:grid;gap:7px;";

        const label = document.createElement("label");
        label.textContent = field.label;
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
        element.style.cssText = "width:100%;box-sizing:border-box;padding:12px;border:1px solid #ddd;border-radius:10px;font:inherit;background:white;";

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

        if (["msa","phylogeny"].includes(tool.kind)) {
            helper.textContent = "Paste FASTA records with a separate >header for each sequence.";
        } else if (tool.kind === "multiple_batch") {
            helper.textContent = "Separate individual FASTA files with a line containing three hyphens (---).";
        } else if (["variants","alignment"].includes(tool.kind)) {
            helper.textContent = "Use the additional sequence fields above for this analysis.";
        } else {
            helper.textContent = "Enter the primary sequence in the main sequence input box.";
        }

        extraPanel.appendChild(helper);
    }

    analysisType.addEventListener("change", updateFields);
    updateFields();

    function getField(id) {
        return document.getElementById("fasta_" + id)?.value.trim() || "";
    }

    function parseFasta(text) {
        const records = [];
        let current = "";

        text.split(/\r?\n/).forEach(line => {
            const value = line.trim();
            if (!value) return;

            if (value.startsWith(">")) {
                if (current) records.push(current);
                current = value + "\n";
            } else {
                if (!current) current = ">Sequence_" + (records.length + 1) + "\n";
                current += value + "\n";
            }
        });

        if (current) records.push(current);

        return records;
    }

    function getRawSequence(text) {
        return text.split(/\r?\n/)
            .filter(line => !line.trim().startsWith(">"))
            .join("")
            .replace(/\s+/g, "")
            .toUpperCase();
    }

    function getSequenceType() {
        return sequenceType.value.toUpperCase();
    }

    function buildPayload(kind) {
        const text = input.value.trim();
        const raw = getRawSequence(text);
        const type = getSequenceType();

        if (!text) throw new Error("Please enter a sequence.");

        switch (kind) {
            case "validate":
                return {
                    sequence: text.startsWith(">") ? text : ">FASTAcheck_Sequence\n" + text,
                    sequence_type: type
                };

            case "dna":
                return {
                    sequence: text.startsWith(">") ? text : ">FASTAcheck_Sequence\n" + text,
                    sequence_type: type
                };

            case "protein":
                return {
                    sequence: raw,
                    sequence_type: "PROTEIN"
                };

            case "translation":
            case "codon_usage":
            case "orfs":
                return {
                    sequence: raw,
                    genetic_code: Number(getField("genetic_code") || 1)
                };

            case "motif":
                if (!getField("motif")) throw new Error("Enter a motif sequence.");
                return {
                    sequence: raw,
                    motif: getField("motif"),
                    both_strands: true
                };

            case "multiple_motifs":
                return {
                    sequence: raw,
                    motifs: getField("motifs").split(",").map(x => x.trim()).filter(Boolean),
                    both_strands: true
                };

            case "restriction":
                return {
                    sequence: raw,
                    enzymes: getField("enzymes").split(",").map(x => x.trim()).filter(Boolean)
                };

            case "alignment":
                return {
                    sequence_a: raw,
                    sequence_b: getRawSequence(getField("sequence_b")),
                    sequence_type: type,
                    mode: getField("mode") || "global"
                };

            case "genomic":
                return {
                    sequence: raw,
                    k: Number(getField("k") || 3)
                };

            case "variants":
                return {
                    reference: getRawSequence(getField("reference")),
                    query: getRawSequence(getField("query"))
                };

            case "primer":
                return {primer: raw};

            case "primer_pair":
                return {
                    forward_primer: getField("forward_primer"),
                    reverse_primer: getField("reverse_primer")
                };

            case "msa":
                return {
                    sequences: parseFasta(text).map(record => getRawSequence(record)),
                    sequence_type: type
                };

            case "phylogeny":
                return {
                    aligned_sequences: parseFasta(text).map(record => getRawSequence(record)),
                    method: getField("method") || "nj",
                    model: getField("model") || "identity"
                };

            case "batch":
                return {
                    fasta_text: text.startsWith(">") ? text : ">FASTAcheck_Sequence\n" + text,
                    sequence_type: type
                };

            case "multiple_batch":
                return {
                    fasta_files: getField("fasta_files").split(/^\s*---\s*$/m).map(x => x.trim()).filter(Boolean),
                    sequence_type: type
                };

            default:
                throw new Error("Unsupported analysis.");
        } 
    }

    function showMessage(message, color) {
        resultsContainer.replaceChildren();

        const box = document.createElement("div");
        box.style.cssText = "padding:18px;border:1px solid #ddd;border-radius:14px;color:" + (color || "#555") + ";white-space:pre-wrap;";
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
        title.style.cssText = "font-size:28px;letter-spacing:-1px;margin:0 0 8px;";

        const subtitle = document.createElement("p");
        subtitle.textContent = "FASTAcheck analysis completed.";
        subtitle.style.cssText = "color:#777;margin:0;";

        heading.append(title, subtitle);
        wrapper.appendChild(heading);

        const result = data.results?.[0] || data;
        const metrics = [];

        if (result.length !== undefined) metrics.push(["Sequence length", result.length]);
        if (result.gc_percentage !== undefined) metrics.push(["GC content", result.gc_percentage + "%"]);
        if (result.status) metrics.push(["Status", result.status]);
        if (data.total_sequences !== undefined) metrics.push(["Sequences", data.total_sequences]);
        if (data.valid_sequences !== undefined) metrics.push(["Valid sequences", data.valid_sequences]);

        if (metrics.length) {
            const grid = document.createElement("div");
            grid.style.cssText = "display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:12px;";

            metrics.forEach(([label, value]) => {
                const card = document.createElement("div");
                card.style.cssText = "padding:20px;border:1px solid #e8e8e8;border-radius:15px;background:white;";

                const small = document.createElement("p");
                small.textContent = label;
                small.style.cssText = "font-size:12px;color:#777;margin:0 0 10px;";

                const large = document.createElement("h3");
                large.textContent = String(value);
                large.style.cssText = "font-size:25px;margin:0;overflow-wrap:anywhere;";

                card.append(small, large);
                grid.appendChild(card);
            });

            wrapper.appendChild(grid);
        }

        const composition = result.composition || result.nucleotide_counts || result.amino_acid_counts;

        if (composition && Object.keys(composition).length) {
            const section = document.createElement("section");
            section.style.cssText = "padding:22px;border:1px solid #e8e8e8;border-radius:15px;background:white;";

            const h3 = document.createElement("h3");
            h3.textContent = "Sequence composition";
            section.appendChild(h3);

            const total = Object.values(composition).reduce((a, b) => a + Number(b || 0), 0);

            Object.entries(composition).forEach(([key, value]) => {
                const row = document.createElement("div");
                row.style.cssText = "display:grid;grid-template-columns:30px 1fr 75px;gap:10px;align-items:center;margin:12px 0;";

                const name = document.createElement("strong");
                name.textContent = key;

                const track = document.createElement("div");
                track.style.cssText = "height:9px;background:#eee;border-radius:20px;overflow:hidden;";

                const bar = document.createElement("div");
                bar.style.cssText = "height:100%;background:#2775e8;width:" + (total ? Number(value) / total * 100 : 0) + "%;";
                track.appendChild(bar);

                const count = document.createElement("span");
                count.textContent = String(value);
                count.style.cssText = "font-size:12px;text-align:right;color:#777;";

                row.append(name, track, count);
                section.appendChild(row);
            });

            wrapper.appendChild(section);
        }

        const details = document.createElement("details");
        details.style.cssText = "padding:20px;border:1px solid #e8e8e8;border-radius:15px;background:white;";

        const summary = document.createElement("summary");
        summary.textContent = "View complete analysis data";
        summary.style.cursor = "pointer";

        const pre = document.createElement("pre");
        pre.textContent = JSON.stringify(data, null, 2);
        pre.style.cssText = "white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px;overflow-x:auto;";

        details.append(summary, pre);
        wrapper.appendChild(details);

        const download = document.createElement("button");
        download.className = "button button-secondary";
        download.textContent = "Download JSON Report";

        download.addEventListener("click", () => {
            const blob = new Blob([JSON.stringify(data, null, 2)], {
                type: "application/json"
            });

            const url = URL.createObjectURL(blob);
            const link = document.createElement("a");
            link.href = url;
            link.download = "FASTAcheck_report.json";
            link.click();
            URL.revokeObjectURL(url);
        });

        wrapper.appendChild(download);
        resultsContainer.appendChild(wrapper);
    }

    analyzeButton.addEventListener("click", async () => {
        const tool = TOOLS[analysisType.value];

        if (!tool) {
            showMessage("Select an analysis tool first.", "#b45309");
            return;
        }

        let payload;

        try { 
            payload = buildPayload(tool.kind);
        } catch (error) {
            showMessage(error.message, "#b45309");
            return;
        }

        if (tool.kind === "msa" || tool.kind === "phylogeny") {
            if (payload.sequences?.length < 2 || payload.aligned_sequences?.length < 2) {
                showMessage("Please provide at least two FASTA sequences.", "#b45309");
                return;
            } 
        }

        analyzeButton.disabled = true;
        analyzeButton.textContent = "Analyzing...";

        showMessage("FASTAcheck is processing your request...");

        try {
            const response = await fetch(API_BASE_URL + tool.endpoint, {
                method: "POST",
                headers: {"Content-Type": "application/json"},
                body: JSON.stringify(payload)
            });

            const responseText = await response.text();
            let data;

            try {
                data = JSON.parse(responseText);
            } catch {
                throw new Error("The backend returned an unreadable response.");
            }

            if (!response.ok) {
                throw new Error(
                    typeof data.detail === "string"
                        ? data.detail
                        : JSON.stringify(data.detail || data)
                );
            }

            renderResults(data);

        } catch (error) {
            console.error("FASTAcheck error:", error);
            showMessage("Analysis failed:\n" + error.message, "#b91c1c");
        } finally {
            analyzeButton.disabled = false;
            analyzeButton.textContent = "Run Analysis";
        }
    });

    clearButton?.addEventListener("click", () => {
        input.value = "";
        extraPanel.querySelectorAll("input, textarea").forEach(el => el.value = "");
        resultsContainer.replaceChildren();

        if (sequenceCount) {
            sequenceCount.textContent = "0 characters";
        }
    });

    input.addEventListener("input", () => {
        if (sequenceCount) {
            sequenceCount.textContent = input.value.length + " characters";
        }
    });

    console.log("FASTAcheck initialized.");
    console.log("Available analysis tools:", Object.keys(TOOLS).length);
});
