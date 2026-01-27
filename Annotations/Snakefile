from pathlib import Path

import pandas as pd

###############################################################################
# Config
###############################################################################

configfile: "config/config.yaml"

ROOT = Path(workflow.basedir).resolve()

MANIFEST_PATH = (ROOT / config["manifest"]).resolve()

PROTEINS_DIR = (ROOT / config["input_dirs"]["proteins"]).resolve()

ARAPORT_DMND = (ROOT / config["references"]["araport_dmnd"]).resolve()
RICE_DMND = (ROOT / config["references"]["rice_dmnd"]).resolve()

ARAPORT_DESC_RAW = (ROOT / config["references"]["araport_desc"]).resolve()
RICE_DESC_RAW = (ROOT / config["references"]["rice_desc"]).resolve()

THREADS_DIAMOND = int(config.get("threads", {}).get("diamond", 8))
EVALUE_AT = str(config.get("diamond", {}).get("evalue_at", 0.1))
EVALUE_OS = str(config.get("diamond", {}).get("evalue_os", 0.1))

###############################################################################
# Manifest parsing / helpers
###############################################################################


def _require_cols(df: pd.DataFrame, cols: list[str], path: Path):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(
            f"Manifest missing required columns: {missing}. "
            f"File: {path}. Columns present: {list(df.columns)}"
        )


def resolve_input_path(original_file: str) -> Path:
    """
    Resolve an input proteome file name to a real file path.

    Search order:
      1) If original_file is an absolute/relative path that exists -> use it
      2) {proteins}/{original_file}
    """
    original_file = str(original_file).strip()
    if not original_file:
        raise ValueError("original_file is empty in manifest")

    p = Path(original_file)
    if p.is_absolute() and p.exists():
        return p
    # allow paths relative to repo root
    p2 = (ROOT / p)
    if p2.exists():
        return p2.resolve()

    candidates = [PROTEINS_DIR / original_file]
    for c in candidates:
        if c.exists():
            return c.resolve()

    raise FileNotFoundError(
        f"Could not resolve original_file '{original_file}'. Tried: "
        + ", ".join(str(x) for x in candidates)
    )


manifest = pd.read_csv(MANIFEST_PATH, sep="\t", dtype=str, comment="#").fillna("")
_require_cols(manifest, ["genome", "original_file", "primary_rule"], MANIFEST_PATH)

manifest["genome"] = manifest["genome"].str.strip()
manifest = manifest[manifest["genome"] != ""].copy()

SAMPLES = manifest["genome"].tolist()

META = {}
for _, row in manifest.iterrows():
    genome = row["genome"]
    META[genome] = {
        "original_file": row["original_file"],
        "primary_rule": int(str(row["primary_rule"]).strip()),
    }

# Always-on sanity check: require manifest input files to exist under proteins/
missing = []
for s in SAMPLES:
    f = PROTEINS_DIR / META[s]["original_file"]
    if not f.exists():
        missing.append(str(f))
if missing:
    raise FileNotFoundError(
        "Sanity check failed: some manifest files do not exist under proteins/.\n"
        "Fix: add/copy/symlink them into proteins/.\n\n"
        + "\n".join(missing)
    )

# Optional "opposite" check: ensure there are no unlisted proteome FASTAs in proteins/.
# Enable with: snakemake ... --config check_all=true
if str(config.get("check_all", "false")).lower() in ("1", "true", "yes", "y", "on"):
    manifest_files = {str(META[s]["original_file"]).strip() for s in SAMPLES}
    fasta_exts = (".fa", ".faa", ".fasta")
    fasta_gz_exts = (".fa.gz", ".faa.gz", ".fasta.gz")

    unlisted = []
    for p in sorted(PROTEINS_DIR.iterdir()):
        if not p.is_file():
            continue
        name = p.name
        if name.endswith(fasta_exts) or name.endswith(fasta_gz_exts):
            if name not in manifest_files:
                unlisted.append(name)

    if unlisted:
        raise FileNotFoundError(
            "check_all failed: found proteome FASTA files in proteins/ that are not listed in proteomes.tsv.\n"
            "Either add them to the manifest or remove them from proteins/.\n\n"
            + "\n".join(unlisted)
        )


###############################################################################
# Rules
###############################################################################


rule all:
    input:
        expand("results/annotations/{sample}.annot.tsv.gz", sample=SAMPLES),
        expand("results/clean/{sample}.fa.gz", sample=SAMPLES),
        expand("results/logs/protein_ids.change/{sample}.done", sample=SAMPLES),


rule prepare_desc_tables:
    input:
        araport=str(ARAPORT_DESC_RAW),
        rice=str(RICE_DESC_RAW),
    output:
        at="resources/desc/desc_at.tsv.gz",
        os="resources/desc/desc_os.tsv.gz",
    message:
        "Preparing reference description tables (Araport11 + IRGSP rice)"
    shell:
        r"""
        mkdir -p resources/desc
        python scripts/prepare_desc_tables.py \
          --araport-desc {input.araport} \
          --rice-desc {input.rice} \
          --out-at {output.at} \
          --out-os {output.os}
        """


rule clean_proteome:
    input:
        fasta=lambda wc: str(resolve_input_path(META[wc.sample]["original_file"])),
    output:
        "results/clean/{sample}.fa.gz"
    params:
        primary_rule=lambda wc: META[wc.sample]["primary_rule"],
    message:
        "Cleaning proteome for {wildcards.sample}"
    shell:
        r"""
        mkdir -p results/clean
        python scripts/clean_proteome.py \
          --input {input.fasta} \
          --output {output} \
          --primary-rule {params.primary_rule}
        """

rule log_first_record_ids:
    input:
        original=lambda wc: str(resolve_input_path(META[wc.sample]["original_file"])),
        clean="results/clean/{sample}.fa.gz",
    output:
        marker="results/logs/protein_ids.change/{sample}.done",
    message:
        "Logging first-record protein ID change for {wildcards.sample}"
    shell:
        r"""
        mkdir -p results/logs/protein_ids.change
        python scripts/log_first_record_ids.py \
          --genome "{wildcards.sample}" \
          --original-fasta "{input.original}" \
          --clean-fasta "{input.clean}" \
          --out-tsv "protein_ids.change.tsv" \
          --marker "{output.marker}"
        """


rule diamond_at:
    input:
        fasta="results/clean/{sample}.fa.gz"
    output:
        tsv="results/diamond/{sample}/at.tsv"
    threads: max(THREADS_DIAMOND, 70)  # Use all cores when running with -j 1 --cores 70
    message:
        "DIAMOND blastp vs Araport11 for {wildcards.sample}"
    shell:
        r"""
        mkdir -p results/diamond/{wildcards.sample}
        
        # Run DIAMOND with error handling
        if ! diamond blastp \
          --db {ARAPORT_DMND} \
          --query {input.fasta} \
          --out {output.tsv} \
          --outfmt 6 qseqid sseqid \
          --max-target-seqs 1 \
          --evalue {EVALUE_AT} \
          --threads {threads} \
          --quiet 2>&1; then
            echo "ERROR: DIAMOND crashed or failed for {wildcards.sample}" >&2
            rm -f "{output.tsv}"
            exit 1
        fi
        
        # Validate output: fail if empty or missing
        if [ ! -s "{output.tsv}" ]; then
            echo "ERROR: DIAMOND output is empty or missing: {output.tsv}" >&2
            rm -f "{output.tsv}"
            exit 1
        fi
        """


rule diamond_os:
    input:
        fasta="results/clean/{sample}.fa.gz"
    output:
        tsv="results/diamond/{sample}/os.tsv"
    threads: max(THREADS_DIAMOND, 70)  # Use all cores when running with -j 1 --cores 70
    message:
        "DIAMOND blastp vs IRGSP rice for {wildcards.sample}"
    shell:
        r"""
        mkdir -p results/diamond/{wildcards.sample}
        
        # Run DIAMOND with error handling
        if ! diamond blastp \
          --db {RICE_DMND} \
          --query {input.fasta} \
          --out {output.tsv} \
          --outfmt 6 qseqid sseqid \
          --max-target-seqs 1 \
          --evalue {EVALUE_OS} \
          --threads {threads} \
          --quiet 2>&1; then
            echo "ERROR: DIAMOND crashed or failed for {wildcards.sample}" >&2
            rm -f "{output.tsv}"
            exit 1
        fi
        
        # Validate output: fail if empty or missing
        if [ ! -s "{output.tsv}" ]; then
            echo "ERROR: DIAMOND output is empty or missing: {output.tsv}" >&2
            rm -f "{output.tsv}"
            exit 1
        fi
        """


rule annotate:
    input:
        dmnd_at="results/diamond/{sample}/at.tsv",
        dmnd_os="results/diamond/{sample}/os.tsv",
        desc_at="resources/desc/desc_at.tsv.gz",
        desc_os="resources/desc/desc_os.tsv.gz",
    output:
        "results/annotations/{sample}.annot.tsv.gz"
    message:
        "Annotating {wildcards.sample} (AT + OS in memory)"
    shell:
        r"""
        mkdir -p results/annotations
        python scripts/annotate.py \
          --diamond-at {input.dmnd_at} \
          --diamond-os {input.dmnd_os} \
          --desc-at {input.desc_at} \
          --desc-os {input.desc_os} \
          --out {output}
        """


onsuccess:
    # Clean up desc tables on success (keep diamond TSVs and cleaned FASTAs)
    shell("rm -rf resources/desc || true")

