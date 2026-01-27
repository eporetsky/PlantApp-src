#!/usr/bin/env python3
import argparse
import gzip
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def open_maybe_gzip(path: str, mode: str):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)  # noqa: P201


def safe_seq(seq: str) -> str:
    # remove stop codon markers used in some proteomes
    return seq.replace("*", "").strip()


# Valid amino acid characters (standard 20 + ambiguous)
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY*XBUZ")
VALID_AA_STRICT = set("ACDEFGHIKLMNPQRSTVWY")  # Standard 20 only


def validate_sequence(seq: str, record_id: str) -> Tuple[bool, str, Optional[str]]:
    """
    Validate a protein sequence.
    Returns: (is_valid, cleaned_seq, error_message)
    """
    if not seq or len(seq.strip()) == 0:
        return False, "", f"Empty sequence for {record_id}"
    
    seq_upper = seq.upper().strip()
    
    # Check for invalid characters
    invalid_chars = set(seq_upper) - VALID_AA
    if invalid_chars:
        # Try to clean: remove invalid chars
        cleaned = "".join(c for c in seq_upper if c in VALID_AA)
        if len(cleaned) == 0:
            return False, "", f"Sequence {record_id} contains only invalid characters: {invalid_chars}"
        return False, cleaned, f"Removed invalid characters {invalid_chars} from {record_id}"
    
    # Check reasonable length (proteins should be > 0 and < 1M amino acids)
    if len(seq_upper) == 0:
        return False, "", f"Zero-length sequence for {record_id}"
    if len(seq_upper) > 1_000_000:
        return False, seq_upper, f"Extremely long sequence for {record_id} ({len(seq_upper)} AA) - possible corruption"
    
    # Check for suspicious patterns (all same character, very repetitive)
    if len(set(seq_upper)) == 1 and len(seq_upper) > 100:
        return False, seq_upper, f"Suspicious sequence for {record_id}: all same character '{seq_upper[0]}'"
    
    # Check for ambiguous characters and normalize them
    ambiguous_chars = [c for c in "BUZ" if c in seq_upper]
    
    # Count all ambiguous characters (X, B, U, Z)
    ambiguous_count = sum(1 for c in seq_upper if c in "XBUZ")
    
    # If >50% ambiguous, discard the sequence
    if ambiguous_count > len(seq_upper) * 0.5:
        return False, "", f"Too many ambiguous characters in {record_id} ({ambiguous_count}/{len(seq_upper)}) - discarded"
    
    # If <50% ambiguous but has B/U/Z, normalize them to X
    if ambiguous_chars:
        cleaned = seq_upper.replace("B", "X").replace("U", "X").replace("Z", "X")
        return True, cleaned, f"Normalized ambiguous characters {ambiguous_chars} to X in {record_id}"
    
    return True, seq_upper, None


def log_qc_issue(log_path: Path, sample: str, record_id: str, issue: str, action: str):
    """Log QC issues to a file outside Snakemake tracking."""
    with open(log_path, "a", encoding="utf-8") as f:
        timestamp = datetime.now().isoformat()
        f.write(f"{timestamp}\t{sample}\t{record_id}\t{issue}\t{action}\n")


def parse_phytozome_locus(description: str) -> Optional[str]:
    # e.g. "... locus=Acora.M055900 ..."
    for token in str(description).split():
        if token.startswith("locus="):
            return token.replace("locus=", "").strip()
    return None


def parse_ensembl_gene(description: str) -> Optional[str]:
    # e.g. "... gene:TraesCS... ..."
    for token in str(description).split():
        if token.startswith("gene:"):
            return token.replace("gene:", "").strip()
    return None


def build_prot2gene_from_gff(gff_path: str) -> Dict[str, str]:
    """
    NCBI-style GFF mapping:
      - protein_id=XP_...;gene=GENEID
    """
    prot2gene: Dict[str, str] = {}
    if not gff_path:
        return prot2gene

    prot_re = re.compile(r"protein_id=([^;\s]+)")
    gene_re = re.compile(r"gene=([^;\s]+)")

    with open_maybe_gzip(gff_path, "rt") as gff:
        for line in gff:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            if fields[2] != "CDS":
                continue
            attrs = fields[8]
            m_prot = prot_re.search(attrs)
            m_gene = gene_re.search(attrs)
            if m_prot and m_gene:
                prot2gene[m_prot.group(1)] = m_gene.group(1)
    return prot2gene


def infer_gff_path_from_fasta(input_fasta: str) -> str:
    """
    Infer GFF path from a FASTA path by replacing a terminal extension:

      *.fa[.gz]    -> *.gff[.gz]
      *.faa[.gz]   -> *.gff[.gz]
      *.fasta[.gz] -> *.gff[.gz]

    Also accepts *.gff3(.gz) if that exists instead.
    """
    p = Path(input_fasta)
    suffixes = "".join(p.suffixes)
    name = p.name
    gz = False
    if name.endswith(".gz"):
        gz = True
        name = name[: -len(".gz")]

    for ext in (".fasta", ".faa", ".fa"):
        if name.endswith(ext):
            gff_name = name[: -len(ext)] + ".gff"
            cand = p.with_name(gff_name + (".gz" if gz else ""))
            if cand.exists():
                return str(cand)
            cand3 = p.with_name(gff_name.replace(".gff", ".gff3") + (".gz" if gz else ""))
            if cand3.exists():
                return str(cand3)
            # Return the primary candidate (for clearer error messages later)
            return str(cand)

    raise ValueError(
        f"Cannot infer GFF from FASTA '{input_fasta}'. Expected extension .fa/.faa/.fasta (optionally .gz)."
    )


@dataclass
class RuleResult:
    gene_key: str
    final_id: str


def extract_gene_key(
    record: SeqRecord,
    primary_rule: int,
    prot2gene: Dict[str, str],
    input_fasta_path: str,
) -> RuleResult:
    """
    primary_rule:
      0: use record.id (first token), no grouping beyond exact id
      1: Phytozome primaryTranscriptOnly: use locus=... from description
      2: Cucumber CLv4: gene = record.id split on '.' (CsaV4_1G...mRNA#)
      3: PeanutBase: gene = record.id split on '.', take -2 (Ah07g....)
      4: Ensembl-style: gene from 'gene:' token in description
      5: Default isoform collapse: gene = record.id split on '-' take first
      6: NCBI + GFF: map protein_id -> gene (requires gff mapping)
    """
    rid = record.id.split()[0]
    desc = record.description

    if primary_rule == 0:
        return RuleResult(gene_key=rid, final_id=rid)
    if primary_rule == 1:
        locus = parse_phytozome_locus(desc)
        if not locus:
            raise ValueError(f"primary_rule=1 expects locus= in description. Record: {rid}")
        return RuleResult(gene_key=locus, final_id=locus)
    if primary_rule == 2:
        gene = rid.split(".")[0]
        return RuleResult(gene_key=gene, final_id=gene)
    if primary_rule == 3:
        parts = rid.split(".")
        if len(parts) < 2:
            raise ValueError(f"primary_rule=3 expects '.' in id. Record: {rid}")
        gene = parts[-2]
        return RuleResult(gene_key=gene, final_id=gene)
    if primary_rule == 4:
        gene = parse_ensembl_gene(desc)
        if not gene:
            raise ValueError(f"primary_rule=4 expects gene:... in description. Record: {rid}")
        return RuleResult(gene_key=gene, final_id=gene)
    if primary_rule == 5:
        gene = rid.split("-")[0]
        return RuleResult(gene_key=gene, final_id=gene)
    if primary_rule == 6:
        prot_id = rid.split()[0]
        if prot_id not in prot2gene:
            # Fall back to the protein id; still emit a record so we don't silently drop data.
            return RuleResult(gene_key=prot_id, final_id=prot_id)
        gene = prot2gene[prot_id]
        return RuleResult(gene_key=gene, final_id=gene)

    raise ValueError(f"Unknown primary_rule={primary_rule}")


def main():
    ap = argparse.ArgumentParser(description="Clean a proteome FASTA (one sample).")
    ap.add_argument("--input", required=True, help="Input protein FASTA (.fa/.faa optionally gz)")
    ap.add_argument("--output", required=True, help="Output cleaned FASTA (.fa.gz)")
    ap.add_argument("--primary-rule", type=int, default=0, help="Numeric primary/longest selection rule ID")
    args = ap.parse_args()

    in_path = args.input
    out_path = args.output

    Path(out_path).parent.mkdir(parents=True, exist_ok=True)

    # Determine sample name from output path for logging
    sample_name = Path(out_path).stem.replace(".fa", "").replace(".faa", "")
    
    # QC log file (outside Snakemake tracking)
    qc_log_path = Path(out_path).parent.parent / "qc_logs" / f"{sample_name}.qc.log"
    qc_log_path.parent.mkdir(parents=True, exist_ok=True)

    prot2gene: Dict[str, str] = {}
    if args.primary_rule == 6:
        gff_path = infer_gff_path_from_fasta(in_path)
        if not Path(gff_path).exists():
            raise FileNotFoundError(
                f"primary_rule=6 requires a GFF next to the FASTA. "
                f"Tried: {gff_path} (derived from {in_path})"
            )
        prot2gene = build_prot2gene_from_gff(gff_path)

    best: Dict[str, Tuple[int, SeqRecord]] = {}
    qc_stats = {
        "total_records": 0,
        "skipped_invalid": 0,
        "fixed_sequences": 0,
        "final_records": 0,
    }

    with open_maybe_gzip(in_path, "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            qc_stats["total_records"] += 1
            original_id = record.id
            
            try:
                rr = extract_gene_key(record, args.primary_rule, prot2gene, input_fasta_path=in_path)
            except Exception as e:
                log_qc_issue(qc_log_path, sample_name, original_id, f"Gene key extraction failed: {e}", "SKIPPED")
                qc_stats["skipped_invalid"] += 1
                continue
            
            gene_key = rr.gene_key
            final_id = rr.final_id
            original_seq = str(record.seq)
            seq = safe_seq(original_seq)
            
            # QC validation
            is_valid, cleaned_seq, error_msg = validate_sequence(seq, original_id)
            
            # Use cleaned sequence if available
            if cleaned_seq and cleaned_seq != seq:
                seq = cleaned_seq
            
            if not is_valid:
                if cleaned_seq and len(cleaned_seq) > 0:
                    # Try to use cleaned sequence
                    log_qc_issue(qc_log_path, sample_name, original_id, error_msg or "Unknown validation error", "FIXED")
                    qc_stats["fixed_sequences"] += 1
                else:
                    # Skip this record
                    log_qc_issue(qc_log_path, sample_name, original_id, error_msg or "Invalid sequence", "SKIPPED")
                    qc_stats["skipped_invalid"] += 1
                    continue
            elif error_msg:
                # Valid but had minor fixes (e.g., normalized ambiguous chars)
                log_qc_issue(qc_log_path, sample_name, original_id, error_msg, "FIXED")
                qc_stats["fixed_sequences"] += 1
            
            new_rec = SeqRecord(seq=Seq(seq), id=final_id, description="")

            ln = len(seq)
            if gene_key not in best or ln > best[gene_key][0]:
                best[gene_key] = (ln, new_rec)

    out_records = [v[1] for v in best.values()]
    qc_stats["final_records"] = len(out_records)

    # Write output
    with gzip.open(out_path, "wt") as out_handle:
        SeqIO.write(out_records, out_handle, "fasta")
    
    # Log summary
    if qc_stats["skipped_invalid"] > 0 or qc_stats["fixed_sequences"] > 0:
        summary_msg = (
            f"QC Summary for {sample_name}: "
            f"Total={qc_stats['total_records']}, "
            f"Final={qc_stats['final_records']}, "
            f"Fixed={qc_stats['fixed_sequences']}, "
            f"Skipped={qc_stats['skipped_invalid']}"
        )
        log_qc_issue(qc_log_path, sample_name, "SUMMARY", summary_msg, "INFO")
        print(f"QC: {summary_msg}", file=__import__("sys").stderr)


if __name__ == "__main__":
    main()

