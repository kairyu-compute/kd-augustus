#!/usr/bin/env python3
"""Differential parity and biological invariant test suite for BriardGene 0.1.0rc1
against pinned upstream AUGUSTUS v3.6.0.

Verifies 0 diffs across:
  - Predicted gene counts and sequential gene/transcript IDs (g1..gN and uniqueGeneId)
  - Exact exon/CDS boundaries (chrom, start, end, strand) and reading frames/phases
  - Exact intron chains (explicit intron features and inter-CDS gaps)
  - Exact start/stop codons, posterior/gene scores, coding sequences, and proteins
  - Modes: -T 1, -T 4, -T 8, --memory-budget 2G / 512M, .fa.gz, stdin (-),
    GTF vs GFF3, --uniqueGeneId=true, BRIARDGENE_FORCE_SINGLE=1, and auto-config
    without AUGUSTUS_CONFIG_PATH.
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


@dataclass
class GeneSummary:
    gene_id: str
    chrom: str
    start: int
    end: int
    strand: str
    score: str
    transcripts: list[tuple[str, str, int, int, str, str]] = field(default_factory=list)
    cds: list[tuple[str, int, int, str, str, str]] = field(default_factory=list)
    exons: list[tuple[str, int, int, str, str, str]] = field(default_factory=list)
    explicit_introns: list[tuple[str, int, int, str, str]] = field(default_factory=list)
    codons: list[tuple[str, str, int, int, str, str]] = field(default_factory=list)
    coding_seqs: list[str] = field(default_factory=list)
    proteins: list[str] = field(default_factory=list)

    def derived_intron_chain(self) -> list[tuple[str, int, int, str]]:
        # Group CDS by parent/transcript ID (last field) and compute inter-CDS gaps
        by_tx: dict[str, list[tuple[str, int, int, str]]] = {}
        for chrom, s, e, strand, _phase, tx in self.cds:
            by_tx.setdefault(tx, []).append((chrom, s, e, strand))
        introns: list[tuple[str, int, int, str]] = []
        for tx in sorted(by_tx):
            blocks = sorted(by_tx[tx], key=lambda x: (x[1], x[2]))
            for prev, nxt in zip(blocks, blocks[1:]):
                introns.append((prev[0], prev[2] + 1, nxt[1] - 1, prev[3]))
        return introns


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def read_single_fasta(path: Path) -> str:
    seq_parts: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith(">") or line.startswith(";"):
            continue
        seq_parts.append(line)
    return "".join(seq_parts)


def wrap_fasta(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width)) + "\n"


def build_default_ci_fixture(out_fa: Path) -> None:
    """Build a deterministic 8-contig eukaryotic FASTA from bundled AUGUSTUS examples."""
    ex = REPO_ROOT / "examples"
    s1 = read_single_fasta(ex / "HS04636.fa")
    s2 = read_single_fasta(ex / "HS08198.fa")
    s3 = read_single_fasta(ex / "hsackI10.fa")
    spacer = "N" * 400
    contigs = [
        ("ci_contig1", s1),
        ("ci_contig2", s2 + spacer + s3),
        ("ci_contig3", revcomp(s1)),
        ("ci_contig4", s3),
        ("ci_contig5", revcomp(s3) + spacer + s2),
        ("ci_contig6", s1 + spacer + s2),
        ("ci_contig7", revcomp(s2) + spacer + s3),
        ("ci_contig8", revcomp(s1) + spacer + revcomp(s2)),
    ]
    with out_fa.open("w", encoding="utf-8") as fh:
        for name, seq in contigs:
            fh.write(f">{name}\n{wrap_fasta(seq)}")


def extract_tx_id(attr: str, is_gff3: bool) -> str:
    if is_gff3:
        m = re.search(r"Parent=([^;\s]+)", attr)
        if m:
            return m.group(1)
        m = re.search(r"ID=([^;\s]+)", attr)
        return m.group(1) if m else attr.strip()
    m = re.search(r'transcript_id "([^"]+)"', attr)
    if m:
        return m.group(1)
    return attr.strip()


def extract_gene_id_from_attr(attr: str, is_gff3: bool) -> str:
    if is_gff3:
        m = re.search(r"ID=([^;\s]+)", attr)
        return m.group(1) if m else attr.strip()
    return attr.strip()


def parse_augustus_output(text: str) -> tuple[list[GeneSummary], list[str]]:
    """Parse AUGUSTUS GFF3/GTF output into structured GeneSummary records and normalized lines."""
    is_gff3 = "##gff-version 3" in text[:256]
    genes: list[GeneSummary] = []
    cur: GeneSummary | None = None
    in_block: str | None = None
    block_buf: list[str] = []
    norm_lines: list[str] = []

    skip_prefixes = (
        "# Looks like ",
        "# command line:",
        "# Initializing the parameters using config directory ",
    )
    skip_next_cmdline = False

    for raw in text.splitlines():
        if skip_next_cmdline:
            skip_next_cmdline = False
            continue
        if raw.startswith("# command line:"):
            skip_next_cmdline = True
            continue
        if not any(raw.startswith(p) for p in skip_prefixes):
            norm_lines.append(raw)

        if raw.startswith("# start gene "):
            gid = raw[len("# start gene ") :].strip()
            cur = GeneSummary(gene_id=gid, chrom="", start=0, end=0, strand=".", score=".")
            genes.append(cur)
            in_block = None
            continue
        if raw.startswith("# end gene "):
            cur = None
            in_block = None
            continue

        if cur is not None:
            if raw.startswith("# coding sequence = ["):
                payload = raw[len("# coding sequence = [") :]
                if payload.endswith("]"):
                    cur.coding_seqs.append(payload[:-1])
                    in_block = None
                else:
                    in_block = "cds"
                    block_buf = [payload]
                continue
            if raw.startswith("# protein sequence = ["):
                payload = raw[len("# protein sequence = [") :]
                if payload.endswith("]"):
                    cur.proteins.append(payload[:-1])
                    in_block = None
                else:
                    in_block = "prot"
                    block_buf = [payload]
                continue
            if in_block is not None and raw.startswith("# "):
                payload = raw[2:]
                if payload.endswith("]"):
                    block_buf.append(payload[:-1])
                    joined = "".join(block_buf)
                    if in_block == "cds":
                        cur.coding_seqs.append(joined)
                    else:
                        cur.proteins.append(joined)
                    in_block = None
                    block_buf = []
                else:
                    block_buf.append(payload)
                continue

        if raw.startswith("#") or not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) != 9 or parts[1] != "AUGUSTUS" or cur is None:
            continue
        chrom, _src, ftype, start_s, end_s, score, strand, phase, attr = parts
        start, end = int(start_s), int(end_s)
        if ftype == "gene":
            cur.chrom = chrom
            cur.start = start
            cur.end = end
            cur.strand = strand
            cur.score = score
            gid_attr = extract_gene_id_from_attr(attr, is_gff3)
            if gid_attr != cur.gene_id:
                raise AssertionError(f"Gene ID mismatch between header {cur.gene_id} and attr {gid_attr}")
        elif ftype == "transcript":
            tx_id = extract_gene_id_from_attr(attr, is_gff3)
            cur.transcripts.append((tx_id, chrom, start, end, strand, score))
        elif ftype == "CDS":
            tx_id = extract_tx_id(attr, is_gff3)
            cur.cds.append((chrom, start, end, strand, phase, tx_id))
        elif ftype == "exon":
            tx_id = extract_tx_id(attr, is_gff3)
            cur.exons.append((chrom, start, end, strand, phase, tx_id))
        elif ftype == "intron":
            tx_id = extract_tx_id(attr, is_gff3)
            cur.explicit_introns.append((chrom, start, end, strand, tx_id))
        elif ftype in ("start_codon", "stop_codon"):
            tx_id = extract_tx_id(attr, is_gff3)
            cur.codons.append((ftype, chrom, start, end, strand, phase))

    return genes, norm_lines


def compare_predictions(
    label: str,
    ref_genes: list[GeneSummary],
    ref_lines: list[str],
    cand_genes: list[GeneSummary],
    cand_lines: list[str],
    require_exact_lines: bool = True,
) -> None:
    if len(ref_genes) != len(cand_genes):
        raise AssertionError(
            f"[{label}] Gene count mismatch: stock={len(ref_genes)} vs briardgene={len(cand_genes)}"
        )
    for idx, (rg, cg) in enumerate(zip(ref_genes, cand_genes), start=1):
        if (rg.gene_id, rg.chrom, rg.start, rg.end, rg.strand, rg.score) != (
            cg.gene_id,
            cg.chrom,
            cg.start,
            cg.end,
            cg.strand,
            cg.score,
        ):
            raise AssertionError(f"[{label}] Gene #{idx} boundary/ID/score mismatch: {rg} != {cg}")
        if rg.transcripts != cg.transcripts:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} transcript mismatch")
        if rg.cds != cg.cds:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} CDS/phase mismatch: {rg.cds} != {cg.cds}")
        if rg.exons != cg.exons:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} exon mismatch")
        if rg.explicit_introns != cg.explicit_introns:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} explicit intron chain mismatch")
        if rg.derived_intron_chain() != cg.derived_intron_chain():
            raise AssertionError(f"[{label}] Gene {rg.gene_id} derived intron chain mismatch")
        if rg.codons != cg.codons:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} start/stop codon mismatch")
        if rg.coding_seqs != cg.coding_seqs:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} coding sequence mismatch")
        if rg.proteins != cg.proteins:
            raise AssertionError(f"[{label}] Gene {rg.gene_id} protein translation mismatch")

    if require_exact_lines and ref_lines != cand_lines:
        for i, (rl, cl) in enumerate(zip(ref_lines, cand_lines), start=1):
            if rl != cl:
                raise AssertionError(
                    f"[{label}] Normalized line {i} differs:\n  stock:      {rl!r}\n  briardgene: {cl!r}"
                )
        raise AssertionError(
            f"[{label}] Normalized line count differs: stock={len(ref_lines)} vs briardgene={len(cand_lines)}"
        )


def validate_biological_invariants(label: str, genes: list[GeneSummary], unique_gene_id: bool) -> None:
    if not genes:
        raise AssertionError(f"[{label}] Expected >0 predicted genes, found 0")
    for idx, g in enumerate(genes, start=1):
        expected_suffix = f"g{idx}"
        if unique_gene_id:
            if not g.gene_id.endswith(f".{expected_suffix}"):
                raise AssertionError(f"[{label}] Non-sequential uniqueGeneId: {g.gene_id} (expected *.{expected_suffix})")
        else:
            if g.gene_id != expected_suffix:
                raise AssertionError(f"[{label}] Non-sequential gene ID: {g.gene_id} (expected {expected_suffix})")
        if not (1 <= g.start <= g.end):
            raise AssertionError(f"[{label}] Invalid gene coordinates for {g.gene_id}: {g.start}..{g.end}")
        if g.strand not in ("+", "-"):
            raise AssertionError(f"[{label}] Invalid strand for {g.gene_id}: {g.strand}")
        if not g.cds:
            raise AssertionError(f"[{label}] Gene {g.gene_id} has no CDS features")
        for chrom, s, e, strand, phase, _tx in g.cds:
            if chrom != g.chrom or strand != g.strand or not (g.start <= s <= e <= g.end):
                raise AssertionError(f"[{label}] CDS outside gene span for {g.gene_id}")
            if phase not in ("0", "1", "2"):
                raise AssertionError(f"[{label}] Invalid CDS reading frame phase {phase!r} in {g.gene_id}")
        if not g.proteins or not all(len(p) > 0 for p in g.proteins):
            raise AssertionError(f"[{label}] Missing protein translation for {g.gene_id}")


def run_cmd(
    cmd: list[str],
    env: dict[str, str],
    stdin_bytes: bytes | None = None,
    expect_rc: int = 0,
) -> subprocess.CompletedProcess[bytes]:
    proc = subprocess.run(
        cmd,
        env=env,
        input=stdin_bytes,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if proc.returncode != expect_rc:
        raise AssertionError(
            f"Command returned {proc.returncode} (expected {expect_rc}): {' '.join(cmd)}\n"
            f"STDERR:\n{proc.stderr.decode('utf-8', errors='replace')}"
        )
    return proc


def main() -> int:
    parser = argparse.ArgumentParser(description="Run BriardGene vs stock AUGUSTUS v3.6.0 parity suite.")
    parser.add_argument("--stock", type=Path, required=True, help="Path to stock augustus v3.6.0 binary")
    parser.add_argument("--briardgene", type=Path, required=True, help="Path to briardgene CLI")
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "config", help="AUGUSTUS config dir for stock")
    parser.add_argument("--fixture", type=Path, default=None, help="Optional multi-contig FASTA fixture")
    parser.add_argument("--species", type=str, default="human", help="AUGUSTUS species model (default: human)")
    args = parser.parse_args()

    stock_bin = args.stock.resolve()
    bg_bin = args.briardgene.resolve()
    cfg_dir = args.config.resolve()
    bg_engine = bg_bin.parent / "briardgene-augustus"

    stock_env = dict(os.environ)
    stock_env["AUGUSTUS_CONFIG_PATH"] = str(cfg_dir)

    # Unset AUGUSTUS_CONFIG_PATH for BriardGene runs to verify automatic config resolution
    clean_env = {k: v for k, v in os.environ.items() if k not in ("AUGUSTUS_CONFIG_PATH", "BRIARDGENE_FORCE_SINGLE")}

    checks_passed = 0

    # Smoke checks: --version, --help, invalid arguments
    ver = run_cmd([str(bg_bin), "--version"], clean_env)
    ver_txt = ver.stdout.decode("utf-8")
    assert "BriardGene 0.1.0rc1" in ver_txt and "AUGUSTUS (3.6.0)" in ver_txt, f"Unexpected version: {ver_txt}"
    hlp = run_cmd([str(bg_bin), "--help"], clean_env)
    assert "--memory-budget" in hlp.stdout.decode("utf-8")
    run_cmd([str(bg_bin), "-T", "0", f"--species={args.species}"], clean_env, expect_rc=2)
    run_cmd([str(bg_bin), "--memory-budget", "bogus", f"--species={args.species}"], clean_env, expect_rc=2)
    checks_passed += 1
    print("[PASS] CLI --version, --help, and invalid-flag validation")

    # Direct C++ engine auto-config check (verifies macOS/Linux findLocationOfSelfBinary fix)
    if bg_engine.is_file():
        direct = run_cmd([str(bg_engine), f"--species={args.species}", str(REPO_ROOT / "examples/HS08198.fa")], clean_env)
        assert b"\tAUGUSTUS\tgene\t" in direct.stdout, "Direct briardgene-augustus auto-config failed"
        checks_passed += 1
        print("[PASS] Direct briardgene-augustus auto-config resolution without AUGUSTUS_CONFIG_PATH")

    with tempfile.TemporaryDirectory(prefix="briardgene_parity_") as td:
        tmp = Path(td)
        if args.fixture is not None:
            fa_path = args.fixture.resolve()
        else:
            fa_path = tmp / "ci_8c.fa"
            build_default_ci_fixture(fa_path)

        gz_path = tmp / "fixture.fa.gz"
        raw_bytes = fa_path.read_bytes()
        with gzip.GzipFile(filename=fa_path.name, mode="wb", fileobj=gz_path.open("wb"), mtime=0) as gz:
            gz.write(raw_bytes)
        gz_bytes = gz_path.read_bytes()

        # ------------------------------------------------------------------
        # Suite A: GFF3 + introns + codingseq + protein
        # ------------------------------------------------------------------
        gff3_flags = [
            f"--species={args.species}",
            "--gff3=on",
            "--introns=on",
            "--codingseq=on",
            "--protein=on",
        ]
        stock_gff3_out = tmp / "stock_gff3.gff"
        run_cmd([str(stock_bin), *gff3_flags, f"--outfile={stock_gff3_out}", str(fa_path)], stock_env)
        ref_genes, ref_lines = parse_augustus_output(stock_gff3_out.read_text(encoding="utf-8"))
        validate_biological_invariants("stock_gff3", ref_genes, unique_gene_id=False)
        total_cds = sum(len(g.cds) for g in ref_genes)
        total_introns = sum(len(g.derived_intron_chain()) for g in ref_genes)
        print(
            f"[INFO] Stock baseline ({fa_path.name}, --species={args.species}): "
            f"{len(ref_genes)} genes, {total_cds} CDS exons, {total_introns} introns"
        )

        gff3_cases: list[tuple[str, list[str], Path | str, dict[str, str], bytes | None, bool]] = [
            ("gff3_T1_plain", ["-T", "1"], fa_path, clean_env, None, True),
            ("gff3_T4_plain", ["-T", "4"], fa_path, clean_env, None, True),
            ("gff3_T8_plain", ["-T", "8"], fa_path, clean_env, None, True),
            ("gff3_T8_budget_2G", ["-T", "8", "--memory-budget", "2G"], fa_path, clean_env, None, True),
            ("gff3_T8_budget_512M", ["-T", "8", "--memory-budget", "512M"], fa_path, clean_env, None, True),
            ("gff3_T4_gz", ["-T", "4"], gz_path, clean_env, None, True),
            ("gff3_T1_gz", ["-T", "1"], gz_path, clean_env, None, True),
            (
                "gff3_force_single",
                ["-T", "8"],
                fa_path,
                dict(clean_env, BRIARDGENE_FORCE_SINGLE="1"),
                None,
                True,
            ),
            ("gff3_T4_stdin_gz", ["-T", "4"], "-", clean_env, gz_bytes, True),
        ]

        for label, extra_flags, target, env_map, stdin_data, exact_lines in gff3_cases:
            out_file = tmp / f"{label}.gff"
            proc = run_cmd(
                [str(bg_bin), *extra_flags, *gff3_flags, f"--outfile={out_file}", str(target)],
                env_map,
                stdin_bytes=stdin_data,
            )
            if label == "gff3_T8_budget_512M":
                err_s = proc.stderr.decode("utf-8", errors="replace")
                assert "advisory --memory-budget: capped workers" in err_s, (
                    f"Expected advisory cap notice for 512M budget, got stderr: {err_s!r}"
                )
            cand_genes, cand_lines = parse_augustus_output(out_file.read_text(encoding="utf-8"))
            validate_biological_invariants(label, cand_genes, unique_gene_id=False)
            compare_predictions(label, ref_genes, ref_lines, cand_genes, cand_lines, require_exact_lines=exact_lines)
            checks_passed += 1
            print(f"[PASS] {label}: 0 diffs ({len(cand_genes)} genes, {total_cds} CDS, {total_introns} introns)")

        # ------------------------------------------------------------------
        # Suite B: GTF default mode + stdout output
        # ------------------------------------------------------------------
        gtf_flags = [f"--species={args.species}", "--codingseq=on", "--protein=on"]
        stock_gtf = run_cmd([str(stock_bin), *gtf_flags, str(fa_path)], stock_env).stdout.decode("utf-8")
        ref_gtf_genes, ref_gtf_lines = parse_augustus_output(stock_gtf)
        cand_gtf = run_cmd([str(bg_bin), "-T", "4", *gtf_flags, str(fa_path)], clean_env).stdout.decode("utf-8")
        cand_gtf_genes, cand_gtf_lines = parse_augustus_output(cand_gtf)
        validate_biological_invariants("gtf_T4_stdout", cand_gtf_genes, unique_gene_id=False)
        compare_predictions("gtf_T4_stdout", ref_gtf_genes, ref_gtf_lines, cand_gtf_genes, cand_gtf_lines)
        checks_passed += 1
        print(f"[PASS] gtf_T4_stdout: 0 diffs ({len(cand_gtf_genes)} genes)")

        # ------------------------------------------------------------------
        # Suite C: GFF3 + uniqueGeneId=true
        # ------------------------------------------------------------------
        uniq_flags = [f"--species={args.species}", "--gff3=on", "--uniqueGeneId=true"]
        stock_uniq = run_cmd([str(stock_bin), *uniq_flags, str(fa_path)], stock_env).stdout.decode("utf-8")
        ref_uniq_genes, ref_uniq_lines = parse_augustus_output(stock_uniq)
        cand_uniq = run_cmd([str(bg_bin), "-T", "4", *uniq_flags, str(fa_path)], clean_env).stdout.decode("utf-8")
        cand_uniq_genes, cand_uniq_lines = parse_augustus_output(cand_uniq)
        validate_biological_invariants("gff3_uniqueGeneId_T4", cand_uniq_genes, unique_gene_id=True)
        compare_predictions(
            "gff3_uniqueGeneId_T4", ref_uniq_genes, ref_uniq_lines, cand_uniq_genes, cand_uniq_lines
        )
        checks_passed += 1
        print(f"[PASS] gff3_uniqueGeneId_T4: 0 diffs ({len(cand_uniq_genes)} genes)")

        # ------------------------------------------------------------------
        # Suite D: Negative control (proves comparator catches 1-bp CDS drift)
        # ------------------------------------------------------------------
        mutated_genes, _ = parse_augustus_output(stock_gff3_out.read_text(encoding="utf-8"))
        c0 = mutated_genes[0].cds[0]
        mutated_genes[0].cds[0] = (c0[0], c0[1] + 1, c0[2], c0[3], c0[4], c0[5])
        caught = False
        try:
            compare_predictions("negative_control", ref_genes, ref_lines, mutated_genes, ref_lines)
        except AssertionError:
            caught = True
        assert caught, "Negative control failed: comparator did not catch a 1-bp CDS coordinate drift"
        checks_passed += 1
        print("[PASS] negative_control: comparator reliably catches 1-bp CDS drift")

    print(f"\nALL {checks_passed}/{checks_passed} BRIARDGENE PARITY CHECKS PASSED (0 diffs).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
