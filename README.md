# BriardGene 0.1.0rc1

BriardGene is Kairyu Bio's `Canidae` DNA genome annotation `optimized-flavor` of upstream `Gaius-Augustus/Augustus v3.6.0` (commit `ed9e443d3de87d17715a2edad19de4a39ad4e097`), distributed under the **Artistic License** (`src/LICENSE.TXT`).

BriardGene keeps the AUGUSTUS `v3.6.0` HMM/CRF dynamic programming, splice-site scoring, and gene-model selection completely unmodified. Every predicted gene boundary, exon coordinate, intron chain, CDS reading frame, posterior score, coding sequence, and protein translation matches single-threaded stock `augustus v3.6.0` with `0` diffs.

## What BriardGene adds over standard AUGUSTUS v3.6.0

1. **Automatic `AUGUSTUS_CONFIG_PATH` resolution on macOS and Linux**: Upstream `AUGUSTUS v3.6.0` fails on macOS when `AUGUSTUS_CONFIG_PATH` is unset because `findLocationOfSelfBinary()` in `src/properties.cc` returns the executable path without resolving symlinks or locating the sibling `config/` directory. BriardGene fixes `findLocationOfSelfBinary()` in `briardgene-augustus` and also auto-resolves `config/` in the `briardgene` CLI relative to the install or `dist/` directory.
2. **Portable zero-Boost, zero-MySQL `-O3` build**: `common.mk` defaults `COMPGENEPRED`, `SQLITE`, `MYSQL`, and `ZIPINPUT` to `false` (all remain overridable on the `make` command line), so `make briardgene` compiles cleanly with `-O3` on macOS ARM64 (`macos-15`), Linux ARM64 (`ubuntu-24.04-arm`), and Linux x86_64 (`ubuntu-24.04`) using only a C++11 compiler and Python 3.
3. **Deterministic multi-contig parallel runner (`-T` / `--threads <N>`)**: `briardgene` streams multi-contig FASTA inputs across up to `N` parallel `briardgene-augustus` worker processes using longest-first scheduling, merges outputs in exact input contig order, rewrites sequence numbers (`1..M`), and renumbers sequential `g1, g2, ...` (and `--uniqueGeneId=true` `<seqname>.gN`) gene IDs identically to single-threaded `augustus v3.6.0`.
4. **Advisory `--memory-budget <SIZE>` concurrency cap**: Parses human sizes (`512M`, `2G`, `4G`, `8G`), estimates per-worker AUGUSTUS working set (`max(300 MiB, min(max_contig_bp, maxDNAPieceSize) * 750 B + 20 MiB)` plus `64 MiB` coordinator reserve), and caps active workers so multi-contig runs stay inside `8 / 16 / 32 GiB` memory tiers without OOM.
5. **Transparent `.fa.gz` and `stdin` (`-`) input streaming**: Upstream `augustus v3.6.0` built without Boost (`ZIPINPUT=false`) cannot read gzipped FASTA files and rejects `stdin` (`-`). `briardgene` detects gzip magic bytes (`0x1f 0x8b`) and streams `.fa.gz` and plain or gzipped `stdin` cleanly across single-process and parallel runs.
6. **Deterministic single-process escape hatch (`BRIARDGENE_FORCE_SINGLE=1`)**: Forces single-process execution on `briardgene-augustus` while retaining auto-config resolution and transparent `.fa.gz` decompression.

## Build and install

```bash
# Build bin/briardgene-augustus, bin/augustus (Standard Version name), and bin/briardgene
make briardgene -j"$(nproc 2>/dev/null || sysctl -n hw.ncpu)"

# Optional: stage standalone binaries into a dist directory
make install-dist DIST_DIR=../dist
```

To enable optional upstream features when system libraries are available:

```bash
make augustus COMPGENEPRED=true ZIPINPUT=true SQLITE=true MYSQL=true
```

## Usage

```bash
# Multi-contig parallel annotation (no AUGUSTUS_CONFIG_PATH needed)
./bin/briardgene -T 8 --species=human --gff3=on genome.fa > predictions.gff3

# Advisory memory budget for an 8 GiB or 16 GiB workstation
./bin/briardgene -T 8 --memory-budget 2G --species=human --gff3=on genome.fa.gz > predictions.gff3

# Deterministic single-process fallback
BRIARDGENE_FORCE_SINGLE=1 ./bin/briardgene -T 8 --species=human --gff3=on genome.fa > predictions.gff3

# Version and help
./bin/briardgene --version
./bin/briardgene --help
```

All standard AUGUSTUS `--option=value` flags (`--species`, `--gff3`, `--outfile`, `--errfile`, `--hintsfile`, `--strand`, `--UTR`, `--protein`, `--codingseq`, `--uniqueGeneId`, `--softmasking`, etc.) pass through unchanged to `briardgene-augustus`.

## Verification

Run the differential parity suite comparing single-threaded stock `augustus v3.6.0` against `briardgene` (`-T 1`, `-T 4`, `-T 8`, `--memory-budget 2G`, `--memory-budget 512M`, `.fa.gz`, gzipped `stdin`, GTF, `--uniqueGeneId=true`, `BRIARDGENE_FORCE_SINGLE=1`, direct `briardgene-augustus` auto-config, and a 1-bp drift negative control):

```bash
python3 tests/ci_briardgene_parity.py \
  --stock /path/to/stock-augustus \
  --briardgene ./bin/briardgene \
  --config ./config
```

## Upstream Standard Version and license

BriardGene is derived from **AUGUSTUS v3.6.0** by Mario Stanke and contributors (`https://github.com/Gaius-Augustus/Augustus`, tag `v3.6.0`, commit `ed9e443d3de87d17715a2edad19de4a39ad4e097`). The unmodified upstream README is preserved in `README_UPSTREAM_AUGUSTUS.md`, the verbatim Artistic License is in `src/LICENSE.TXT`, and full third-party attribution is in `THIRD_PARTY_NOTICES.md`. Per Artistic License Sections 3(c) and 4(c), non-standard executables are named `briardgene` and `briardgene-augustus`, while `make briardgene` also provides the standard `bin/augustus` executable.
