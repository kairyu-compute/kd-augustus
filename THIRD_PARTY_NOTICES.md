# Third-Party Notices for BriardGene 0.1.0rc1

BriardGene 0.1.0rc1 is Kairyu Bio's `Canidae` DNA genome annotation `optimized-flavor` derived from upstream `Gaius-Augustus/Augustus v3.6.0`.

## 1. AUGUSTUS v3.6.0 (Upstream Core Engine)

- **Project**: AUGUSTUS (`https://github.com/Gaius-Augustus/Augustus`)
- **Pinned release**: tag `v3.6.0` (2026-11-27), commit `ed9e443d3de87d17715a2edad19de4a39ad4e097`
- **Authors / Copyright Holders**: Mario Stanke (`mario.stanke@uni-greifswald.de`), Oliver Keller, Stefanie Konig, Lizzy Gerischer, Lars Romoth, Katharina Hoff, Henry Mehlan, Daniel Honsel, and AUGUSTUS contributors
- **License**: Artistic License 1.0 (`https://opensource.org/licenses/artistic-license-1.0`), preserved verbatim in `src/LICENSE.TXT` (`sha256: e710730660976e919ba77574b7283fe04ceceabed08f6d26a41c96f8c6cd8e3b`).
- **Modifications in BriardGene 0.1.0rc1** (all carrying prominent dated notices per Artistic License Section 3):
  - `src/properties.cc`: Guarded Linux-only `get_self()` with `#ifndef __APPLE__` and fixed `findLocationOfSelfBinary()` on macOS and Linux to resolve symlinks via `realpath()` and locate sibling `config/` directories.
  - `common.mk`, `src/Makefile`, `Makefile`: Defaulted `COMPGENEPRED`, `SQLITE`, `MYSQL`, and `ZIPINPUT` to `false` via `?=` for portable `-O3` builds without Boost or MySQL; added `briardgene-augustus`, `briardgene`, `install-dist`, and `clean-briardgene` targets while keeping the upstream `augustus` target intact.
  - Added `scripts/briardgene`, `tests/ci_briardgene_parity.py`, `.github/workflows/ci.yml`, `THIRD_PARTY_NOTICES.md`, and `README.md` (preserving upstream `README.md` as `README_UPSTREAM_AUGUSTUS.md`).
  - Zero modifications to HMM/CRF dynamic programming, splice-site scoring, or gene-model selection sources (`augustus.cc`, `exonmodel.cc`, `intronmodel.cc`, `utrmodel.cc`, `igenicmodel.cc`, `namgene.cc`, `gene.cc`, `statemodel.cc`, `vitmatrix.cc`, `mea.cc`, `lldouble.cc`, `ncmodel.cc`).

## 2. Bundled Upstream Headers

- **JSON for Modern C++ (`nlohmann/json`)**: Bundled upstream in `include/json.hpp` (unmodified from `Gaius-Augustus/Augustus v3.6.0`), copyright Niels Lohmann, licensed under the MIT License.

## 3. Runtime Libraries

In the default BriardGene portable build (`COMPGENEPRED=false SQLITE=false MYSQL=false ZIPINPUT=false`), `briardgene-augustus` links only the operating system C/C++ standard runtime libraries:

- **macOS ARM64 (`macos-15`)**: `/usr/lib/libc++.1.dylib`, `/usr/lib/libSystem.B.dylib`
- **Linux ARM64 (`ubuntu-24.04-arm`) and Linux x86_64 (`ubuntu-24.04`)**: `libstdc++.so.6`, `libm.so.6`, `libgcc_s.so.1`, `libc.so.6`

The `briardgene` CLI runner uses only the Python 3 standard library (`gzip`, `subprocess`, `concurrent.futures`, `tempfile`, `pathlib`, `re`, `shutil`, `signal`). No Boost, MySQL, SQLite, GSL, or lp_solve runtime libraries are linked or required.
