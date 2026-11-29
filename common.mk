# Definitions common to all Makefiles
# This file is included from other Makefiles in the augustus project.
#
# Modification notice (Artistic License Section 3):
#   2026-11-29 | BriardGene 0.1.0rc1 (Kairyu Bio) | Defaulted ZIPINPUT, COMPGENEPRED,
#              | SQLITE, and MYSQL to false via ?= for portable -O3 builds across
#              | macOS ARM64, Linux ARM64, and Linux x86_64 without Boost or MySQL.
AUGVERSION = 3.6.0
BRIARDGENE_VERSION = 0.1.0rc1

# set ZIPINPUT to true if you want native Boost iostreams gzip input inside augustus;
# BriardGene defaults this to false and handles .fa.gz transparently in the briardgene CLI.
ZIPINPUT ?= false

# set COMPGENEPRED to true if you require comparative gene prediction mode (CGP)
# and have libgsl-dev, libboost-all-dev, libsuitesparse-dev, liblpsolve55-dev,
# libmysql++-dev, and libsqlite3-dev installed.
COMPGENEPRED ?= false
SQLITE ?= false
MYSQL ?= false

# Optional switches for a faster augustus, see docs/INSTALL.md. The results do not change.
#
# MIMALLOC: link the mimalloc memory allocator, 5-21 % faster. Requires libmimalloc-dev; if only
# the runtime library is installed, set e.g. MIMALLOC_LIB=-l:libmimalloc.so.3
MIMALLOC = false
MIMALLOC_LIB = -lmimalloc

# LTO: link-time optimization. Not faster on its own, use it only together with PGO.
LTO = false

# PGO: profile-guided optimization (GCC 10 or later), 3-8 % faster, together with LTO 6-11 %.
# "make pgo" does all steps with training runs on the example data. Manually:
#   1. rm -rf pgo-profile; make clean; make PGO=gen     (instrumented build)
#   2. run augustus on representative input (the profile is written to PGO_DIR)
#   3. make clean; make PGO=use     (optimized build using the profile)
# For PGO with LTO, set LTO=true in both steps 1 and 3.
PGO =
# := so that the directory of this file is taken, not of a makefile that includes it
PGO_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))/pgo-profile

# set these paths to the correct locations if you have installed the corresponding packages in non-default locations:
#INCLUDE_PATH_ZLIB        := -I/usr/include
#LIBRARY_PATH_ZLIB        := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_BOOST       := -I/usr/include
#LIBRARY_PATH_BOOST       := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_LPSOLVE     := -I/usr/include/lpsolve
#LIBRARY_PATH_LPSOLVE     := -L/usr/lib/lp_solve/ -Wl,-rpath,/usr/l ib/lp_solve/
#INCLUDE_PATH_SUITESPARSE := -I/usr/include/suitesparse/
#LIBRARY_PATH_SUITESPARSE := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_GSL         := -I/usr/include
#LIBRARY_PATH_GSL         := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_MYSQL       := -I/usr/include -I/usr/include/mysql      # the path to mysql++ may have to be adjusted
#LIBRARY_PATH_MYSQL       := -L/usr/lib -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_SQLITE      := -I/usr/include
#LIBRARY_PATH_SQLITE      := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_BAMTOOLS    := -I/usr/include/bamtools
#LIBRARY_PATH_BAMTOOLS    := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_HTSLIB      := -I/usr/include/htslib
#LIBRARY_PATH_HTSLIB      := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
#INCLUDE_PATH_SEQLIB      := -I /usr/include/SeqLib -I/usr/include/htslib -I/usr/include/jsoncpp
#LIBRARY_PATH_SEQLIB      := -L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu

# alternatively add paths with header files to INCLS and paths with library files to LDFLAGS

ifeq ($(shell uname -s), Darwin)
	# path for default homebrew installation of lp_solve
	INCLUDE_PATH_LPSOLVE = -I/usr/local/opt/lp_solve/include
	# path for default homebrew installation of mysql and mysql++
	INCLUDE_PATH_MYSQL = -I/usr/local/opt/mysql/include/mysql -I/usr/local/opt/mysql++/include/mysql
	# path for default homebrew installation of bamtools
	INCLUDE_PATH_BAMTOOLS = -I/usr/local/opt/bamtools/include/bamtools
	# path for default homebrew installation of htslib
	INCLUDE_PATH_HTSLIB = -I/usr/local/opt/htslib/include/htslib
endif
