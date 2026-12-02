#!/usr/bin/env bash
# Build THORIN against htslib and boost from a conda environment, without root.
# Produces bin/thorin_v1.3 (dynamically linked, with an rpath into the environment) and prints its options.
# Usage: bash build_conda.sh [env_prefix]      default prefix: $HOME/envs/thorin-build
set -euo pipefail
P=${1:-$HOME/envs/thorin-build}
if [ ! -x "$P/bin/x86_64-conda-linux-gnu-g++" ]; then
  CONDA=$(command -v mamba || command -v micromamba || command -v conda)
  "$CONDA" create -y -p "$P" -c conda-forge -c bioconda \
    gxx_linux-64 make "htslib>=1.17" libboost-devel zlib bzip2 xz libcurl libdeflate openssl
fi
cd "$(dirname "$0")"
make clean > /dev/null
make -j 8 bin/thorin_v1.3 \
  CXX="$P/bin/x86_64-conda-linux-gnu-g++ -std=c++17" \
  HTSLIB_INC="$P/include" HTSLIB_LIB="$P/lib/libhts.so" \
  BOOST_INC="$P/include" BOOST_LIB_IO="$P/lib/libboost_iostreams.so" BOOST_LIB_PO="$P/lib/libboost_program_options.so" \
  DYN_LIBS="-L$P/lib -Wl,-rpath,$P/lib -lz -lpthread -lbz2 -llzma -lcurl -lcrypto -ldeflate"
bin/thorin_v1.3 --help | head -40 || true
