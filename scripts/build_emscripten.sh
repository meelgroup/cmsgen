#!/usr/bin/env bash
# Builds html/cmsgen.{js,wasm}. Needs emcc in PATH. Also installs to $EMINSTALL if that is set.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD="$REPO/build-wasm"

embuilder build sysroot zlib
emcmake cmake -S "$REPO" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
    ${EMINSTALL:+-DCMAKE_INSTALL_PREFIX="$EMINSTALL"}
cmake --build "$BUILD" -j"$(nproc)"
cp "$BUILD"/cmsgen.{js,wasm} "$REPO/html/"
if [ -n "${EMINSTALL:-}" ]; then cmake --install "$BUILD"; fi
