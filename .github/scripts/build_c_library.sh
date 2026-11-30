#!/usr/bin/env bash
# Builds the static pink26 C library for one platform, checks that a program
# links against the installed copy and runs, and packs it as
# dist/pink26-<version>-<platform>.tar.gz (.zip on Windows).
#
# Usage: build_c_library.sh <platform> [extra CMake arguments...]
# Run from the repository root. Used by .github/workflows/wheels.yml.
set -euo pipefail

platform=$1
shift

# manylinux images have no cmake on the PATH: take it from pip.
if ! command -v cmake >/dev/null 2>&1; then
    /opt/python/cp312-cp312/bin/python -m pip install --quiet cmake
    export PATH="/opt/python/cp312-cp312/bin:$PATH"
fi

version=$(sed -n 's/^version = "\(.*\)"/\1/p' pyproject.toml)
name="pink26-$version-$platform"
build="build-c-library"
prefix="$PWD/dist/$name"

cmake -S . -B "$build" -DP26_PYTHON=OFF -DP26_C_LIBRARY=ON -DP26_WERROR=ON \
    -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build "$build" --config Release --parallel
cmake --install "$build" --config Release --prefix "$prefix"

# A program built against the installed headers and library only.
cmake -S tests/package -B "$build-consumer" -DPINK26_PREFIX="$prefix" \
    -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build "$build-consumer" --config Release
consumer=$(find "$build-consumer" -type f \( -name consumer -o -name consumer.exe \) | head -n 1)
"$consumer"
if [ "$(uname -s)" = Darwin ] && [ "$(uname -m)" = arm64 ]; then
    arch -x86_64 "$consumer" # the x86_64 slice, under Rosetta
fi

cd dist
case "$platform" in
windows-*) cmake -E tar cf "$name.zip" --format=zip "$name" ;;
*) tar czf "$name.tar.gz" "$name" ;;
esac
echo "Packed dist/$(ls "$name".*)"
