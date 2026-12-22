#!/bin/bash
set -euxo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"
KAHYPAR_DIR="$(cd "$BASE_DIR/../kahypar" && pwd)"
echo "Rebuilding all in $BASE_DIR"

cd "$BASE_DIR/cadical/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/cadiback/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/breakid/build" || exit 1
./build_static.sh

cd "$BASE_DIR/cryptominisat/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/sbva/build" || exit 1
./build_static.sh

cd "$BASE_DIR/EvalMaxSAT/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/treedecomp/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/arjun/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/approxmc/build" || exit 1
./build_static_release.sh

cd "$KAHYPAR_DIR/build" || exit 1
./build_static_release.sh

cd "$BASE_DIR/ganak/build" || exit 1
./build_static_release.sh

export PATH="$PATH:$HOME/.elan/bin:$HOME/.elan/toolchains/stable/bin"
if command -v lake > /dev/null; then
  cd "$BASE_DIR/ganak/lean" && lake build
else
  echo "No lake found: the Lean checker of --certify is not built"
fi
