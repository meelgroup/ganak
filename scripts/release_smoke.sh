#!/usr/bin/env bash
# Checks an unpacked release archive. Usage: release_smoke.sh <unpacked dir> <ganak checkout>
set -euo pipefail
dir=$(cd "$1" && pwd)
repo=$(cd "$2" && pwd)
ext=""
[[ -e "$dir/ganak.exe" ]] && ext=.exe

for b in ganak bdnnf ganak-model; do
  f="$dir/$b$ext"
  [[ -f "$f" ]] || { echo "ERROR: $b$ext is not in the archive"; exit 1; }
  [[ -x "$f" ]] || { echo "ERROR: $b$ext is not executable"; exit 1; }
done

# Relative paths: MSYS2 would otherwise have to translate them for the native .exe files.
work=$(mktemp -d)
cd "$work"
printf 'p cnf 3 2\n1 2 0\n-1 3 0\n' > t.cnf
cp "$repo/tests/cnf-files/gmodel/compile.gm" m.gm

# tr: MinGW binaries print \r\n.
run() { "$@" | tr -d '\r'; }
expect() {
  if [[ "$2" != *"$3"* ]]; then
    echo "ERROR: $1: expected '$3' in:"
    echo "$2"
    exit 1
  fi
  echo "OK: $1"
}

version=$(run "$dir/ganak$ext" --version)
echo "$version"
[[ "$version" =~ KaHyPar\ SHA1:\ [0-9a-f]{40} ]] || { echo "ERROR: built without KaHyPar"; exit 1; }
for l in LICENSE.txt LICENSE-GPL-3.0.txt; do
  [[ -f "$dir/$l" ]] || { echo "ERROR: $l is not in the archive"; exit 1; }
done
expect "ganak --compile" "$(run "$dir/ganak$ext" --compile t.bdnnf t.cnf)" "c s exact arb int 4"
expect "bdnnf verify" "$(run "$dir/bdnnf$ext" verify --cnf t.cnf t.bdnnf)" "bdnnf verify: OK (count=4"
expect "bdnnf count" "$(run "$dir/bdnnf$ext" count t.bdnnf | grep -v '^c ')" "4"
expect "ganak-model --solve" "$(run "$dir/ganak-model$ext" --solve m.gm)" "P(top) = 50999/50000000"
