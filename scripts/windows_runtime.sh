#!/usr/bin/env bash
# Collect transitive MinGW dependencies alongside the executables. Only copy
# from the active MSYS2 toolchain, never from Windows system directories.
set -euo pipefail
cd "$1"
copy_imports() {
    local dll imports
    imports=$(objdump -p "$1" | awk '/DLL Name:/ {print $3}')
    while read -r dll; do
        if [[ -f "$MINGW_PREFIX/bin/$dll" && ! -f "$dll" ]]; then
            cp "$MINGW_PREFIX/bin/$dll" .
            copy_imports "$dll"
        fi
    done <<< "$imports"
}
for exe in ganak.exe bdnnf.exe ganak-model.exe; do
    copy_imports "$exe"
done
