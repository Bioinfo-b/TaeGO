#!/usr/bin/env bash
# bash tests/isolated.sh /path/to/installer.sh /path/to/Rscript
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd -P)
installer=$(realpath -e -- "${1:?installer required}")
rs=$(realpath -e -- "${2:?Rscript required}")
test -x "$rs"
hash=$(cut -d ' ' -f1 "$installer.sha256")
[[ "$hash" =~ ^[a-f0-9]{64}$ ]]
printf '%s  %s\n' "$hash" "$installer" | sha256sum -c -
work=$(mktemp -d "${TMPDIR:-/tmp}/taego-2.1.0.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/env/bin"
ln -s "$rs" "$work/env/bin/Rscript"
bash "$installer" --prefix "$work/env"
exe="$work/env/bin/taego"
"$exe" validate
"$exe" doctor --strict
genes="$root/tests/fixtures/wheat_animal_go_genes.txt"
"$exe" wheat -i "$genes" -o "$work/results/wheat"
"$exe" wheat-mammal -i "$genes" -o "$work/results/mammal" -t both
python3 "$root/tests/check_regression.py" "$work/results"
