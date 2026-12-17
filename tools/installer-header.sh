#!/usr/bin/env bash
set -euo pipefail

VERSION="@VERSION@"
PREFIX=""

show_help() {
    cat <<HELP
TaeGO ${VERSION} installer

Usage:
  bash TaeGO-${VERSION}-Linux-x86_64.sh
  bash TaeGO-${VERSION}-Linux-x86_64.sh --prefix /path/to/environment

By default TaeGO is installed into the currently activated
micromamba/conda environment.

Options:
  --prefix DIR    Install into DIR
  -h, --help      Show this help
HELP
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --prefix)
            [[ $# -ge 2 ]] || { echo "TaeGO installer: --prefix requires a directory." >&2; exit 2; }
            PREFIX="$2"
            shift 2
            ;;
        -h|--help)
            show_help
            exit 0
            ;;
        *)
            echo "TaeGO installer: unknown option '$1'." >&2
            exit 2
            ;;
    esac
done

[[ "$(uname -s)" == "Linux" ]] || { echo "TaeGO installer: Linux is required." >&2; exit 2; }
[[ "$(uname -m)" == "x86_64" ]] || { echo "TaeGO installer: x86_64 architecture is required." >&2; exit 2; }

if [[ -z "$PREFIX" ]]; then
    if [[ -n "${CONDA_PREFIX:-}" ]]; then
        PREFIX="$CONDA_PREFIX"
    else
        echo "TaeGO installer: no active micromamba/conda environment detected." >&2
        echo "Activate the TaeGO environment first, or use --prefix DIR." >&2
        exit 2
    fi
fi

PREFIX="$(cd "$PREFIX" 2>/dev/null && pwd -P)" || {
    echo "TaeGO installer: prefix does not exist: $PREFIX" >&2
    exit 2
}

[[ -x "$PREFIX/bin/Rscript" ]] || {
    echo "TaeGO installer: Rscript not found in $PREFIX/bin" >&2
    echo "Create/activate the TaeGO runtime environment before installation." >&2
    exit 2
}

if [[ -e "$PREFIX/bin/taego" || -L "$PREFIX/bin/taego" ]]; then
    echo "Use a separate test prefix without an existing TaeGO installation." >&2
    exit 2
fi

PAYLOAD_LINE="$(awk '/^__TAEGO_PAYLOAD_BELOW__$/ { print NR + 1; exit }' "$0")"
[[ -n "$PAYLOAD_LINE" ]] || { echo "TaeGO installer: embedded payload was not found." >&2; exit 2; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/taego-install.${VERSION}.XXXXXX")"
SHARE_PARENT="$PREFIX/share/taego"
TARGET="$SHARE_PARENT/$VERSION"
STAGE="$SHARE_PARENT/.${VERSION}.stage.$$"
BACKUP="$SHARE_PARENT/.${VERSION}.backup.$$"
LAUNCHER_TMP="$PREFIX/bin/.taego.${VERSION}.tmp.$$"
PROMOTED=0
BACKED_UP=0
SUCCESS=0

cleanup_and_rollback() {
    local rc=$?
    rm -rf "$WORK" "$STAGE" 2>/dev/null || true
    rm -f "$LAUNCHER_TMP" 2>/dev/null || true
    if [[ "$SUCCESS" -ne 1 ]]; then
        if [[ "$PROMOTED" -eq 1 ]]; then
            rm -rf "$TARGET" 2>/dev/null || true
        fi
        if [[ "$BACKED_UP" -eq 1 && -e "$BACKUP" ]]; then
            mv "$BACKUP" "$TARGET" 2>/dev/null || true
        fi
    else
        rm -rf "$BACKUP" 2>/dev/null || true
    fi
    return "$rc"
}
trap cleanup_and_rollback EXIT

# Extract and verify the complete embedded release BEFORE touching an existing install.
mkdir -p "$WORK/extract"
tail -n +"$PAYLOAD_LINE" "$0" | tar --no-same-owner -xzf - -C "$WORK/extract"
SRC="$WORK/extract/payload/release"

[[ -d "$SRC" ]] || { echo "TaeGO installer: invalid payload (release root missing)." >&2; exit 2; }
[[ -x "$SRC/bin/taego" ]] || { echo "TaeGO installer: invalid payload (bin/taego missing)." >&2; exit 2; }
[[ -s "$SRC/SHA256SUMS" ]] || { echo "TaeGO installer: invalid payload (SHA256SUMS missing)." >&2; exit 2; }
[[ "$(tr -d '\r\n' < "$SRC/VERSION")" == "$VERSION" ]] || {
    echo "TaeGO installer: payload version does not match installer version." >&2
    exit 2
}

if ! (cd "$SRC" && sha256sum -c SHA256SUMS >/dev/null); then
    echo "TaeGO installer: embedded payload checksum verification failed." >&2
    exit 2
fi

echo "PAYLOAD_CHECKSUMS=PASS"

mkdir -p "$PREFIX/bin" "$SHARE_PARENT"
rm -rf "$STAGE" "$BACKUP"
mkdir -p "$STAGE"
cp -a "$SRC/." "$STAGE/"
chmod -R go-w,a+rX "$STAGE"

# Verify the staged copy as a second integrity gate.
if ! (cd "$STAGE" && sha256sum -c SHA256SUMS >/dev/null); then
    echo "TaeGO installer: staged release checksum verification failed." >&2
    exit 2
fi

echo "STAGED_CHECKSUMS=PASS"

install -m 0755 "$STAGE/bin/taego" "$LAUNCHER_TMP"

# Promote the version only after every verification has passed. Existing same-version
# installs are temporarily renamed and restored automatically if promotion fails.
if [[ -e "$TARGET" ]]; then
    mv "$TARGET" "$BACKUP"
    BACKED_UP=1
fi
mv "$STAGE" "$TARGET"
PROMOTED=1
mv -f "$LAUNCHER_TMP" "$PREFIX/bin/taego"

SUCCESS=1

echo
echo "TaeGO ${VERSION} installed successfully."
echo "Prefix: $PREFIX"
echo "Executable: $PREFIX/bin/taego"
echo "Verify with:"
echo "  $PREFIX/bin/taego -v"
echo "  $PREFIX/bin/taego doctor"
echo "  $PREFIX/bin/taego validate"

exit 0

__TAEGO_PAYLOAD_BELOW__
