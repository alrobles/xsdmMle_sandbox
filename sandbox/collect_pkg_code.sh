
#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  collect_pkg_code_txt.sh /path/to/pkg_root [/path/to/output.txt]

What it does:
  - Writes a SINGLE text file containing the contents of relevant R package files
  - Includes: *.R, *.cpp, *.c, *.cc, *.cxx, *.h, *.hpp
  - Also includes key context files: DESCRIPTION, NAMESPACE, Makevars*, configure*, etc.
  - Skips typical build/IDE/cache/binary directories and binary files

Examples:
  ./collect_pkg_code_txt.sh ~/dev/xsdmMle
  ./collect_pkg_code_txt.sh ~/dev/xsdmMle ~/tmp/xsdmMle_codebase.txt
EOF
}

if [[ $# -lt 1 || $# -gt 2 ]]; then
  usage
  exit 1
fi

PKG_ROOT="$(realpath "$1")"
OUT_FILE="${2:-"${PWD}/$(basename "$PKG_ROOT")_codebase.txt"}"
OUT_FILE="$(realpath -m "$OUT_FILE")"

if [[ ! -d "$PKG_ROOT" ]]; then
  echo "Error: package root does not exist or is not a directory: $PKG_ROOT" >&2
  exit 1
fi

mkdir -p "$(dirname "$OUT_FILE")"

# Quick text test (skip binaries safely)
is_text_file() {
  local f="$1"
  grep -Iq . "$f" 2>/dev/null
}

# Find prune for typical noise dirs
# (Add more if you have them; these are safe defaults)
PRUNE=(
  -name .git -o
  -name .github -o
  -name .Rproj.user -o
  -name revdep -o
  -name doc -o
  -name docs -o
  -name inst -path "$PKG_ROOT/inst/doc" -o
  -name src-i386 -o
  -name src-x64 -o
  -name ..Rcheck -o
  -name build -o
  -name dist -o
  -name libs -o
  -name lib -o
  -name cmake-build-debug -o
  -name cmake-build-release -o
  -name .cache -o
  -name __pycache__
)

# Start output
: > "$OUT_FILE"
{
  echo "### R package codebase export (single file)"
  echo "# Package root: $PKG_ROOT"
  echo "# Created: $(date -Is)"
  echo
  echo "# Each file is delimited like:"
  echo "# ===== FILE: relative/path ====="
  echo "# ...content..."
  echo "# ===== END FILE: relative/path ====="
  echo
} >> "$OUT_FILE"

# Collect files (context + sources + headers)
# We assemble an explicit list then sort for deterministic output.
TMP_LIST="$(mktemp)"
trap 'rm -f "$TMP_LIST"' EXIT

# Context files (if present)
for rel in \
  DESCRIPTION NAMESPACE .Rbuildignore _pkgdown.yml \
  README README.md README.Rmd \
  NEWS NEWS.md \
  LICENSE LICENSE.md LICENSE.note \
  cran-comments.md \
  configure configure.ac configure.win cleanup \
  Makefile \
  src/Makevars src/Makevars.in src/Makevars.win src/Makefile \
  R/RcppExports.R src/RcppExports.cpp
do
  f="$PKG_ROOT/$rel"
  [[ -f "$f" ]] && printf '%s\n' "$f" >> "$TMP_LIST"
done

# Source + headers + inst/include (important for Rcpp)
# Note: inst/include is a directory tree; we include headers under it via patterns below.
find "$PKG_ROOT" \
  \( \( "${PRUNE[@]}" \) \) -prune -o \
  -type f \( \
    -name '*.R' -o \
    -name '*.c' -o -name '*.cc' -o -name '*.cpp' -o -name '*.cxx' -o \
    -name '*.h' -o -name '*.hpp' -o \
    -path "$PKG_ROOT/inst/include/*" -o \
    -name 'Makevars' -o -name 'Makevars.*' -o \
    -name 'Makefile' -o -name 'Makefile.*' -o \
    -name '*.in' -o -name '*.m4' \
  \) -print >> "$TMP_LIST"

# De-duplicate + sort by relative path
sort -u "$TMP_LIST" | while IFS= read -r f; do
  [[ -f "$f" ]] || continue

  # Skip common binary-ish extensions if they slip through
  case "$f" in
    *.o|*.so|*.dll|*.dylib|*.a|*.exe|*.pdf|*.png|*.jpg|*.jpeg|*.tif|*.tiff|*.zip|*.tar|*.tar.gz|*.tgz|*.gz|*.bz2|*.xz|*.rds|*.rda|*.RData)
      continue
      ;;
  esac

  if ! is_text_file "$f"; then
    continue
  fi

  rel="$(realpath --relative-to="$PKG_ROOT" "$f" 2>/dev/null || true)"
  if [[ -z "${rel:-}" ]]; then
    # Fallback if realpath --relative-to is unavailable
    rel="${f#"$PKG_ROOT"/}"
  fi

  {
    echo
    echo "===== FILE: $rel ====="
    echo
    LC_ALL=C cat "$f"
    echo
    echo "===== END FILE: $rel ====="
    echo
  } >> "$OUT_FILE"
done

echo "Wrote: $OUT_FILE"
echo "Included files: $(grep -c '^===== FILE:' "$OUT_FILE" || true)"
echo "Size: $(du -h "$OUT_FILE" | awk '{print $1}')"

