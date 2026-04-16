
#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  rdir_files_to_txt.sh /path/to/pkg/R /path/to/output.txt

What it does:
  - Recursively finds all *.R files under the input R/ directory
  - Appends them into ONE output text file
  - Adds a header for each file using the relative filename:
      ===== FILE: R/foo/bar.R =====
      ...file contents...
      ===== END FILE: R/foo/bar.R =====
EOF
}

if [[ $# -ne 2 ]]; then
  usage
  exit 1
fi

IN_DIR="$(realpath "$1")"
OUT_FILE="$(realpath -m "$2")"

if [[ ! -d "$IN_DIR" ]]; then
  echo "Error: input directory not found: $IN_DIR" >&2
  exit 1
fi

mkdir -p "$(dirname "$OUT_FILE")"
: > "$OUT_FILE"

{
  echo "### R directory export (single file)"
  echo "# Input R dir: $IN_DIR"
  echo "# Created: $(date -Is)"
  echo
} >> "$OUT_FILE"

# Deterministic order; safe with spaces/newlines in filenames
while IFS= read -r -d '' f; do
  rel="$(realpath --relative-to="$IN_DIR" "$f" 2>/dev/null || echo "${f#"$IN_DIR"/}")"
  {
    echo
    echo "===== FILE: $rel ====="
    echo
       cat "$f"
    echo
    echo "===== END FILE: $rel ====="
    echo
  } >> "$OUT_FILE"
done < <(find "$IN_DIR" -type f -name '*.R' -print0 | sort -z)

echo "Wrote: $OUT_FILE"

