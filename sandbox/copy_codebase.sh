#!/usr/bin/env bash
set -euo pipefail

# Ubicación del script y raíz del paquete
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Salidas en sandbox
OUT_TXT="${SCRIPT_DIR}/codebase_R_cpp.txt"
OUT_TAR="${SCRIPT_DIR}/xsdmMle_sources.tar.gz"

# Limpia/crea archivo de texto
: > "${OUT_TXT}"

echo "==> Paquete raíz: ${PKG_ROOT}"
echo "==> Generando texto concatenado: ${OUT_TXT}"

# Volcar archivos R/
find "${PKG_ROOT}/R" -type f \( -iname "*.R" -o -iname "*.r" \) -print0 \
| sort -z \
| while IFS= read -r -d '' f; do
    printf '\n===== FILE: %s =====\n' "${f#"${PKG_ROOT}/"}" >> "${OUT_TXT}"
    cat "$f" >> "${OUT_TXT}"
done

# Volcar archivos C/C++ en src/

