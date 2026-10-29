#!/usr/bin/env bash
# Scoville Splice Codes — run all six codes in sequence.
# Outputs (PNG figures, printed tables) go to the notebooks/ directory.
#
# Usage:
#   conda activate capsaicin-repro
#   ./run_all.sh
#
# Codes: TXOME · FLUXR · KINET · VRANT · CRISP · XSPLC

set -euo pipefail
cd "$(dirname "$0")/notebooks"

CODES=(TXOME.py FLUXR.py KINET.py VRANT.py CRISP.py XSPLC.py)

run_code() {
    local code="$1"
    echo ""
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    echo "  ${code%.py}  →  $code"
    echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    python -I "$code"
}

echo "Scoville Splice Codes — executing all six codes"
echo ""

FAILED=()
for code in "${CODES[@]}"; do
    if run_code "$code"; then
        echo "  ✓ ${code%.py}"
    else
        echo "  ✗ ${code%.py} FAILED"
        FAILED+=("$code")
    fi
done

echo ""
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
if [ ${#FAILED[@]} -eq 0 ]; then
    echo "  All six codes completed."
    echo "  Figures saved in notebooks/ as fig*.png"
else
    echo "  ${#FAILED[@]} code(s) failed: ${FAILED[*]}"
    exit 1
fi
