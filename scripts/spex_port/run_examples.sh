#!/usr/bin/env bash
set -euo pipefail

# Tiny runner for common dry-run checks before conversion.
# Usage: bash scripts/spex_port/run_examples.sh

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

python scripts/spex_port/port_to_spex.py pn \
  --obsid 0865600201 \
  --interval Dipping \
  --dry-run

python scripts/spex_port/port_to_spex.py rgs \
  --obsid 0865600201 \
  --interval Full \
  --dry-run

echo "Dry-run checks completed. Remove --dry-run for real conversion."
