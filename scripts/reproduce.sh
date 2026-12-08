#!/usr/bin/env bash
# I2: reproduce the plant-to-primer chain with one run_id.
#   ./scripts/reproduce.sh [--run-id ID] [--date YYYY-MM-DD]
set -euo pipefail
cd "$(dirname "$0")/.."
exec Rscript scripts/reproduce.R "$@"
