#!/usr/bin/env bash
# I2: reproduce the four-stage plant-to-primer chain with one run_id.
#   ./scripts/reproduce.sh [--run-id ID] [--date YYYY-MM-DD] [--locus LOCUS]
set -euo pipefail
cd "$(dirname "$0")/.."
exec Rscript scripts/reproduce.R "$@"
