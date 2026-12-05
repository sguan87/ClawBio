#!/usr/bin/env bash
################################################################################
# claw-amplicon-dada2 — CI shell harness
#
# CI's shell-harness job builds skills/claw-amplicon-dada2/environment.yml with
# micromamba and runs this script inside it. It runs the skill's pytest suite
# with R + dada2 present, so the end-to-end tests (which skip in the main
# Python job, where there is no R) really run.
#
# Local use:
#   micromamba create -n amplicon-dada2 -f skills/claw-amplicon-dada2/environment.yml
#   micromamba run -n amplicon-dada2 bash skills/claw-amplicon-dada2/tests/run_test.sh
################################################################################
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"

for tool in Rscript python; do
  command -v "$tool" >/dev/null || { echo "✗ $tool not on PATH: activate the amplicon-dada2 environment" >&2; exit 1; }
done
Rscript -e 'quit(status = !requireNamespace("dada2", quietly = TRUE))' \
  || { echo "✗ the dada2 R package is missing" >&2; exit 1; }

cd "$REPO_ROOT"
# -p no:cacheprovider: write nothing into the checkout.
# The demo snapshot test is included: it is skipped in the R-less Python job.
python -m pytest skills/claw-amplicon-dada2/tests -p no:cacheprovider -q -o addopts="--import-mode=importlib"
