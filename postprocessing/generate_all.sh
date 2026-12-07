#!/usr/bin/env bash
set -Eeuo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export MPLBACKEND=Agg
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/poisson-fem-matplotlib}"

python3 "${project_dir}/postprocessing/generate_figures.py" \
  --project-root "${project_dir}" "$@"
