#!/usr/bin/env bash
set -Eeuo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
mode="${1:-all}"

export_one()
{
  local level="$1"
  "${project_dir}/scripts/run.sh" --export \
    "mesh/generated/annulus_${level}.xdmf"
}

case "${mode}" in
  all)
    export_one h020
    export_one h010
    export_one h005
    export_one h0025
    ;;
  h020|h010|h005|h0025)
    export_one "${mode}"
    ;;
  *)
    printf "Uso: %s [all|h020|h010|h005|h0025]\n" "$0" >&2
    exit 2
    ;;
esac
