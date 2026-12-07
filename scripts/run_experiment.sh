#!/usr/bin/env bash
set -Eeuo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
if (( $# != 1 )); then
  printf "Uso: %s h_positivo\n" "$0" >&2
  exit 2
fi
target_h="$1"
if [[ ! "${target_h}" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)$ ]] \
    || ! awk -v value="${target_h}" 'BEGIN { exit !(value > 0) }'; then
  printf "Error: h debe ser un número positivo.\n" >&2
  exit 2
fi
normalized_h="$(awk -v value="${target_h}" 'BEGIN { printf "%.12g", value }')"
tag="h${normalized_h/./p}"
mesh_stem="${project_dir}/mesh/experiments/annulus_${tag}"
log_dir="${project_dir}/results/experiments/${tag}"
mkdir -p "${log_dir}"

{
  printf "=== Experimento personalizado: h=%s (%s) ===\n" \
    "${normalized_h}" "${tag}"
  "${project_dir}/scripts/run.sh" --generate-mesh "${normalized_h}" \
    "${mesh_stem}"
  "${project_dir}/scripts/run.sh" --mesh "${mesh_stem}.xdmf" \
    "${normalized_h}"
  "${project_dir}/scripts/run.sh" --export "${mesh_stem}.xdmf"
} 2>&1 | tee "${log_dir}/experiment.log"

"${project_dir}/postprocessing/generate_all.sh" --levels "${tag}"
printf "Experimento completado. Log: %s\n" "${log_dir}/experiment.log"
printf "Campos: results/visualization/%s\n" "${tag}"
printf "Figuras: results/figures/%s\n" "${tag}"
