#!/usr/bin/env bash
set -Eeuo pipefail

trap 'printf "Error: la generación de malla falló en la línea %s.\n" "$LINENO" >&2' ERR

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
output_dir="${project_dir}/mesh/generated"
mode="${1:-all}"

executable="${project_dir}/build/poisson_fem"
if [[ ! -x "${executable}" ]]; then
  printf "Error: no existe %s. Ejecute scripts/build.sh primero.\n" \
    "${executable}" >&2
  exit 1
fi

mkdir -p "${output_dir}"

generate_one()
{
  local h="$1"
  local stem="$2"
  local output_stem="${output_dir}/${stem}"

  printf "\nGenerando %s con h objetivo = %s...\n" "${stem}" "${h}"
  "${executable}" --generate-mesh "${h}" "${output_stem}"
}

if [[ "${mode}" == "all" ]]; then
  generate_one "0.20" "annulus_h020"
  generate_one "0.10" "annulus_h010"
  generate_one "0.05" "annulus_h005"
  generate_one "0.025" "annulus_h0025"
else
  if [[ ! "${mode}" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)$ ]] \
      || ! awk -v value="${mode}" 'BEGIN { exit !(value > 0) }'; then
    printf "Uso: %s [all|h_positivo]\n" "$0" >&2
    exit 2
  fi
  case "${mode}" in
    0.20|0.2|.20|.2) stem="annulus_h020" ;;
    0.10|0.1|.10|.1) stem="annulus_h010" ;;
    0.05|.05) stem="annulus_h005" ;;
    0.025|.025) stem="annulus_h0025" ;;
    *)
      custom_tag="${mode//./}"
      custom_tag="${custom_tag#0}"
      [[ -n "${custom_tag}" ]] || custom_tag="custom"
      stem="annulus_h${custom_tag}"
      ;;
  esac
  generate_one "${mode}" "${stem}"
fi

if (( EUID == 0 )); then
  project_owner="$(stat -c '%u:%g' "${project_dir}")"
  chown -R "${project_owner}" "${output_dir}"
  printf "Propiedad de mesh/generated ajustada a %s.\n" "${project_owner}"
fi

printf "\nGeneración terminada en %s\n" "${output_dir}"
