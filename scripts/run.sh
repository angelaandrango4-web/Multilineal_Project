#!/usr/bin/env bash
set -Eeuo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
executable="${project_dir}/build/poisson_fem"
processes=1
if (( $# > 0 )) && [[ "$1" =~ ^[1-9][0-9]*$ ]]; then
  processes="$1"
  shift
fi

if [[ ! -x "${executable}" ]]; then
  printf "Error: no existe el ejecutable %s. Ejecute scripts/build.sh primero.\n" \
    "${executable}" >&2
  exit 1
fi

if (( processes == 1 )); then
  "${executable}" "$@"
else
  if ! command -v mpirun >/dev/null 2>&1; then
    printf "Error: mpirun no está disponible.\n" >&2
    exit 1
  fi
  mpirun -n "${processes}" "${executable}" "$@"
fi

if (( EUID == 0 )); then
  project_owner="$(stat -c '%u:%g' "${project_dir}")"
  for generated_path in \
    "${project_dir}/results" \
    "${project_dir}/mesh/generated" \
    "${project_dir}/mesh/cpp_generated"; do
    if [[ -d "${generated_path}" ]]; then
      chown -R "${project_owner}" "${generated_path}"
    fi
  done
fi
