#!/usr/bin/env bash
set -Eeuo pipefail

trap 'printf "Error: la compilación falló en la línea %s.\n" "$LINENO" >&2' ERR

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
build_dir="${project_dir}/build"
build_type="${1:-Release}"

for tool in cmake pkg-config c++; do
  if ! command -v "${tool}" >/dev/null 2>&1; then
    printf "Error: no se encontró la herramienta requerida: %s\n" "${tool}" >&2
    exit 1
  fi
done

export PETSC_DIR="${PETSC_DIR:-/usr/local/petsc}"
export PETSC_ARCH="${PETSC_ARCH:-linux-gnu-real64-32}"
petsc_pkgconfig="${PETSC_DIR}/${PETSC_ARCH}/lib/pkgconfig"

if [[ ! -d "${petsc_pkgconfig}" ]]; then
  printf "Error: no existe el directorio pkg-config de PETSc: %s\n" "${petsc_pkgconfig}" >&2
  exit 1
fi

if [[ -n "${PKG_CONFIG_PATH:-}" ]]; then
  export PKG_CONFIG_PATH="${petsc_pkgconfig}:${PKG_CONFIG_PATH}"
else
  export PKG_CONFIG_PATH="${petsc_pkgconfig}"
fi

dolfinx_dir="${DOLFINX_DIR:-/usr/local/dolfinx-real/lib/cmake/dolfinx}"
if [[ ! -f "${dolfinx_dir}/DOLFINXConfig.cmake" ]]; then
  printf "Error: no se encontró la configuración real de DOLFINx en %s\n" "${dolfinx_dir}" >&2
  exit 1
fi

printf "PETSc detectado: %s\n" "$(pkg-config --modversion PETSc)"
printf "Configurando el proyecto (%s)...\n" "${build_type}"
cmake -S "${project_dir}" -B "${build_dir}" \
  -DCMAKE_BUILD_TYPE="${build_type}" \
  -DDOLFINX_DIR="${dolfinx_dir}"

printf "Compilando...\n"
cmake --build "${build_dir}" --parallel

# La imagen se usa normalmente como root. En un bind mount, devolvemos los
# artefactos al dueño del proyecto para que Ubuntu pueda editarlos y borrarlos.
if (( EUID == 0 )); then
  project_owner="$(stat -c '%u:%g' "${project_dir}")"
  chown -R "${project_owner}" "${build_dir}"
  printf "Propiedad de build/ ajustada a %s para el anfitrión.\n" "${project_owner}"
fi

printf "Compilación completada: %s\n" "${build_dir}/poisson_fem"
