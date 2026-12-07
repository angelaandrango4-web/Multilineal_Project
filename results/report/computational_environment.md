# Entorno computacional

Versiones consultadas en el contenedor utilizado para la validación final.

| Componente | Versión o configuración | Función en el proyecto |
|---|---|---|
| Imagen Docker | `dolfinx/dolfinx:stable` | Entorno reproducible montado en `/workspace`. |
| C++ | C++20; GCC 13.3.0 | Núcleo computacional completo. |
| CMake | 4.3.2 | Configuración y enlace. |
| DOLFINx | 0.11.0 (`0.11.0.post0` en módulo Python instalado) | Mallas, espacios, formas, ensamblaje, funciones e IO. |
| Basix | 0.11.0 | Elemento P1, tabulación y cuadraturas. |
| Gmsh | 4.15.2-git-657c8e9 | CAD OpenCASCADE y triangulación. |
| PETSc | 3.25.1, real, doble precisión | Matrices/vectores dispersos, CG, Jacobi y Cholesky de validación. |
| MPI | MPICH/HYDRA 5.0.1 | Comunicaciones y reducciones globales. |
| HDF5 tools | 2.1.1 | Persistencia HDF5 asociada a XDMF. |
| Python | 3.12.3 | Solo posprocesamiento. |
| NumPy | 2.4.6 en el entorno base | Lectura/organización de datos para figuras. |
| Matplotlib | 3.10.9, backend Agg | PNG de 300 DPI y PDF. |
| h5py | 3.16.0 durante la validación | Lectura de campos HDF5 exportados por C++. |

## Separación de responsabilidades

- C++/FEniCSx calcula mallas, sistema, solución, errores, órdenes y
  validaciones.
- Python no resuelve la EDP ni recalcula errores; solo lee HDF5/CSV y dibuja.
- No se usa UFL ni FFCx en el flujo computacional.

## Configuración del solver

- KSP: gradientes conjugados (`CG`).
- Precondicionador: Jacobi.
- Tolerancia relativa: `1e-10`.
- Escalares: reales de doble precisión.
- Cuadratura de errores: grado 8.

## Limitaciones registradas

- Tiempos medidos una sola vez; no constituyen un benchmark estadístico.
- No se realizó estudio de escalabilidad MPI.
- Cholesky de validación y perfil radial se ejecutaron en serie.
- Fronteras curvas aproximadas por segmentos; las integrales se calculan sobre
  el dominio poligonal `Omega_h`.
- Las figuras `u_exact` representan el interpolante nodal P1, no el polinomio
  exacto continuo.
