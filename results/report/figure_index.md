# Índice selectivo de figuras

Las diez figuras prioritarias también están copiadas, con nombres numerados,
en `results/report/figures_selected/`.

Se seleccionan figuras representativas de las 51 disponibles. Cada figura
existe en PNG (300 DPI) y PDF. Las rutas indicadas son relativas a la raíz del
proyecto.

| Uso sugerido | Ruta PDF | Contenido |
|---|---|---|
| Definición del dominio | `results/figures/geometry/annular_domain.pdf` | Anillo, radios interior 0.5 y exterior 1. |
| Comparación de mallas | `results/figures/meshes/mesh_refinement_comparison.pdf` | Cuatro refinamientos en disposición 2×2; conserva el agujero. |
| Malla de referencia | `results/figures/h010/mesh.pdf` | Malla h=0.10, 408 vértices y 690 triángulos. |
| Malla más fina | `results/figures/h0025/mesh.pdf` | Malla h=0.025, 4919 vértices y 9334 triángulos. |
| Comparación de campos | `results/figures/h010/solution_comparison_2d.pdf` | Solución FEM y exacta interpolada P1 con escala común. |
| Solución numérica 3D | `results/figures/h010/solution_numerical_3d.pdf` | Superficie P1 numérica con conectividad original. |
| Error nodal 2D | `results/figures/h010/absolute_nodal_error_2d.pdf` | Interpolación P1 del error absoluto nodal; no es el error continuo. |
| Error nodal 3D fino | `results/figures/h0025/absolute_nodal_error_3d.pdf` | Distribución del error nodal en la malla más fina. |
| Perfil radial | `results/figures/h010/radial_profile.pdf` | Comparación numérica/analítica en y=0 y error absoluto. |
| Convergencia conjunta | `results/figures/convergence/combined_convergence.pdf` | L2 y H1 con referencias O(h²) y O(h). |
| Convergencia L2 | `results/figures/convergence/l2_convergence.pdf` | Error L2 frente a h máximo real. |
| Convergencia H1 | `results/figures/convergence/h1_convergence.pdf` | Norma y seminorma H1 frente a h máximo real. |
| Error geométrico | `results/figures/convergence/area_convergence.pdf` | Error absoluto de área y referencia O(h²). |
| Experimento personalizado | `results/figures/h0p075/solution_comparison_2d.pdf` | Campos numérico y exacto P1 para h=0.075. |
| Perfil personalizado | `results/figures/h0p075/radial_profile.pdf` | Perfil radial del experimento h=0.075. |

Para insertar imágenes raster, sustituir la extensión `.pdf` por `.png`. Las
figuras de solución exacta muestran el interpolante nodal P1 `I_h u`; los
errores integrales del CSV fueron calculados contra la función analítica.
