# Poisson FEM anular — implementación computacional C++

Proyecto de elementos finitos para

\[
-\Delta u=16(x^2+y^2)-5,
\qquad
\Omega=\{(x,y)\in\mathbb R^2:1/4<x^2+y^2<1\},
\]

con `u=0` en las fronteras interior y exterior. Las fases de entorno, geometría, espacio P1, ensamblaje, solución y análisis de error están implementadas íntegramente en C++.

## Restricción académica

Toda la implementación matemática y computacional permanece en C++: geometría,
FEM, ensamblaje, solver, solución exacta y errores. No se utiliza UFL ni FFCx.
Python se usa exclusivamente en `postprocessing/` para leer resultados ya
calculados y generar figuras con Matplotlib; nunca recalcula la solución.

## Estructura

```text
Poisson_Annular_FEM/
├── src/
│   ├── main.cpp
│   ├── mesh_generator.cpp/.hpp
│   ├── mesh_loader.cpp/.hpp
│   ├── function_space.cpp/.hpp
│   ├── boundary_conditions.cpp/.hpp
│   ├── poisson_forms.cpp/.hpp
│   ├── assembler.cpp/.hpp
│   ├── solver.cpp/.hpp
│   ├── exact_solution.cpp/.hpp
│   ├── error_analysis.cpp/.hpp
│   ├── visualization.cpp/.hpp
│   ├── convergence.cpp/.hpp
│   └── manual_validation.cpp/.hpp
├── mesh/
│   ├── generated/          # cuatro mallas reproducibles
│   └── cpp_generated/      # malla de validación de la migración
├── results/
│   ├── mesh_statistics.csv
│   ├── visualization/     # XDMF/HDF5 con campos por refinamiento
│   ├── profiles/          # perfiles radiales CSV
│   ├── figures/           # figuras PNG/PDF generadas con Matplotlib
│   ├── ffcx_reference_K.dat
│   └── ffcx_reference_F.dat
├── scripts/
│   ├── build.sh
│   ├── generate_mesh.sh
│   ├── export_results.sh
│   ├── run_experiment.sh
│   └── run.sh
├── postprocessing/
│   ├── generate_figures.py
│   ├── generate_all.sh
│   └── requirements.txt
├── .vscode/
├── .devcontainer/
├── CMakeLists.txt
└── README.md
```

Los archivos `ffcx_reference_*.dat` son datos binarios PETSc históricos utilizados únicamente para verificar la migración. No son código generado ni se necesitan para ensamblar el sistema; si existen, el programa calcula automáticamente las normas de diferencia.

## Generación de mallas en C++

`mesh_generator.cpp` usa la API oficial de Gmsh:

1. Inicializa Gmsh y OpenCASCADE.
2. Crea discos de radios 1 y 0.5 con `occ::addDisk`.
3. Ejecuta `occ::cut` y consulta las entidades resultantes.
4. Clasifica las circunferencias mediante sus cajas envolventes.
5. Crea los grupos físicos `inner_boundary=1`, `outer_boundary=2` y `annular_domain=3`.
6. Genera triángulos lineales y escribe `.msh`.
7. Recupera nodos y conectividad con `getNodes` y `getElements`.
8. Aplica la permutación Gmsh→DOLFINx mediante `io::cells::perm_gmsh`.
9. Construye la malla con `mesh::create_mesh`.
10. Crea `MeshTags` de celdas y facetas y exporta XDMF/HDF5 desde C++.

La generación se realiza en serie; los XDMF/HDF5 resultantes pueden cargarse posteriormente con MPI.

```bash
./scripts/build.sh
./scripts/generate_mesh.sh all
./scripts/generate_mesh.sh 0.075
```

También puede invocarse directamente:

```bash
./scripts/run.sh --generate-mesh 0.10 mesh/cpp_generated/annulus_cpp_h010
```

## Espacio P1 y fronteras

Basix crea el elemento Lagrange escalar

```text
P1(T) = span{1, x, y}.
```

DOLFINx construye el `FunctionSpace`. Los DOFs de frontera se obtienen con `locate_dofs_topological` sobre los tags 1 y 2 y se imponen mediante dos `DirichletBC` homogéneas.

Para h=0.10:

| Cantidad | Valor |
|---|---:|
| DOFs totales | 408 |
| DOFs restringidos | 126 |
| DOFs libres | 282 |

## Kernels elementales C++

`poisson_forms.cpp` crea directamente dos objetos `dolfinx::fem::Form` mediante `integral_data`, sin UFCx ni código generado.

Para cada triángulo P1, el kernel de rigidez calcula

\[
K^e_{ij}=A_e\,\nabla N_i\cdot\nabla N_j,
\]

usando el jacobiano físico y gradientes constantes. El kernel de carga usa una regla triangular Basix exacta de grado 3, tabula las funciones P1, transforma los puntos al triángulo físico y calcula

\[
F^e_i=\int_T(16x^2+16y^2-5)N_i\,dA.
\]

## Ensamblaje global

El ensamblador conserva las estructuras dispersas de DOLFINx/PETSc:

- crea el patrón y la matriz PETSc desde el `Form` C++;
- ensambla celdas mediante los kernels personalizados;
- aplica las condiciones de Dirichlet y la diagonal;
- ensambla el vector, aplica lifting y acumula contribuciones;
- no crea matrices densas.

```bash
./scripts/run.sh --assemble mesh/generated/annulus_h010.xdmf
```

Resultado validado:

```text
DOFs totales: 408
DOFs restringidos: 126
DOFs libres: 282
Matriz K: 408 x 408
Vector F: 408
Entradas no nulas de K: 2604
||K_cpp-K_referencia||_F = 6.73277e-15
||F_cpp-F_referencia||_2 = 1.18046e-16
```

Las diferencias son redondeo de doble precisión.

## Solución y análisis de error

`solver.cpp` resuelve el sistema disperso con PETSc mediante CG y
precondicionamiento Jacobi. La tolerancia relativa predeterminada es
`1e-10`; `KSPSetFromOptions` acepta opciones PETSc con el prefijo
`-poisson_`. Tras resolver se dispersan los valores fantasma de la
`dolfinx::fem::Function`, se calcula el residuo verdadero `||F-KU||_2` y se
verifica que todos los DOFs de Dirichlet permanezcan en cero.

La solución exacta y su gradiente son

\[
u=(r^2-1/4)(1-r^2),\qquad
\nabla u=(x(5/2-4r^2),y(5/2-4r^2)).
\]

`error_analysis.cpp` integra los errores `L2`, seminorma `H1` y norma `H1`
elemento a elemento. Usa una cuadratura triangular Basix de grado 8,
transforma los gradientes mediante el jacobiano de cada celda y suma las
contribuciones entre procesos con MPI. Las normas se evalúan sobre el dominio
poligonal representado por la malla, no sobre el anillo curvo ideal.

```bash
./scripts/run.sh --solve mesh/generated/annulus_h010.xdmf
```

Resultado de la validación mínima para `h=0.10`:

| Cantidad | Valor |
|---|---:|
| Método | CG + Jacobi |
| Iteraciones | 47 |
| Residuo verdadero | `3.525604770133e-11` |
| Máximo en frontera | `0.0` |
| Error nodal máximo | `4.035139122892e-03` |
| Error L2 | `6.795189790523e-03` |
| Seminorma de error H1 | `2.165298864283e-01` |
| Norma de error H1 | `2.166364842794e-01` |

## Exportación y visualización

El comando `--export` resuelve la malla indicada y escribe cuatro campos P1:

- `u_numerical`: solución FEM;
- `u_exact`: interpolación nodal P1 de la solución analítica;
- `absolute_error`: error nodal absoluto;
- `signed_error`: `u_exact-u_numerical` en los nodos.

La función exportada como `u_exact` no es el polinomio analítico de grado
cuatro en todo punto: es su interpolante P1 determinado por los valores en los
nodos. Esta representación es apropiada para comparar campos en Matplotlib. Los
errores L2 y H1 continúan evaluando directamente la solución analítica y su
gradiente en los puntos de cuadratura, sin usar este interpolante.

```bash
./scripts/run.sh --export mesh/generated/annulus_h010.xdmf
./scripts/export_results.sh h010
./scripts/export_results.sh all
```

Las salidas para `h=0.10` son:

```text
results/visualization/h010/poisson_fields.xdmf
results/visualization/h010/poisson_fields.h5
results/profiles/profile_h010.csv
```

El XDMF conserva la malla triangular y los `cell_tags`/`facet_tags`. El perfil
CSV usa 201 puntos sobre `y=0`, `0.5 <= r <= 1`, localiza las celdas con el
árbol geométrico de DOLFINx y evalúa `Function::eval`. Si un punto no pertenece
al dominio poligonal se escribe `nan`, nunca un cero inventado. Actualmente el
perfil se exporta en serie.

### Figuras con Matplotlib

El posprocesador lee directamente la conectividad original
`/Mesh/annulus/topology` y no crea una triangulación Delaunay nueva. Esto evita
cerrar artificialmente el agujero central. También verifica que ningún
triángulo contenga el origen y que los campos exportados satisfagan
`signed_error = u_exact-u_numerical`.

Instalación recomendada en un entorno virtual independiente:

```bash
python3 -m venv .venv-postprocessing
source .venv-postprocessing/bin/activate
python3 -m pip install -r postprocessing/requirements.txt
```

Generación completa mediante un único comando:

```bash
./postprocessing/generate_all.sh
```

También puede procesarse un subconjunto:

```bash
./postprocessing/generate_all.sh --levels h010
```

El backend es `Agg`; no requiere interfaz gráfica. Cada figura se guarda en
PNG a 300 DPI y PDF vectorial. Para cada refinamiento se generan:

- malla triangular;
- solución numérica 2D y 3D;
- interpolante nodal P1 de la exacta en 2D y 3D;
- comparación 2D con escala común;
- error nodal interpolado 2D y 3D con escala independiente;
- perfil radial numérico/analítico y su error.

Además se generan la geometría del anillo y una comparación 2×2 de las cuatro
mallas. Las escalas de solución y error se calculan globalmente sobre los
cuatro refinamientos, y las vistas 3D comparten límites y cámara.

El nombre “interpolated nodal error” es deliberado: el campo representado se
obtiene de errores en nodos y no debe confundirse con el error continuo usado
en las integrales L2/H1 del programa C++.

## Validación integral y convergencia

El estudio se calcula íntegramente en C++. Para cada malla se vuelve a resolver
el problema, se integra el error y se registra el tamaño máximo real. Los
órdenes experimentales se calculan como

\[
p=\frac{\log(E_{k-1}/E_k)}{\log(h_{\max,k-1}/h_{\max,k})}.
\]

```bash
./scripts/run.sh --convergence
./scripts/run.sh --manual-validation
./postprocessing/generate_all.sh
```

El primer comando crea `results/convergence/convergence.csv`. El tercero solo
lee ese CSV y genera las curvas en `results/figures/convergence/`.

### Resultados reales

| h objetivo | h máx. | Vértices/DOFs | Triángulos | Restringidos/libres | Área malla | Error área | Error L2 | Orden L2 | Seminorma H1 | Orden | Norma H1 | Error nodal máx. | Residuo | Iter. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.251987 | 143 | 222 | 64/79 | 2.341083864 | 1.511063e-2 | 2.180572e-2 | — | 3.772416e-1 | — | 3.778713e-1 | 9.042145e-3 | 2.831816e-11 | 25 |
| 0.10 | 0.128666 | 408 | 690 | 126/282 | 2.352290376 | 3.904114e-3 | 6.795190e-3 | 1.7346 | 2.165299e-1 | 0.8259 | 2.166365e-1 | 4.035139e-3 | 3.525605e-11 | 47 |
| 0.05 | 0.0670093 | 1367 | 2482 | 252/1115 | 2.355218097 | 9.763927e-4 | 1.555935e-3 | 2.2596 | 1.028899e-1 | 1.1405 | 1.029017e-1 | 8.311782e-4 | 3.457910e-11 | 85 |
| 0.025 | 0.0335729 | 4919 | 9334 | 504/4415 | 2.355950369 | 2.441209e-4 | 4.016533e-4 | 1.9595 | 5.262281e-2 | 0.9702 | 5.262435e-2 | 2.704744e-4 | 1.762171e-11 | 163 |

Los órdenes asintóticos finales son aproximadamente 1.96 en L2 y 0.97 en la
seminorma H1, coherentes con los valores teóricos esperados para P1,
$O(h^2)$ y $O(h)$ respectivamente. El primer salto no tiene por qué estar aún
en el régimen asintótico. La disminución observada no se impuso ni ajustó.

Los tiempos reales de ensamblaje y solución también están en el CSV. Son
mediciones de una ejecución concreta y no deben interpretarse como *benchmark*
sin repeticiones controladas.

### Comprobaciones algebraicas y topológicas

Para cada nivel:

- `MatIsSymmetric` verifica simetría con tolerancia `1e-12`;
- una factorización Cholesky dispersa PETSc confirma definición positiva;
- CG debe devolver una razón de convergencia positiva;
- se calcula directamente `||F-KU||_2`;
- los DOFs de Dirichlet deben permanecer en cero;
- tags de frontera, conectividad, característica de Euler cero y facetas
  interiores verifican la conservación del agujero.

Las matrices FEM grandes nunca se convierten a formato denso. La validación
Cholesky se ejecuta en serie con el backend PETSc disponible.

### Comparación con la malla manual

`manual_validation.cpp` ensambla independientemente la malla de 12 nodos y
extrae los DOFs P5, P6, P7 y P8. La matriz densa 4×4 se permite únicamente en
esta prueba pequeña.

```text
||K_cpp-K_manual||_F = 0
||F_cpp-F_manual||_2 = 2.99580265385e-16
||U_cpp-U_manual||_2 = 2.43480042510e-17
U = [0.0302083333333, 0.0114583333333,
     0.0302083333333, 0.0114583333333]
```

Las diferencias de `F` y `U` son exclusivamente redondeo binario. El detalle
entrada por entrada está en `results/validation/manual_comparison.csv`.

### Experimentos con h personalizado

```bash
./scripts/run_experiment.sh 0.075
```

Este comando genera la malla mediante Gmsh C++, valida, resuelve, calcula
errores, exporta XDMF/HDF5/CSV y genera figuras Matplotlib sin sobrescribir los
niveles canónicos. El valor se codifica como `h0p075` en las rutas.

Resultado validado para `h=0.075`:

| Cantidad | Valor |
|---|---:|
| Vértices / triángulos | 672 / 1176 |
| h mínimo / máximo real | 0.02066499 / 0.10064143 |
| Error de área | 2.196542e-3 |
| Error L2 | 3.626897e-3 |
| Seminorma H1 | 1.578831e-1 |
| Norma H1 | 1.579247e-1 |
| Error nodal máximo | 2.055496e-3 |
| Residuo | 5.396945e-11 |
| Iteraciones | 59 |

Las salidas quedan en `mesh/experiments/`,
`results/visualization/h0p075/`, `results/figures/h0p075/` y
`results/experiments/h0p075/experiment.log`.

## Otros comandos

```bash
docker start poisson-fem
docker exec -it poisson-fem bash
cd /workspace

./scripts/build.sh
./scripts/run.sh --environment
./scripts/run.sh --mesh mesh/generated/annulus_h010.xdmf 0.10
./scripts/run.sh --all
```

Para VSCode use `Dev Containers: Attach to Running Container...`, seleccione `poisson-fem`, abra `/workspace` y ejecute las tareas configuradas. La tarea compuesta compila antes de generar las mallas.

## Tecnologías

| Componente | Uso |
|---|---|
| Gmsh C++ 4.15.2 | OpenCASCADE, malla y grupos físicos |
| DOLFINx C++ 0.11.0 | malla, espacios, formas, ensamblaje e IO |
| Basix C++ 0.11.0 | P1, tabulación y cuadratura |
| PETSc 3.25.1 | matriz/vector dispersos y solver CG/Jacobi |
| MPI | distribución y comunicaciones |
| Python + NumPy/h5py | lectura exclusiva de resultados exportados |
| Matplotlib (Agg) | figuras académicas PNG/PDF |

## Pendiente

No quedan fases computacionales solicitadas. Un análisis de rendimiento con
repeticiones, escalabilidad MPI o mallas de orden superior queda fuera del
alcance actual.
