# Resultados de validación

Fuente: `results/convergence/convergence.csv` y
`results/validation/manual_comparison.csv`. Este documento centraliza hechos
ya calculados; no constituye todavía el informe académico.

## Validación algebraica en las cuatro mallas

| Nivel | Simétrica | Definida positiva | CG convergió | Máx. frontera | Agujero conservado |
|---|---:|---:|---:|---:|---:|
| h020 | Sí | Sí | Sí | 0 | Sí |
| h010 | Sí | Sí | Sí | 0 | Sí |
| h005 | Sí | Sí | Sí | 0 | Sí |
| h0025 | Sí | Sí | Sí | 0 | Sí |

Comprobaciones realizadas por el ejecutable C++:

- simetría dispersa mediante `MatIsSymmetric`, tolerancia `1e-12`;
- definición positiva mediante factorización Cholesky dispersa PETSc;
- razón de convergencia positiva de KSP CG;
- residuo verdadero calculado como `||F-KU||_2`;
- verificación de los DOFs de Dirichlet de ambas fronteras;
- conectividad, etiquetas, característica de Euler cero y presencia de
  facetas interiores para conservar el agujero;
- disminución monótona de L2, H1, error nodal y error geométrico.

No se convirtieron las matrices FEM a formato denso. La factorización Cholesky
de validación se ejecutó en serie.

## Residuos

| Nivel | Residuo verdadero | Iteraciones CG |
|---|---:|---:|
| h020 | 2.831816388697667e-11 | 25 |
| h010 | 3.525604770132952e-11 | 47 |
| h005 | 3.457910018550686e-11 | 85 |
| h0025 | 1.762171052222771e-11 | 163 |

## Comparación con el ejercicio manual

Correspondencia de DOFs libres: `[P5, P6, P7, P8]`.

| Objeto | Norma de la diferencia |
|---|---:|
| Matriz reducida K, Frobenius | 0 |
| Vector reducido F, L2 | 2.995802653854976e-16 |
| Solución reducida U, L2 | 2.434800425099963e-17 |

Solución computacional:

```text
[0.03020833333333332,
 0.01145833333333332,
 0.03020833333333333,
 0.01145833333333332]
```

Solución manual exacta:

```text
[29/960, 11/960, 29/960, 11/960]
```

La matriz coincide exactamente en doble precisión. Las diferencias de `F` y
`U` están en el nivel de redondeo binario. El detalle entrada por entrada se
encuentra en `manual_vs_computational.csv`.

## Limitaciones de esta validación

- Los tiempos proceden de una ejecución, no de un benchmark repetido.
- No se estudió escalabilidad MPI.
- La comprobación Cholesky se limitó a ejecución serial.
- Las normas se integran sobre el dominio anular poligonal discretizado.
