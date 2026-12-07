# Resultados experimentales

## Estudio principal de convergencia

Los órdenes se calcularon en C++ usando el tamaño máximo real:

$$
p_k=\frac{\log(E_{k-1}/E_k)}
          {\log(h_{\max,k-1}/h_{\max,k})}.
$$

| h objetivo | h mín. | h máx. | DOFs | Error L2 | Orden L2 | Seminorma H1 | Orden H1 | Error H1 | Error nodal máx. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.0514174 | 0.251987 | 143 | 2.180572e-2 | — | 3.772416e-1 | — | 3.778713e-1 | 9.042145e-3 |
| 0.10 | 0.0298936 | 0.128666 | 408 | 6.795190e-3 | 1.7346 | 2.165299e-1 | 0.8259 | 2.166365e-1 | 4.035139e-3 |
| 0.05 | 0.0140179 | 0.0670093 | 1367 | 1.555935e-3 | 2.2596 | 1.028899e-1 | 1.1405 | 1.029017e-1 | 8.311782e-4 |
| 0.025 | 0.00715118 | 0.0335729 | 4919 | 4.016533e-4 | 1.9595 | 5.262281e-2 | 0.9702 | 5.262435e-2 | 2.704744e-4 |

Los órdenes del último refinamiento son 1.9595 en L2 y 0.9702 en seminorma
H1. Son coherentes con los órdenes teóricos P1, respectivamente 2 y 1. No se
forzaron pendientes ni valores.

## Geometría

| h objetivo | Vértices | Triángulos | Área aproximada | Error absoluto área | Error relativo (%) | Orden geométrico |
|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 143 | 222 | 2.3410838642 | 1.5110626e-2 | 0.641315 | — |
| 0.10 | 408 | 690 | 2.3522903758 | 3.9041144e-3 | 0.165696 | 2.0135 |
| 0.05 | 1367 | 2482 | 2.3552180975 | 9.7639272e-4 | 0.0414394 | 2.1244 |
| 0.025 | 4919 | 9334 | 2.3559503692 | 2.4412094e-4 | 0.0103608 | 2.0058 |

Área exacta de referencia: `2.356194490192345`.

## Experimento personalizado h=0.075

Identificador de salida: `h0p075`.

| Magnitud | Resultado real |
|---|---:|
| Vértices | 672 |
| Triángulos | 1176 |
| Facetas interiores/exteriores | 84 / 84 |
| h mínimo / máximo | 0.0206649902833 / 0.10064142822 |
| Área aproximada | 2.35399794797 |
| Error absoluto de área | 0.00219654221998 |
| Error relativo de área | 0.0932241472053 % |
| Error nodal máximo | 2.055495847024e-3 |
| Error L2 | 3.626897085589e-3 |
| Seminorma H1 | 1.578830559013e-1 |
| Norma H1 | 1.579247090332e-1 |
| Residuo verdadero | 5.396944646243e-11 |
| Iteraciones CG | 59 |
| Puntos del perfil evaluados | 201 / 201 |

La malla fue generada por la ruta C++ del proyecto. Conectividad, etiquetas,
característica de Euler y agujero central fueron validados. El registro íntegro
se conserva en `results/experiments/h0p075/experiment.log`.
