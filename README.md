# rs-fMRI frente a pseudo-reposo derivado de tarea motora en gliomas

Flujo en MATLAB (SPM25 + CONN25.b) y Python para comparar, en cada paciente, la conectividad funcional del **reposo real (rs-fMRI)** con la de un **pseudo-reposo**: los residuales de un GLM de una tarea motora de mano.

> Código de investigación. No es una herramienta clínica ni demuestra que ambos métodos sean equivalentes.

## Documentación

- [Guía de implementación (PDF)](docs/guia_implementacion.pdf)
- [Fuente LaTeX](docs/guia_implementacion.tex)

## Requisitos

- MATLAB
- SPM25
- CONN25.b
- Python 3 (`pip install -r requirements.txt`), solo para el diagnóstico (script aún no incluido)

## Estructura

```text
00_scripts/
├── 01_preprocesamiento/       pipeline_spm25_task_based.m
├── 02_comparacion_residuales/ comparación, diagnóstico y reparación
├── 03_analisis_redes/         Dice, ICC, matriz cruzada y agregación
└── 04_visualizacion/          overlays y visualizador MNI
docs/                          guía de implementación
```

## Inicio rápido

1. Organiza tus datos fuera del control de versiones:

   ```text
   03_datos_pacientes/Paciente_<id>/{ANAT, MOTOR MANO, RESTING-STATE}
   ```

2. En MATLAB, añade SPM25, CONN y los scripts al path:

   ```matlab
   addpath(genpath('00_scripts'))
   ```

3. Edita el bloque `cfg` de `pipeline_spm25_task_based.m` y ejecútalo.

   **Atención:** `cfg.overwriteOutput = true` borra la carpeta de salida del paciente.

4. Revisa el control de calidad (normalización, movimiento, activación y denoising).

5. Analiza por red y agrega:

   ```matlab
   ejecutar_analisis_redes_por_paciente({'<id>'}, raizPacientes)
   generar_promedio_resultados_pacientes
   ```

## Scripts

| Script | Función |
|---|---|
| `pipeline_spm25_task_based.m` | Preprocesamiento, GLM, residuales y proyectos CONN |
| `comparar_mapas_tb_fmri_residuales_conn.m` | Explora BOLD, residuales y datos con denoising |
| `comparar_rs_residuales.m` | Compara visualmente las dos ramas por semilla |
| `reparar_sbc_conn_pacientes.m` | Repite denoising y primer nivel sobre una copia |
| `analisis_dice_redes_por_paciente.m` | Dice por red (umbral 0,3) |
| `analisis_icc_redes_por_paciente.m` | ICC(A,1), CCC, Pearson y RMSE |
| `grafico_matriz_cruzada_redes_por_paciente.m` | Matriz cruzada 8×8 |
| `ejecutar_analisis_redes_por_paciente.m` | Ejecución en lote de los tres anteriores |
| `generar_promedio_resultados_pacientes.m` | Resúmenes grupales |
| `overlay_mni_redes_por_paciente.m` | Figuras sobre plantilla MNI |
| `visualizador_mni_z.m` | Visualizador interactivo |

## Antes de usarlo

- Conserva la estructura `00_scripts/<subcarpeta>/`: los scripts localizan `03_datos_pacientes/` y `05_resultados/` a partir de su ubicación.
- La plantilla MNI se toma de tu instalación de SPM.
- El pipeline espera DICOM, o NIfTI crudos cuyo nombre empiece por `s`.
- Comprueba el orden de cortes que imprime el pipeline: prioriza `InstanceNumber` de los DICOM sobre `SliceTiming`.
- `reparar_sbc_conn_pacientes` recibe los casos particulares en `opts` (ver `help reparar_sbc_conn_pacientes`).

## Pendiente

- Falta el código que genera las métricas por semilla y la prueba t grupal.
- Falta incluir `diagnostico_pacientes_anomalos.py`.
- Los resultados de ICC por red obtenidos con la versión anterior del script deben recalcularse.

## Datos

Este repositorio **no incluye datos de pacientes**: ni imágenes, ni proyectos CONN, ni resultados individuales.
