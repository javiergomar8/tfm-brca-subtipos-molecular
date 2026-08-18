# TFM — Clasificación de subtipos moleculares del cáncer de mama mediante aprendizaje automático clásico y modelos híbridos de aprendizaje profundo

**Autor:** Javier Gomar Ferrero
**Tutora:** Dña. Beatriz Magán Pinto
**Máster Universitario en Bioinformática — Universidad Alfonso X el Sabio (UAX)**

Un estudio comparativo sobre datos de expresión génica de TCGA-BRCA.

---

## Resumen

Este repositorio contiene el pipeline completo y reproducible del Trabajo de Fin de
Máster: comparación de cuatro modelos de aprendizaje automático clásico (Regresión
Logística, Random Forest, SVM y XGBoost) frente a un modelo híbrido (Autoencoder +
clasificador) para la clasificación de los cinco subtipos moleculares PAM50 del
cáncer de mama, a partir de 1.099 muestras de expresión génica (RNA-Seq) del
proyecto TCGA-BRCA.

Las diferencias de rendimiento entre modelos se contrastan mediante el **test de
DeLong** sobre el AUC (con corrección de Bonferroni), y se evalúa la relación entre
el subtipo molecular —tanto real como predicho— y la supervivencia de las pacientes
mediante el estimador de **Kaplan-Meier** y el test de log-rank.

### Resultados principales

| Modelo | Accuracy | F1-macro |
|---|---|---|
| SVM (lineal) — mejor modelo | 0,909 | **0,883** |
| Híbrido (Autoencoder + Clasificador) | 0,827 | 0,793 |

El SVM supera de forma estadísticamente significativa al modelo híbrido
(test de DeLong, p < 0,01) específicamente en los subtipos **Luminal A** y
**Luminal B**; en Basal-like, HER2-enriquecido y Normal-like ambos modelos son
estadísticamente equivalentes. El subtipo PAM50 real predice significativamente la
supervivencia (log-rank p = 0,021), pero el subtipo predicho por el SVM pierde esta
significancia (p = 0,879), evidenciando la brecha entre rendimiento discriminativo y
utilidad pronóstica real.

La memoria completa del TFM, con el desarrollo íntegro de la metodología, los
resultados y la discusión, está disponible en el propio depósito académico.

---

## Estructura del proyecto

```
tfm_brca_project/
├── scripts_r/
│   └── 01_download_tcga_brca.R          # Descarga y preparación inicial (TCGAbiolinks)
├── src/
│   ├── 01_preprocesado_eda.ipynb        # Filtrado, normalización log-CPM, PCA exploratorio
│   ├── 02_modelos_clasicos.py           # Entrenamiento de los 4 modelos clásicos (GridSearchCV)
│   ├── 03_evaluacion_modelos.ipynb      # Matrices de confusión, informes de clasificación
│   ├── 04_modelo_hibrido_autoencoder.ipynb  # Autoencoder + clasificador sobre espacio latente
│   ├── 05_test_delong.ipynb             # Comparación estadística SVM vs. híbrido (AUC)
│   └── 06_kaplan_meier.ipynb            # Supervivencia por subtipo real y predicho
├── docs/
│   └── manifest-datos.tsv               # Registro de trazabilidad de cada fichero de datos
├── entorno/
│   └── environment.yml                  # Entorno conda reproducible (tfm-brca)
├── data/                                 # No versionado (ver .gitignore)
│   ├── raw/
│   └── processed/
├── results/                              # Figuras (.png) versionadas; modelos/datos no versionados
├── .gitignore
└── README.md
```

## Cómo reproducir el pipeline

### 1. Descarga de datos (R)

Abrir `scripts_r/01_download_tcga_brca.R` en RStudio y ejecutarlo completo.
Requiere el paquete `TCGAbiolinks` (Bioconductor). La descarga de RNA-Seq puede
tardar varios minutos. Al finalizar, genera en `data/processed/` la matriz de
conteos, los metadatos clínicos y las etiquetas de subtipo PAM50.

### 2. Entorno Python

```bash
conda env create -f entorno/environment.yml
conda activate tfm-brca
```

### 3. Pipeline de modelado (en orden)

| Paso | Fichero | Descripción |
|---|---|---|
| 1 | `src/01_preprocesado_eda.ipynb` | Filtrado de genes, log-CPM, selección de 2.000 genes de mayor varianza, PCA |
| 2 | `src/02_modelos_clasicos.py` | Entrenamiento de los 4 modelos clásicos con GridSearchCV (5-fold) |
| 3 | `src/03_evaluacion_modelos.ipynb` | Matrices de confusión e informes de clasificación por subtipo |
| 4 | `src/04_modelo_hibrido_autoencoder.ipynb` | Autoencoder (2000-128-32-128-2000) + clasificador, con early stopping |
| 5 | `src/05_test_delong.ipynb` | Test de DeLong (SVM vs. híbrido) por subtipo, corrección de Bonferroni |
| 6 | `src/06_kaplan_meier.ipynb` | Curvas de Kaplan-Meier y test de log-rank (subtipo real y predicho) |

Todos los pasos aleatorios fijan `random_state=42` para garantizar la
reproducibilidad de los resultados.

## Trazabilidad

Cada fichero de datos generado se registra en `docs/manifest-datos.tsv` con su
origen y fecha. Los resultados intermedios (modelos entrenados, splits,
predicciones) se guardan en `results/` para permitir auditar o reproducir
cualquier etapa posterior sin repetir las etapas previas.

## Citación

Si este código resulta de utilidad, por favor cita el TFM original:

> Gomar Ferrero, J. (2026). *Clasificación de subtipos moleculares del cáncer de
> mama mediante aprendizaje automático clásico y modelos híbridos de aprendizaje
> profundo: un estudio comparativo sobre datos de expresión génica de TCGA-BRCA*
> [Trabajo de Fin de Máster, Universidad Alfonso X el Sabio].

## Licencia

Este código se distribuye bajo licencia MIT (ver `LICENSE`). Los datos de
TCGA-BRCA están sujetos a las condiciones de uso del [Genomic Data Commons](https://gdc.cancer.gov/access-data/data-access-policies).
