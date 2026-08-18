# ============================================================
# 01_download_tcga_brca.R
# Descarga y preparación inicial de datos TCGA-BRCA
# (RNA-Seq, datos clínicos, subtipos PAM50, supervivencia)
#
# Autor: Javier Gomar
# Proyecto: TFM - Clasificación de subtipos moleculares BRCA
# ============================================================

# --- 0. Instalación de paquetes (solo la primera vez) ---
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(
  c("TCGAbiolinks", "SummarizedExperiment"),
  update = FALSE, ask = FALSE
)

library(TCGAbiolinks)
library(SummarizedExperiment)

# --- 1. Descarga de expresión génica (RNA-Seq, STAR - Counts) ---
query_expr <- GDCquery(
  project       = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query_expr, directory = "../data/raw/gdc_download")
expr_data <- GDCprepare(query_expr, directory = "../data/raw/gdc_download")

# Matriz de conteos (genes x muestras) y metadatos
counts_matrix <- assay(expr_data, "unstranded")
gene_info     <- as.data.frame(rowData(expr_data))
sample_info   <- as.data.frame(colData(expr_data))

# --- 2. Datos clínicos completos ---
# NOTA: se descartó la descarga de datos clínicos BCR Biotab (bloque comentado abajo)
# porque sample_info ya contiene las variables necesarias (vital_status, days_to_death,
# days_to_last_follow_up, ajcc_pathologic_stage, age_at_index), y GDCprepare_clinic
# fallaba al intentar leer el formato Biotab como XML.

#query_clin <- GDCquery(
  #project       = "TCGA-BRCA",
 # data.category = "Clinical",
  #data.type     = "Clinical Supplement",
 # data.format   = "BCR Biotab"
#)
#GDCdownload(query_clin, directory = "data/raw/gdc_download")
#clinical <- GDCprepare_clinic(query_clin, clinical.info = "patient", directory = "data/raw/gdc_download")

# --- 3. Subtipos moleculares PAM50 y variables clínicas relevantes ---
pam50 <- sample_info[, c("barcode", "paper_BRCA_Subtype_PAM50",
                         "vital_status", "days_to_death", "days_to_last_follow_up",
                         "ajcc_pathologic_stage", "age_at_index")]

# --- 4. Guardado de datos procesados ---
dir.create("../data/processed", recursive = TRUE, showWarnings = FALSE)

write.csv(counts_matrix, "../data/processed/rnaseq_counts_raw.csv")
write.csv(gene_info,     "../data/processed/gene_annotation.csv", row.names = FALSE)
write.csv(sample_info_clean, "../data/processed/sample_metadata.csv", row.names = FALSE)
write.csv(pam50,         "../data/processed/pam50_subtypes.csv", row.names = FALSE)

# --- 5. Resumen para el runlog ---
cat("========================================\n")
cat("Descarga completada:", as.character(Sys.time()), "\n")
cat("Muestras:", ncol(counts_matrix), "\n")
cat("Genes:", nrow(counts_matrix), "\n")
cat("Distribución de subtipos PAM50:\n")
print(table(pam50$paper_BRCA_Subtype_PAM50, useNA = "ifany"))
cat("========================================\n")

# NOTA: la descarga puede tardar bastante (varios GB) según tu conexión.
# Si se interrumpe, vuelve a ejecutar el script: TCGAbiolinks no vuelve
# a descargar los ficheros que ya están en data/raw/gdc_download.
