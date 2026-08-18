"""
02_modelos_clasicos.py (v2 - optimizado para recursos limitados)

Preprocesado final (split + escalado sin data leakage), selección de genes
más variables, y entrenamiento de los 4 modelos clásicos de comparación:
Regresión Logística, Random Forest, SVM y XGBoost.

TFM - Clasificación de subtipos moleculares BRCA
Autor: Javier Gomar
"""

from pathlib import Path
import numpy as np
import pandas as pd
import joblib

from sklearn.model_selection import train_test_split, GridSearchCV, StratifiedKFold
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.metrics import classification_report, accuracy_score, f1_score
from xgboost import XGBClassifier

RANDOM_STATE = 42
N_JOBS = 2           # limitar procesos en paralelo (antes: -1 = todos los núcleos)
TOP_N_GENES = 2000   # quedarnos con los genes más variables (antes: ~23.637)

# --- 0. Localizar carpetas del proyecto ---
cwd = Path.cwd()
project_root = cwd if (cwd / "data" / "processed").exists() else cwd.parent
data_dir = project_root / "data" / "processed"
results_dir = project_root / "results"
results_dir.mkdir(exist_ok=True)

# --- 1. Cargar datos y preprocesar (igual que antes) ---
print("Cargando datos...")
counts = pd.read_csv(data_dir / "rnaseq_counts_raw.csv", index_col=0)
pam50 = pd.read_csv(data_dir / "pam50_subtypes.csv")

pam50_clean = pam50.dropna(subset=["paper_BRCA_Subtype_PAM50"]).copy()
counts_labeled = counts[pam50_clean["barcode"]]

min_counts = 10
min_samples = int(0.2 * counts_labeled.shape[1])
genes_pass_filter = (counts_labeled >= min_counts).sum(axis=1) >= min_samples
counts_filtered = counts_labeled.loc[genes_pass_filter]

cpm = counts_filtered.div(counts_filtered.sum(axis=0), axis=1) * 1e6
log_cpm = np.log2(cpm + 1)

print(f"Genes tras filtrado inicial: {log_cpm.shape[0]}")

# --- 2. NUEVO: seleccionar los genes más variables ---
# Con miles de genes y ~1.000 muestras, reducir a los más informativos evita
# sobreajuste y hace el entrenamiento viable en un portátil normal.
gene_variances = log_cpm.var(axis=1)
top_genes = gene_variances.sort_values(ascending=False).head(TOP_N_GENES).index
log_cpm_top = log_cpm.loc[top_genes]

print(f"Genes seleccionados por mayor varianza: {log_cpm_top.shape[0]}")

X = log_cpm_top.T.values
y = pam50_clean["paper_BRCA_Subtype_PAM50"].values
print("Dimensiones finales: X =", X.shape, " y =", y.shape)

# --- 3. Codificar etiquetas ---
le = LabelEncoder()
y_encoded = le.fit_transform(y)
print("Clases:", dict(zip(le.classes_, range(len(le.classes_)))))

# --- 4. Split train/test estratificado (80/20) ---
X_train, X_test, y_train, y_test = train_test_split(
    X, y_encoded, test_size=0.2, stratify=y_encoded, random_state=RANDOM_STATE
)
print(f"Train: {X_train.shape[0]} muestras | Test: {X_test.shape[0]} muestras")

# --- 5. Escalado: fit SOLO en train ---
scaler = StandardScaler()
X_train_scaled = scaler.fit_transform(X_train)
X_test_scaled = scaler.transform(X_test)

# --- 6. Modelos con rejillas de hiperparámetros más pequeñas ---
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=RANDOM_STATE)

modelos = {
    "logreg": (
        LogisticRegression(max_iter=5000, random_state=RANDOM_STATE),
        {"C": [0.1, 1, 10]}
    ),
    "random_forest": (
        RandomForestClassifier(random_state=RANDOM_STATE, n_jobs=1),
        {"n_estimators": [200], "max_depth": [None, 15]}
    ),
    "svm": (
        SVC(probability=True, random_state=RANDOM_STATE),
        {"C": [1, 10], "kernel": ["linear", "rbf"]}
    ),
    "xgboost": (
        XGBClassifier(eval_metric="mlogloss", random_state=RANDOM_STATE, n_jobs=1),
        {"n_estimators": [200], "max_depth": [3, 6], "learning_rate": [0.1]}
    ),
}

# --- 7. Entrenamiento, uno por uno, guardando resultados según terminan ---
resultados = {}

for nombre, (modelo, param_grid) in modelos.items():
    print(f"\n=== Entrenando {nombre} ===")
    grid = GridSearchCV(modelo, param_grid, cv=cv, scoring="f1_macro", n_jobs=N_JOBS)
    grid.fit(X_train_scaled, y_train)

    mejor_modelo = grid.best_estimator_
    y_pred = mejor_modelo.predict(X_test_scaled)

    acc = accuracy_score(y_test, y_pred)
    f1 = f1_score(y_test, y_pred, average="macro")

    print(f"Mejores hiperparámetros: {grid.best_params_}")
    print(f"Accuracy test: {acc:.4f} | F1-macro test: {f1:.4f}")
    print(classification_report(y_test, y_pred, target_names=le.classes_))

    resultados[nombre] = {"accuracy": acc, "f1_macro": f1, "best_params": grid.best_params_}

    # Guardar INMEDIATAMENTE tras cada modelo (checkpoint, por si algo falla después)
    joblib.dump(mejor_modelo, results_dir / f"modelo_{nombre}.joblib")
    pd.DataFrame(resultados).T[["accuracy", "f1_macro"]].to_csv(
        results_dir / "resumen_modelos_clasicos.csv"
    )
    print(f"✓ Modelo '{nombre}' guardado en results/")

# --- 8. Guardar objetos comunes para los siguientes scripts ---
joblib.dump(scaler, results_dir / "scaler.joblib")
joblib.dump(le, results_dir / "label_encoder.joblib")
joblib.dump(list(top_genes), results_dir / "genes_seleccionados.joblib")
np.savez(
    results_dir / "train_test_split.npz",
    X_train=X_train_scaled, X_test=X_test_scaled,
    y_train=y_train, y_test=y_test
)

print("\n" + "=" * 50)
print("RESUMEN COMPARATIVO (test set)")
print("=" * 50)
print(pd.DataFrame(resultados).T[["accuracy", "f1_macro"]].sort_values("f1_macro", ascending=False))
