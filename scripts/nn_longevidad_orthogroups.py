#!/usr/bin/env python3
#
# Nombre:
#     Red neuronal MLP para longevidad ~ copias de ortogrupos
#
# Versión:
#     1.3.1
#
# Autor:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#
# Descripción general:
#     Este script entrena una red neuronal de tipo MLP (Multilayer Perceptron)
#     para modelar la relación entre la longevidad máxima de distintas especies
#     y el número de copias génicas por ortogrupo (OG), utilizando como entrada:
#
#         1) Una tabla de AnAge filtrada con la longevidad máxima por especie.
#         2) La matriz Orthogroups.GeneCount.tsv generada por OrthoFinder.
#
#     El modelo se ajusta en un espacio estandarizado (StandardScaler) y luego
#     se evalúa en términos de R² y RMSE en entrenamiento y prueba. Además, se
#     calcula una importancia global de los OGs vía permutation importance.
#
#     Flujo general:
#
#         1. Lectura y validación de:
#              - AnAge (especie + Maximum.longevity..yrs.).
#              - Orthogroups.GeneCount.tsv (columna 'Orthogroup' + especies).
#
#         2. Normalización de nombres de especie:
#              - Convierte "Genus species" -> "Genus_species" para hacerlos
#                compatibles con los encabezados de Orthogroups.
#
#         3. Construcción de la matriz especie × OG:
#              - Pasa Orthogroups.GeneCount.tsv a formato largo (melt),
#                suma copias por (especie, Orthogroup) y pivotea a formato
#                ancho (filas = especies, columnas = OGs, valores = conteos).
#
#         4. Integración con longevidad:
#              - Une la matriz especie × OG con la longevidad máxima de AnAge.
#              - Elimina las especies sin valor de longevidad no-NA.
#
#         5. Preparación de X e y:
#              - X: matriz de conteos de ortogrupos, filtrando OGs sin varianza
#                (columnas con un solo valor).
#              - y: longevidad máxima en años, o log10(longevidad) si se activa
#                la opción --log-lon.
#
#         6. División train/test + estandarización:
#              - Separamos un subconjunto de test utilizando train_test_split.
#              - Estandarizamos X (media 0, varianza 1) mediante StandardScaler.
#
#         7. Entrenamiento del MLP:
#              - Ajustamos un MLPRegressor con capas ocultas, regularización L2
#                y número máximo de iteraciones configurables.
#              - Calculamos R² y RMSE en entrenamiento y prueba.
#
#         8. Tabla de predicción por especie:
#              - Aplicamos el modelo a todas las especies y guardamos:
#                    especie, longevidad observada, longevidad predicha,
#                    residuo y |residuo|.
#
#         9. Importancia global (Permutation Importance):
#              - Calculamos permutation_importance sobre el conjunto de prueba
#                para estimar la importancia media de cada OG en el MLP.
#
#         10. Efecto por copia (tipo PD) en años:
#              - Para los OGs más importantes (hasta --top-k-effects), fijamos
#                su valor en un grid de copias, predecimos y promediamos la
#                longevidad (en años) y calculamos una pendiente media:
#                    mean_effect_years_per_copy = Δ(longevidad)/Δ(copias)
#              - Clasificamos la dirección como:
#                    "más copias → mayor longevidad"
#                    "más copias → menor longevidad"
#                    "sin efecto aparente"
#
#         11. Tabla resumen:
#              - Integra importancia global, efecto en años/copia, dirección de
#                efecto y clases cualitativas (importancia + fuerza del efecto).
#
#         12. Métricas y modelo:
#              - Guarda las métricas globales del MLP (R², RMSE, etc.) y
#                serializa el modelo y el scaler con joblib.
#
#     En alineación con los principios FAIR:
#
#         - Findable:
#             * Los archivos de salida tienen nombres descriptivos y se
#               almacenan en un directorio de salida explícito (--outdir).
#
#         - Accessible:
#             * Todas las tablas se generan en formato TSV (texto plano),
#               fácilmente accesible por otras herramientas.
#
#         - Interoperable:
#             * La organización de columnas (Orthogroup, perm_importance,
#               mean_effect_years_per_copy, direction, importance_class, etc.)
#               facilita su integración con otros análisis estadísticos y
#               visualizaciones.
#
#         - Reusable:
#             * Los parámetros clave (arquitectura de la red, alpha,
#               test-size, top-k-effects, uso de log10(longevidad), etc.)
#               se exponen como argumentos de línea de comando, lo que
#               permite replicar o extender el análisis en otros datasets.
#
# Argumentos:
#     -a, --anage
#         TSV de AnAge con columnas:
#             especie
#             Maximum.longevity..yrs.
#
#     -g, --orthogroups
#         Archivo Orthogroups.GeneCount.tsv de OrthoFinder con:
#             - columna 'Orthogroup'
#             - columnas de especies (nombres compatibles con AnAge tras
#               reemplazar espacios por guiones bajos).
#
#     -o, --outdir
#         Directorio de salida donde se escribirán todos los resultados
#         (tablas TSV y modelo serializado).
#
#     --log-lon
#         Si se incluye, el modelo se entrena con log10(longevidad) como y.
#         Las interpretaciones de efectos (en años) se devuelven siempre
#         en unidades de años.
#
#     --hidden
#         Arquitectura de las capas ocultas del MLP, en formato:
#             "n1,n2,..." (por ejemplo, "128,64").
#         [default: 128,64]
#
#     --alpha
#         Factor de regularización L2 del MLP (parámetro alpha).
#         [default: 0.0001]
#
#     --max-iter
#         Número máximo de iteraciones de entrenamiento del MLP.
#         [default: 5000]
#
#     --test-size
#         Proporción de datos destinada al conjunto de prueba (0–1).
#         [default: 0.2]
#
#     --random-state
#         Semilla para la inicialización del generador aleatorio.
#         [default: 42]
#
#     --top-k-effects
#         Número máximo de OGs top (según importancia por permutation importance)
#         para los que se estima el efecto medio en años por copia.
#         [default: 300]
#
# Salidas (todos los archivos en --outdir):
#
#     - nn_predictions.tsv
#           especie
#           max_lon_obs
#           max_lon_pred
#           residuo
#           residuo_abs
#
#     - nn_importance.tsv
#           Orthogroup
#           perm_importance
#           perm_importance_std
#
#     - nn_effects_orthogroups.tsv
#           Orthogroup
#           mean_effect_years_per_copy
#           direction
#           min_copies
#           max_copies
#
#     - nn_summary_orthogroups.tsv
#           Orthogroup
#           perm_importance
#           perm_importance_std
#           mean_effect_years_per_copy
#           direction
#           importance_class
#           effect_strength
#
#     - nn_metrics.tsv
#           n_species
#           n_ogs
#           hidden_layers
#           alpha
#           max_iter
#           log_lon
#           test_size
#           r2_train
#           r2_test
#           rmse_train
#           rmse_test
#
#     - nn_model.joblib
#           Objeto serializado con:
#               - modelo MLP entrenado
#               - scaler (StandardScaler)
#               - lista de features utilizadas
#
# Uso típico:
#     ./nn_longevidad_orthogroups.py \
#         -a AnAge_filtrado.tsv \
#         -g Orthogroups.GeneCount.tsv \
#         -o resultados_nn \
#         --log-lon \
#         --hidden 128,64 \
#         --alpha 0.0001 \
#         --max-iter 5000 \
#         --test-size 0.2 \
#         --top-k-effects 300
#


import argparse, os, sys
import numpy as np
import pandas as pd

from sklearn.neural_network import MLPRegressor
from sklearn.metrics import r2_score, mean_squared_error
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.inspection import permutation_importance
import joblib


def parse_args():
    p = argparse.ArgumentParser(
        description="Red neuronal (MLP) + tabla de efectos de ortogrupos sobre longevidad"
    )
    p.add_argument(
        "-a", "--anage", required=True,
        help="TSV de AnAge con columnas 'especie' y 'Maximum.longevity..yrs.'"
    )
    p.add_argument(
        "-g", "--orthogroups", required=True,
        help="Orthogroups.GeneCount.tsv"
    )
    p.add_argument(
        "-o", "--outdir", required=True,
        help="Directorio de salida"
    )
    p.add_argument(
        "--log-lon", action="store_true",
        help="Usar log10(longevidad) como respuesta"
    )
    p.add_argument(
        "--hidden", type=str, default="128,64",
        help="Capas ocultas, formato 'n1,n2,...' [default: 128,64]"
    )
    p.add_argument(
        "--alpha", type=float, default=0.0001,
        help="Regularización L2 (alpha) [default: 0.0001]"
    )
    p.add_argument(
        "--max-iter", type=int, default=5000,
        help="Iteraciones máximas del MLP [default: 5000]"
    )
    p.add_argument(
        "--test-size", type=float, default=0.2,
        help="Proporción para test (0–1) [default: 0.2]"
    )
    p.add_argument(
        "--random-state", type=int, default=42,
        help="Semilla RNG [default: 42]"
    )
    p.add_argument(
        "--top-k-effects", type=int, default=300,
        help="Número de OGs top para estimar efecto por copia [default: 300]"
    )
    return p.parse_args()


def norm_species(x: str) -> str:
    """
    Normaliza nombres de especies a Genus_species:
      - colapsa espacios múltiples
      - reemplaza espacios por "_"
    """
    if x is None:
        return x
    s = str(x).strip()
    s = " ".join(s.split())
    s = s.replace(" ", "_")
    return s


def rmse(y_true, y_pred) -> float:
    """
    RMSE compatible con versiones antiguas de scikit-learn.
    En versiones viejas, mean_squared_error() no soporta el parámetro squared=.
    """
    return float(np.sqrt(mean_squared_error(y_true, y_pred)))


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    hidden_layers = tuple(int(x) for x in args.hidden.split(",") if x.strip() != "")

    print("============================================")
    print("  MLP: longevidad ~ copias de ortogrupos")
    print("============================================")
    print("[INFO] AnAge        :", args.anage)
    print("[INFO] Orthogroups  :", args.orthogroups)
    print("[INFO] Outdir       :", args.outdir)
    print("[INFO] log-lon      :", args.log_lon)
    print("[INFO] hidden       :", hidden_layers)
    print("[INFO] alpha        :", args.alpha)
    print("[INFO] max-iter     :", args.max_iter)
    print("[INFO] test-size    :", args.test_size)
    print("[INFO] random-state :", args.random_state)
    print("[INFO] top-k-effects:", args.top_k_effects)
    print()

    # --------- Leer AnAge ---------
    print("[INFO] Leyendo AnAge...")
    anage = pd.read_csv(args.anage, sep="\t")
    need = {"especie", "Maximum.longevity..yrs."}
    if not need.issubset(set(anage.columns)):
        sys.exit("ERROR: AnAge debe tener columnas: especie, Maximum.longevity..yrs.")

    # Normalizar nombres de especie en AnAge
    anage["especie"] = anage["especie"].astype(str).map(norm_species)

    longev = anage[["especie", "Maximum.longevity..yrs."]].rename(
        columns={"Maximum.longevity..yrs.": "max_lon"}
    )

    # Si log-lon, asegurar max_lon > 0
    longev["max_lon"] = pd.to_numeric(longev["max_lon"], errors="coerce")
    if args.log_lon:
        longev = longev[(~longev["max_lon"].isna()) & (longev["max_lon"] > 0)]
    else:
        longev = longev[~longev["max_lon"].isna()]

    # --------- Leer Orthogroups ---------
    print("[INFO] Leyendo Orthogroups...")
    og = pd.read_csv(args.orthogroups, sep="\t")
    if "Orthogroup" not in og.columns:
        sys.exit("ERROR: Orthogroups debe tener columna 'Orthogroup'.")

    # NORMALIZACIÓN CLAVE: especies en Orthogroups (encabezados)
    new_cols = ["Orthogroup"] + [norm_species(c) for c in og.columns.tolist()[1:]]
    og.columns = new_cols

    bird_species = og.columns.tolist()[1:]
    print(f"[INFO] Especies en Orthogroups: {len(bird_species)}")

    # --------- Filtrar especies con longevidad ---------
    longev = longev[longev["especie"].isin(bird_species)]

    if longev.shape[0] == 0:
        sys.exit(
            "ERROR: No hay especies comunes entre Orthogroups y AnAge.\n"
            "TIP: revisa si Orthogroups trae espacios vs underscores; este script normaliza ambos,\n"
            "pero si tus especies tienen sufijos raros (p.ej. _GCF_...) hay que recortarlos."
        )

    # --------- Matriz especie × OG ---------
    print("[INFO] Construyendo matriz especie × OG...")

    long = og.melt(id_vars="Orthogroup", var_name="especie", value_name="count")
    long["especie"] = long["especie"].astype(str).map(norm_species)

    # Forzar conteos numéricos: strings/NA -> 0
    long["count"] = pd.to_numeric(long["count"], errors="coerce").fillna(0)

    long = long.groupby(["especie", "Orthogroup"], as_index=False)["count"].sum()
    wide = long.pivot(index="especie", columns="Orthogroup", values="count").fillna(0)

    # --------- Unir con longevidad ---------
    print("[INFO] Uniendo con longevidad...")
    dat = wide.merge(longev, on="especie", how="inner").set_index("especie")

    before = dat.shape[0]
    dat = dat.dropna(subset=["max_lon"])
    after = dat.shape[0]
    print(f"[INFO] Especies totales tras unir: {before}")
    print(f"[INFO] Especies con max_lon no-NA: {after}")

    if dat.shape[0] < 20:
        print("[WARN] Muy pocas especies, el modelo puede sobreajustar.")

    # --------- X, y ---------
    feature_cols = dat.columns.drop("max_lon")
    X = dat[feature_cols].copy()

    # Quitar OGs sin varianza
    nunique = X.nunique(dropna=False)
    keep = nunique[nunique > 1].index
    X = X[keep]
    feature_cols = X.columns
    print(f"[INFO] OGs con varianza > 0: {X.shape[1]}")

    if X.shape[1] == 0:
        sys.exit("ERROR: No quedaron OGs con varianza > 0.")

    if args.log_lon:
        y = np.log10(dat["max_lon"].values)
        if not np.all(np.isfinite(y)):
            sys.exit("ERROR: log10(max_lon) produjo valores no finitos. Revisa max_lon > 0.")
    else:
        y = dat["max_lon"].values

    # --------- Train / Test split ---------
    X_train, X_test, y_train, y_test = train_test_split(
        X, y,
        test_size=args.test_size,
        random_state=args.random_state
    )

    # --------- Escalado ---------
    scaler = StandardScaler(with_mean=True, with_std=True)
    X_train_s = scaler.fit_transform(X_train)
    X_test_s = scaler.transform(X_test)

    # --------- Entrenar MLP ---------
    print("[INFO] Entrenando MLPRegressor...")
    mlp = MLPRegressor(
        hidden_layer_sizes=hidden_layers,
        activation="relu",
        solver="adam",
        alpha=args.alpha,
        max_iter=args.max_iter,
        random_state=args.random_state
    )
    mlp.fit(X_train_s, y_train)

    # --------- Métricas ---------
    y_train_pred = mlp.predict(X_train_s)
    y_test_pred = mlp.predict(X_test_s)

    r2_train = r2_score(y_train, y_train_pred)
    r2_test = r2_score(y_test, y_test_pred)

    # FIX: compatibilidad con scikit-learn antiguo (sin squared=)
    rmse_train = rmse(y_train, y_train_pred)
    rmse_test = rmse(y_test, y_test_pred)

    print("[INFO] R2 train:", r2_train)
    print("[INFO] R2 test :", r2_test)
    print("[INFO] RMSE train:", rmse_train)
    print("[INFO] RMSE test :", rmse_test)

    # ======================================================
    # 1) TABLA DE PREDICCIÓN POR ESPECIE
    # ======================================================
    print("[INFO] Generando tabla de predicción por especie...")
    X_all_s = scaler.transform(X)
    y_all_pred = mlp.predict(X_all_s)

    # Convertir a años si el modelo se entrenó en log10
    if args.log_lon:
        y_obs_years = dat["max_lon"].values
        y_pred_years = np.power(10.0, y_all_pred)
    else:
        y_obs_years = dat["max_lon"].values
        y_pred_years = y_all_pred

    pred_df = pd.DataFrame({
        "especie": dat.index,
        "max_lon_obs": y_obs_years,
        "max_lon_pred": y_pred_years
    })
    pred_df["residuo"] = pred_df["max_lon_pred"] - pred_df["max_lon_obs"]
    pred_df["residuo_abs"] = np.abs(pred_df["residuo"])

    pred_path = os.path.join(args.outdir, "nn_predictions.tsv")
    pred_df.to_csv(pred_path, sep="\t", index=False)

    # ======================================================
    # 2) IMPORTANCIA GLOBAL (Permutation Importance)
    # ======================================================
    print("[INFO] Calculando permutation importance (test set)...")

    pi = permutation_importance(
        mlp, X_test_s, y_test,
        n_repeats=20,
        random_state=args.random_state,
        n_jobs=-1
    )

    imp_df = pd.DataFrame({
        "Orthogroup": feature_cols,
        "perm_importance": pi.importances_mean,
        "perm_importance_std": pi.importances_std
    }).sort_values("perm_importance", ascending=False)

    imp_path = os.path.join(args.outdir, "nn_importance.tsv")
    imp_df.to_csv(imp_path, sep="\t", index=False)

    # ======================================================
    # 3) DIRECCIÓN Y EFECTO EN AÑOS POR COPIA
    # ======================================================
    print("[INFO] Estimando efecto por copia de OG (en años)...")

    top_k = min(args.top_k_effects, imp_df.shape[0])
    top_ogs = imp_df["Orthogroup"].iloc[:top_k].tolist()

    X_all = X.copy()
    effects_records = []

    for og_name in top_ogs:
        x_vec = X_all[og_name].values
        uniq_vals = np.sort(np.unique(x_vec))

        if len(uniq_vals) <= 1:
            effects_records.append({
                "Orthogroup": og_name,
                "mean_effect_years_per_copy": 0.0,
                "direction": "sin efecto aparente",
                "min_copies": float(uniq_vals[0]) if len(uniq_vals) == 1 else np.nan,
                "max_copies": float(uniq_vals[0]) if len(uniq_vals) == 1 else np.nan
            })
            continue

        # Grid de valores (hasta 15 puntos, usando cuantiles)
        if len(uniq_vals) > 15:
            qs = np.linspace(0, 1, 15)
            grid = np.unique(np.quantile(uniq_vals, qs))
        else:
            grid = uniq_vals

        mean_pred_years = []

        for v in grid:
            X_tmp = X_all.copy()
            X_tmp[og_name] = v
            X_tmp_s = scaler.transform(X_tmp)
            y_pred_grid = mlp.predict(X_tmp_s)

            # Convertir siempre a años para interpretación
            if args.log_lon:
                y_pred_grid_years = np.power(10.0, y_pred_grid)
            else:
                y_pred_grid_years = y_pred_grid

            mean_pred_years.append(np.mean(y_pred_grid_years))

        grid = np.array(grid, dtype=float)
        mean_pred_years = np.array(mean_pred_years, dtype=float)

        # Pendientes (años por copia)
        if len(grid) > 1:
            slopes = np.diff(mean_pred_years) / np.diff(grid)
            mean_slope_years = float(np.mean(slopes))
        else:
            mean_slope_years = 0.0

        eps = 1e-6
        if mean_slope_years > eps:
            direction = "más copias → mayor longevidad"
        elif mean_slope_years < -eps:
            direction = "más copias → menor longevidad"
        else:
            direction = "sin efecto aparente"

        effects_records.append({
            "Orthogroup": og_name,
            "mean_effect_years_per_copy": mean_slope_years,
            "direction": direction,
            "min_copies": float(grid.min()),
            "max_copies": float(grid.max())
        })

    effects_df = pd.DataFrame.from_records(effects_records)
    effects_path = os.path.join(args.outdir, "nn_effects_orthogroups.tsv")
    effects_df.to_csv(effects_path, sep="\t", index=False)

    # ======================================================
    # 4) TABLA RESUMEN FINAL (IMPORTANCIA + EFECTO)
    # ======================================================
    summary = imp_df.merge(effects_df, on="Orthogroup", how="left")

    # Clasificación de importancia (Q3 de perm_importance)
    thr = summary["perm_importance"].quantile(0.75)
    summary["importance_class"] = np.where(
        summary["perm_importance"] >= thr,
        "importante",
        "no_importante"
    )

    # Clasificación de fuerza de efecto (umbral heurístico en años/copia)
    abs_eff = np.abs(summary["mean_effect_years_per_copy"])
    summary["effect_strength"] = np.where(
        abs_eff >= 5.0, "fuerte",
        np.where(abs_eff >= 1.0, "moderado", "débil")
    )

    summary_path = os.path.join(args.outdir, "nn_summary_orthogroups.tsv")
    summary.to_csv(summary_path, sep="\t", index=False)

    # ======================================================
    # 5) MÉTRICAS Y MODELO
    # ======================================================
    metrics = pd.DataFrame({
        "n_species": [X.shape[0]],
        "n_ogs": [X.shape[1]],
        "hidden_layers": [",".join(str(h) for h in hidden_layers)],
        "alpha": [args.alpha],
        "max_iter": [args.max_iter],
        "log_lon": [args.log_lon],
        "test_size": [args.test_size],
        "r2_train": [r2_train],
        "r2_test": [r2_test],
        "rmse_train": [rmse_train],
        "rmse_test": [rmse_test]
    })
    metrics_path = os.path.join(args.outdir, "nn_metrics.tsv")
    metrics.to_csv(metrics_path, sep="\t", index=False)

    model_path = os.path.join(args.outdir, "nn_model.joblib")
    joblib.dump({
        "model": mlp,
        "scaler": scaler,
        "features": list(feature_cols)
    }, model_path)

    print("\n[OK] Archivos generados:")
    print(" -", pred_path, "        (predicción por especie)")
    print(" -", imp_path, "         (importancia MLP por OG)")
    print(" -", effects_path, "     (efecto en años/copia por OG)")
    print(" -", summary_path, "     (resumen importancia + efecto)")
    print(" -", metrics_path, "     (métricas del modelo)")
    print(" -", model_path, "       (modelo + scaler)")
    print("\nListo.")


if __name__ == "__main__":
    main()
