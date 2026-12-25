#!/usr/bin/env python3
"""
Validacion de esencialidad: modelo vs datos experimentales (Keio).
Version corregida segun revision-base:
  - Umbral relativo: 10% del crecimiento WT (antes 0.01 absoluto)
  - Fitness redondeado a 1e-6 (estabilidad de comparaciones)
  - WT sin crecimiento -> sys.exit(1) (no continuar silenciosamente)
  - Reporte con trazabilidad guardado en reportes/
"""
import sys
import json
import argparse
from datetime import datetime
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cobra.io import read_sbml_model
from cobra.flux_analysis import single_gene_deletion

import metabo_engineer as me


def main():
    parser = argparse.ArgumentParser(
        description="Valida esencialidad del modelo contra datos experimentales (Keio)"
    )
    parser.add_argument("--model", required=True, help="Ruta al archivo SBML del modelo")
    parser.add_argument("--data", required=True,
                        help="CSV con columnas: gene,essential (0/1)")
    parser.add_argument("--threshold", type=float, default=0.1,
                        help="Fraccion del crecimiento WT para considerar esencial (default: 0.1 = regla revision-base)")
    parser.add_argument("--default-medium", action="store_true",
                        help="Usar el medio por defecto del modelo")
    parser.add_argument("--rich-medium", action="store_true",
                        help="Abrir todos los exchanges (excepto glucosa) para simular medio rico tipo Keio")
    args = parser.parse_args()

    model = read_sbml_model(args.model)

    # --- Configuracion del medio (regla revision-base: explicito, nada implicito) ---
    if args.rich_medium:
        for rxn in model.exchanges:
            if rxn.id != "EX_glc__D_e":
                rxn.lower_bound = -1000.0
                rxn.upper_bound = 1000.0
        print(f"[medio] Rico: todos los exchanges abiertos (excepto glucosa)")
    elif args.default_medium:
        print(f"[medio] Por defecto del modelo")
    else:
        me.configurar_ambiente(model, "aerobio")
        print(f"[medio] configurar_ambiente(aerobio)")

    # --- Chequeo WT: abortar con error si no crece (revision-base) ---
    wt_growth = model.slim_optimize()
    if wt_growth is None or wt_growth < 0.01:
        print(f"❌ El modelo no crece en las condiciones dadas (WT={wt_growth}). Abortando.")
        sys.exit(1)
    print(f"[WT] Crecimiento: {wt_growth:.6f}")

    threshold_value = wt_growth * args.threshold
    print(f"[umbral] {args.threshold:.0%} del WT = {threshold_value:.6f}")

    # --- Prediccion de esenciales (fitness redondeado a 1e-6) ---
    print("[KO] Ejecutando single_gene_deletion (esto puede tardar)...")
    deletion_results = single_gene_deletion(model, processes=1)
    predicted_essential = set()
    for _, row in deletion_results.iterrows():
        growth = round(row["growth"], 6) if row["growth"] is not None else 0.0
        if growth < threshold_value:
            for gid in row["ids"]:
                predicted_essential.add(gid)
    print(f"[pred] Esenciales predichos: {len(predicted_essential)}")

    # --- Cargar datos experimentales ---
    df = read_experimental(args.data)
    print(f"[exp] Genes etiquetados: {len(df)} "
          f"(esenciales exp: {int(df['is_essential_exp'].sum())})")

    # --- Mapeo nombre de gen (Keio) -> id del modelo ---
    gene_name_to_id = {}
    for g in model.genes:
        if g.name:
            gene_name_to_id[g.name] = g.id
    print(f"[map] Nombres mapeados: {len(gene_name_to_id)} de {len(model.genes)} genes")

    exp_essential = set()
    exp_non_essential = set()
    for _, r in df.iterrows():
        gid = gene_name_to_id.get(r["gene"])
        if gid is None:
            continue
        if r["is_essential_exp"]:
            exp_essential.add(gid)
        else:
            exp_non_essential.add(gid)

    common = exp_essential | exp_non_essential
    if not common:
        print("❌ No hay genes en comun entre el modelo y los datos experimentales.")
        sys.exit(1)
    print(f"[comun] Genes comparables: {len(common)}")

    # --- Matriz de confusion ---
    tp = len(exp_essential & predicted_essential)
    fn = len(exp_essential - predicted_essential)
    fp = len(exp_non_essential & predicted_essential)
    tn = len(exp_non_essential - predicted_essential)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    accuracy = (tp + tn) / len(common)

    print("\n=== Matriz de confusion ===")
    print(f"  TP (esencial exp y pred): {tp}")
    print(f"  FN (esencial exp, no pred): {fn}")
    print(f"  FP (no esencial exp, pred esencial): {fp}")
    print(f"  TN (no esencial ambos): {tn}")
    print(f"Precision: {precision:.4f} | Recall: {recall:.4f} | F1: {f1:.4f} | Accuracy: {accuracy:.4f}")

    # --- Reporte con trazabilidad en reportes/ ---
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    rep_dir = PROJECT_ROOT / "reportes"
    rep_dir.mkdir(exist_ok=True)
    report = {
        "timestamp": stamp,
        "modelo": str(args.model),
        "datos": str(args.data),
        "umbral_relativo_wt": args.threshold,
        "wt_growth": round(wt_growth, 6),
        "medio": "rich" if args.rich_medium else ("default" if args.default_medium else "aerobio"),
        "pred_essential": len(predicted_essential),
        "exp_essential": len(exp_essential),
        "genes_comparables": len(common),
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
        "precision": round(precision, 4),
        "recall": round(recall, 4),
        "f1": round(f1, 4),
        "accuracy": round(accuracy, 4),
    }
    out = rep_dir / f"keio_validacion_iML1515_{stamp}.json"
    out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\n📄 Reporte guardado: {out}")


def read_experimental(path):
    import pandas as pd
    df = pd.read_csv(path)
    df["gene"] = df["gene"].astype(str).str.strip()
    df = df[df["gene"] != ""]
    df["is_essential_exp"] = df["essential"].astype(int) == 1
    return df


if __name__ == "__main__":
    main()
