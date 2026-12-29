#!/usr/bin/env python3
"""Validacion experimental de esencialidad de iCN900.xml vs Tn-seq de C. difficile (Dembek et al. 2015).

Notas metodolÃ³gicas sobre los datos de entrada:
- data/dembek_2015_essential_r20291.csv contiene una LISTA POSITIVA de genes:
  404 esenciales y 33 ambiguos de C. difficile R20291 (Dembek et al. 2015). NO
  contiene el listado completo de genes no esenciales del genoma (~3.800 genes).
  Por tanto, un gen ausente del CSV NO es evidencia de no-esencialidad y no puede
  usarse como negativo en una matriz de confusiÃ³n binaria sobre el genoma completo.
- data/dembek_2015_ortologos_630.pdf contiene solo un subconjunto de ortologos
  (genes con cambio de fitness logFC < -2). Mapear solo por este PDF deja fuera la
  mayoria de los 404 genes esenciales del CSV (solo 5 coinciden con iCN900).

Estrategia de mapeo CDR20291_xxxx -> CD630_xxxxx:
  1. Primero, pares directos de ortologia extraidos del PDF.
  2. Para los genes del CSV que NO estan en el PDF, mapeo contra los 900 genes de
     iCN900.xml por nombre estandar de gen/enzima: se empareja annotated_function
     (CSV) con gene.name y nombres de reacciones asociadas (iCN900.xml) usando
     coincidencia exacta normalizada de nombres enzimaticos UNICOS (un nombre
     normalizado debe asociarse a exactamente un gen de iCN900 para evitar falsos
     emparejamientos).
  3. El resultado se guarda en data/dembek_2015_cd630_mapeado.csv con la columna
     metodo_mapeo (pdf_ortologo | nombre_enzima_unico | '').

Metrica primaria (recall / sensibilidad sobre esenciales experimentales mapeados):
  De los N genes esenciales de Dembek et al. (2015) mapeados a iCN900.xml, cuÃ¡ntos
  (TP) predice iCN900 como esenciales (mu < 5% mu(WT)) y cuÃ¡ntos (FN) predice como
  no esenciales, en cdmm_like (primario) y aminoacidos (sensibilidad), con IC 95%
  bootstrap (1.000 replicas).

No se calcula MCC binario sobre los 900 genes de iCN900 asumiendo como "no
esenciales" los ausentes del CSV, porque el CSV no es el genoma completo; hacerlo
introduciria falsos negativos/positivos artificiales.
"""
import sys, json, re, math
from collections import defaultdict
from pathlib import Path
from datetime import datetime
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
from cobra.io import read_sbml_model
from cobra.flux_analysis import single_gene_deletion
import metabo_engineer as me
from medios import obtener_medio, obtener_curacion


def limpiar_id_cd630(s):
    s = str(s).strip()
    m = re.search(r'CD630[\s_]*(\d{5})', s)
    if m:
        return f"CD630_{m.group(1)}"
    return s


def _norm_cdr(x):
    m = re.match(r'(CDR20291_\d+)[A-Za-z]*', str(x).strip())
    return m.group(1) if m else str(x).strip()


def extraer_ortologos_pdf(ruta_pdf):
    """Devuelve dict {CDR20291_xxxx: [CD630_xxxxx, ...]} a partir del PDF de ortologos."""
    from pypdf import PdfReader
    reader = PdfReader(str(ruta_pdf))
    texto = ""
    for p in reader.pages:
        texto += (p.extract_text() or "") + "\n"
    texto = re.sub(r'CD630\s+(\d{5})', r'CD630_\1', texto)
    pares = {}
    bloques = re.split(r'(?=CDR20291_\d+)', texto)
    for b in bloques:
        m_cdr = re.search(r'CDR20291_\d+', b)
        if not m_cdr:
            continue
        cdr = m_cdr.group(0)
        cds = re.findall(r'CD630_\d{5}', b)
        if cds:
            pares.setdefault(cdr, [])
            for c in cds:
                if c not in pares[cdr]:
                    pares[cdr].append(c)
    return pares


def _norm_nombre(s):
    """Normalizacion exacta de un nombre enzimatico/gen para comparacion."""
    s = str(s).lower()
    s = s.replace('--', ' ')
    s = re.sub(r'[^a-z0-9\s]', ' ', s)
    s = re.sub(r'\s+', ' ', s).strip()
    return s


def construir_indice_enzimas(modelo):
    """Indexa nombres normalizados -> set de IDs de genes iCN900.

    Usa gene.name y los nombres de reacciones asociadas. Devuelve ademas el
    subconjunto de nombres UNICOS (asociados a exactamente un gen), que son los
    unicos aptos para mapeo sin riesgo de falsos emparejamientos.
    """
    idx = defaultdict(set)
    for g in modelo.genes:
        nombres = set()
        if g.name:
            nombres.add(_norm_nombre(g.name))
        for r in g.reactions:
            if r.name:
                nombres.add(_norm_nombre(r.name))
        for n in nombres:
            if n:
                idx[n].add(g.id)
    unicos = {n: gs for n, gs in idx.items() if len(gs) == 1}
    return idx, unicos


def mapear_por_nombre_enzima(annotated_function, unicos):
    """Devuelve el ID de gen iCN900 si el nombre enzimatico es un match unico unico, else None."""
    if not annotated_function:
        return None
    n = _norm_nombre(annotated_function)
    if not n:
        return None
    hits = unicos.get(n)
    if hits:
        return next(iter(hits))
    return None


TRNA_SYNTHETASES = {"SERTRS", "CYSTRS", "THRTRS", "TYRTRS", "ASNTRS", "LEUTRS",
                    "FMETTRS", "TRPTRS", "VALTRS", "METTRS"}
ISOENZYMES_CORE = {"ENO", "PGK", "PGI", "ADK1", "FTHFLi", "DHPS2"}


def clasificar_falso_negativo(gen, rxns):
    """Clasifica un falso negativo en una de tres categorias biologicas/tecnicas."""
    rset = {str(r).upper() for r in (rxns or [])}
    gen_u = str(gen).upper()
    if rset & TRNA_SYNTHETASES or gen_u in TRNA_SYNTHETASES:
        return "limitacion_modelo_trnA_o_biomasa"
    if rset & ISOENZYMES_CORE or gen_u in ISOENZYMES_CORE:
        return "redundancia_isoenzimas_o_ruta_alternativa"
    return "efecto_medio_o_mapeo"


clasificar_fn = clasificar_falso_negativo
clasificar_categoria_fn = clasificar_falso_negativo


def mcc(tp, fp, fn, tn):
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if denom == 0:
        return 0.0
    return (tp * tn - fp * fn) / denom


def calcular_metricas(exp, pred):
    tp = sum(1 for e, p in zip(exp, pred) if e and p)
    fn = sum(1 for e, p in zip(exp, pred) if e and not p)
    fp = sum(1 for e, p in zip(exp, pred) if (not e) and p)
    tn = sum(1 for e, p in zip(exp, pred) if (not e) and (not p))
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    n = len(exp)
    accuracy = (tp + tn) / n if n else 0.0
    return {"tp": tp, "fn": fn, "fp": fp, "tn": tn,
            "precision": precision, "recall": recall, "f1": f1,
            "accuracy": accuracy, "mcc": mcc(tp, fp, fn, tn), "n": n}


def bootstrap_ci(pares, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(pares)
    keys = ["precision", "recall", "f1", "accuracy", "mcc"]
    boots = {k: [] for k in keys}
    arr = np.array(pares, dtype=int)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        sub = arr[idx]
        m = calcular_metricas(sub[:, 0].tolist(), sub[:, 1].tolist())
        for k in keys:
            boots[k].append(m[k])
    ci = {}
    for k in keys:
        ci[k] = (float(np.percentile(boots[k], 2.5)),
                 float(np.percentile(boots[k], 97.5)))
    return ci


def _prioridad_cat(cat):
    orden = {"essential": 3, "ambiguous": 2, "non_essential": 1, "no_mapeado": 0}
    return orden.get(cat, 0)


def _prioridad_metodo(m):
    return {"pdf_ortologo": 2, "nombre_enzima_unico": 1, "": 0}.get(m, 0)


def main():
    data_dir = PROJECT_ROOT / "data"
    res_dir = PROJECT_ROOT / "resultados" / "validacion_tnseq"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Leer esenciales (lista positiva: esenciales + ambiguos, no genoma completo)
    ess_df = pd.read_csv(data_dir / "dembek_2015_essential_r20291.csv")
    ess_map = {}
    ess_func = {}
    for _, r in ess_df.iterrows():
        k = _norm_cdr(r["locus_tag"])
        cat = str(r["categoria"]).strip()
        ess_map[k] = cat
        ess_func[k] = r["annotated_function"]
    n_essential = int(sum(1 for v in ess_map.values() if v == "essential"))
    n_ambiguous = int(sum(1 for v in ess_map.values() if v == "ambiguous"))
    n_exp_genes = len(ess_map)
    n_essential_raw = int(sum(1 for _, r in ess_df.iterrows() if str(r["categoria"]).strip() == "essential"))
    n_ambiguous_raw = int(sum(1 for _, r in ess_df.iterrows() if str(r["categoria"]).strip() == "ambiguous"))
    print(f"[exp] Genes en CSV (filas): {len(ess_df)} "
          f"(essential: {n_essential_raw}, ambiguous: {n_ambiguous_raw}); "
          f"despues de normalizar locus (variantes 1914A/B, 3473A/B): {n_exp_genes} "
          f"(essential: {n_essential}, ambiguous: {n_ambiguous})")

    # 2. Extraer ortologos del PDF (pares directos, primero)
    pares = extraer_ortologos_pdf(data_dir / "dembek_2015_ortologos_630.pdf")
    print(f"[pdf] Parejas CDR20291->CD630: {len(pares)}")

    # 3. Cargar modelo iCN900 y construir indice de nombres enzimaticos
    model_path = PROJECT_ROOT / "modelos" / "iCN900.xml"
    model = read_sbml_model(str(model_path))
    gene_ids = [g.id for g in model.genes]
    icn900_ids = set(gene_ids)
    print(f"[model] Genes iCN900: {len(gene_ids)}")
    _, unicos = construir_indice_enzimas(model)
    print(f"[enzima] Nombres enzimaticos unicos indexados: {len(unicos)}")

    # 4. Mapear cada gen del CSV a iCN900: PDF primero, luego nombre enzimatico unico
    # cdr -> lista de (cd630, metodo_mapeo)
    mapeo_cdr = {}
    for cdr, cat in ess_map.items():
        af = ess_func[cdr]
        entradas = []
        if cdr in pares:
            # PDF primero: todos los CD630 reportados por el ortologo
            for cd630 in pares[cdr]:
                entradas.append((cd630, "pdf_ortologo"))
        else:
            gid = mapear_por_nombre_enzima(af, unicos)
            if gid is not None:
                entradas.append((gid, "nombre_enzima_unico"))
        mapeo_cdr[cdr] = entradas

    # Agregar por gen iCN900: una fila por gen del modelo
    cd630_entradas = defaultdict(list)  # cd630 -> [(cdr, cat, metodo)]
    for cdr, entradas in mapeo_cdr.items():
        cat = ess_map[cdr]
        for cd630, metodo in entradas:
            cd630_entradas[cd630].append((cdr, cat, metodo))

    rows = []
    n_mapa_pdf = 0
    n_mapa_enzima = 0
    for gid in gene_ids:
        ents = cd630_entradas.get(gid, [])
        if not ents:
            rows.append({
                "cd630": gid,
                "cdr20291": "",
                "categoria_exp": "no_mapeado",
                "metodo_mapeo": "",
                "en_esenciales_csv": False,
            })
            continue
        cdrs = sorted({e[0] for e in ents})
        # categoria: prioridad essential > ambiguous > non_essential
        # un CDR no presente en ess_map (ortologo PDF sin llamada de esencialidad)
        # se trata como non_essential solo a nivel de anotacion del mapeo.
        cats = [e[1] if e[1] in ess_map.values() else "non_essential" for e in ents]
        categoria_exp = max(cats, key=_prioridad_cat)
        # metodo: PDF tiene prioridad sobre nombre_enzima_unico
        metodo_mapeo = max((e[2] for e in ents), key=_prioridad_metodo)
        en_csv = any(e[1] in ("essential", "ambiguous") for e in ents)
        if metodo_mapeo == "pdf_ortologo":
            n_mapa_pdf += 1
        elif metodo_mapeo == "nombre_enzima_unico":
            n_mapa_enzima += 1
        rows.append({
            "cd630": gid,
            "cdr20291": ";".join(cdrs),
            "categoria_exp": categoria_exp,
            "metodo_mapeo": metodo_mapeo,
            "en_esenciales_csv": en_csv,
        })

    mapped_df = pd.DataFrame(rows)
    mapped_path = data_dir / "dembek_2015_cd630_mapeado.csv"
    mapped_df.to_csv(mapped_path, index=False)
    print(f"[map] Guardado: {mapped_path}")
    print(f"[map] iCN900 mapeados por PDF: {n_mapa_pdf}, por nombre enzimatico unico: {n_mapa_enzima}")

    # Cobertura de esenciales experimentales mapeados a iCN900
    esenciales_mapeados = []  # (cd630, cdr, metodo)
    for cdr, entradas in mapeo_cdr.items():
        if ess_map[cdr] != "essential":
            continue
        for cd630, metodo in entradas:
            if cd630 in icn900_ids:
                esenciales_mapeados.append((cd630, cdr, metodo))
    # Unicos por cd630 (mapeo 1:1 en la practica)
    esenciales_mapeados_unicos = {}
    for cd630, cdr, metodo in esenciales_mapeados:
        esenciales_mapeados_unicos.setdefault(cd630, (cdr, metodo))
    N = len(esenciales_mapeados_unicos)
    n_pdf = sum(1 for _, m in esenciales_mapeados_unicos.values() if m == "pdf_ortologo")
    n_enzima = sum(1 for _, m in esenciales_mapeados_unicos.values() if m == "nombre_enzima_unico")
    print(f"[map] Esenciales experimentales mapeados a iCN900: {N} "
          f"(pdf_ortologo={n_pdf}, nombre_enzima_unico={n_enzima})")
    n_exp_mapeados = int(mapped_df["en_esenciales_csv"].sum())
    print(f"[map] Genes iCN900 con categoria experimental (ess+ambig): {n_exp_mapeados}/{n_exp_genes}")

    # 5. Configurar ambiente primario (cdmm_like)
    medio_nom, medio = obtener_medio("iCN900", "cdmm_like")
    cur_nom, cur = obtener_curacion("iCN900", "amid_irreversible")
    model_p = me.configurar_ambiente(model, "anaerobio", medio=medio,
                                     nombre_medio=medio_nom, curacion=cur,
                                     nombre_curacion=cur_nom)
    wt = model_p.slim_optimize()
    threshold = me.FRACCION_LETAL_KEIO * wt
    print(f"[WT] cdmm_like mu={wt:.6f}, umbral 5%={threshold:.6f}")

    del_res = single_gene_deletion(model_p, processes=1)
    predicted_p = set()
    for _, row in del_res.iterrows():
        growth = row["growth"]
        growth = 0.0 if (growth is None or (isinstance(growth, float) and math.isnan(growth))) else float(growth)
        if growth < threshold:
            for gid in row["ids"]:
                predicted_p.add(gid)
    print(f"[pred] Esenciales predichos (cdmm_like, total modelo): {len(predicted_p)}")

    # 6. Metrica primaria: recall sobre esenciales mapeados (cdmm_like)
    exp_labels = []
    pred_labels = []
    fn_genes = []
    for cd630, (cdr, metodo) in esenciales_mapeados_unicos.items():
        exp_labels.append(1)
        pred = 1 if cd630 in predicted_p else 0
        pred_labels.append(pred)
        if pred == 0:
            fn_genes.append(cd630)
    TP = sum(pred_labels)
    FN = N - TP
    recall = TP / N if N else 0.0
    print(f"[metrica primaria] cdmm_like: TP={TP} FN={FN} N={N} Recall={recall:.4f}")
    pares_bp = list(zip(exp_labels, pred_labels))
    ci_p = bootstrap_ci(pares_bp, n_boot=1000, seed=42) if N else {
        k: (0.0, 0.0) for k in ["precision", "recall", "f1", "accuracy", "mcc"]}
    print(f"[bootstrap] Recall IC95% cdmm_like: [{ci_p['recall'][0]:.4f}, {ci_p['recall'][1]:.4f}]")

    # Detalle falsos negativos (esenciales experimentales predichos no-esenciales)
    fn_detail = []
    for g in fn_genes:
        rxns = sorted({r.id for r in model.genes.get_by_id(g).reactions})
        cdr, metodo = esenciales_mapeados_unicos[g]
        categoria = clasificar_falso_negativo(g, rxns)
        fn_detail.append({"gen": g, "cdr20291": cdr, "metodo_mapeo": metodo,
                          "reacciones": rxns, "categoria": categoria})

    # 7. Sensibilidad: medio aminoacidos
    amino_nom, amino = obtener_medio("iCN900", "aminoacidos")
    model_a = me.configurar_ambiente(read_sbml_model(str(model_path)), "anaerobio",
                                     medio=amino, nombre_medio=amino_nom,
                                     curacion=cur, nombre_curacion=cur_nom)
    wt_a = model_a.slim_optimize()
    thr_a = me.FRACCION_LETAL_KEIO * wt_a
    del_a = single_gene_deletion(model_a, processes=1)
    pred_a = set()
    for _, row in del_a.iterrows():
        growth = row["growth"]
        growth = 0.0 if (growth is None or (isinstance(growth, float) and math.isnan(growth))) else float(growth)
        if growth < thr_a:
            for gid in row["ids"]:
                pred_a.add(gid)
    TP_a = sum(1 for cd630 in esenciales_mapeados_unicos if cd630 in pred_a)
    FN_a = N - TP_a
    recall_a = TP_a / N if N else 0.0
    pares_bp_a = [(1, 1 if g in pred_a else 0) for g in esenciales_mapeados_unicos]
    ci_a = bootstrap_ci(pares_bp_a, n_boot=1000, seed=42) if N else {
        k: (0.0, 0.0) for k in ["precision", "recall", "f1", "accuracy", "mcc"]}
    print(f"[sensibilidad aminoacidos] TP={TP_a} FN={FN_a} N={N} Recall={recall_a:.4f}")
    print(f"[bootstrap] Recall IC95% aminoacidos: [{ci_a['recall'][0]:.4f}, {ci_a['recall'][1]:.4f}]")

    # Ambiguous genes (reportados por separado, excluidos del recall binario)
    ambig_mapeados = []
    for cdr, entradas in mapeo_cdr.items():
        if ess_map[cdr] != "ambiguous":
            continue
        for cd630, metodo in entradas:
            if cd630 in icn900_ids:
                ambig_mapeados.append((cd630, cdr, metodo))
    print(f"[ambig] Genes ambiguos mapeados a iCN900 (excluidos del recall): {len(ambig_mapeados)}")

    # 8. Guardar reporte JSON
    report = {
        "timestamp": datetime.now().strftime("%Y%m%d_%H%M%S"),
        "modelo": str(model_path),
        "notas_metodologicas": {
            "csv_lista_positiva": True,
            "genes_csv_filas_raw": len(ess_df),
            "genes_esenciales_csv_raw": n_essential_raw,
            "genes_ambiguos_csv_raw": n_ambiguous_raw,
            "genes_csv_unicos": n_exp_genes,
            "genes_esenciales_csv": n_essential,
            "genes_ambiguos_csv": n_ambiguous,
            "genoma_r20291_aprox": 3800,
            "dedup_nota": (
                "4 filas del CSV son variantes de locus (CDR20291_1914A/B y CDR20291_3473A/B) que se "
                "normalizan a 2 IDs unicos (ambos esenciales); por ello 437 filas -> 435 genes unicos "
                "(402 esenciales + 33 ambiguos). Se usan los IDs unicos normalizados para emparejar con el PDF."
            ),
            "motivo_sin_mcc_sobre_genoma": (
                "El CSV es una lista positiva de esenciales/ambiguos, no el genoma completo de R20291 "
                "(~3.800 genes). Un gen ausente del CSV no es evidencia de no-esencialidad, por lo que "
                "asumir 'no esencial' para los genes ausentes introduciria falsos "
                "negativos/positivos artificiales y un MCC/binaria sobre los 900 genes de iCN900 no "
                "seria interpretable. Se reporta solo recall (sensibilidad) sobre los esenciales "
                "experimentales mapeados, que es la metrica valida con los datos disponibles."
            ),
        },
        "parametros": {
            "ambiente": "anaerobio",
            "medio_primario": "cdmm_like",
            "medio_sensibilidad": "aminoacidos",
            "curacion": "amid_irreversible",
            "umbral": "FRACCION_LETAL_KEIO=0.05 (mu < 5% mu(WT))",
            "n_boot": 1000,
            "seed_bootstrap": 42,
        },
        "mapeo": {
            "genes_csv_filas_raw": len(ess_df),
            "genes_csv_unicos": n_exp_genes,
            "esenciales_csv": n_essential,
            "ambiguos_csv": n_ambiguous,
            "genes_mapeados_pdf": n_mapa_pdf,
            "genes_mapeados_nombre_enzima": n_mapa_enzima,
            "esenciales_mapeados_icn900": N,
            "esenciales_mapeados_pdf_ortologo": n_pdf,
            "esenciales_mapeados_nombre_enzima_unico": n_enzima,
            "ambiguos_mapeados_icn900": len(ambig_mapeados),
            "genes_icn900_con_categoria_exp": n_exp_mapeados,
            "genes_icn900_total": len(gene_ids),
        },
        "wt_growth": {"cdmm_like": round(wt, 6), "aminoacidos": round(wt_a, 6)},
        "metrica_primaria_cdmm_like": {
            "N": N,
            "TP": TP,
            "FN": FN,
            "recall": round(recall, 4),
            "ic95_recall": [round(ci_p['recall'][0], 4), round(ci_p['recall'][1], 4)],
        },
        "sensibilidad_aminoacidos": {
            "N": N,
            "TP": TP_a,
            "FN": FN_a,
            "recall": round(recall_a, 4),
            "ic95_recall": [round(ci_a['recall'][0], 4), round(ci_a['recall'][1], 4)],
        },
        "falsos_negativos_experimentales": fn_detail,
        "nota_mcc": (
            "No se reporta MCC/specificidad binaria sobre los 900 genes de iCN900: el CSV de Dembek et "
            "al. (2015) solo contiene esenciales y ambiguos (lista positiva), no el genoma completo. "
            "Tratar a los ausentes como no-esenciales crearia falsos negativos/positivos artificiales."
        ),
    }
    json_path = res_dir / "validacion_tnseq_iCN900.json"
    json_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[out] JSON: {json_path}")

    # Reporte markdown
    md = []
    md.append("# Validacion Tn-seq C. difficile - iCN900")
    md.append("")
    md.append(f"Fecha: {report['timestamp']}")
    md.append("")
    md.append("## Notas metodologicas (datos de entrada)")
    md.append("- `data/dembek_2015_essential_r20291.csv` es una **lista positiva**: 404 filas esenciales y 33 ambiguas de C. difficile R20291 (Dembek et al. 2015). Tras normalizar variantes de locus (1914A/B y 3473A/B -> 1914, 3473) quedan 435 genes unicos (402 esenciales + 33 ambiguos). No contiene el genoma completo (~3.800 genes), por lo que un gen ausente del CSV no se interpreta como no-esencial.")
    md.append("- `data/dembek_2015_ortologos_630.pdf` solo cubre un subconjunto de ortologos (logFC < -2); mapear solo por PDF recupera 5 coincidencias con iCN900. Se complementa con mapeo por nombre enzimatico unico contra iCN900.xml.")
    md.append("")
    md.append("## Parametros (pre-registrados)")
    md.append("- Ambiente: anaerobio")
    md.append("- Medio primario: cdmm_like")
    md.append("- Medio sensibilidad: aminoacidos")
    md.append("- Curacion: amid_irreversible")
    md.append("- Umbral: FRACCION_LETAL_KEIO = 0.05 (gen esencial si mu(KO) < 5% mu(WT))")
    md.append("- Bootstrap: 1.000 replicas, semilla 42, IC 95%")
    md.append("")
    md.append("## Mapeo CDR20291 -> CD630 (iCN900)")
    md.append(f"- Genes experimentales en CSV: {n_exp_genes} (esenciales {n_essential}, ambiguos {n_ambiguous})")
    md.append(f"- Genes iCN900 totales: {len(gene_ids)}")
    md.append(f"- Genes iCN900 mapeados por ortologia PDF: {n_mapa_pdf}")
    md.append(f"- Genes iCN900 mapeados por nombre enzimatico unico: {n_mapa_enzima}")
    md.append(f"- Genes iCN900 con categoria experimental: {n_exp_mapeados}")
    md.append("")
    md.append("### Esenciales experimentales mapeados a iCN900 (metrica primaria)")
    md.append(f"- Total mapeados (N): {N}")
    md.append(f"  - por ortologia PDF (pdf_ortologo): {n_pdf}")
    md.append(f"  - por nombre enzimatico unico (nombre_enzima_unico): {n_enzima}")
    md.append(f"- Genes ambiguos mapeados (reportados aparte, excluidos del recall): {len(ambig_mapeados)}")
    md.append("")
    md.append("## Metrica primaria: Recall / Sensibilidad sobre esenciales mapeados (cdmm_like)")
    md.append(f"- N (esenciales experimentales mapeados a iCN900): {N}")
    md.append(f"- TP (predichos esenciales por iCN900): {TP}")
    md.append(f"- FN (predichos no esenciales): {FN}")
    md.append(f"- Recall = TP/N = {recall:.4f}")
    md.append(f"- IC 95% bootstrap (1.000 replicas): [{ci_p['recall'][0]:.4f}, {ci_p['recall'][1]:.4f}]")
    md.append("")
    md.append("## Sensibilidad (medio aminoacidos)")
    md.append(f"- N: {N}")
    md.append(f"- TP: {TP_a}")
    md.append(f"- FN: {FN_a}")
    md.append(f"- Recall: {recall_a:.4f}")
    md.append(f"- IC 95% bootstrap (1.000 replicas): [{ci_a['recall'][0]:.4f}, {ci_a['recall'][1]:.4f}]")
    md.append("")
    md.append("## Crecimiento WT")
    md.append(f"- cdmm_like: {wt:.6f} h-1")
    md.append(f"- aminoacidos: {wt_a:.6f} h-1")
    md.append("")
    md.append("## Por quÃ© NO se calcula MCC binario sobre los 900 genes")
    md.append("El CSV de Dembek et al. (2015) es una lista positiva de esenciales y ambiguos, no el genoma completo de R20291 (~3.800 genes).")
    md.append("Asumir que los genes ausentes del CSV son 'no esenciales' introduciria falsos negativos y falsos positivos artificiales,")
    md.append("haciendo no interpretable una matriz de confusion binaria / MCC sobre los 900 genes de iCN900. Por ello se reporta unicamente")
    md.append("el recall (sensibilidad) sobre los esenciales experimentales mapeados, que es la metrica valida con los datos disponibles.")
    md.append("")
    md.append("## Falsos negativos experimentales (esenciales mapeados predichos no esenciales, cdmm_like)")
    if fn_detail:
        for d in fn_detail:
            md.append(f"- {d['gen']} (CDR {d['cdr20291']}, mapeo={d['metodo_mapeo']}, categoria={d['categoria']}): {', '.join(d['reacciones'])}")
    else:
        md.append("- Ninguno.")
    md.append("")
    md_path = res_dir / "validacion_tnseq_iCN900.md"
    md_path.write_text("\n".join(md), encoding="utf-8")
    print(f"[out] MD: {md_path}")


if __name__ == "__main__":
    main()
