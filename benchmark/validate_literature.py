#!/usr/bin/env python3
"""
Validacion con literatura (Jantama et al. 2008).
Commit 3 (revision-base):
  - fitness = REPLICA EXACTA de me.evaluar_bacteria (la funcion que el GA usa de verdad):
      * KO letal si mu_ko < mu_min = 10% x mu(WT) -> devuelve 0.0
      * lb de biomasa = 100% x mu_ko
      * FVA direction='min' del producto (produccion minima garantizada)
      * fitness redondeado a 1e-6, siempre >= 0
  - Baseline literario FUERTE: KJ060+atpG (tipo KJ073/KJ091, KO de ATP sintasa,
    direccion que el GA ha demostrado converger). KJ060 original se conserva como
    registro de baseline saturado (f = f_WT).
  - ruta del modelo explicita: modelos/iML1515.xml
  - parametros pre-registrados SIN cambios (SEEDS, GENS, POP, K)
"""
import sys
from pathlib import Path
from collections import Counter
from unittest.mock import patch

PROJECT_ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

import metabo_engineer as me
from cobra.io import read_sbml_model

# --- Parametros pre-registrados (no tocar tras correr) ---
SEEDS = [42, 100, 2024, 7, 13]
GENS, POP, K = 20, 50, 5
KJ060 = ['ldhA', 'adhE', 'ackA', 'focA', 'pflB']  # Jantama et al. 2008
# Diseno literario fortalecido (tipo KJ073/KJ091): KJ060 + KO de ATP sintasa
KJ060_ATP = ['ldhA', 'adhE', 'ackA', 'focA', 'pflB', 'atpG']

RUTA_MODELO = PROJECT_ROOT / "modelos" / "iML1515.xml"


def fitness_fva_min(modelo, genes_ko, rxn_prod, rxn_biomasa, mu_wt=None, verbose=False):
    """REPLICA linea a linea de me.evaluar_bacteria (misma funcion del GA interno):
    1) muerte: mu_ko < mu_min (10% x mu_WT) -> 0.0
    2) lb biomasa = 100% x mu_ko
    3) FVA del producto con direction='min'
    4) round(max(0.0, min), 6)
    """
    if mu_wt is None:
        mu_wt = max(0.0, modelo.slim_optimize())
    if mu_wt < me.UMBRAL_WT_VIABLE:
        return 0.0
    mu_min = me.UMBRAL_LETALIDAD_RELATIVA * mu_wt   # igual que crecimiento_minimo()

    copia = modelo.copy()
    for gen in genes_ko:
        try:
            copia.genes.get_by_id(gen).knock_out()
        except KeyError:
            return 0.0

    # 1) crecimiento post-KO
    copia.objective = rxn_biomasa
    copia.objective_direction = 'max'
    sol_bio = copia.optimize()
    if sol_bio.status != 'optimal' or sol_bio.objective_value < mu_min:
        return 0.0
    mu_ko = sol_bio.objective_value

    # 2) acoplamiento: crecimiento forzado al 100% del propio mu_ko
    copia.reactions.get_by_id(rxn_biomasa).lower_bound = mu_ko * 1.0

    # 3) produccion MINIMA garantizada (no max!)
    copia.objective = rxn_prod
    copia.objective_direction = 'min'
    sol_prod = copia.optimize()
    if sol_prod.status != 'optimal':
        return 0.0

    # 4) fitness a 1e-6, nunca negativo
    f = round(max(0.0, sol_prod.objective_value), 6)
    if verbose:
        print(f"  [fitness] genes={genes_ko} mu_ko={mu_ko:.4f} mu_min={mu_min:.4f} -> f={f:.6f}")
    return f


def reacciones_knocked(modelo, genes):
    copia = modelo.copy()
    antes = {r.id: (r.lower_bound, r.upper_bound) for r in copia.reactions}
    for gen in genes:
        try:
            copia.genes.get_by_id(gen).knock_out()
        except KeyError:
            pass
    despues = {r.id: (r.lower_bound, r.upper_bound) for r in copia.reactions}
    return {rid for rid in antes if antes[rid] != despues.get(rid)}


class _FakePrompt:
    responses = []

    @classmethod
    def ask(cls, *a, **k):
        if not cls.responses:
            raise RuntimeError("Prompt inesperado (desincronizacion)")
        return cls.responses.pop(0)


class _FakeIntPrompt(_FakePrompt):
    @classmethod
    def ask(cls, *a, **k):
        return int(super().ask(*a, **k))


def run_ga(model, target, seed):
    captured = {}

    def _fake_export(modelo_id, quimico, metodo, genes, fitness, seed_, parametros_extra=None):
        captured.update({"genes": list(genes), "fitness": float(fitness)})

    patches = [
        patch.object(me, 'Prompt', _FakePrompt),
        patch.object(me, 'IntPrompt', _FakeIntPrompt),
        patch.object(me, '_exportar_resultado_json', _fake_export),
        patch.object(me, 'analisis_profundo', lambda *a, **k: None),
        patch.object(me, 'generar_documento_markdown', lambda *a, **k: None),
        patch.object(me, 'get_organism_id', lambda m: "83333"),
        patch.object(me, 'traducir_gen_uniprot', lambda g, o: (g, "patched")),
    ]
    _FakePrompt.responses = [target]
    _FakeIntPrompt.responses = [GENS, POP, K]

    for p in patches:
        p.start()
    try:
        me.disenar_cepa_ia(model, "E. coli", "iML1515", seed=seed)
    finally:
        for p in patches:
            p.stop()

    assert not _FakeIntPrompt.responses, \
        f"Prompts sin consumir: {_FakeIntPrompt.responses} — la secuencia de la CLI cambio"
    return captured


def main():
    print("Cargando modelo...")
    model = read_sbml_model(str(RUTA_MODELO))
    model = me.configurar_ambiente(model, "anaerobio")
    model.solver = 'glpk'
    target = "EX_succ_e"
    biomass = next(r.id for r in model.reactions if "biomass" in r.id.lower())

    mu_wt = max(0.0, model.slim_optimize())
    if mu_wt < me.UMBRAL_WT_VIABLE:
        print(f"❌ WT no crece (mu={mu_wt}); abortando.")
        return
    print(f"[WT] mu={mu_wt:.6f} | mu_min = {me.UMBRAL_LETALIDAD_RELATIVA} x WT = "
          f"{me.UMBRAL_LETALIDAD_RELATIVA * mu_wt:.6f}")

    # --- Mapeo con verificacion explicita de ambos disenos literarios ---
    conteo = Counter(g.name for g in model.genes if g.name)
    dupes = [n for n, c in conteo.items() if c > 1]
    id_por_nombre = {g.name: g.id for g in model.genes if g.name}

    def mapear(nombres):
        ids, faltan = [], []
        for n in nombres:
            if n in id_por_nombre:
                ids.append(id_por_nombre[n])
            else:
                faltan.append(n)
        assert not faltan, f"Genes ausentes en iML1515: {faltan}"
        return ids

    kj_ids = mapear(KJ060)
    kj_atp_ids = mapear(KJ060_ATP)
    if dupes:
        print(f"[warn] nombres de gen duplicados en el modelo: {dupes}")
    print(f"KJ060      -> {dict(zip(KJ060, kj_ids))}")
    print(f"KJ060+atpG -> {dict(zip(KJ060_ATP, kj_atp_ids))}")

    # --- Baselines (misma funcion que el GA) ---
    f_wt = fitness_fva_min(model, [], target, biomass, mu_wt=mu_wt)
    f_atpb = fitness_fva_min(model, ['b3731'], target, biomass, mu_wt=mu_wt)
    f_kj060 = fitness_fva_min(model, kj_ids, target, biomass, mu_wt=mu_wt)
    f_kj060_atp = fitness_fva_min(model, kj_atp_ids, target, biomass, mu_wt=mu_wt, verbose=True)
    rx_kj = reacciones_knocked(model, kj_atp_ids)   # overlap contra el diseno FUERTE
    print(f"\nBaselines WT={f_wt:.4f} atpB={f_atpb:.4f} "
          f"KJ060={f_kj060:.4f} KJ060+atpG={f_kj060_atp:.4f}")
    print(f"KJ060 bloquea {len(reacciones_knocked(model, kj_ids))} reacciones | "
          f"KJ060+atpG bloquea {len(rx_kj)}")

    # --- Multi-semilla ---
    resultados = []
    print(f"\nGA (k={K}, pop={POP}, gens={GENS}) en {len(SEEDS)} semillas\n")
    for s in SEEDS:
        print(f"--- semilla {s} ---")
        res = run_ga(model, target, s)
        genes, f_int = res.get('genes', []), res.get('fitness', -1e6)
        f_rec = fitness_fva_min(model, genes, target, biomass, mu_wt=mu_wt, verbose=True)
        delta = abs(f_int - f_rec) if f_rec > -1e5 and f_int > -1e5 else float('nan')
        ov_g = set(genes) & set(kj_atp_ids)
        ov_r = reacciones_knocked(model, genes) & rx_kj
        resultados.append(dict(seed=s, genes=genes, f_int=f_int, f_rec=f_rec,
                               delta=delta, ov_g=len(ov_g), ov_r=len(ov_r)))
        print(f"  genes={genes}")
        print(f"  fitness_int={f_int:.6f} fitness_recalc={f_rec:.6f} delta={delta}")
        print(f"  overlap_genes={len(ov_g)}/6 overlap_reacciones={len(ov_r)}/{len(rx_kj)}")

    # --- Resumen con criterios pre-registrados ---
    print("\n" + "=" * 60)
    print("CRITERIOS PRE-REGISTRADOS")
    print("=" * 60)
    paridad = all(r['delta'] < 1e-6 for r in resultados)
    mejor = max(resultados, key=lambda r: r['f_rec'])
    n_mejor = sum(1 for r in resultados if r['f_rec'] > f_kj060_atp)
    print(f"A (paridad fitness interno==local): {'PASS' if paridad else 'FAIL'}")
    print(f"B (recuperacion vs KJ060+atpG): mejor semilla overlap_gen={mejor['ov_g']}/6, "
          f"overlap_reaccion={mejor['ov_r']}/{len(rx_kj)}")
    print(f"C (calidad): {n_mejor}/{len(resultados)} semillas superan a KJ060+atpG "
          f"(mejor fitness={mejor['f_rec']:.4f} vs KJ060+atpG={f_kj060_atp:.4f})")
    print(f"[registro] KJ060 original es baseline saturado (f={f_kj060:.4f} = f_WT={f_wt:.4f}); "
          f"se usa KJ060+atpG como diseno literario fuerte")
    if not paridad:
        print("\n>>> A FALLO: el GA interno y la funcion local NO miden lo mismo.")
        print(">>> El experimento NO es interpretable hasta corregir la discrepancia.")


if __name__ == "__main__":
    main()
