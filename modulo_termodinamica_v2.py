import re
import warnings
warnings.filterwarnings("ignore")

from equilibrator_api import ComponentContribution, Q_
from rich.console import Console
from rich.table import Table

console = Console()

_SUFIJO_COMPARTIMENTO = re.compile(r"_[a-z]{1,2}$")


def _id_bigg_sin_compartimento(met_id):
    """'atp_c' -> 'atp'. eQuilibrator indexa BiGG sin el sufijo de compartimento."""
    return _SUFIJO_COMPARTIMENTO.sub("", met_id)


def construir_reaccion(modelo, reaccion):
    """Formula de eQuilibrator para una reaccion interna.

    Lanza ValueError si la reaccion es de frontera o tiene un solo lado: una reaccion asi
    no tiene un DG' bien definido y completarla con un sustrato inventado daria un numero falso.
    """
    if reaccion.boundary:
        raise ValueError(f"{reaccion.id} es una reaccion de frontera (intercambio/demanda/sumidero)")

    lado_izquierdo = []
    lado_derecho = []

    for metabolito, coeficiente in reaccion.metabolites.items():
        kegg_annot = metabolito.annotation.get('kegg.compound')
        if isinstance(kegg_annot, list): kegg_id = kegg_annot[0] if kegg_annot else None
        elif isinstance(kegg_annot, str): kegg_id = kegg_annot
        else: kegg_id = None

        if kegg_id and kegg_id.startswith('C'): termino = f"kegg:{kegg_id}"
        else: termino = f"bigg.metabolite:{_id_bigg_sin_compartimento(metabolito.id)}"

        if abs(coeficiente) != 1: 
            termino = f"{abs(coeficiente):g} {termino}"
            
        if coeficiente < 0: lado_izquierdo.append(termino)
        else: lado_derecho.append(termino)

    if not lado_izquierdo or not lado_derecho:
        raise ValueError(f"{reaccion.id} tiene un solo lado; no se puede calcular DG'")
    return f"{' + '.join(lado_izquierdo)} = {' + '.join(lado_derecho)}"


def es_multicompartimento(reaccion):
    """True si la reaccion involucra metabolitos de mas de un compartimento (transporte, bombeo de H+...)."""
    return len(reaccion.compartments) > 1


def clasificar_viabilidad(dg, flujo=None, multicompartimento=False):
    """(texto, color) de la columna 'Viable'.

    Reacciones entre compartimentos: DG' sin potencial de membrana ni gradientes, no interpretable (N/A) en vez
    de un 'NO' falso (p. ej. transportes con DG' = 0.0 o la ATP sintasa).
    """
    if multicompartimento:
        return "N/A (multicompartimento)", "dim"
    if flujo is None:
        favorable = dg < 0
    elif abs(flujo) < 1e-6:
        return "N/A (Flujo 0)", "dim"
    elif flujo > 0:
        favorable = dg < 0
    else:                       # flujo < 0: la reaccion corre en sentido inverso
        favorable = dg > 0
    return ("SI", "green") if favorable else ("NO", "red")


NOTA_TERMODINAMICA = ("DG' a pH 7.0, I = 0.1 M, 1 mM (physiological_dg_prime). 'NO' es una alerta de cribado: no incluye "
                      "rangos de concentracion. Reacciones entre compartimentos: sin potencial de membrana, DG' no interpretable.")


UMBRAL_DESFAVORABLE_KJ = 30.0   # heuristica de cribado: DG' > 30 kJ/mol en el sentido de flujo es muy dificil de compensar con concentraciones


def crear_cc():
    """ComponentContribution con las condiciones fisiologicas que usa todo el modulo (pH 7.0, pMg 3.0, I = 0.1 M)."""
    cc = ComponentContribution()
    cc.p_h, cc.p_mg, cc.ionic_strength = Q_(7.0), Q_(3.0), Q_("0.1 M")
    return cc


def dg_prima_reaccion(modelo, reaccion_id, cc=None):
    """(DG' en kJ/mol de la reaccion tal como esta escrita, None) o (None, motivo) si no se puede calcular."""
    try:
        cc = cc or crear_cc()
        reaccion = modelo.reactions.get_by_id(reaccion_id)
        eq = cc.parse_reaction_formula(construir_reaccion(modelo, reaccion))
        return float(cc.physiological_dg_prime(eq).value.magnitude), None
    except Exception as e:                                       # noqa: BLE001
        return None, f"{type(e).__name__}: {str(e).splitlines()[0][:60] if str(e) else ''}"


def clasificar_direccion(dg, flujo, multicompartimento=False):
    """Veredicto del sentido en que corre una reaccion: favorable / marginal / desfavorable / no_interpretable / sin_dato.

    `dg` es el DG' de la reaccion tal como esta escrita; si el flujo es negativo corre al reves y el DG' relevante es -dg.
    """
    if multicompartimento:
        return "no_interpretable"
    if dg is None:
        return "sin_dato"
    dg_sentido = dg if flujo >= 0 else -dg
    if dg_sentido < 0:
        return "favorable"
    return "marginal" if dg_sentido <= UMBRAL_DESFAVORABLE_KJ else "desfavorable"


def analizar_termodinamica_universal(modelo, reacciones_ids, fluxes=None):
    """Analiza el DG' de las reacciones. Si se pasa `fluxes` (diccionario de flujos),
    tiene en cuenta el sentido de la reaccion para decidir si es viable."""
    console.print("\n[cyan]INFO[/cyan] Termodinamica Universal\n")
    cc = ComponentContribution()
    cc.p_h, cc.p_mg, cc.ionic_strength = Q_(7.0), Q_(3.0), Q_("0.1 M")

    tabla = Table(title="Termodinamica Automatica")
    tabla.add_column("Reaccion", style="cyan"); tabla.add_column("Formula", style="dim"); tabla.add_column("DG' (kJ/mol)", style="magenta"); tabla.add_column("Viable", style="green")

    for r_id in reacciones_ids:
        if r_id not in modelo.reactions: continue
        
        if r_id.startswith("EX_"):
            tabla.add_row(r_id, "Intercambio", "N/A", "N/A")
            continue
            
        reaccion = modelo.reactions.get_by_id(r_id)
        if r_id.startswith("CAFT") or r_id.startswith("XAN"):
            tabla.add_row(r_id, "Metabolito Sintetico", "N/A", "N/A")
            continue

        formula = ""
        try:
            formula = construir_reaccion(modelo, reaccion)
            eq = cc.parse_reaction_formula(formula)
            dg = cc.physiological_dg_prime(eq).value.magnitude
            
            flujo = fluxes[r_id] if (fluxes is not None and r_id in fluxes) else None
            viable, color = clasificar_viabilidad(dg, flujo, es_multicompartimento(reaccion))

            formula_mostrar = formula[:40] + "..." if len(formula) > 40 else formula
            tabla.add_row(r_id, formula_mostrar, f"[{color}]{round(dg, 2)}[/{color}]", viable)
        except Exception as e:
            error_msg = str(e).split('\n')[0][:30]
            tabla.add_row(r_id, formula[:20], "Error API", error_msg)
    console.print(tabla)
    console.print(f"[dim]{NOTA_TERMODINAMICA}[/dim]")
