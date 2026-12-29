import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent / "benchmark"))
import validar_tnseq_cdifficile as v


def test_mcc_perfect():
    # all correct
    assert v.mcc(5, 0, 0, 5) == 1.0


def test_mcc_worst():
    # all wrong
    assert v.mcc(0, 5, 5, 0) == -1.0


def test_mcc_balanced_zero():
    # random-ish -> mcc ~0
    assert abs(v.mcc(2, 2, 2, 2)) < 1e-9


def test_calcular_metricas():
    exp = [1, 1, 0, 0]
    pred = [1, 0, 1, 0]
    m = v.calcular_metricas(exp, pred)
    assert m["tp"] == 1 and m["fn"] == 1 and m["fp"] == 1 and m["tn"] == 1
    assert abs(m["precision"] - 0.5) < 1e-9
    assert abs(m["recall"] - 0.5) < 1e-9
    assert abs(m["f1"] - 0.5) < 1e-9
    assert abs(m["accuracy"] - 0.5) < 1e-9


def test_bootstrap_ci_bounds():
    pares = [(1, 1)] * 5 + [(0, 0)] * 5 + [(1, 0)] * 2 + [(0, 1)] * 2
    ci = v.bootstrap_ci(pares, n_boot=200, seed=1)
    for k in ("precision", "recall", "f1", "accuracy", "mcc"):
        lo, hi = ci[k]
        assert lo <= hi
        assert 0.0 <= lo or lo >= -1.0
        assert hi <= 1.0 or hi >= -1.0


def test_limpiar_id_cd630():
    assert v.limpiar_id_cd630("CD630 00390") == "CD630_00390"
    assert v.limpiar_id_cd630("CD630_00390") == "CD630_00390"
    assert v.limpiar_id_cd630("  CD630 12345  ") == "CD630_12345"
    assert v.limpiar_id_cd630("CD630_00140 extra") == "CD630_00140"


def test_norm_nombre():
    assert v._norm_nombre("seryl--tRNA synthetase") == "seryl trna synthetase"
    assert v._norm_nombre("Thymidylate synthase") == "thymidylate synthase"
    assert v._norm_nombre("  DNA--directed RNA polymerase beta chain  ") == "dna directed rna polymerase beta chain"
    assert v._norm_nombre("") == ""
    assert v._norm_nombre("nicotinate--nucleotide adenylyltransferase") == "nicotinate nucleotide adenylyltransferase"


def test_clasificar_falso_negativo():
    assert v.clasificar_falso_negativo("CD630_00001", ["SERTRS"]) == "limitacion_modelo_trnA_o_biomasa"
    assert v.clasificar_falso_negativo("CD630_00002", ["ENO"]) == "redundancia_isoenzimas_o_ruta_alternativa"
    assert v.clasificar_falso_negativo("CD630_00003", ["ADA"]) == "efecto_medio_o_mapeo"
    unicos = {
        "thymidylate synthase": {"CD630_00140"},
        "enolase": {"CD630_31700"},
    }
    # match unico
    assert v.mapear_por_nombre_enzima("thymidylate synthase", unicos) == "CD630_00140"
    # case / guion dobles insensibles
    assert v.mapear_por_nombre_enzima("THYMIDYLATE SYNTHASE", unicos) == "CD630_00140"
    # sin match -> None
    assert v.mapear_por_nombre_enzima("hypothetical protein", unicos) is None
    assert v.mapear_por_nombre_enzima("", unicos) is None
