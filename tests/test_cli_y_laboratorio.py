import pytest
from pathlib import Path
from cobra.io import read_sbml_model

import cli_unificado
import generar_manifiesto
import metabo_engineer as me


def test_cli_help_y_subcomandos():
    parser = cli_unificado.build_parser()
    with pytest.raises(SystemExit) as exc:
        parser.parse_args(["--help"])
    assert exc.value.code == 0
    for sub in ("design", "audit", "compare"):
        extra = ["--medios", "todos"] if sub == "compare" else []
        args = parser.parse_args([sub, "-m", "textbook", "-q", "EX_succ_e"] + extra)
        assert args.comando == sub
        assert callable(args.func)


def test_exportar_cepa_sbml_bloquea_reacciones(modelo_textbook, tmp_path):
    gen = list(modelo_textbook.reactions[0].genes)[0].id
    ruta = me.exportar_cepa_sbml(modelo_textbook, [gen], tmp_path / "cepa.xml")
    assert Path(ruta).exists()
    m2 = read_sbml_model(ruta)
    assert gen in m2.notes.get('genes_knockout', [])


def test_generar_manifiesto_crea_hashes(tmp_path, monkeypatch):
    res = tmp_path / "resultados"
    res.mkdir()
    (res / "a.txt").write_text("hola", encoding="utf-8")
    monkeypatch.setattr(generar_manifiesto, "ROOT", tmp_path)
    monkeypatch.setattr(generar_manifiesto, "RESULTADOS", res)
    generar_manifiesto.main()
    man = res / "MANIFIESTO.md"
    assert man.exists()
    texto = man.read_text(encoding="utf-8")
    assert "SHA256" in texto or "sha256" in texto.lower()
    assert "a.txt" in texto


