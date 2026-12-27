"""Los modulos opcionales (mapa, termodinamica, reporte) se cargan en bloques independientes:
si falta uno, los demas siguen disponibles y se emite un aviso WARN visible."""
import importlib
import sys
import types


def test_equilibrator_api_faltante_mapa_sigue_disponible_y_se_avisa(monkeypatch, capsys):
    # pyvis tambien falta en este entorno; lo finjimos para aislar la falta de equilibrator-api
    red = types.ModuleType("pyvis.network")
    red.Network = object
    pyvis = types.ModuleType("pyvis")
    pyvis.network = red
    monkeypatch.setitem(sys.modules, "pyvis", pyvis)
    monkeypatch.setitem(sys.modules, "pyvis.network", red)
    monkeypatch.setitem(sys.modules, "equilibrator_api", None)  # import se detiene: None in sys.modules

    original = sys.modules.get("metabo_engineer")
    try:
        for mod in ("metabo_engineer", "modulo_termodinamica_v2"):
            if mod in sys.modules:
                del sys.modules[mod]
        importlib.import_module("metabo_engineer")
        import metabo_engineer as recargado

        assert recargado.MAPA_DISPONIBLE is True
        assert recargado.TERMODINAMICA_DISPONIBLE is False

        salida = (capsys.readouterr().out + capsys.readouterr().err).lower()
        assert "warn" in salida
        assert "equilibrator-api" in salida or "termodinamica" in salida
    finally:
        if original is not None:
            sys.modules["metabo_engineer"] = original
        else:
            sys.modules.pop("metabo_engineer", None)
