"""Las dependencias de testing viven en el extra dev y no hay extra web."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _lineas_requerimientos():
    return (ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines()


def test_requirements_no_tiene_testing_ni_extra_web():
    lineas = [linea.strip() for linea in _lineas_requerimientos()]
    codigo = [linea for linea in lineas if linea and not linea.startswith("#")]
    assert not any(linea.lower().startswith("pytest") for linea in codigo)
    assert not any("pytest-cov" in linea.lower() for linea in codigo)
    assert not any("interfaz web" in linea.lower() for linea in lineas)
    assert not any("streamlit" in linea.lower() for linea in lineas)


def test_extra_dev_tiene_testing_y_no_existe_extra_web():
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert "pytest>=7.4.0" in pyproject
    assert "pytest-cov>=4.1.0" in pyproject
    assert "web       =" not in pyproject
    assert "streamlit" not in pyproject.lower()


def test_no_hay_codigo_streamlit():
    token = "stream" + "lit"
    for python in ROOT.rglob("*.py"):
        if "site-packages" in str(python) or "\\.venv" in str(python):
            continue
        if python.name == "test_tarea4_dependencias.py":
            continue
        if token in python.read_text(encoding="utf-8", errors="ignore").lower():
            raise AssertionError(f"Hay codigo Streamlit en {python}")