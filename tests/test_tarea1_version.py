"""La version unificada es 0.3.1 y el esquema de cache pasa a 3."""
from pathlib import Path

import metabo_engineer as me

ROOT = Path(__file__).resolve().parents[1]


def test_version_y_esquema_de_cache():
    assert me.__version__ == "0.3.1"
    assert me.CACHE_SCHEMA == 3


def test_docstring_cabecera_y_dockerfile_usan_0_3_1():
    codigo = (ROOT / "metabo_engineer.py").read_text(encoding="utf-8")
    dockerfile = (ROOT / "Dockerfile").read_text(encoding="utf-8")

    assert "MetaboEngineer Pro v0.3.1" in codigo
    assert "0.3.0" not in codigo
    assert 'LABEL version="0.3.1"' in dockerfile
    assert "0.3.0" not in dockerfile


def test_readme_no_menciona_la_version_anterior():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "v0.3.1" in readme
    assert "0.3.0" not in readme