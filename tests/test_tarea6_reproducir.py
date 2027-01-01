"""reproducir.ps1 se detiene cuando cualquier llamada a python falla."""
import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PS1 = ROOT / "reproducir.ps1"


@pytest.fixture
def powershell_cmd():
    powershell = shutil.which("powershell") or shutil.which("pwsh")
    if powershell is None:
        pytest.skip("PowerShell no esta disponible")
    return powershell


def _ejecutar_con_python_fallido(powershell_cmd, tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log = tmp_path / "llamadas.log"
    fake = bin_dir / "python.cmd"
    fake.write_text(
        "@echo off\r\n"
        "echo %* >> \"%FAKE_PYTHON_LOG%\"\r\n"
        "exit /b 1\r\n",
        encoding="ascii",
    )
    env = os.environ.copy()
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["FAKE_PYTHON_LOG"] = str(log)

    resultado = subprocess.run(
        [powershell_cmd, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(PS1)],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    if log.exists():
        llamadas = log.read_text(encoding="utf-8", errors="replace").splitlines()
    else:
        llamadas = []
    return resultado.returncode, llamadas, resultado.stdout + resultado.stderr


def test_reproducir_detiene_si_python_falla(powershell_cmd, tmp_path):
    returncode, llamadas, salida = _ejecutar_con_python_fallido(powershell_cmd, tmp_path)
    assert returncode != 0, salida
    assert len(llamadas) == 1, (
        f"El script continuo tras un fallo. Llamadas a python: {llamadas}"
    )