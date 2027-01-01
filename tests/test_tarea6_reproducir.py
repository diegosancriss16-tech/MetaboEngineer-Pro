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
    contador = tmp_path / "contador.txt"
    fake = bin_dir / "python.cmd"
    fake.write_text(
        "@echo off\r\n"
        "setlocal\r\n"
        "if not exist \"%FAKE_PYTHON_COUNTER%\" echo 0> \"%FAKE_PYTHON_COUNTER%\"\r\n"
        "set /p LLAMADA=<\"%FAKE_PYTHON_COUNTER%\"\r\n"
        "set /a LLAMADA+=1\r\n"
        "> \"%FAKE_PYTHON_COUNTER%\" echo %LLAMADA%\r\n"
        "echo %* >> \"%FAKE_PYTHON_LOG%\"\r\n"
        "if %LLAMADA% LSS 3 exit /b 0\r\n"
        "exit /b 1\r\n",
        encoding="ascii",
    )
    env = os.environ.copy()
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["FAKE_PYTHON_LOG"] = str(log)
    env["FAKE_PYTHON_COUNTER"] = str(contador)

    resultado = subprocess.run(
        [powershell_cmd, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(PS1)],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=20,
    )
    if log.exists():
        llamadas = log.read_text(encoding="utf-8", errors="replace").splitlines()
    else:
        llamadas = []
    return resultado.returncode, llamadas, resultado.stdout + resultado.stderr


def test_reproducir_detiene_si_python_falla(powershell_cmd, tmp_path):
    returncode, llamadas, salida = _ejecutar_con_python_fallido(powershell_cmd, tmp_path)
    assert returncode != 0, salida
    assert len(llamadas) == 3, (
        f"El script no completo los pasos previos o se detuvo antes del objetivo. "
        f"Llamadas a python: {llamadas}"
    )
    assert "generar_manifiesto.py" in llamadas[-1], (
        f"El script no detuvo el paso objetivo (manifesto). Llamadas: {llamadas}"
    )