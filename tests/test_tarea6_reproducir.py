import os
import stat
import subprocess
from pathlib import Path

import pytest


def test_reproducir_detiene_si_python_falla(tmp_path):
    script_orig = Path(__file__).resolve().parent.parent / "reproducir.ps1"
    script_tmp = tmp_path / "reproducir.ps1"
    script_tmp.write_text(script_orig.read_text(encoding="utf-8"), encoding="utf-8")

    # Mock para Windows (python.cmd)
    fake_cmd = tmp_path / "python.cmd"
    fake_cmd.write_text(
        "@echo off\r\n"
        "echo %* | findstr /C:\"auditoria.py\" >nul\r\n"
        "if %errorlevel%==0 exit /b 1\r\n"
        "exit /b 0\r\n",
        encoding="utf-8",
    )

    # Mock para Linux/macOS (python ejecutable con chmod +x)
    fake_sh = tmp_path / "python"
    fake_sh.write_text(
        "#!/usr/bin/env sh\n"
        "case \"$*\" in\n"
        "  *auditoria.py*) exit 1 ;;\n"
        "  *) exit 0 ;;\n"
        "esac\n",
        encoding="utf-8",
    )
    fake_sh.chmod(fake_sh.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    env = os.environ.copy()
    env["PATH"] = f"{tmp_path}{os.pathsep}{env.get('PATH', '')}"

    pwsh = "pwsh" if os.name != "nt" else "powershell"
    try:
        res = subprocess.run(
            [pwsh, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(script_tmp)],
            cwd=str(tmp_path),
            env=env,
            capture_output=True,
            text=True,
            timeout=20,
        )
    except FileNotFoundError:
        pytest.skip("PowerShell (pwsh) no disponible en este entorno")

    assert res.returncode != 0
