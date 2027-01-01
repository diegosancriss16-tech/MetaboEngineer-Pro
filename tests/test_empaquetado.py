import subprocess, sys, tempfile, os
from pathlib import Path

def test_empaquetado_wheel_import():
    repo = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        subprocess.run([sys.executable, "-m", "pip", "wheel", "--no-deps", "-w", str(td), str(repo)], check=True)
        wheels = list(td.glob("*.whl"))
        assert wheels, "no wheel built"
        target = td / "install"
        target.mkdir()
        subprocess.run([sys.executable, "-m", "pip", "install", "--no-deps", "--target", str(target), str(wheels[0])], check=True)
        code = "import metabo_engineer, cli_unificado; print('OK')"
        env = os.environ.copy()
        env["PYTHONPATH"] = str(target)
        r = subprocess.run([sys.executable, "-c", code], cwd=str(td), env=env, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert "OK" in r.stdout
