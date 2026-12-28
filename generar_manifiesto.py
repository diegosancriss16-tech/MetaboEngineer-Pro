#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Genera resultados/MANIFIESTO.md con hash SHA256 y tamano de todos los archivos
actuales en resultados/ (y de modelos/*.xml si estan presentes).

Sirve como ancla de reproducibilidad: cualquier cambio en un archivo de resultados
o modelo se detecta comparando contra este manifiesto.
"""
import hashlib
import os
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTADOS = ROOT / "resultados"
MODELOS = ROOT / "modelos"
MANIFIESTO_NOMBRE = "MANIFIESTO.md"


def _sha256_archivo(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def _coleccionar_archivos():
    archivos = []
    if RESULTADOS.exists():
        for p in sorted(RESULTADOS.rglob("*")):
            if p.is_file() and p.name != MANIFIESTO_NOMBRE:
                archivos.append(p)
    if MODELOS.exists():
        for p in sorted(MODELOS.glob("*.xml")):
            archivos.append(p)
    return archivos


def main():
    lineas = [
        "# Manifiesto de reproducibilidad",
        "",
        f"Generado: {datetime.now():%Y-%m-%d %H:%M:%S}",
        "",
        "## Archivos rastreados",
        "",
        "| Ruta | SHA256 | Tamano (bytes) |",
        "|---|---|---|",
    ]
    archivos = _coleccionar_archivos()
    for p in archivos:
        rel = os.path.relpath(p, ROOT).replace(os.sep, "/")
        lineas.append(f"| {rel} | {_sha256_archivo(p)} | {p.stat().st_size} |")
    lineas += ["", f"Total: {len(archivos)} archivos rastreados.", ""]

    salida = RESULTADOS / MANIFIESTO_NOMBRE
    salida.parent.mkdir(parents=True, exist_ok=True)
    salida.write_text("\n".join(lineas), encoding="utf-8")
    print(f"[OK] Manifiesto escrito en {salida} ({len(archivos)} archivos rastreados)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
