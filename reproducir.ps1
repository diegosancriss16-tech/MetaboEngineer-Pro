# reproducir.ps1
# Regenera los resultados oficiales de MetaboEngineer Pro y actualiza
# resultados/MANIFIESTO.md (hashes SHA256 y tamaños de resultados/ y modelos/*.xml).
#
# Uso: .\reproducir.ps1   (desde la raiz del proyecto)
$ErrorActionPreference = "Stop"

Write-Host "== MetaboEngineer Pro: reproduccion de resultados oficiales ==" -ForegroundColor Cyan

Write-Host "[1/3] Auditoria oficial: textbook -> EX_succ_e (aerobio)" -ForegroundColor Yellow
python auditoria.py -m textbook -q EX_succ_e --ambiente aerobio --semillas 10 --generaciones 10 --poblacion 20 --mutaciones 4 --sin-escaneo
if ($LASTEXITCODE -ne 0) {
    Write-Host "ERROR: el paso [1/3] fallo con codigo $LASTEXITCODE." -ForegroundColor Red
    exit $LASTEXITCODE
}

Write-Host "[2/3] Auditoria oficial: iCN900 -> EX_ac_e (anaerobio, medio MDM por defecto)" -ForegroundColor Yellow
python auditoria.py -m modelos/iCN900.xml -q EX_ac_e --ambiente anaerobio --semillas 10 --generaciones 10 --poblacion 20 --mutaciones 4 --sin-escaneo
if ($LASTEXITCODE -ne 0) {
    Write-Host "ERROR: el paso [2/3] fallo con codigo $LASTEXITCODE." -ForegroundColor Red
    exit $LASTEXITCODE
}

Write-Host "[3/3] Actualizar manifiesto de reproducibilidad (resultados/MANIFIESTO.md)" -ForegroundColor Yellow
python generar_manifiesto.py
if ($LASTEXITCODE -ne 0) {
    Write-Host "ERROR: el paso [3/3] fallo con codigo $LASTEXITCODE." -ForegroundColor Red
    exit $LASTEXITCODE
}

Write-Host "Listo: resultados regenerados y resultados/MANIFIESTO.md actualizado." -ForegroundColor Green
