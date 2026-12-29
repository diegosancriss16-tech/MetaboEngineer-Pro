# Validacion Tn-seq C. difficile - iCN900

Fecha: 20261229_132559

## Notas metodologicas (datos de entrada)
- `data/dembek_2015_essential_r20291.csv` es una **lista positiva**: 404 filas esenciales y 33 ambiguas de C. difficile R20291 (Dembek et al. 2015). Tras normalizar variantes de locus (1914A/B y 3473A/B -> 1914, 3473) quedan 435 genes unicos (402 esenciales + 33 ambiguos). No contiene el genoma completo (~3.800 genes), por lo que un gen ausente del CSV no se interpreta como no-esencial.
- `data/dembek_2015_ortologos_630.pdf` solo cubre un subconjunto de ortologos (logFC < -2); mapear solo por PDF recupera 5 coincidencias con iCN900. Se complementa con mapeo por nombre enzimatico unico contra iCN900.xml.

## Parametros (pre-registrados)
- Ambiente: anaerobio
- Medio primario: cdmm_like
- Medio sensibilidad: aminoacidos
- Curacion: amid_irreversible
- Umbral: FRACCION_LETAL_KEIO = 0.05 (gen esencial si mu(KO) < 5% mu(WT))
- Bootstrap: 1.000 replicas, semilla 42, IC 95%

## Mapeo CDR20291 -> CD630 (iCN900)
- Genes experimentales en CSV: 435 (esenciales 402, ambiguos 33)
- Genes iCN900 totales: 900
- Genes iCN900 mapeados por ortologia PDF: 5
- Genes iCN900 mapeados por nombre enzimatico unico: 21
- Genes iCN900 con categoria experimental: 26

### Esenciales experimentales mapeados a iCN900 (metrica primaria)
- Total mapeados (N): 23
  - por ortologia PDF (pdf_ortologo): 3
  - por nombre enzimatico unico (nombre_enzima_unico): 20
- Genes ambiguos mapeados (reportados aparte, excluidos del recall): 3

## Metrica primaria: Recall / Sensibilidad sobre esenciales mapeados (cdmm_like)
- N (esenciales experimentales mapeados a iCN900): 23
- TP (predichos esenciales por iCN900): 5
- FN (predichos no esenciales): 18
- Recall = TP/N = 0.2174
- IC 95% bootstrap (1.000 replicas): [0.0435, 0.3913]

## Sensibilidad (medio aminoacidos)
- N: 23
- TP: 7
- FN: 16
- Recall: 0.3043
- IC 95% bootstrap (1.000 replicas): [0.1304, 0.4783]

## Crecimiento WT
- cdmm_like: 0.186413 h-1
- aminoacidos: 0.112067 h-1

## Por quÃ© NO se calcula MCC binario sobre los 900 genes
El CSV de Dembek et al. (2015) es una lista positiva de esenciales y ambiguos, no el genoma completo de R20291 (~3.800 genes).
Asumir que los genes ausentes del CSV son 'no esenciales' introduciria falsos negativos y falsos positivos artificiales,
haciendo no interpretable una matriz de confusion binaria / MCC sobre los 900 genes de iCN900. Por ello se reporta unicamente
el recall (sensibilidad) sobre los esenciales experimentales mapeados, que es la metrica valida con los datos disponibles.

## Falsos negativos experimentales (esenciales mapeados predichos no esenciales, cdmm_like)
- CD630_00140 (CDR CDR20291_0003, mapeo=pdf_ortologo, categoria=limitacion_modelo_trnA_o_biomasa): SERTRS, SERTRS2
- CD630_00150 (CDR CDR20291_0004, mapeo=pdf_ortologo, categoria=efecto_medio_o_mapeo): ADA, CSND, DADA
- CD630_00520 (CDR CDR20291_0041, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): CYSTRS
- CD630_00910 (CDR CDR20291_0088, mapeo=nombre_enzima_unico, categoria=redundancia_isoenzimas_o_ruta_alternativa): ADK1, DADK
- CD630_05560 (CDR CDR20291_0481, mapeo=pdf_ortologo, categoria=efecto_medio_o_mapeo): XYLI2
- CD630_05740 (CDR CDR20291_0498, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): THRTRS
- CD630_07180 (CDR CDR20291_0645, mapeo=nombre_enzima_unico, categoria=efecto_medio_o_mapeo): FTHFLi
- CD630_14500 (CDR CDR20291_1299, mapeo=nombre_enzima_unico, categoria=redundancia_isoenzimas_o_ruta_alternativa): DHPS2, DHPS2_2
- CD630_15210 (CDR CDR20291_1370, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): TYRTRS
- CD630_22450 (CDR CDR20291_2144, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): ASNTRS
- CD630_25210 (CDR CDR20291_2410, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): LEUTRS
- CD630_25840 (CDR CDR20291_2470, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): FMETTRS
- CD630_26100 (CDR CDR20291_2493, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): TRPTRS
- CD630_31700 (CDR CDR20291_3026, mapeo=nombre_enzima_unico, categoria=redundancia_isoenzimas_o_ruta_alternativa): ENO
- CD630_31730 (CDR CDR20291_3029, mapeo=nombre_enzima_unico, categoria=redundancia_isoenzimas_o_ruta_alternativa): PGK
- CD630_32560 (CDR CDR20291_3114, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): VALTRS
- CD630_32850 (CDR CDR20291_3146, mapeo=nombre_enzima_unico, categoria=redundancia_isoenzimas_o_ruta_alternativa): PGI, PGI1c
- CD630_35400 (CDR CDR20291_3375, mapeo=nombre_enzima_unico, categoria=limitacion_modelo_trnA_o_biomasa): METTRS
