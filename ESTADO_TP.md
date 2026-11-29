# Estado del TP de Bioinformática, Partes 1 y 2 (al 29/11/2026)

Documento de traspaso: para que el asistente (o la persona) que retome el trabajo
entienda rápido qué está hecho, qué falta y qué decisiones quedan abiertas.
Las consignas están en `docs/TP Bioinformatica-2026 - Parte 1.pdf` y
`docs/TP Bioinformatica-2026 - Parte 2 (1).pdf`.

**La entrega del TP completo (Partes 1 y 2 en PDF) es el domingo 29/11/2026.**

## Datos fijos del trabajo (no cambiar)

- Enfermedad: Parkinson tipo 1 (OMIM 168601). Gen: **SNCA** (OMIM 163890).
- mRNA de referencia: **NM_000345.4** (3177 nt). Proteína: α-sinucleína, 140 aa (UniProt P37840).
- Entorno: Windows + PowerShell, Python 3.12 + Biopython 1.88.
  - BLAST+ 2.17.0 en la máquina de Lucas (`C:\Program Files\NCBI\blast-2.17.0+\bin`, en el PATH).
  - EMBOSS 6.6.0 mediante Docker en la máquina de Juan Cruz (que no tiene BLAST+ instalado).
- Convenciones: código y comentarios en español, simples. Todo se ejecuta **desde la raíz**
  del repo. Cada script tiene un docstring al principio con uso, argumentos y salidas.
- Regla del grupo: **no hacer commit ni push sin preguntar**.

## Estado por ejercicio

| Ejercicio | Estado | Script | Salidas |
|---|---|---|---|
| 1: 6 marcos + ORF | ✅ Hecho | `scripts/ex1.py` | `output/ex1_6frames.fas`, `output/ex1_orf.fas` |
| 2.a: BLAST local | ✅ Hecho | `scripts/ex2.py` | `output/blast/local_*.xml/.txt`, `resumen.csv` |
| 2.a: BLAST remoto | ⚠️ Código listo, **sin resultados** (NCBI no responde) | `scripts/ex2.py --modo remoto` | falta `output/blast/remoto_*` |
| 2.b: interpretación BLAST | ✅ Redactada en el informe | — | informe |
| 3: MSA | ✅ Hecho, interpretación en el informe | `scripts/ex3.py` | `output/msa/*` |
| 4: parseo del BLAST | ✅ Hecho | `scripts/ex4.py` | `output/ex4/*` |
| 5: EMBOSS y PROSITE | ✅ Hecho | `scripts/ex5.py` | `output/ex5/*` |
| 6: bases de datos (a–g) | ✅ Redactado, **a revisar por el grupo** | — | informe |
| 7: presentación | ⚠️ Armada (15 diapositivas con guion), faltan fotos y ensayo | — | en claude.ai (privada, cuenta de Juan Cruz) |
| README.md | ❌ No existe | — | `README.md` |

Los scripts y salidas de los Ej. 1 a 5 están en `origin/main`.

**No se versiona:**
- `db/` (Swiss-Prot, ~700 MB): cada uno la genera con `python scripts/descargar.py`.
- `data/prosite/`: `ex5.py` la descarga si falta.
- `docs/ej6_borrador.md`: borrador local de Juan Cruz, sin commitear. Su contenido, resumido,
  está en el informe.

**Informe:** no está en el repo. La versión completa más prolija es
`TP-Bioinformatica-Informe.docx` (hecha sobre la carátula del informe de avance, con las
Partes 1 y 2). El grupo la está revisando y ordenando.

---

### Ejercicio 1: procesamiento de secuencias ✅

- `scripts/descargar.py` baja `data/NM_000345.gbk` de NCBI y arma la base Swiss-Prot en `db/`
  (descarga `swissprot.gz` y corre `makeblastdb`). Requiere BLAST+ instalado.
- `scripts/ex1.py [entrada.gbk] [salida.fas]` traduce los 6 marcos y elige como marco real el
  que tiene el ORF más largo (de M hasta el stop). Además lo valida contra el CDS anotado en
  el GenBank.
- Resultado: **marco +1**, ORF de **140 aa**, idéntico a la traducción anotada
  (CDS 226..648). Los ORF más largos de los otros marcos: +2: 51, +3: 27, −1: 46, −2: 79, −3: 74 aa.

### Ejercicio 2.a: BLAST

`scripts/ex2.py` corre blastp contra Swiss-Prot, una consulta por secuencia.

```powershell
python scripts/ex2.py                                     # default: 6 marcos + ORF, local y remoto
python scripts/ex2.py --modo local                        # solo local (segundos)
python scripts/ex2.py output/ex1_orf.fas --modo remoto    # solo el ORF, remoto
```

- Argumentos: `entrada` (uno o más FASTA; default `output/ex1_6frames.fas output/ex1_orf.fas`),
  `--modo local|remoto|ambos` (default `ambos`), `--db` (default `db/swissprot`),
  `--salida` (default `output/blast`), `--top` (default 10).
- Local: `blastp` por `subprocess` con salida XML (`-outfmt 5`). Remoto: `Bio.Blast.NCBIWWW.qblast`
  contra la base `swissprot` del NCBI. Las consultas remotas van de a una, en orden (lo pide el NCBI).
- Por cada consulta y modo guarda `<modo>_<id>.xml` (crudo) y `<modo>_<id>.txt` (legible:
  tabla de hits + los 5 primeros alineamientos).
- `resumen.csv` tiene el top N por consulta y modo. Columnas: `secuencia, modo, rank, accession,
  especie, proteina, identidad_pct, evalue, bit_score, cobertura_pct`. Se **actualiza** sin
  borrar lo anterior: correr solo `--modo remoto` conserva las filas locales.
- % identidad y E-value salen del mejor HSP. La cobertura es la unión de los HSPs sobre la
  consulta (como "Query Cover" en la web del NCBI).
- Limitaciones conocidas: el modo remoto no tiene tiempo límite ni muestra avance (parece
  colgado), y `resumen.csv` se escribe recién al final, así que si se corta una corrida con
  `--modo ambos` se pierden también las filas locales de esa corrida.

**Resultados locales (completos):**

| Consulta | Hits | Mejor hit | E-value |
|---|---|---|---|
| frame+1 (1059 aa) | 25 | P37840 α-sinucleína humana, 100% | 2.8e-90 |
| frame+2 | 2 | ruido (E≈2.6) | — |
| frame+3 | 0 | — | — |
| frame−1 | 1 | ruido (E≈1.3) | — |
| frame−2 | 3 | O00370 LINE-1 ORF2 humano, 44% | 6.0e-6 |
| frame−3 | 0 | — | — |
| ORF (140 aa) | 32 | P37840 α-sinucleína humana, 100%, cob. 100% | 6.4e-94 |

Datos para interpretar:
- El marco +1 es el único que encuentra la proteína: **el BLAST confirma que el marco real es el +1**.
- Hits del ORF: rangos 1–11 son α-sinucleínas de primates, cerdo, rata, ratón, vaca y canario
  (87–100%, E ≤ 4e-77). Rangos 12–20 son los parálogos **β- y γ-sinucleína** (58–73%,
  E 5e-38 a 7e-28) y el 21 la sinucleína de la raya *Tetronarce californica* (56%, E=2.7e-27).
  Del 22 en adelante hay ruido (E > 0.3, proteínas sin relación).
- En los marcos la cobertura sale ~13% aunque el hit sea perfecto, porque cada marco traduce
  el mRNA entero (1059 aa) y la proteína ocupa solo 140. Con el ORF la cobertura es 100%.
- El marco −2 tiene un hit con E-value bajo contra LINE-1 (retrotransposón), pero cubre solo
  4.5% y cae en el 3' UTR (aprox. posiciones 1446–1589 del mRNA). No es la proteína. **No
  escribir que los otros marcos no dan ningún hit.**

**BLAST remoto, sin resultados:**
- 28/11: dos solicitudes (RID `GPK811UT016`, marco +1, y `GPNXG4JD016`, ORF de 140 aa) quedaron
  más de 1–2 horas en `Status=WAITING`. Log: `output/blast/corrida_remoto.log`.
- 29/11: una solicitud del ORF (RID `GSV7YCR5016`, 15:20) hecha con un script aparte, sin
  Biopython. El NCBI estimó **17352 s (~4,8 h)** de espera. A las 16:57 seguía en `WAITING`.
  Conclusión: el problema es la cola del NCBI, no el código.
- Para ver el estado de un RID:
  `https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_OBJECT=SearchInfo&RID=<RID>`
- Alternativa sin implementar: `--servidor ncbi|ebi` usando el servicio NCBI-BLAST de EBI
  (`https://www.ebi.ac.uk/Tools/services/rest/ncbiblast`, base UniProtKB/Swiss-Prot).
- El informe dice que no hubo resultados remotos. Si llegan, actualizarlo.

### Ejercicio 3: MSA ✅

```powershell
python scripts/ex3.py      # requiere haber corrido ex2.py en modo local antes
```

- Lee `output/blast/local_NM_000345.4_ORF_frame+1.xml` y toma el mejor hit de cada especie
  elegida. Baja esas proteínas de NCBI (Entrez, FASTA) y las alinea con la humana (el ORF del
  Ej. 1) usando **Clustal Omega por la API REST de EBI** (`outfmt=clustal_num`, `order=input`).
- Argumentos: `--blast`, `--humana`, `--especies` (default `"Mus musculus" "Rattus norvegicus"
  "Serinus canaria" "Tetronarce californica"`), `--posiciones` (default `30 46 50 51 53`,
  mutaciones conocidas de Parkinson), `--salida` (default `output/msa`).
- Importa `especie()` de `ex2.py`. Usa el email de Lucas como contacto para NCBI/EBI (constante
  `EMAIL`, igual que en `descargar.py`).
- Salidas en `output/msa/`: `secuencias.fas`, `alineamiento.aln`, `identidad.pim`
  (matriz de % identidad), `arbol.ph` (Newick), `analisis.txt`.

Especies elegidas: ratón O55042, rata P37377, canario Q91448 (ave, la única α-sinucleína no
mamífera en Swiss-Prot) y raya eléctrica P37379 (pez cartilaginoso, el vertebrado más lejano
entre los hits significativos).

**Resultados:**

| Especie | Identidad con humano | Pos. 30 | 46 | 50 | 51 | **53** |
|---|---|---|---|---|---|---|
| Humano | 100% | A | E | H | G | **A** |
| Ratón | 95.0% | A | E | H | G | **T** |
| Rata | 95.0% | A | E | H | G | **T** |
| Canario | 87.9% | A | E | H | G | **T** |
| Raya | 57.1% (61% según .pim) | A | E | Q | S | **N** |

- **A53T:** la treonina que en humanos causa Parkinson familiar es el residuo normal en ratón,
  rata y canario. Es el punto más interesante para la exposición.
- Conservación (posiciones idénticas en las 5 especies): N-terminal 1–60 **76.7%**,
  NAC 61–95 **62.9%**, C-terminal 96–140 **20.0%**; total 77/140 (55%).
- Bloques 100% conservados: 11–26 `AKEGVVAAAEKTKQGV`, 32–37 `KTKEGV`, 44–49 `TKEGVV`,
  57–62 `EKTKEQ`, 66–71 `VGGAVV`. Son las repeticiones `KTKEGV` típicas de la proteína.
- La raya tiene una inserción de 11 aa después de la posición 24 (una repetición `KTKxGV` extra).
- Ojo: el árbol de `arbol.ph` agrupa canario con raya. Es un árbol guía sin raíz con pocas
  secuencias y **no** representa la filogenia real. Hay que aclararlo si se muestra.
- La diferencia de identidad de la raya (57.1% en `analisis.txt` vs. 61.07% en `.pim`) viene
  de cómo se cuenta: el script divide por los 140 aa humanos y Clustal por las posiciones
  alineadas sin gaps.

### Ejercicio 4: parseo del reporte BLAST ✅

```powershell
python scripts/ex4.py "Mus musculus"                  # filtra y descarga las secuencias
python scripts/ex4.py Beta-synuclein --sin-fasta      # solo la lista, sin conexión
```

- Argumentos: `patron` (obligatorio, sin distinguir mayúsculas), `--blast` (default el XML local
  del ORF), `--salida` (default `output/ex4`), `--sin-fasta`.
- Si BLAST agrupa en un hit varias entradas con la misma secuencia, informa el accession de la
  que coincide (ej. `Gorilla` devuelve P61140, no el humano).
- Baja las secuencias completas con Entrez (punto extra). Importa funciones de `ex2.py` y `ex3.py`.
- Resultado con `Mus musculus`: 4 hits (O55042 α, Q91ZZ3 β, Q9Z0F7 γ y Q8BU04, una ligasa de
  ubiquitina con E=7.6, que es azar).

### Ejercicio 5: EMBOSS y PROSITE ✅

```powershell
python scripts/ex5.py      # con Docker Desktop abierto, o EMBOSS en el PATH
```

- Argumentos: `proteinas` (default `output/ex1_orf.fas`), `--mrna`, `--prosite` (default
  `data/prosite`), `--salida` (default `output/ex5`), `--minimo` (default 150 nt).
- Corre `getorf`, `pepstats`, `prosextract` y `patmatmotifs` (`-full -noprune`).
- Si no encuentra EMBOSS usa la imagen `quay.io/biocontainers/emboss:6.6.0--h0f19ade_14`
  (~512 MB). Probado solo con Docker.
- Resultados: 6 ORF de 150 nt o más (el mayor, 226–645, es la proteína de 140 aa); 14.46 kDa,
  punto isoeléctrico 4.37, carga −8.5, sin Cys ni Trp; 8 motivos: 6 `MYRISTYL` (probables
  falsos positivos, la modificación es de la glicina N-terminal), 1 `CK2_PHOSPHO_SITE` (54–57)
  y 1 `TYR_PHOSPHO_SITE_1` (32–39). Ningún dominio de familia.

### Ejercicio 6: bases de datos ✅ (a revisar)

Consultas hechas el 29/11 por las APIs públicas (no se revisaron las páginas web a mano).

- a) NCBI Gene 6622, 4q22.1.
- b) **HomoloGene ya no está disponible** (redirige a NCBI Datasets). NCBI: 537 genes ortólogos;
  Ensembl: 178 especies. Solo vertebrados. Parálogos: SNCB y SNCG.
- c) RefSeq: 12 transcriptos revisados y 12 predichos; Ensembl: 40. Domina la isoforma de 140 aa.
- d) NCBI Gene 1555 proteínas, UniProt 164, 50 en común (comparación por nombre, aproximada).
- e–f) GO desde UniProt. KEGG hsa05010, hsa05012, hsa05022; Reactome R-HSA-977225, R-HSA-9833482.
- g) rs104893877 (A53T), patogénica, 1 alelo en 46190 (ALFA).
- Son **opinión a confirmar por el grupo**: por qué se eligió el gen (a) y que RefSeq es más
  preciso que Ensembl (c).

## Pendientes, en orden

1. Terminar de revisar el informe, actualizar el índice y exportarlo a PDF. En la Introducción,
   revisar la frase que dice que los cuerpos de Lewy están en **todos** los pacientes: algunas
   formas genéticas no los presentan.
2. Presentación: poner las fotos, revisar el diseño, ensayar (10 minutos justos) y exportar PDF.
3. BLAST remoto: revisar si llegó el resultado (opcional, suma puntos).
4. Escribir `README.md`: qué hace cada script, instalación (venv, `pip install -r requirements.txt`,
   BLAST+, `descargar.py`, Docker o EMBOSS), cómo ejecutar cada uno, inputs y outputs.
5. Revisar y pedir permiso antes de cada commit/push.

## Cosas a tener en cuenta

- En PowerShell 5.1, `Get-Content` muestra mal los acentos de los `.txt` (ej. `ProteÃ­na`).
  Los archivos están bien en UTF-8: usar `Get-Content -Encoding UTF8`.
- El paso de EBI tarda un par de minutos en cola (`QUEUED`). Es normal.
- `requirements.txt` solo tiene `biopython==1.88`. Los scripts usan solo la librería estándar
  además de Biopython (`urllib` para EBI y PROSITE).
