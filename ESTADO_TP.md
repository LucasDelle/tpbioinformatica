# Estado del TP de Bioinformática, Parte 1 (al 28/11/2026)

Documento de traspaso: para que el asistente (o la persona) que retome el trabajo
entienda rápido qué está hecho, qué falta y qué decisiones quedan abiertas.
La consigna completa está en `docs/TP Bioinformatica-2026 - Parte 1.pdf`.

## Datos fijos del trabajo (no cambiar)

- Enfermedad: Parkinson tipo 1 (OMIM 168601). Gen: **SNCA** (OMIM 163890).
- mRNA de referencia: **NM_000345.4** (3177 nt). Proteína: α-sinucleína, 140 aa (UniProt P37840).
- Entorno: Windows + PowerShell, Python 3.12 + Biopython 1.88 en `.venv`, BLAST+ 2.17.0
  (`C:\Program Files\NCBI\blast-2.17.0+\bin`, ya en el PATH de la máquina de Lucas).
- Convenciones: código y comentarios en español, simples. Todo se ejecuta **desde la raíz**
  del repo, con argumentos opcionales y valores por defecto. Cada script tiene un docstring
  al principio con uso, argumentos y salidas.
- Regla del grupo: **no hacer commit ni push sin preguntar**.

## Estado por ejercicio

| Ejercicio | Estado | Script | Salidas |
|---|---|---|---|
| 1: 6 marcos + ORF | ✅ Hecho | `scripts/ex1.py` | `output/ex1_6frames.fas`, `output/ex1_orf.fas` |
| 2.a: BLAST local | ✅ Hecho | `scripts/ex2.py` | `output/blast/local_*.xml/.txt`, `resumen.csv` |
| 2.a: BLAST remoto | ⚠️ Código listo, **sin resultados** (NCBI no responde) | `scripts/ex2.py --modo remoto` | falta `output/blast/remoto_*` |
| 2.b: interpretación BLAST | ❌ Falta redactar (ver datos abajo) | — | `output/notas_interpretacion.md` |
| 3: MSA | ✅ Hecho | `scripts/ex3.py` | `output/msa/*` |
| README.md | ❌ No existe | — | `README.md` |
| Notas de interpretación | ❌ No existe | — | `output/notas_interpretacion.md` |

Todo lo anterior (incluida la consigna en `docs/`) está commiteado y subido a `origin/main`.
La base `db/` **no** se sube a propósito: pesa demasiado (GitHub daba error) y cada uno la
genera con `scripts/descargar.py`.

---

### Ejercicio 1: procesamiento de secuencias ✅

- `scripts/descargar.py` baja `data/NM_000345.gbk` de NCBI y arma la base Swiss-Prot en `db/`
  (descarga `swissprot.gz` y corre `makeblastdb`). `db/` está en `.gitignore` (~700 MB), así
  que **cada compañero tiene que correr `python scripts/descargar.py`** con BLAST+ instalado.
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

Datos para interpretar (sirven para el 2.b):
- Solo el marco +1 da hits significativos, así que **el BLAST confirma que el marco real es el +1**.
- Hits del ORF: rangos 1–11 son α-sinucleínas de primates, cerdo, rata, ratón, vaca y canario
  (86–100%, E ≤ 1e-77). Rangos 12–21 son los parálogos **β- y γ-sinucleína** (58–73%,
  E 1e-38 a 1e-28) y la sinucleína de la raya *Tetronarce californica* (56%, E=2.7e-27).
  Del 22 en adelante hay ruido (E > 0.3, proteínas sin relación).
- En los marcos la cobertura sale ~13% aunque el hit sea perfecto, porque cada marco traduce
  el mRNA entero (1059 aa) y la proteína ocupa solo 140. Con el ORF la cobertura es 100%.
- El hit del marco −2 contra LINE-1 probablemente viene de un fragmento de retrotransposón
  en el 3'UTR del mRNA (no verificado). No es la proteína.

**BLAST remoto, el problema pendiente:**
- El 28/11/2026 se intentó dos veces. Las dos solicitudes (RID `GPK811UT016`, marco +1, y
  `GPNXG4JD016`, ORF de 140 aa) quedaron más de 1–2 horas en `Status=WAITING` en el NCBI y
  nunca se procesaron. Se cortaron a mano. Log: `output/blast/corrida_remoto.log`.
- Como falló también el ORF (corto y sin stops), se descarta un problema de la consulta.
  Parece un problema del lado del NCBI ese día.
- Para ver el estado de un RID:
  `https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_OBJECT=SearchInfo&RID=<RID>`
- **Decisión abierta** (Lucas todavía no eligió):
  1. Agregar a `ex2.py` un `--servidor ncbi|ebi` y hacer el remoto por el servicio NCBI-BLAST de
     EBI (`https://www.ebi.ac.uk/Tools/services/rest/ncbiblast`, base UniProtKB/Swiss-Prot).
     Es la opción recomendada: la API REST de EBI funcionó bien para el Ej. 3.
  2. Reintentar con el NCBI otro día (`python scripts/ex2.py output/ex1_orf.fas --modo remoto`).
  3. Las dos cosas.

### Ejercicio 2.b: interpretación ❌

Falta redactarla en `output/notas_interpretacion.md`, en lenguaje simple: el grupo sabe poco
de la materia y tiene que poder defenderla. Tiene que explicar qué secuencias se encontraron
(ortólogos vs. parálogos vs. ruido, ver arriba) y qué significan **E-value, bit score,
% identidad, % positivos y cobertura** (el Cap. 4 de Mount es la referencia que da la consigna).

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

## Pendientes, en orden

1. Resolver el BLAST remoto (decisión abierta, ver Ej. 2.a) y regenerar `resumen.csv`.
2. Escribir `output/notas_interpretacion.md`: BLAST (2.b) y MSA, en lenguaje simple.
3. Escribir `README.md`: qué hace cada script, instalación (venv, `pip install -r requirements.txt`,
   BLAST+, `descargar.py`), cómo ejecutar cada uno, inputs y outputs.
4. Revisar y pedir permiso antes de cada commit/push.

## Cosas a tener en cuenta

- En PowerShell 5.1, `Get-Content` muestra mal los acentos de los `.txt` (ej. `ProteÃ­na`).
  Los archivos están bien en UTF-8: usar `Get-Content -Encoding UTF8`.
- El paso de EBI tarda un par de minutos en cola (`QUEUED`). Es normal.
- `requirements.txt` solo tiene `biopython==1.88`. Los scripts nuevos usan solo la librería
  estándar además de Biopython (`urllib` para EBI).
