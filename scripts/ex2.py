"""
Ejercicio 2.a - BLAST

Corre un BLAST (blastp contra Swiss-Prot) por cada secuencia de un archivo
FASTA, de forma local, remota (servidores del NCBI) o ambas. Por cada
secuencia y modo guarda el reporte crudo (XML) y uno legible (TXT), y al
final arma un resumen CSV con los mejores hits de cada consulta.

Las consultas remotas se hacen de a una (una termina antes de mandar la
siguiente), como pide el NCBI.

Uso (desde la carpeta raíz del proyecto):
    python scripts/ex2.py                                   # 6 marcos + ORF, local y remoto
    python scripts/ex2.py output/ex1_orf.fas --modo local   # solo el ORF, solo local

Argumentos (todos opcionales):
    entrada     uno o más FASTA de proteínas
                (default: output/ex1_6frames.fas output/ex1_orf.fas)
    --modo      local | remoto | ambos (default: ambos)
    --db        base local de BLAST (default: db/swissprot)
    --salida    carpeta de salida (default: output/blast)
    --top       hits por secuencia en el resumen (default: 10)

Salidas (en output/blast/):
    <modo>_<secuencia>.xml  -> reporte BLAST crudo
    <modo>_<secuencia>.txt  -> reporte legible (tabla de hits + alineamientos)
    resumen.csv             -> top de hits por secuencia y modo
"""
import argparse
import csv
import os
import re
import subprocess
from io import StringIO
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

MAX_HITS = 50          # hits que se piden a BLAST
ALINEAMIENTOS_TXT = 5  # alineamientos que se muestran en el reporte legible


def blast_local(registro, db):
    """Corre blastp local y devuelve el XML como texto."""
    fasta = f">{registro.id}\n{registro.seq}\n"
    resultado = subprocess.run(
        ["blastp", "-db", db, "-outfmt", "5", "-evalue", "10",
         "-max_target_seqs", str(MAX_HITS)],
        input=fasta, capture_output=True, text=True, check=True,
    )
    return resultado.stdout


def blast_remoto(registro):
    """Corre blastp en los servidores del NCBI (espera hasta que termine)."""
    with NCBIWWW.qblast("blastp", "swissprot", str(registro.seq),
                        expect=10, hitlist_size=MAX_HITS) as h:
        return h.read()


def especie(descripcion):
    """La especie aparece entre corchetes al final: '... [Homo sapiens]'."""
    m = re.search(r"\[([^\]]+)\]", descripcion)
    return m.group(1) if m else "?"


def proteina(descripcion):
    """Nombre de la proteína: 'RecName: Full=Alpha-synuclein; ...' -> 'Alpha-synuclein'."""
    m = re.search(r"Full=([^;\[]+)", descripcion)
    return m.group(1).strip() if m else descripcion[:40]


def cobertura(alineamiento, largo_query):
    """% de la consulta cubierto por los HSPs del hit (como 'Query Cover' del NCBI)."""
    cubiertas = set()
    for hsp in alineamiento.hsps:
        cubiertas.update(range(hsp.query_start, hsp.query_end + 1))
    return 100 * len(cubiertas) / largo_query


def resumir_hits(record, top):
    """Lista de diccionarios con los datos de los primeros 'top' hits."""
    filas = []
    for rank, aln in enumerate(record.alignments[:top], start=1):
        hsp = aln.hsps[0]  # el mejor HSP del hit
        filas.append({
            "rank": rank,
            "accession": aln.accession,
            "especie": especie(aln.hit_def),
            "proteina": proteina(aln.hit_def),
            "identidad_pct": round(100 * hsp.identities / hsp.align_length, 1),
            "evalue": f"{hsp.expect:.2e}",
            "bit_score": round(hsp.bits, 1),
            "cobertura_pct": round(cobertura(aln, record.query_length), 1),
        })
    return filas


def reporte_legible(record, modo, consulta_id):
    """Arma un reporte de texto a partir del resultado parseado."""
    lineas = [
        f"BLASTP {modo} contra Swiss-Prot",
        f"Consulta: {consulta_id} ({record.query_length} aa)",
        f"Hits encontrados: {len(record.alignments)}",
        "",
        f"{'#':>3}  {'Accession':<10} {'%Ident':>6} {'E-value':>9} {'Bits':>7} "
        f"{'Cob%':>5}  Proteína [especie]",
    ]
    for f in resumir_hits(record, len(record.alignments)):
        lineas.append(
            f"{f['rank']:>3}  {f['accession']:<10} {f['identidad_pct']:>6} "
            f"{f['evalue']:>9} {f['bit_score']:>7} {f['cobertura_pct']:>5}  "
            f"{f['proteina']} [{f['especie']}]")

    for aln in record.alignments[:ALINEAMIENTOS_TXT]:
        hsp = aln.hsps[0]
        lineas += [
            "", "-" * 70,
            f"{aln.accession} {proteina(aln.hit_def)} [{especie(aln.hit_def)}]",
            f"Score = {hsp.bits:.1f} bits, E-value = {hsp.expect:.2e}, "
            f"Identidades = {hsp.identities}/{hsp.align_length}, "
            f"Positivos = {hsp.positives}/{hsp.align_length}, Gaps = {hsp.gaps}",
        ]
        for i in range(0, len(hsp.query), 60):
            lineas += [
                "",
                f"Query  {hsp.query_start + i:<5} {hsp.query[i:i + 60]}",
                f"             {hsp.match[i:i + 60]}",
                f"Sbjct  {hsp.sbjct_start + i:<5} {hsp.sbjct[i:i + 60]}",
            ]
    return "\n".join(lineas) + "\n"


def main():
    parser = argparse.ArgumentParser(description="BLAST local y/o remoto contra Swiss-Prot")
    parser.add_argument("entrada", nargs="*",
                        default=["output/ex1_6frames.fas", "output/ex1_orf.fas"])
    parser.add_argument("--modo", choices=["local", "remoto", "ambos"], default="ambos")
    parser.add_argument("--db", default="db/swissprot")
    parser.add_argument("--salida", default="output/blast")
    parser.add_argument("--top", type=int, default=10)
    args = parser.parse_args()

    os.makedirs(args.salida, exist_ok=True)
    modos = ["local", "remoto"] if args.modo == "ambos" else [args.modo]
    filas_csv = []

    registros = [r for archivo in args.entrada for r in SeqIO.parse(archivo, "fasta")]

    for modo in modos:
        for registro in registros:
            print(f"\n[{modo}] BLAST de {registro.id} ({len(registro.seq)} aa)...")
            if modo == "local":
                xml = blast_local(registro, args.db)
            else:
                xml = blast_remoto(registro)

            base = os.path.join(args.salida, f"{modo}_{registro.id}")
            with open(base + ".xml", "w", encoding="utf-8") as f:
                f.write(xml)

            record = NCBIXML.read(StringIO(xml))
            with open(base + ".txt", "w", encoding="utf-8") as f:
                f.write(reporte_legible(record, modo, registro.id))

            filas = resumir_hits(record, args.top)
            for fila in filas:
                filas_csv.append({"secuencia": registro.id, "modo": modo, **fila})

            if filas:
                mejor = filas[0]
                print(f"  {len(record.alignments)} hits. Mejor: {mejor['accession']} "
                      f"{mejor['proteina']} [{mejor['especie']}] "
                      f"E={mejor['evalue']} ident={mejor['identidad_pct']}%")
            else:
                print("  Sin hits.")

    columnas = ["secuencia", "modo", "rank", "accession", "especie", "proteina",
                "identidad_pct", "evalue", "bit_score", "cobertura_pct"]
    ruta_csv = os.path.join(args.salida, "resumen.csv")

    # Si el resumen ya existe, se conservan las filas de las consultas que no
    # se volvieron a correr (ej. correr solo --modo remoto no borra las locales)
    if os.path.exists(ruta_csv):
        corridas = {(r.id, modo) for modo in modos for r in registros}
        with open(ruta_csv, newline="", encoding="utf-8") as f:
            anteriores = [fila for fila in csv.DictReader(f)
                          if (fila["secuencia"], fila["modo"]) not in corridas]
        filas_csv = anteriores + filas_csv

    with open(ruta_csv, "w", newline="", encoding="utf-8") as f:
        escritor = csv.DictWriter(f, fieldnames=columnas)
        escritor.writeheader()
        escritor.writerows(filas_csv)
    print(f"\nReportes en {args.salida}/ y resumen en {ruta_csv}")


if __name__ == "__main__":
    main()
