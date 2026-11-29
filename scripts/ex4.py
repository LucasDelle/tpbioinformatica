"""
Ejercicio 4 - Parseo del reporte BLAST

Lee un reporte BLAST (XML, generado en el Ej. 2) e identifica los hits en
cuya descripción aparece un patrón (una palabra o frase, sin distinguir
mayúsculas). Además toma el accession de cada hit encontrado, baja la
secuencia completa de NCBI y la escribe en un archivo FASTA.

Uso (desde la carpeta raíz del proyecto, después de correr ex2.py):
    python scripts/ex4.py "Mus musculus"
    python scripts/ex4.py Beta-synuclein --sin-fasta

Argumentos:
    patron        palabra o frase a buscar en la descripción de los hits
    --blast       reporte BLAST en XML
                  (default: output/blast/local_NM_000345.4_ORF_frame+1.xml)
    --salida      carpeta de salida (default: output/ex4)
    --sin-fasta   no descarga las secuencias (no necesita conexión)

Salidas (en output/ex4/):
    <patron>_hits.csv   -> los hits que coinciden con el patrón
    <patron>.fas        -> las secuencias completas de esos hits
"""
import argparse
import csv
import os
import re
from Bio import SeqIO
from Bio.Blast import NCBIXML
from ex2 import especie, proteina
from ex3 import descargar_proteina


def entradas(alineamiento):
    """Devuelve [(accession, descripción)] de un hit.

    Cuando varias entradas de Swiss-Prot tienen la misma secuencia, BLAST las
    junta en un solo hit: 'desc 1 >sp|P61140.1| desc 2 >sp|...'.
    """
    partes = alineamiento.hit_def.split(" >")
    resultado = [(alineamiento.accession, partes[0])]
    for parte in partes[1:]:
        identificador, descripcion = parte.split(" ", 1)
        accession = identificador.split("|")[1].split(".")[0]
        resultado.append((accession, descripcion))
    return resultado


def buscar(record, patron):
    """Lista de diccionarios con las entradas que coinciden con el patrón."""
    filas = []
    for rank, aln in enumerate(record.alignments, start=1):
        hsp = aln.hsps[0]  # el mejor HSP del hit
        for accession, descripcion in entradas(aln):
            if patron.lower() in descripcion.lower():
                filas.append({
                    "rank": rank,
                    "accession": accession,
                    "especie": especie(descripcion),
                    "proteina": proteina(descripcion),
                    "identidad_pct": round(100 * hsp.identities / hsp.align_length, 1),
                    "evalue": f"{hsp.expect:.2e}",
                    "bit_score": round(hsp.bits, 1),
                })
    return filas


def main():
    parser = argparse.ArgumentParser(description="Filtra los hits de un reporte BLAST")
    parser.add_argument("patron")
    parser.add_argument("--blast", default="output/blast/local_NM_000345.4_ORF_frame+1.xml")
    parser.add_argument("--salida", default="output/ex4")
    parser.add_argument("--sin-fasta", action="store_true")
    args = parser.parse_args()

    with open(args.blast, encoding="utf-8") as f:
        record = NCBIXML.read(f)

    filas = buscar(record, args.patron)
    print(f"Reporte: {args.blast} ({len(record.alignments)} hits)")
    print(f"Coincidencias con '{args.patron}': {len(filas)}\n")
    if not filas:
        return

    for f in filas:
        print(f"{f['rank']:>3}  {f['accession']:<10} E={f['evalue']:>9} "
              f"ident={f['identidad_pct']:>5}%  {f['proteina']} [{f['especie']}]")

    os.makedirs(args.salida, exist_ok=True)
    nombre = re.sub(r"[^A-Za-z0-9-]+", "_", args.patron).strip("_")
    ruta_csv = os.path.join(args.salida, f"{nombre}_hits.csv")
    with open(ruta_csv, "w", newline="", encoding="utf-8") as f:
        escritor = csv.DictWriter(f, fieldnames=list(filas[0]))
        escritor.writeheader()
        escritor.writerows(filas)
    print(f"\nLista guardada en {ruta_csv}")

    if args.sin_fasta:
        return

    # Punto extra: secuencias completas (equivalente a Bio::DB::GenBank)
    secuencias = []
    for f in filas:
        secuencias.append(descargar_proteina(f["accession"]))
        print(f"Descargada {f['accession']} ({len(secuencias[-1].seq)} aa)")
    ruta_fasta = os.path.join(args.salida, f"{nombre}.fas")
    SeqIO.write(secuencias, ruta_fasta, "fasta")
    print(f"Secuencias guardadas en {ruta_fasta}")


if __name__ == "__main__":
    main()
