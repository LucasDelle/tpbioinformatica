"""
Ejercicio 5 - EMBOSS

Llama a programas de la suite EMBOSS para analizar el mRNA y la proteína:
    getorf       -> busca los ORFs del mRNA y los traduce
    pepstats     -> propiedades de la proteína (peso, carga, composición)
    prosextract  -> prepara la base PROSITE
    patmatmotifs -> busca dominios/motivos de PROSITE en las secuencias de aa

Si EMBOSS está instalado (en el PATH) se usa ese; si no, se ejecuta dentro de
un contenedor Docker (requiere Docker Desktop abierto).

Uso (desde la carpeta raíz del proyecto, después de correr ex1.py):
    python scripts/ex5.py
    python scripts/ex5.py output/ex1_6frames.fas

Argumentos (todos opcionales):
    proteinas   FASTA con una o más secuencias de aa
                (default: output/ex1_orf.fas)
    --mrna      GenBank con el mRNA (default: data/NM_000345.gbk)
    --prosite   carpeta de PROSITE; si faltan los archivos se descargan
                (default: data/prosite)
    --salida    carpeta de salida (default: output/ex5)
    --minimo    largo mínimo de un ORF en nucleótidos (default: 150)

Salidas (en output/ex5/):
    orfs.fas      -> ORFs del mRNA traducidos (getorf)
    pepstats.txt  -> propiedades de las proteínas (pepstats)
    dominios.txt  -> motivos de PROSITE encontrados (patmatmotifs)
"""
import argparse
import os
import shlex
import shutil
import subprocess
import urllib.request
from Bio import SeqIO

IMAGEN = "quay.io/biocontainers/emboss:6.6.0--h0f19ade_14"
PROSITE_URL = "https://ftp.expasy.org/databases/prosite/"


def ruta(*partes):
    """Ruta relativa con '/', que sirve en Windows y dentro del contenedor."""
    return os.path.join(*partes).replace("\\", "/")


def descargar_prosite(carpeta):
    """Baja prosite.dat y prosite.doc si todavía no están."""
    os.makedirs(carpeta, exist_ok=True)
    for nombre in ("prosite.dat", "prosite.doc"):
        destino = ruta(carpeta, nombre)
        if not os.path.exists(destino):
            print(f"Descargando {PROSITE_URL + nombre}...")
            urllib.request.urlretrieve(PROSITE_URL + nombre, destino)


def correr_emboss(comandos):
    """Ejecuta una lista de comandos EMBOSS (cada uno es una lista de argumentos)."""
    comandos = [c + ["-auto"] for c in comandos]  # -auto: no hace preguntas
    if shutil.which("patmatmotifs"):
        for c in comandos:
            print("  " + " ".join(c))
            subprocess.run(c, check=True)
        return
    # Con Docker van todos en el mismo contenedor, porque prosextract deja
    # la base preparada dentro de la instalación de EMBOSS
    for c in comandos:
        print("  " + " ".join(c))
    guion = "set -e; " + "; ".join(shlex.join(c) for c in comandos)
    subprocess.run(
        ["docker", "run", "--rm", "-v", f"{os.getcwd()}:/work", "-w", "/work",
         IMAGEN, "sh", "-c", guion],
        check=True,
    )


def main():
    parser = argparse.ArgumentParser(description="Análisis con EMBOSS y PROSITE")
    parser.add_argument("proteinas", nargs="?", default="output/ex1_orf.fas")
    parser.add_argument("--mrna", default="data/NM_000345.gbk")
    parser.add_argument("--prosite", default="data/prosite")
    parser.add_argument("--salida", default="output/ex5")
    parser.add_argument("--minimo", type=int, default=150)
    args = parser.parse_args()

    os.makedirs(args.salida, exist_ok=True)
    descargar_prosite(args.prosite)

    # EMBOSS recibe el mRNA en FASTA
    mrna_fas = ruta(args.salida, "mrna.fas")
    SeqIO.convert(args.mrna, "genbank", mrna_fas, "fasta")

    comandos = [
        # -find 1: ORFs desde un codón de inicio (ATG) hasta un stop
        ["getorf", "-sequence", mrna_fas, "-outseq", ruta(args.salida, "orfs.fas"),
         "-find", "1", "-minsize", str(args.minimo)],
        ["pepstats", "-sequence", ruta(args.proteinas),
         "-outfile", ruta(args.salida, "pepstats.txt")],
        ["prosextract", "-prositedir", ruta(args.prosite)],
    ]

    # patmatmotifs analiza de a una secuencia
    registros = list(SeqIO.parse(args.proteinas, "fasta"))
    partes = []
    for i, registro in enumerate(registros, start=1):
        entrada = ruta(args.salida, f"_seq{i}.fas")
        reporte = ruta(args.salida, f"_dom{i}.txt")
        SeqIO.write(registro, entrada, "fasta")
        # -full: agrega la descripción de cada motivo
        # -noprune: incluye los motivos frecuentes (ej. sitios de fosforilación)
        comandos.append(["patmatmotifs", "-sequence", entrada, "-outfile", reporte,
                         "-full", "-noprune"])
        partes.append((entrada, reporte))

    print(f"Analizando {len(registros)} secuencia(s) con EMBOSS...")
    correr_emboss(comandos)

    # Se juntan los reportes en un solo archivo y se borran los temporales
    ruta_dominios = ruta(args.salida, "dominios.txt")
    with open(ruta_dominios, "w", encoding="utf-8") as salida:
        for entrada, reporte in partes:
            with open(reporte, encoding="utf-8") as f:
                salida.write(f.read() + "\n")
            os.remove(entrada)
            os.remove(reporte)

    print(f"\nResultados en {args.salida}/ (dominios: {ruta_dominios})")


if __name__ == "__main__":
    main()
