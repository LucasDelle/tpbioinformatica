"""
Ejercicio 3 - Alineamiento múltiple (MSA)

Toma del resultado del BLAST un hit por cada especie elegida, descarga esas
proteínas de NCBI en formato FASTA y las alinea junto con la proteína humana
(el ORF del Ej. 1) usando Clustal Omega por la API REST de EBI. Después
analiza el alineamiento: qué residuo tiene cada especie en las posiciones de
interés (ej. 53, la mutación A53T) y qué regiones están más conservadas.

Uso (desde la carpeta raíz del proyecto, después de correr ex2.py):
    python scripts/ex3.py
    python scripts/ex3.py --especies "Mus musculus" "Bos taurus" "Serinus canaria"

Argumentos (todos opcionales):
    --blast       XML del BLAST de donde salen los hits
                  (default: output/blast/local_NM_000345.4_ORF_frame+1.xml)
    --humana      FASTA con la proteína humana (default: output/ex1_orf.fas)
    --especies    especies a alinear, tal como aparecen en el BLAST
                  (default: ratón, rata, canario y raya eléctrica)
    --posiciones  posiciones de la proteína humana a informar
                  (default: 30 46 50 51 53, mutaciones conocidas de Parkinson)
    --salida      carpeta de salida (default: output/msa)

Salidas (en output/msa/):
    secuencias.fas   -> las secuencias que se alinearon
    alineamiento.aln -> el MSA en formato Clustal
    identidad.pim    -> matriz de % de identidad entre pares (de Clustal Omega)
    arbol.ph         -> árbol filogenético (formato Newick)
    analisis.txt     -> residuos por posición y regiones conservadas
"""
import argparse
import os
import time
import urllib.parse
import urllib.request
from Bio import AlignIO, Entrez, SeqIO
from Bio.Blast import NCBIXML
from ex2 import especie

EMAIL = "lukitasdelle@gmail.com"  # NCBI y EBI piden un email de contacto
Entrez.email = EMAIL

EBI_CLUSTALO = "https://www.ebi.ac.uk/Tools/services/rest/clustalo"

# Regiones de la alfa-sinucleína (en posiciones de la proteína humana)
REGIONES = [
    ("N-terminal (se une a membranas)", 1, 60),
    ("NAC (forma los agregados)", 61, 95),
    ("C-terminal (ácida, flexible)", 96, 140),
]
MIN_BLOQUE = 6  # largo mínimo de un bloque 100% conservado para informarlo


def elegir_hits(ruta_xml, especies):
    """Devuelve [(especie, accession)] con el mejor hit de cada especie."""
    with open(ruta_xml, encoding="utf-8") as f:
        record = NCBIXML.read(f)
    elegidos = {}
    for aln in record.alignments:  # vienen ordenados de mejor a peor
        sp = especie(aln.hit_def)
        if sp in especies and sp not in elegidos:
            elegidos[sp] = aln.accession
    faltan = [sp for sp in especies if sp not in elegidos]
    if faltan:
        raise SystemExit(f"No hay hits de {faltan} en {ruta_xml}")
    return [(sp, elegidos[sp]) for sp in especies]


def descargar_proteina(accession):
    """Baja una proteína de NCBI en formato FASTA."""
    with Entrez.efetch(db="protein", id=accession, rettype="fasta", retmode="text") as h:
        return SeqIO.read(h, "fasta")


def leer_url(url, datos=None):
    with urllib.request.urlopen(url, data=datos) as r:
        return r.read().decode("utf-8")


def clustalo_ebi(fasta):
    """Manda el FASTA a Clustal Omega (EBI), espera y devuelve los resultados."""
    datos = urllib.parse.urlencode({
        "email": EMAIL, "title": "SNCA", "sequence": fasta,
        "stype": "protein", "outfmt": "clustal_num", "order": "input",
    }).encode()
    trabajo = leer_url(f"{EBI_CLUSTALO}/run", datos)
    print(f"Trabajo enviado a EBI: {trabajo}")

    while True:
        time.sleep(5)
        estado = leer_url(f"{EBI_CLUSTALO}/status/{trabajo}")
        print(f"  estado: {estado}")
        if estado == "FINISHED":
            break
        if estado not in ("RUNNING", "QUEUED"):
            raise SystemExit(f"Clustal Omega terminó con estado {estado}")

    return {tipo: leer_url(f"{EBI_CLUSTALO}/result/{trabajo}/{tipo}")
            for tipo in ("aln-clustal_num", "pim", "phylotree")}


def analizar(ruta_aln, posiciones):
    """Arma el texto del análisis del MSA."""
    aln = AlignIO.read(ruta_aln, "clustal")
    humana = next(r for r in aln if r.id.startswith("Homo"))
    # columnas[k] = columna del alineamiento donde está el residuo humano k+1
    columnas = [i for i, c in enumerate(humana.seq) if c != "-"]
    conservada = [len(set(aln[:, i])) == 1 for i in range(aln.get_alignment_length())]

    lineas = [f"Alineamiento de {len(aln)} secuencias, {aln.get_alignment_length()} columnas", ""]

    lineas.append("Identidad de cada especie con la proteína humana:")
    for r in aln:
        iguales = sum(1 for i in columnas if r.seq[i] == humana.seq[i])
        lineas.append(f"  {r.id:<31} {100 * iguales / len(columnas):5.1f}%")

    lineas += ["", "Residuo de cada especie en las posiciones de la proteína humana:"]
    lineas.append(f"  {'':<31}" + "".join(f"{p:>5}" for p in posiciones))
    for r in aln:
        residuos = "".join(f"{r.seq[columnas[p - 1]]:>5}" for p in posiciones)
        lineas.append(f"  {r.id:<31}{residuos}")

    lineas += ["", "Conservación por región (% de posiciones idénticas en todas las especies):"]
    for nombre, ini, fin in REGIONES:
        fin = min(fin, len(columnas))
        n = sum(conservada[columnas[p - 1]] for p in range(ini, fin + 1))
        lineas.append(f"  {ini:>3}-{fin:<3} {nombre:<34} {100 * n / (fin - ini + 1):5.1f}%")
    total = sum(conservada[i] for i in columnas)
    lineas.append(f"  Total: {total}/{len(columnas)} posiciones idénticas "
                  f"({100 * total / len(columnas):.1f}%)")

    lineas += ["", f"Bloques 100% conservados de {MIN_BLOQUE} o más residuos:"]
    inicio = None
    for p in range(1, len(columnas) + 2):
        ok = p <= len(columnas) and conservada[columnas[p - 1]]
        if ok and inicio is None:
            inicio = p
        elif not ok and inicio is not None:
            if p - inicio >= MIN_BLOQUE:
                bloque = "".join(humana.seq[columnas[q - 1]] for q in range(inicio, p))
                lineas.append(f"  {inicio:>3}-{p - 1:<3} {bloque}")
            inicio = None
    return "\n".join(lineas) + "\n"


def main():
    parser = argparse.ArgumentParser(description="MSA con Clustal Omega (EBI)")
    parser.add_argument("--blast", default="output/blast/local_NM_000345.4_ORF_frame+1.xml")
    parser.add_argument("--humana", default="output/ex1_orf.fas")
    parser.add_argument("--especies", nargs="+", default=[
        "Mus musculus", "Rattus norvegicus", "Serinus canaria", "Tetronarce californica"])
    parser.add_argument("--posiciones", nargs="+", type=int, default=[30, 46, 50, 51, 53])
    parser.add_argument("--salida", default="output/msa")
    args = parser.parse_args()

    os.makedirs(args.salida, exist_ok=True)

    # 1) Secuencias: la humana del Ej. 1 + un hit por especie
    humana = SeqIO.read(args.humana, "fasta")
    secuencias = [f">Homo_sapiens_{humana.id.split('_ORF')[0]}\n{humana.seq}"]
    for sp, accession in elegir_hits(args.blast, args.especies):
        prot = descargar_proteina(accession)
        print(f"Descargada {accession}: {sp} ({len(prot.seq)} aa)")
        secuencias.append(f">{sp.replace(' ', '_')}_{accession}\n{prot.seq}")

    fasta = "\n".join(secuencias) + "\n"
    with open(os.path.join(args.salida, "secuencias.fas"), "w", encoding="utf-8") as f:
        f.write(fasta)

    # 2) Alineamiento con Clustal Omega en EBI
    resultados = clustalo_ebi(fasta)
    archivos = {"aln-clustal_num": "alineamiento.aln", "pim": "identidad.pim",
                "phylotree": "arbol.ph"}
    for tipo, nombre in archivos.items():
        with open(os.path.join(args.salida, nombre), "w", encoding="utf-8") as f:
            f.write(resultados[tipo])

    # 3) Análisis
    ruta_aln = os.path.join(args.salida, "alineamiento.aln")
    analisis = analizar(ruta_aln, args.posiciones)
    with open(os.path.join(args.salida, "analisis.txt"), "w", encoding="utf-8") as f:
        f.write(analisis)
    print("\n" + resultados["aln-clustal_num"])
    print(analisis)
    print(f"Resultados en {args.salida}/")


if __name__ == "__main__":
    main()
