"""
Descarga los datos necesarios para el TP (ejecutar desde la carpeta raíz):
    python scripts/descargar.py

- data/NM_000345.gbk -> mRNA de SNCA desde NCBI Nucleotide
- db/swissprot*      -> base Swiss-Prot de NCBI, formateada con makeblastdb
                        (requiere BLAST+ instalado y en el PATH)
"""
import gzip
import os
import shutil
import subprocess
import urllib.request
from Bio import Entrez

Entrez.email = "lukitasdelle@gmail.com"

SWISSPROT_URL = "https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/swissprot.gz"

# GenBank
os.makedirs("data", exist_ok=True)
with Entrez.efetch(db="nucleotide", id="NM_000345", rettype="gb", retmode="text") as h:
    contenido = h.read()

with open("data/NM_000345.gbk", "w", encoding="utf-8") as f:
    f.write(contenido)

print("Descargado. Primeras líneas:")
print("\n".join(contenido.splitlines()[:10]))

# Swiss-Prot
os.makedirs("db", exist_ok=True)
if os.path.exists("db/swissprot.pin"):
    print("\nLa base db/swissprot ya existe, no se vuelve a descargar.")
else:
    if not os.path.exists("db/swissprot.gz"):
        print(f"\nDescargando {SWISSPROT_URL} (~140 MB)...")
        urllib.request.urlretrieve(SWISSPROT_URL, "db/swissprot.gz")

    print("Descomprimiendo...")
    with gzip.open("db/swissprot.gz", "rb") as fin, open("db/swissprot", "wb") as fout:
        shutil.copyfileobj(fin, fout)

    print("Formateando con makeblastdb...")
    subprocess.run(
        ["makeblastdb", "-in", "db/swissprot", "-dbtype", "prot", "-out", "db/swissprot"],
        check=True,
    )
    print("Base db/swissprot lista.")
