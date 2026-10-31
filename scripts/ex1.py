"""
Ejercicio 1 - Procesamiento de secuencias

Lee un archivo GenBank con uno o más mRNA, traduce los 6 marcos de lectura
posibles y escribe las traducciones en formato FASTA. Además identifica el
marco correcto (el que contiene el ORF más largo) y lo valida contra el CDS
anotado en el propio GenBank.

Uso (desde la carpeta raíz del proyecto):
    python scripts/ex1.py data/NM_000345.gbk output/ex1_6frames.fas

Salidas:
    output/ex1_6frames.fas  -> las 6 traducciones de cada secuencia
    output/ex1_orf.fas      -> el ORF más largo (la proteína) de cada secuencia
"""
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def seis_marcos(seq):
    """Devuelve una lista de (nombre_marco, traducción) para los 6 marcos."""
    marcos = []
    for hebra, s in (("+", seq), ("-", seq.reverse_complement())):
        for offset in range(3):
            sub = s[offset:]
            sub = sub[: len(sub) - len(sub) % 3]  # largo múltiplo de 3
            marcos.append((f"{hebra}{offset + 1}", sub.translate()))
    return marcos


def orf_mas_largo(proteina):
    """ORF más largo: fragmento entre stops (*) que empieza con Met (M)."""
    mejor = ""
    for fragmento in str(proteina).split("*"):
        inicio = fragmento.find("M")
        if inicio != -1 and len(fragmento) - inicio > len(mejor):
            mejor = fragmento[inicio:]
    return mejor


def main():
    entrada = sys.argv[1] if len(sys.argv) > 1 else "data/NM_000345.gbk"
    salida = sys.argv[2] if len(sys.argv) > 2 else "output/ex1_6frames.fas"
    salida_orf = salida.replace("6frames", "orf")

    registros_marcos, registros_orf = [], []

    for rec in SeqIO.parse(entrada, "genbank"):
        print(f"\n=== {rec.id} | {rec.description}")
        print(f"Largo del mRNA: {len(rec.seq)} nt")

        mejor_marco, mejor_orf = None, ""
        for nombre, prot in seis_marcos(rec.seq):
            registros_marcos.append(SeqRecord(
                prot, id=f"{rec.id}_frame{nombre}",
                description=f"traduccion marco {nombre}"))
            orf = orf_mas_largo(prot)
            print(f"  Marco {nombre}: ORF más largo = {len(orf)} aa")
            if len(orf) > len(mejor_orf):
                mejor_marco, mejor_orf = nombre, orf

        print(f"\n-> Marco correcto: {mejor_marco} ({len(mejor_orf)} aa)")
        print(f"   {mejor_orf}")
        registros_orf.append(SeqRecord(
            Seq(mejor_orf),
            id=f"{rec.id}_ORF_frame{mejor_marco}",
            description=f"ORF mas largo, marco {mejor_marco}, {len(mejor_orf)} aa"))

        # Validación contra el CDS anotado en el GenBank
        for feat in rec.features:
            if feat.type == "CDS":
                inicio = int(feat.location.start)
                marco_cds = f"+{inicio % 3 + 1}" if feat.location.strand == 1 else "-"
                prot_cds = feat.qualifiers.get("translation", [""])[0]
                coincide = "SI" if prot_cds == mejor_orf else "NO"
                print(f"\nCDS anotado: posiciones {inicio + 1}..{int(feat.location.end)}, "
                      f"marco {marco_cds}")
                print(f"¿La proteína del ORF coincide con la anotada? {coincide}")
                break

    SeqIO.write(registros_marcos, salida, "fasta")
    SeqIO.write(registros_orf, salida_orf, "fasta")
    print(f"\nArchivos generados: {salida} y {salida_orf}")


if __name__ == "__main__":
    main()