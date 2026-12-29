"""Writes the formatted files in database/ from brulee/data/bruleedb.fasta.gz. usage: python docs/make_database_files.py [with_primers.fasta]"""
import gzip, sys
from brulee import core


def w(name, items):
    with open("database/" + name, "wb") as r, gzip.GzipFile(filename="", mode="wb", fileobj=r, mtime=0, compresslevel=9) as g: g.write("".join(items).encode())


L = core.lineage; R = list(core.fasta(core.DATA + "/bruleedb.fasta.gz")); ids = [f"BR{i:05d}" for i in range(1, len(R) + 1)]
w("bruleedb_vsearch.fasta.gz", (f">{h}\n{s}\n" for h, s in R))
w("bruleedb_dada2_toGenus.fasta.gz", (">" + ";".join(L(h)[:6]) + f";\n{s}\n" for h, s in R))
w("bruleedb_dada2_toSpecies.fasta.gz", (">" + ";".join(L(h)[:6] + [L(h)[6].split("_")[-1]]) + f";\n{s}\n" for h, s in R))
w("bruleedb_dada2_addSpecies.fasta.gz", (f">{h.split(';')[0]} {L(h)[6].replace('_', ' ')}\n{s}\n" for h, s in R))
w("bruleedb_qiime2_sequences.fasta.gz", (f">{i}\n{s}\n" for i, (h, s) in zip(ids, R)))
w("bruleedb_qiime2_taxonomy.tsv.gz", ["Feature ID\tTaxon\n"] + [f"{i}\t{'; '.join(h.split(';')[1:8])}\n" for i, (h, s) in zip(ids, R)])
if len(sys.argv) > 1:
    keep = set(R); w("bruleedb_with_primers.fasta.gz", (f">{h}\n{s}\n" for h, s in core.fasta(sys.argv[1]) if (h, s[18:-18]) in keep))
