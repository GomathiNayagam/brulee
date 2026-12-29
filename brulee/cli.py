import argparse, gzip, os
from . import __version__, core


def main(argv=None):
    p = argparse.ArgumentParser(prog="brulee", description="Archaeal profiling with the rpoA1 amplicon G-Arc270"); p.add_argument("--version", action="version", version=__version__); s = p.add_subparsers(dest="cmd", required=True)
    r = s.add_parser("run", help="reads to species table"); r.add_argument("--reads", required=True, help="folder with FASTQ files, one sample per file (nanopore) or file pair (illumina)")
    r.add_argument("--platform", required=True, choices=["illumina", "nanopore"]); r.add_argument("--out", required=True); r.add_argument("--threads", type=int, default=4); r.add_argument("--db", help="other database: FASTA without primers, same header format as the built-in one")
    r.add_argument("--max-ee", type=float, default=2, help="illumina: expected errors allowed per read"); r.add_argument("--min-overlap", type=int, default=20, help="illumina: overlap of the read pair")
    r.add_argument("--min-q", type=float, default=15, help="nanopore: lowest mean read quality"); r.add_argument("--cluster-id", type=float, default=0.97, help="nanopore: cluster identity"); r.add_argument("--min-size", type=int, default=5, help="nanopore: smallest cluster kept")
    r.add_argument("--force", action="store_true"); r.add_argument("--keep-tmp", action="store_true")
    d = s.add_parser("db", help="write the database for other tools"); d.add_argument("--format", required=True, choices=["vsearch", "dada2_genus", "dada2_species"]); d.add_argument("--out", required=True)
    a = p.parse_args(argv)
    if a.cmd == "run": return core.run(a)
    with open(a.out, "w") as f:
        for h, q in core.fasta(os.path.join(core.DATA, "bruleedb.fasta.gz")):
            t = core.lineage(h); f.write(f">{h if a.format == 'vsearch' else ';'.join(t[:6] + ([t[6].split('_')[-1]] if a.format == 'dada2_species' else [])) + ';'}\n{q}\n")


if __name__ == "__main__": main()
