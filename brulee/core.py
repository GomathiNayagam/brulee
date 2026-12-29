"""BRULEE steps: trim -> clean -> check -> name -> report."""
import collections, glob, gzip, os, re, shutil, subprocess, sys

FWD, REV = "GARGAYGAYHTNACNCAY", "RAARTYNRYNCKYTTNCC"      # REV covers G-Arc270R and G-Arc270R2 (same site)
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
CUTS = {"species": 98.5, "genus": 92.0, "family": 85.0, "order": 80.0, "class": 80.0, "phylum": 75.0, "domain": 65.0}   # % identity; measured by hiding each species from the database (docs/calibration.md)
LEN = (204, 264)                                            # length without primers; the usual length is 231
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
_C = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def rc(s): return s[::-1].translate(_C)


def sh(cmd):
    p = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    if p.returncode: sys.exit(f"brulee: {cmd[0]} failed\n{p.stderr[-2000:]}")
    return p.stdout


def fasta(path):
    h, s = None, []
    for l in (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)):
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:].strip(), []
        else: s.append(l.strip().upper())
    if h is not None: yield h, "".join(s)


def write_fasta(path, items):
    with open(path, "w") as f: f.writelines(f">{h}\n{s}\n" for h, s in items)


def count_reads(path):
    with (gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")) as f: return sum(1 for _ in f) // 4


def find_samples(folder, platform):
    """{sample: [files]}; Illumina files are paired by _R1 / _R2 (or _1 / _2)"""
    fs = sorted(f for e in ("fastq", "fq", "fastq.gz", "fq.gz") for f in glob.glob(os.path.join(folder, "*." + e))); out = {}
    if platform == "nanopore": return {re.sub(r"\.(fastq|fq)(\.gz)?$", "", os.path.basename(f)): [f] for f in fs}
    for f in fs:
        m = re.match(r"(.+?)(?:_S\d+)?(?:_L\d{3})?_R?1(?:_001)?\.(?:fastq|fq)(?:\.gz)?$", os.path.basename(f))
        if not m: continue
        mate = re.sub(r"_(R?)1((?:_001)?\.(?:fastq|fq)(?:\.gz)?)$", r"_\g<1>2\2", f)
        if mate not in fs: sys.exit(f"brulee: no second read file for {f}")
        if m[1] in out: sys.exit(f"brulee: two files give the same sample name '{m[1]}'; rename one")
        out[m[1]] = [f, mate]
    return out


def coding_ok(s):
    """right length, in frame, no stop codon (the first letter after the forward primer starts a codon)"""
    return LEN[0] <= len(s) <= LEN[1] and len(s) % 3 == 0 and not any(s[i:i + 3] in ("TAA", "TAG", "TGA") for i in range(0, len(s), 3)) and "N" not in s


# 1. trim -------------------------------------------------------------------------------------------------
def trim(samples, platform, out, threads):
    os.makedirs(out, exist_ok=True); track = {}; f, r = FWD, REV
    for s, files in samples.items():
        base = ["cutadapt", "-j", threads, "-e", "0.12", "-O", "16", "--discard-untrimmed", "-m", "50", "--quiet"]
        if platform == "illumina":
            o = [f"{out}/{s}_R{i}.fastq.gz" for i in (1, 2)]
            sh(base + ["-g", f"{f};required...{rc(r)};optional", "-G", f"{r};required...{rc(f)};optional", "-o", o[0], "-p", o[1]] + files)
        else:
            o = [f"{out}/{s}.fastq.gz"]; sh(base + ["--revcomp", "-g", f"{f};required...{rc(r)};required", "-o", o[0]] + files)
        track[s] = {"input": count_reads(files[0]), "both_primers": count_reads(o[0])}
    return track


# 2. clean ------------------------------------------------------------------------------------------------
def clean_illumina(tmp, track, threads, max_ee, min_overlap):
    if not any(t["both_primers"] for t in track.values()): sys.exit("brulee: no read has both primers. Is this G-Arc270 data?")
    sh(["Rscript", os.path.join(os.path.dirname(__file__), "dada2.R"), f"{tmp}/trimmed", f"{tmp}/asv.tsv", f"{tmp}/track.tsv", threads, max_ee, min_overlap])
    counts = collections.defaultdict(dict)
    for l in list(open(f"{tmp}/asv.tsv"))[1:]: q, s, n = l.rstrip("\n").split("\t"); counts[q][s] = int(n)
    h, *rows = [l.rstrip("\n").split("\t") for l in open(f"{tmp}/track.tsv")]
    for x in rows: track[x[0]].update({k: int(v) for k, v in zip(h[1:], x[1:])})
    return counts


def clean_nanopore(tmp, track, threads, min_q, cluster_id, min_size):
    """quality filter, then cluster all samples together and use the consensus of each cluster (single reads have too many errors)"""
    reads = []
    for s in track:
        k = 0
        with gzip.open(f"{tmp}/trimmed/{s}.fastq.gz", "rt") as f:
            while True:
                h, q, _, w = (f.readline().rstrip("\n") for _ in range(4))
                if not h: break
                err = sum(10 ** (-(ord(c) - 33) / 10) for c in w) / max(1, len(w))
                if err <= 10 ** (-min_q / 10) and len(q) <= 1000: k += 1; reads.append((err, f"{s}|{k}", q))
        track[s]["filtered"] = k
    if not reads: sys.exit("brulee: no reads left after quality filtering")
    write_fasta(f"{tmp}/all.fa", ((h, q) for _, h, q in sorted(reads)))      # best reads first, so they start the clusters
    sh(["vsearch", "--cluster_smallmem", f"{tmp}/all.fa", "--usersort", "--id", cluster_id, "--iddef", "1", "--strand", "plus", "--consout", f"{tmp}/cons.fa", "--uc", f"{tmp}/clusters.uc", "--minseqlength", "50", "--threads", threads, "--quiet"])
    cons = [s for _, s in fasta(f"{tmp}/cons.fa")]; counts = collections.defaultdict(collections.Counter); size = collections.Counter(); mem = []
    for l in open(f"{tmp}/clusters.uc"):
        x = l.split("\t")
        if x[0] in "SH": mem.append((int(x[1]), x[8].rsplit("|", 1)[0])); size[int(x[1])] += 1
    good = {i for i in range(len(cons)) if size[i] >= min_size and coding_ok(cons[i])}; move = {}      # clusters broken by an inserted or lost letter join the near-identical intact cluster
    if good:
        write_fasta(f"{tmp}/good.fa", ((str(i), cons[i]) for i in good)); write_fasta(f"{tmp}/bad.fa", ((str(i), c) for i, c in enumerate(cons) if i not in good))
        if os.path.getsize(f"{tmp}/bad.fa"): move = {int(q): int(max(t, key=lambda x: size[int(x)])) for q, (_, t) in search(f"{tmp}/bad.fa", f"{tmp}/good.fa", 0.96, threads, tmp).items()}
    for s in track: track[s]["in_clusters"] = 0
    for c, s in mem:
        c = move.get(c, c)
        if size[c] >= min_size: counts[cons[c]][s] += 1; track[s]["in_clusters"] += 1
    return counts


# 3. check + 4. name --------------------------------------------------------------------------------------
def search(query, db, min_id, threads, tmp):
    """{query: (best identity, [headers with that identity])}"""
    o = f"{tmp}/hits.tsv"; best = {}
    sh(["vsearch", "--usearch_global", query, "--db", db, "--id", min_id, "--iddef", "1", "--strand", "plus", "--maxaccepts", "0", "--maxrejects", "0", "--query_cov", "0.8", "--minseqlength", "50",
        "--userfields", "query+target+id", "--userout", o, "--threads", threads, "--quiet"])
    for l in open(o):
        q, t, i = l.rstrip("\n").split("\t"); i = float(i)
        if q not in best or i > best[q][0]: best[q] = (i, [t])
        elif i == best[q][0]: best[q][1].append(t)
    return best


def lineage(header): return [x.split("__", 1)[1] for x in header.split(";")[1:8]]


def assign(identity, headers):
    """shared lineage of all equally good hits, cut at the rank the identity supports; the rest is 'unknown'"""
    H = [lineage(h) for h in headers]; out = []
    for k, r in enumerate(RANKS):
        if identity < CUTS[r] or len({tuple(h[:k + 1]) for h in H}) > 1: break
        out.append(H[0][k])
    tie = sorted({h[6] for h in H}) if identity >= CUTS["species"] else []
    return out + ["unknown"] * (7 - len(out)), tie if len(tie) > 1 else []


def classify(counts, tmp, threads, db=None, indels=False):
    """indels=True (nanopore): a sequence of the right length that is close to a known archaeon is kept, and flagged, even if its reading frame is broken"""
    seqs = sorted(counts, key=lambda q: (-sum(counts[q].values()), q)); ids = {f"q{i}": q for i, q in enumerate(seqs)}; res = {}
    write_fasta(f"{tmp}/q.fa", ids.items()); write_fasta(f"{tmp}/db.fa", fasta(db or f"{DATA}/bruleedb.fasta.gz"))
    arc = search(f"{tmp}/q.fa", f"{tmp}/db.fa", CUTS["domain"] / 100, threads, tmp); dec = search(f"{tmp}/q.fa", f"{DATA}/decoys.fasta", 0.7, threads, tmp)
    for i, q in ids.items():
        a, d = arc.get(i, (0, [])), dec.get(i, (0, []))
        if d[0] > a[0]: res[q] = dict(group=d[1][0].split(";")[0], identity=d[0], tax=None, tie=[], flag="")
        elif indels and not coding_ok(q) and a[0] >= CUTS["genus"] and LEN[0] <= len(q) <= LEN[1]: t, tie = assign(*a); res[q] = dict(group="archaea", identity=a[0], tax=t, tie=tie, flag="frame_error")
        elif not coding_ok(q): res[q] = dict(group="broken_archaeal" if a[0] >= CUTS["phylum"] else "other", identity=a[0], tax=None, tie=[], flag="")
        elif a[0]: t, tie = assign(*a); res[q] = dict(group="archaea", identity=a[0], tax=t, tie=tie, flag="")
        else: res[q] = dict(group="unknown_coding", identity=0, tax=None, tie=[], flag="")
    return seqs, res


# 5. report -----------------------------------------------------------------------------------------------
def report(seqs, res, counts, track, out):
    S = list(track); arc = [q for q in seqs if res[q]["group"] == "archaea"]; off = [q for q in seqs if res[q]["group"] != "archaea"]
    with open(f"{out}/sequences.tsv", "w") as f, open(f"{out}/sequences.fasta", "w") as g:
        f.write("\t".join(["id", *RANKS, "identity", "equal_species", "flag", *S]) + "\n")
        for i, q in enumerate(arc, 1):
            r = res[q]; f.write("\t".join([f"ARC{i:04d}", *r["tax"], f"{r['identity']:.1f}", "|".join(r["tie"]), r["flag"], *(str(counts[q].get(s, 0)) for s in S)]) + "\n"); g.write(f">ARC{i:04d}\n{q}\n")
    tab = collections.defaultdict(collections.Counter)
    for q in arc:
        for s, n in counts[q].items(): tab[tuple(res[q]["tax"])][s] += n
    with open(f"{out}/species_table.tsv", "w") as f:
        f.write("\t".join([*RANKS, *S]) + "\n")
        for t in sorted(tab, key=lambda t: -sum(tab[t].values())): f.write("\t".join([*t, *(str(tab[t][s]) for s in S)]) + "\n")
    write_fasta(f"{out}/off_target.fasta", ((f"OFF{i:04d};{res[q]['group']};length={len(q)};reads={sum(counts[q].values())}", q) for i, q in enumerate(off, 1)))
    for q in seqs:
        for s, n in counts[q].items(): k = res[q]["group"]; track[s][k] = track[s].get(k, 0) + n
    cols = ["input", "both_primers", "filtered", "merged", "non_chimeric", "in_clusters", "archaea", "broken_archaeal", "alga", "plant", "bacterium", "other", "unknown_coding"]
    cols = [c for c in cols if any(c in track[s] for s in S) or c == "archaea"]
    with open(f"{out}/read_summary.tsv", "w") as f:
        f.write("\t".join(["sample", *cols]) + "\n"); f.writelines("\t".join([s, *(str(track[s].get(c, 0)) for c in cols)]) + "\n" for s in S)


def run(a):
    need = ["cutadapt", "vsearch"] + (["Rscript"] if a.platform == "illumina" else []); miss = [x for x in need if not shutil.which(x)]
    if miss: sys.exit("brulee: please install " + ", ".join(miss))
    samples = find_samples(a.reads, a.platform)
    if not samples: sys.exit(f"brulee: no FASTQ files found in {a.reads}")
    if os.path.exists(f"{a.out}/species_table.tsv") and not a.force: sys.exit(f"brulee: {a.out} already has results; use --force to replace them")
    tmp = f"{a.out}/tmp"; shutil.rmtree(tmp, ignore_errors=True); os.makedirs(tmp); print(f"{len(samples)} sample(s)"); print("1/5 trim")
    track = trim(samples, a.platform, f"{tmp}/trimmed", a.threads); print("2/5 clean")
    counts = clean_illumina(tmp, track, a.threads, a.max_ee, a.min_overlap) if a.platform == "illumina" else clean_nanopore(tmp, track, a.threads, a.min_q, a.cluster_id, a.min_size); print("3/5 check, 4/5 name")
    seqs, res = classify(counts, tmp, a.threads, a.db, a.platform == "nanopore"); print("5/5 report"); report(seqs, res, counts, track, a.out)
    if not a.keep_tmp: shutil.rmtree(tmp)
    print(open(f"{a.out}/read_summary.tsv").read())
