"""Simulated reads with known truth. simulate(outdir, seed) writes ill150/, ill250/, nano/, truth.tsv and db_hidden.fasta (database without the 'new' species)."""
import collections, gzip, os, random
from brulee import core
I = dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", N="ACGT", K="GT", H="ACT")


def simulate(out, seed=1, depth=6000, nano_depth=3000):
    g = random.Random(seed); db = [(h, s) for h, s in core.fasta(os.path.join(core.DATA, "bruleedb.fasta.gz"))]; sp = collections.defaultdict(list)
    for h, s in db: sp[core.lineage(h)[6]].append((h, s))
    uniq = collections.Counter(s for _, s in db); ok = sorted(k for k, v in sp.items() if uniq[v[0][1]] == 1); dec = [(h, s) for h, s in core.fasta(os.path.join(core.DATA, "decoys.fasta"))]
    by = collections.defaultdict(list)
    for k in ok: by[core.lineage(sp[k][0][0])[1]].append(k)
    ph = sorted(by, key=lambda p: -len(by[p]))[:12]; known = [g.choice(by[p]) for p in ph]; rest = [k for k in ok if k not in known]; new = g.sample(rest, 6)
    fecal = [("Methanocatella_smithii", 95), ("Methanomassiliicoccus_A_intestinalis", 5)]; truth = {"fecal": [(sp[k][0], w) for k, w in fecal], "soil": [(sp[k][0], 2 ** g.uniform(0, 4)) for k in known], "new": [(sp[k][0], 10) for k in new]}
    alga = [x for x in dec if x[0].startswith("alga")]; bact = [x for x in dec if x[0].startswith("bacterium") and 200 < len(x[1]) < 270]; truth["soil"] += [(alga[0], 12), (alga[3], 8), (bact[0], 5)]
    prim = lambda p: "".join(g.choice(I[c]) for c in p); os.makedirs(out, exist_ok=True)
    for d in ("ill150", "ill250", "nano"): os.makedirs(f"{out}/{d}", exist_ok=True)
    junk = lambda n: "".join(g.choice("ACGT") for _ in range(n))
    def ill(s):                                                      # quality falls along the read; errors follow the quality
        q = [max(12, min(38, int(g.gauss(37 - 9 * (i / len(s)) ** 2, 1.5)))) for i in range(len(s))]; return "".join(g.choice("ACGT".replace(c, "")) if g.random() < 10 ** (-x / 10) else c for c, x in zip(s, q)), "".join(chr(33 + x) for x in q)
    def ont(s):
        o = []
        for i, c in enumerate(s):
            e = .008 + (.03 if i > 3 and s[i - 4:i + 1] == c * 5 else 0); r = g.random()
            if r < e * .4: continue
            o.append(g.choice("ACGT") if r < e * .75 else c)
            if e * .75 <= r < e: o.append(g.choice("ACGT"))
        s = "".join(o); return s, "".join(chr(33 + max(8, min(40, int(g.gauss(22, 4))))) for _ in s)
    T = open(f"{out}/truth.tsv", "w")
    for name, mix in truth.items():
        tot = sum(w for _, w in mix)
        for (h, _), w in mix: T.write(f"{name}\t{h}\t{w / tot:.5f}\n")
        pick = lambda: core.FWD and g.choices(mix, [w for _, w in mix])[0][0][1]
        amp = lambda: prim(core.FWD) + pick() + core.rc(prim("RAARTYNRYNCKYTTNCC"))
        for L in (150, 250):
            with gzip.open(f"{out}/ill{L}/{name}_S1_L001_R1_001.fastq.gz", "wt") as a, gzip.open(f"{out}/ill{L}/{name}_S1_L001_R2_001.fastq.gz", "wt") as b:
                for i in range(depth):
                    s = amp() if g.random() > .02 else junk(270)
                    for f, x in ((a, s + "AGATCGGAAGAGC" + junk(200)), (b, core.rc(s) + "AGATCGGAAGAGC" + junk(200))): y, q = ill(x[:L]); f.write(f"@{name}{i}\n{y}\n+\n{q}\n")
        with gzip.open(f"{out}/nano/{name}.fastq.gz", "wt") as f:
            for i in range(nano_depth): s = amp() if g.random() > .02 else junk(270); y, q = ont(s if g.random() < .5 else core.rc(s)); f.write(f"@{name}{i}\n{y}\n+\n{q}\n")
    T.close(); core.write_fasta(f"{out}/db_hidden.fasta", ((h, s) for h, s in db if core.lineage(h)[6] not in new)); return truth
