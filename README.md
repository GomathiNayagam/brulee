# BRULEE

**B**asic **R**poA1 **U**tility for **L**ineage **E**numeration in **E**nvironments: a small pipeline and database for profiling **archaea** with the RNA polymerase gene *rpoA1* instead of 16S rRNA. From the author of [CUSTARD](https://github.com/uwyomagelab/custard), the pipeline for bacterial *rpoC*.

> **Status: early version (0.1.1).** Tested on simulated reads and computer PCR only. Laboratory tests have not been reported yet.

## Install
Needs Python 3.9+, [cutadapt](https://cutadapt.readthedocs.io), [vsearch](https://github.com/torognes/vsearch) and, for Illumina reads, R with [DADA2](https://benjjneb.github.io/dada2/).

```
git clone https://github.com/GomathiNayagam/brulee
pip install ./brulee
```

## Use
```
brulee run --reads folder/ --platform illumina --out results/
brulee run --reads folder/ --platform nanopore --out results/
```
One FASTQ file per sample for Nanopore, one `_R1`/`_R2` pair per sample for Illumina (2x150 or longer). Leave the primers on the reads.

| Output | Content |
|---|---|
| `species_table.tsv` | reads per species and sample |
| `sequences.tsv`, `sequences.fasta` | every archaeal sequence with its name and identity |
| `off_target.fasta` | algal, plant, bacterial and other products |
| `read_summary.tsv` | reads left after each step |

## What it does
1. **Trim:** keep reads with the primers and remove them.
2. **Clean:** DADA2 for Illumina; quality filter and cluster consensus for Nanopore.
3. **Check:** right length, in frame, no stop codon; algal, plant and bacterial products are set aside.
4. **Name:** compare with BRULEEdb. A name is given only down to the rank that the identity supports; the rest is `unknown` ([how the cutoffs were chosen](docs/calibration.md)).
5. **Report.**

## Primers (G-Arc270, about 267 bp)
| Name | Sequence (5'-3') | Versions |
|---|---|---|
| G-Arc270F | `GARGAYGAYHTNACNCAY` | 768 |
| G-Arc270R | `RAARTYNACNCKYTTNCC` | 2,048 |
| G-Arc270R2 | `GAARTYNRYNCKYTTNCC` | 4,096 |

Use the forward primer with **one** of the two reverse primers. Computer PCR, exact match (for R2 the first two letters may differ):

| GTDB r232 species | with R | with R2 |
|---|---|---|
| All archaea (10,122) | 71.2% | 86.3% |
| Genomes at least 90% complete (4,761) | 81.6% | 95.8% |
| Nanobdellota, DPANN (1,861) | 23.4% | 87.3% |
| Asgardarchaeota (400) | 68.8% | 69.0% |
| Bacteria (189,801) | 0.007% | 0.014% |

Green algae of lichens can give a product of about 455-620 bp. Cut the 267 bp band from a gel when algae are present.

## Compared with 16S rRNA
3,299 archaeal species of GTDB r232 with both markers available, 16S region of A519F/Arch915R (about 420 bp):

| Marker | Species that share a sequence with another species |
|---|---|
| 16S rRNA | 656 (20%) |
| rpoA1 (BRULEEdb 0.1.1) | 41 (1.2%) |
| Both markers | 17 (0.5%) |

16S uses one gene per species, rpoA1 all sequences in the database. BRULEEdb was cleaned of clear contamination; the 16S genes were used as GTDB provides them.

## Test on simulated reads
Done with version 0.1.0. Three simulated data sets, each with a two-species sample, a 12-species sample with algae and bacteria, and six species removed from the database.

| Reads | Known species found | Wrong species names | Abundance error (Bray-Curtis) |
|---|---|---|---|
| Illumina 2x150 | 42 of 42 | 0 | 0.002-0.017 |
| Illumina 2x250 | 42 of 42 | 0 | 0.001-0.020 |
| Nanopore (about 1% errors) | 42 of 42 | 0 | 0.000-0.034 |

Of the 18 species removed from the database, 17 were named correctly down to the genus, family or order reported. One got the name of a very similar species.

## Limits
- Simulated reads are easier than real ones.
- Nanopore: species closer than about 3% are merged into one cluster.
- About 2% of the database sequences contain a stretch similar to the reverse primer and may be cut short by the trimming step.
- 171 species share a sequence with another species.

## Database
Formatted files for vsearch, DADA2 and QIIME 2 are in [`database/`](database/).

## Licence
Code: MIT. Database: CC BY-SA 4.0 (from GTDB). Please also cite GTDB, ArchaeaHQ, cutadapt, vsearch and DADA2.
