# BRULEEdb 0.1.1

rpoA1 amplicon sequences of archaea, 11,613 entries, 8,929 of the 10,122 archaeal species in GTDB r232. Primers are removed, except in the last file.

| File | For |
|---|---|
| `bruleedb_vsearch.fasta.gz` | vsearch, BLAST; also the format BRULEE reads |
| `bruleedb_dada2_toGenus.fasta.gz`, `bruleedb_dada2_toSpecies.fasta.gz` | DADA2 `assignTaxonomy` |
| `bruleedb_dada2_addSpecies.fasta.gz` | DADA2 `addSpecies` |
| `bruleedb_qiime2_sequences.fasta.gz`, `bruleedb_qiime2_taxonomy.tsv.gz` | QIIME 2 import (unzip first) |
| `bruleedb_with_primers.fasta.gz` | sequences including both primer sites |

**Sources.** All archaeal genomes of GTDB r232 (22,343; one could not be downloaded) and ArchaeaHQ v1.0 (21,644 genomes). ArchaeaHQ genomes outside GTDB r232 were used only when they match a GTDB species representative (skani: ANI >= 95%, aligned share >= 50%): 1,626 of 4,513. Names follow GTDB r232.

**Rule.** Forward primer exact; reverse primer exact in its last 16 letters. Kept: 240-300 bases with primers, in frame, no stop codon, no unknown letter, and a match to archaeal rpoA1 protein.

**Cleaning in 0.1.1.** In 0.1.0, 43 sequences occurred in more than one genus, which usually means a contaminated genome. Each was compared with the other members of both groups. 26 entries that clearly belonged to the other group were removed. Every decision is listed in [`docs/shared_between_genera.tsv`](../docs/shared_between_genera.tsv).

**Known limits**
- 171 species share a sequence with another species, so they cannot be told apart. BRULEE lists them in `equal_species`.
- 17 sequences still occur in two genera (one of them in two phyla) because the evidence was not clear enough to remove either entry. BRULEE names them only down to the shared rank.
- 2,887 ArchaeaHQ genomes without a close GTDB species are not included.

**Licence.** CC BY-SA 4.0, because the taxonomy comes from GTDB (CC BY-SA 4.0). Please cite GTDB and [ArchaeaHQ](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.001884).
