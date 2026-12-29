# How the identity cutoffs were chosen

Measured on BRULEEdb 0.1.0 (11,639 sequences); 0.1.1 has 26 entries fewer.

Every database sequence was searched against the database with its own species hidden. This imitates an unknown species. The table shows how often the best remaining hit has the right name.

| Identity of the best hit | Sequences | Phylum | Class | Order | Family | Genus |
|---|---|---|---|---|---|---|
| 99.5-100% | 425 | 97.4 | 96.7 | 95.3 | 87.5 | 68.9 |
| 98-99.5% | 666 | 98.6 | 98.5 | 98.3 | 96.8 | 90.1 |
| 97-98% | 847 | 99.9 | 99.9 | 99.9 | 99.2 | 94.8 |
| 95-97% | 1,183 | 99.9 | 99.9 | 99.8 | 97.4 | 93.2 |
| 92-95% | 1,992 | 99.9 | 99.9 | 99.7 | 94.6 | 87.2 |
| 90-92% | 1,258 | 99.8 | 99.4 | 98.7 | 95.4 | 84.7 |
| 85-90% | 2,733 | 99.7 | 99.3 | 97.8 | 90.7 | 64.5 |
| 80-85% | 2,009 | 98.5 | 96.7 | 92.3 | 71.9 | 40.8 |
| 75-80% | 370 | 88.4 | 82.7 | 69.5 | 46.5 | 21.1 |

Cutoffs used: species 98.5%, genus 92%, family 85%, order and class 80%, phylum 75%.

**Species names can be wrong for new species.** For 7.2% of the sequences, another species is at least 98.5% identical. If such a species is missing from the database, it gets its neighbour's name.
