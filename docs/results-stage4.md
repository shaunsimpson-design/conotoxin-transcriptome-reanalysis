# Stage 4 — do the MS-sequenced venom peptides have precursors in the assemblies?

Queries: Rajesh et al. 2021 Table 1 (PMC7938137), 15 sequences (11 novel + 4 comparators), normalized
O→P (hydroxyproline), Z→Q (N-terminal pyroglutamate), C-terminal amidation stripped
(`reference/rajesh2021_ms_peptides.csv`). After normalization 11 unique sequences were searched.
Search: tblastn, word_size 2, E ≤ 10, against the three Trinity assemblies
(`results/ms_match/<acc>_vs_peptides.tsv`). Only alignments ≥12 aa and ≥85% identity are interpreted;
the 7–9 aa contryphans match by chance and are not interpretable.

Best hit per unique query (all individuals pooled):

| query (MS peptide) | superfamily | best individual | transcript | identity | alignment | E |
|---|---|---|---|---|---|---|
| In1746 (== In1762 after norm.) | M | SRR31304106 | TRINITY_DN4555_c0_g2_i1 | **100%** | 15/15 | 4.6e-5 |
| In1878 | A | SRR31304106 | TRINITY_DN1633_c0_g2_i2 | **100%** | 17/17 | 6.5e-7 |
| In1907 (== In1891) | A | SRR31304107 | TRINITY_DN5024_c0_g1_i1 | **100%** | 17/17 | 6.8e-7 |
| In1874 (== In1857) | A | SRR31304107 | TRINITY_DN5024_c0_g1_i1 | 94.1% | 17/17 | 1.4e-6 |
| In1696 | M | SRR31304106 | TRINITY_DN4555_c0_g2_i1 | 93.3% | 15/15 | 3.5e-4 |
| In1761 | A | SRR31304107 | TRINITY_DN5024_c0_g1_i1 | 64.7% | 17/17 | 0.01 |
| In1172 / In896 | contryphan | — | (chance-level only) | — | 5–7 aa | >1 |

## What this shows

- The 11 novel MS peptides are 8 distinct sequences after PTM normalization. **5 of 8 have a precursor at
  ≥93% identity** in the assemblies: 3 exact (In1746/1762, In1878, In1907/1891) and 2 at 93–94% (In1696,
  In1874/1857). In1761 is found at 65%. Contryphans are too short to judge.
- All matching transcripts are members of the curated-reference tblastn hit set (103/89/116 transcripts per
  individual).
- The exact matches sit in SRR31304106 (A: DN1633_c0_g2_i2; M: DN4555_c0_g2_i1) and SRR31304107
  (A: DN5024_c0_g1_i1); SRR31304108 (CISE1) has only a related A-superfamily precursor,
  DN788_c0_g1_i1 (76% to Lo1a; 65–71% to the In1874/1878/1907 group; 56% to In1761) — individual variation
  and/or lower assembly completeness (BUSCO C+F 73.8% vs 77.0% for CISE3).

## Conclusion

The assembled transcriptome does encode the peptides found by mass spectrometry. The homology-based pipeline
is therefore not blind to C. inscriptus conotoxins; the gap between ~35 precursors per individual (162 distinct
transcripts across three) and the 6,066 reported by Raju et al. is a difference of definition, not of detection.
