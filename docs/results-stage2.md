# Stage 2 results — how many conotoxin genes are in the C. inscriptus venom-gland transcriptome?

All numbers at e/E < 1e-5. Ten million read pairs per individual; assemblies from Trinity 2.16.5.

| step | SRR31304106 (CISE3) | SRR31304107 (CISE2) | SRR31304108 (CISE1) |
|---|---|---|---|
| Trinity transcripts | 78,756 | 61,782 | 83,063 |
| TransDecoder proteins | 19,070 | 12,664 | 19,362 |
| DIAMOND vs curated conotoxin reference | 35 | 35 | 35 |
| Peng 2016 pHMM (27 superfamily models) | 0 | 3 | 2 |
| union DIAMOND ∪ HMM | 35 | 35 | 35 |
| tblastn, transcript level (all frames) | 103 | 89 | 116 |
| proteins <=150 aa with >=4 Cys | 1,381 (7.2%) | 1,027 (8.1%) | 1,512 (7.8%) |

- All HMM hits are already DIAMOND hits; the HMM adds nothing on these proteomes.
- Pooled tblastn transcripts: 308 sequences -> **162 distinct at 90% nucleotide identity** (CD-HIT-EST), 277 at 99%.
- Raju et al. 2026 claim: 6,066 conotoxin genes out of 75,366 CDS = **8.0%**; our <=150 aa / >=4 Cys class is
  7.2-8.1% of predicted proteins, i.e. the same fraction.

## Interpretation

Homology-defined conotoxin precursors in this transcriptome: **~35 per individual (162 distinct transcripts
across three individuals, 90% identity)**. The published 6,066 is ~40x larger and is about the size of the entire
short-cysteine-rich-ORF class, consistent with a cysteine-framework classifier rather than a homology filter.
Caveats: our per-individual data are 10M-pair subsamples (~12-25% of the published read depth per individual),
and TransDecoder keeps one ORF per transcript; the tblastn row is the least assumption-laden number.
