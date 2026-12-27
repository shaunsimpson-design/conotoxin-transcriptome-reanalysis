# *Conus inscriptus* conotoxin repertoire: a reanalysis

Reanalysis of the first venom-gland transcriptome of the vermivorous cone snail *Conus inscriptus*, reported by
**Raju et al. (2026), *Marine Biotechnology* 28:119** ([doi:10.1007/s10126-026-10675-6](https://doi.org/10.1007/s10126-026-10675-6)),
with a comparison against the 34-species *Conus* transcriptome panel of
**Zheng et al. (2023), *BMC Genomics* 24:604** ([doi:10.1186/s12864-023-09689-4](https://doi.org/10.1186/s12864-023-09689-4)).

## Summary

Six findings, from a fresh assembly of the three *C. inscriptus* venom-gland libraries (PRJNA1181646).

**1. The assemblies are sound.** Each individual was subsampled to ~10M read pairs and assembled with Trinity 2.16.5:
61,782–83,063 transcripts, N50 1,484–1,650 bp — above the top of the Zheng et al. panel's N50 range (290–1,213 bp).
BUSCO (metazoa_odb10, complete+fragmented): 77.0% (CISE3), 73.8% (CISE1), 55.0% (CISE2); panel median 66.3%.

**2. A homology-based annotation gives ~35 conotoxin precursors per individual, not thousands.** TransDecoder predicted
12,664–19,362 proteins per individual. DIAMOND against a curated *Conus* conotoxin reference (7,391 sequences,
e < 1e-5): **35 hits in each individual**. The 27-superfamily pHMM of Peng et al. 2016 adds nothing (0 / 3 / 2 hits,
all already DIAMOND hits). The least assumption-laden number is transcript-level tblastn: 103 / 89 / 116 transcripts,
**162 distinct across all three at 90% identity**.

**3. The published 6,066 is the size of a short-cysteine-rich-ORF class, not a homology-filtered set.**
6,066 / 75,366 CDS = 8.0%. In our predicted proteomes, proteins ≤150 aa with ≥4 cysteines are 7.2%, 8.1% and 7.8% —
the same fraction, ~40× larger than the homology-supported precursor count.

**4. The pipeline recovers peptides actually found in the venom.** Rajesh et al. (2021) sequenced 11 novel venom
peptides (8 distinct after PTM normalization). **5 of 8 have a ≥93% identical precursor in the assemblies — 3 of them
exact** (In1746/1762, In1878, In1907/1891; E ≤ 5e-5). The pipeline is not blind to *C. inscriptus* conotoxins; the
discrepancy with 6,066 is a difference of definition, not of detection.

**5. Positive control — the same pipeline reproduces a panel count on another species.** Run identically on
*C. virgo* (SRR8195631, 10M pairs — Zheng et al. report **199** conotoxins, BUSCO 87.3%), the pipeline returns
**196 distinct transcripts** at the transcript level (149 at 90% nt identity) — 1.5% from the published number —
and 53 at the strict single-ORF protein level. *C. inscriptus* at the transcript level is 103 / 89 / 116 per
individual (162 pooled at 90% nt identity) — the panel median is 109 (range 34–282). The ~35 is the strictest
definition in the stack, not a limit on what the pipeline can see (`docs/results-stage3.md`).

**6. Caveats.** Libraries are 10M-pair subsamples (~12–25% of the published depth per individual); Trinity's in-silico
read normalisation was left on; TransDecoder keeps one ORF per transcript; ConoServer is offline, so the reference is a
curated UniProtKB substitute (7,391 sequences) plus the original Peng et al. 2016 pHMMs. CISE2 (SRR31304107) is the
weakest library (lowest BUSCO, smallest assembly).

---

## Figures

![Figure 1 — the same transcriptome, counted five ways](figures/fig1_definition_ladder.png)

**Figure 1 — the same transcriptome, counted five ways.** Each row is a definition of "conotoxin"; the grey band is
Zheng et al. 2023's 34-species range (34–282, median 109). *C. inscriptus* points are the median and range of the
three libraries; *C. virgo* is the Stage 3 positive control. (SVG: `figures/fig1_definition_ladder.svg`.)

![Figure 2 — C. inscriptus against the 34-species panel](figures/fig2_panel_rank.png)

**Figure 2 — *C. inscriptus* against the 34-species panel.** Zheng et al. 2023 Table 2 counts, with *C. virgo* (the
positive control) highlighted; the bottom two rows add *C. inscriptus* at the two definitions. (SVG:
`figures/fig2_panel_rank.svg`.)

![Figure 3 — positive control](figures/fig3_positive_control.png)

**Figure 3 — positive control: the same pipeline, published vs reproduced.** Dumbbell = transcript-level tblastn
result (the definition that matches Zheng et al. for *C. virgo*) to the published count. (SVG:
`figures/fig3_positive_control.svg`.)

All three are built from the tracked result files by `python3 scripts/make_figures.py`.

---

## The question

Raju et al. report 6,066 putative conotoxin genes from a single pooled venom-gland transcriptome
(259,828 transcripts, 75,366 CDS). In the Zheng et al. panel, the same tissue type across 34 *Conus* species yields
34–282 conotoxin genes per species (median 109). That is a ~20-fold gap at the upper end. How much of the reported
*C. inscriptus* repertoire survives a single, consistent annotation pipeline applied identically to both datasets, and
where does the species sit relative to the 34-species panel in conotoxin superfamily and orthogroup space?

A prior mass-spectrometry study of *C. inscriptus* venom from the same coast (Rajesh et al., 2021) gives 37 conotoxins,
11 sequenced de novo, providing an independent transcriptome-to-venom check that costs no new data.

## Data

| What | Accession | Notes |
|---|---|---|
| *C. inscriptus* venom-gland RNA-seq | [PRJNA1181646](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1181646) | 3 individuals (CISE1–CISE3), NovaSeq 6000 PE, ~89.8M read pairs, ~28.6 Gbp total |
| Reference panel (34 *Conus* species) | see `metadata/bmc2023_34species_panel.csv` | Zheng et al. 2023 Table S1 + Tables 1–2 |
| *C. inscriptus* venom MS | [PMC7938137](https://pmc.ncbi.nlm.nih.gov/articles/PMC7938137) | Rajesh et al. 2021: 37 conotoxins, 11 de novo sequences |
| COI barcodes for the sequenced specimens | GenBank PP825917, PP825807, PQ465280 | deposited by Raju et al. |

No assembled transcriptome was deposited with Raju et al. — the assembly has to be rebuilt.

## Status

- [x] Stage 0 — reference tables, candidate panel, analysis plan (`docs/plan.md`)
- [x] Stage 1a — download, trim (fastp), subsample to ~10M pairs per individual
- [x] Stage 1b — Trinity assembly + BUSCO for SRR31304108 (C+F 73.8%; see `docs/methods-log.md`)
- [x] Stage 1c — Trinity assembly + BUSCO for SRR31304106 and SRR31304107 (C+F 77.0% and 55.0%)
- [x] Stage 2 — annotation stack (curated UniProt reference + Peng 2016 pHMM) and filter funnel (`docs/results-stage2.md`)
- [x] Stage 3 — positive control: the same pipeline on a Zheng et al. 2023 panel species (*C. virgo*): 196 distinct transcripts vs 199 published (`docs/results-stage3.md`). OrthoFinder across a species panel was not run
- [x] Stage 4 — match the 11 MS-sequenced peptides against the precursor set (`docs/results-stage4.md`)

## Repository layout

```
README.md
docs/plan.md                        analysis plan, pipeline details, known blockers
docs/methods-log.md                 commands, versions, parameters and tool workarounds used
docs/results-stage2.md              conotoxin funnel: DIAMOND / pHMM / tblastn counts vs the 6,066 claim
docs/results-stage4.md              MS-sequenced venom peptides matched to precursors in the assemblies
docs/results-stage3.md              positive control: identical pipeline on C. virgo (196 transcripts vs 199 published)
docs/supplementary-request-email.md draft request to the corresponding author for the Raju et al. tables
scripts/fetch_ena_parallel.py       parallel ranged ENA downloader (+ NCBI SRA fallback)
scripts/make_figures.py             builds Figures 1–3 from the tracked results
figures/                            Figures 1–3 as SVG + PNG
metadata/bmc2023_34species_panel.csv  Zheng et al. 2023 panel: BioProject, tissue, unigenes, N50, BUSCO, conotoxins
metadata/samples_inscriptus.csv     the three SRA runs and per-run read counts
reference/uniprot_conotoxin_curated_conus.fasta  curated Conus conotoxin reference (7,391 seqs, ConoServer substitute)
reference/peng2016_phmm/            the 27 superfamily pHMMs of Peng et al. 2016
reference/rajesh2021_ms_peptides.csv  venom peptides from Rajesh et al. 2021, PTM-normalized
```

## Known caveats

- **ConoServer is down** (checked Dec 2026). The 2023 annotation stack cannot be reproduced verbatim; the reference is
  a curated UniProtKB substitute (7,391 sequences; `reference/uniprot_conotoxin_curated_conus.fasta`) plus the
  original Peng et al. 2016 pHMMs, and that substitution is stated in `docs/methods-log.md` §7.
- **Read depth**: our per-individual libraries are 10M-pair subsamples of the 89.8M pairs; full-depth assemblies
  could add rare precursors, but not a 40-fold change.
- **Raju et al. supplementary tables could not be downloaded** — Springer Nature's CDN returns HTTP 503 for its
  whole domain (re-checked 26 Dec 2026), the paper is not open access and has no PMC copy. A background probe
  keeps retrying; a draft request to the corresponding author is in `docs/supplementary-request-email.md`. The
  per-gene comparison of their 6,066 list against this reference remains outstanding.
- **Tissue confound in the panel**: several species have non-venom or multi-tissue libraries. Comparisons are reported
  with and without those species.
- **The Stage 3 positive control is one species, one library**: *C. virgo* SRR8195631, 10M pairs, BUSCO 60.0%
  (Zheng et al. pooled two libraries, 87.3%). The check is a magnitude match (196 vs 199), not a replication of
  their procedure; caveats in `docs/results-stage3.md`.
- **Read depth does not explain the panel spread** (conotoxin count vs BUSCO r = −0.19, vs unigenes r = −0.39), so a
  high *C. inscriptus* count must be traced to a specific filter step rather than attributed to sequencing depth.
- **PTM notation in the 2021 MS table** uses `O` (hydroxyproline), `Z` (pyroglutamate) and `-NH2` (amidation);
  normalize before matching.

## References

- Raju K, Kathirvelpandian A, Sudhagar A, Murali S, Ajith Kumar TT. De novo Transcriptome Assembly of the Venom Gland
  of *Conus inscriptus* Provides Insights into its Conotoxin Repertoire. *Mar Biotechnol* **28**, 119 (2026).
- Zheng J-W, Lu Y, Yang Y-F, et al. Systematic dissection of genomic features determining the vast diversity of
  conotoxins. *BMC Genomics* **24**, 604 (2023).
- Rajesh RP, et al. Mass spectrometric identification and de novo sequencing of novel conotoxins from vermivorous
  cone snail (*Conus inscriptus*). *Saudi J Biol Sci* **28**(3), 1582–1595 (2021).
