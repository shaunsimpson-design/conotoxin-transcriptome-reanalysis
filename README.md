# *Conus inscriptus* conotoxin repertoire: a reanalysis

Reanalysis of the first venom-gland transcriptome of the vermivorous cone snail *Conus inscriptus*, reported by
**Raju et al. (2026), *Marine Biotechnology* 28:119** ([doi:10.1007/s10126-026-10675-6](https://doi.org/10.1007/s10126-026-10675-6)),
with a comparison against the 34-species *Conus* transcriptome panel of
**Zheng et al. (2023), *BMC Genomics* 24:604** ([doi:10.1186/s12864-023-09689-4](https://doi.org/10.1186/s12864-023-09689-4)).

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
- [ ] Stage 3 — OrthoFinder on a scoped panel (8–10 species)
- [x] Stage 4 — match the 11 MS-sequenced peptides against the precursor set (`docs/results-stage4.md`)

## Repository layout

```
README.md
docs/plan.md                        analysis plan, pipeline details, known blockers
docs/methods-log.md                 commands, versions, parameters and tool workarounds used
metadata/bmc2023_34species_panel.csv  Zheng et al. 2023 panel: BioProject, tissue, unigenes, N50, BUSCO, conotoxins
metadata/samples_inscriptus.csv     the three SRA runs and per-run read counts
```

## Known caveats

- **ConoServer is down** (checked Dec 2026). The 2023 annotation stack cannot be reproduced verbatim; a substitute
  reference set (UniProtKB, NCBI) will be documented and the substitution stated.
- **Tissue confound in the panel**: several species have non-venom or multi-tissue libraries. Comparisons are reported
  with and without those species.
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
