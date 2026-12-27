# Conus inscriptus conotoxin reanalysis — analysis plan

Status: repository created Dec 2026. Stages 0–4 done — see `README.md` for the status list and summary of findings,
`docs/results-stage2.md` (annotation funnel), `docs/results-stage3.md` (positive control on *C. virgo*) and
`docs/results-stage4.md` (MS peptide match). Outstanding: Raju et al. 2026 supplementary tables (Springer CDN
returning 503; draft request in `docs/supplementary-request-email.md`).

## Why this is worth doing
- Raju et al. 2026 (Mar Biotechnol 28:119, doi:10.1007/s10126-026-10675-6) report the first C. inscriptus
  venom-gland transcriptome: 179.6M reads, 259,828 transcripts, 75,366 CDS, 6,066 putative conotoxin genes.
- Zheng et al. 2023 (BMC Genomics, doi:10.1186/s12864-023-09689-4) report 34 Conus transcriptomes with
  34-282 conotoxins per species (median 109). 6,066 is ~20x the panel maximum.
- Prior MS study of C. inscriptus venom: Rajesh et al. 2021, Saudi J Biol Sci (PMC7938137), Tamil Nadu coast;
  37 conotoxins, 11 sequenced de novo (Table 1). Enables transcriptome <-> proteome check for free.

## Data
- PRJNA1181646: three C. inscriptus venom-gland libraries, three individuals.
  CISE1 SRR31304108 (~21.2M pairs, 6.7 Gbp)
  CISE2 SRR31304107 (~34.5M pairs, 10.9 Gbp)
  CISE3 SRR31304106 (~34.1M pairs, 10.9 Gbp)
  NovaSeq 6000, paired-end, ~13.5 GB fastq.gz total. No assembly deposited (COI only: PP825917, PP825807, PQ465280).
- Panel data: bmc2023_34species_panel.csv in this folder (species, BioProject, tissue, unigenes, N50, BUSCO, conotoxin count).
- C. inscriptus is absent from the 34-species panel -> would be species #35.
- C. inscriptus: vermivorous (polychaetes), subgenus Phasmoconus, Indo-West Pacific.

## Pipeline to mirror (Zheng et al. 2023)
Trimmomatic (LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:80) -> Trinity 2.6.6
(--min_kmer_cov 2 --min_glue 3 --no_normalize_reads) -> Corset 1.09 (unigenes) -> DIAMOND vs ConoServer (-e 1e-5)
+ conotoxin profile HMM (HMMER -E 1e-5 --domE 1e-5) -> merge + dedup -> manual curation vs NR -> ConoPrec domains
-> OrthoFinder 2.2.1 (91 orthogroups) -> Ka/Ks. (Reads were pooled per species, one assembly each.)

## Things already checked
- Panel conotoxin count vs BUSCO r = -0.19; vs unigene count r = -0.39; vs N50 r = -0.31
  -> depth/completeness does not explain the 34-282 spread, so a high C. inscriptus count cannot be
  waved off as "more reads"; show which filter step produces it.
- Tissue confound in the panel: C. purpurascens = liver/proboscis/foot/eye (no venom tissue), C. chaldaeus =
  osphradium only, C. consors = 8 tissues, C. betulinus = duct+bulb, C. ventricosus = gland+foot.
  Run the comparison with and without those species and report both.

## Blockers / caveats
- ConoServer is down (site unavailable as of Dec 2026) -> exact 2023 annotation stack not reproducible;
  substitute UniProtKB (7,704 Conus conotoxin/conopeptide entries) and say so.
- Per-species conotoxin sets were not deposited -> re-annotating all 34 transcriptomes is not laptop-feasible.
  Scope to ~8-10 panel species: Indo-Pacific vermivores (C. ebraeus, C. coronatus, C. arenatus, C. sponsalis,
  C. rattus, C. lividus, C. miliaris, C. litteratus, C. quercinus) plus 1-2 outgroups.
- Raju assembly is pooled across all three individuals -> per-individual reassembly is an unexplored angle.
- 2021 MS table uses PTM shorthand (O = hydroxyproline, Z = pyroglutamate, -NH2 = amidation): normalize before matching.

## Stages when resuming
1. Reference table + species selection + pre-specified hypotheses (no reads needed).
2. Download, trim, assemble per individual (subsample for RAM), BUSCO vs panel ranges.
3. Annotation stack + funnel counts: raw ORFs -> homology -> HMM -> dedup -> signal peptide/cysteine -> curated.
4. OrthoFinder on scoped panel; superfamily profile vs ecology.
5. Match the 11 MS-sequenced peptides against the precursor set.
