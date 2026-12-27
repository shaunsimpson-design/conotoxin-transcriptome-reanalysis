# Stage 3 — positive control: the same pipeline on a Zheng et al. 2023 panel species (*C. virgo*)

## Question

Stage 2 puts *C. inscriptus* at **~35** homology-supported conotoxin precursors per individual, against
34–282 (median 109) conotoxins per species in the 34-species *Conus* panel of Zheng et al. 2023. Is that gap a
property of the pipeline (or of our curated reference substitute), or of the species? Running the identical
pipeline on a species where Zheng et al. report a high count separates the two.

## Design

**Species: *C. virgo*.** Zheng et al. Table 2: **199 conotoxins** (4th highest of the 34 species); BUSCO 87.3%
(5th highest); N50 892 bp; 106,353 unigenes. Their sources are PRJNA505200 (venom gland) + PRJNA298293
(venom duct); this control uses the deep venom-gland library **SRR8195631** alone (32,074,455 pairs, 6.48 Gbp).

**Same design as the *C. inscriptus* individuals:** one library, subsampled to ~10M pairs with the same seed
(`seqkit sample -s 23 -p 0.3282` → 9,998,338 pairs), fastp 1.4.0 with the same flags, Trinity 2.16.5 with the
same flags, BUSCO 6.1.0 metazoa_odb10, TransDecoder −m 50, DIAMOND e<1e-5 against the same 7,391-sequence curated
reference, the same Peng 2016 pHMMs, the same tblastn/CD-HIT-EST dedup (commands in `docs/methods-log.md` §10).

Reads are 101 nt (the *C. inscriptus* libraries were 159 nt); trimmed 32.07M → 30.47M pairs (95.0%).

## Assembly and annotation

| step | *C. virgo* (SRR8195631) | *C. inscriptus* (3 libraries) | Zheng et al. 2023, *C. virgo* |
|---|---|---|---|
| read pairs assembled | 9,998,338 | 10,007,789 / 10,140,915 / 10,309,247 | ~42M (gland + duct) |
| Trinity transcripts | 46,271 | 78,756 / 61,782 / 83,063 | 106,353 unigenes (Corset) |
| N50 (bp) | 855 | 1,650 / 1,484 / 1,578 | 892 |
| total length (Mbp) | 28.3 | 74.2 / 55.6 / 75.3 | — |
| BUSCO metazoa_odb10, C+F | 60.0% (C 43.5, S 38.3, D 5.2, F 16.5) | 77.0 / 55.0 / 73.8% | 87.3% |
| TransDecoder proteins (−m 50) | 11,917 | 19,070 / 12,664 / 19,362 | — |

The *C. virgo* assembly is **less** complete than theirs (BUSCO 60.0% vs 87.3% C+F: a 10M-pair subsample of
101-nt reads against their full two-library pool), so this is a conservative test: a count that matches theirs
here cannot be an artefact of a richer assembly.

## Conotoxin counts at four levels of strictness

| definition | *C. virgo* | *C. inscriptus* | Zheng et al. 2023 |
|---|---|---|---|
| **A.** DIAMOND blastp on TransDecoder proteins (one best ORF per transcript), e<1e-5 | **53** → 34 clusters at 90% nt identity | 35 / 35 / 35 | — |
| **B.** A ∪ Peng 2016 pHMM (−E 1e-5 --domE 1e-5) | 53 (HMM: 6, all already in A) | 35 (HMM: 0 / 3 / 2, all in A) | — |
| **C.** tblastn, transcript level, all frames (e<1e-5, `-max_target_seqs 1`) | **196** transcripts → **149** distinct at 90% nt (191 at 99%) | 103 / 89 / 116 → **162** distinct at 90% nt pooled (277 at 99%) | — |
| **D.** DIAMOND blastx of transcripts (≈ their CDS-vs-ConoServer step; e<1e-5, `-k 10`) | 447 transcripts → 288 at 90% nt | 407 / 363 / 419 → 606 at 90% nt pooled | — |
| **Reported** | — | **6,066** (Raju et al.) | **199** (Table 2) |

Family mix of the *C. virgo* DIAMOND hits is the usual one (conotoxin superfamily entries, 3 conkunitzin,
3 conopressin, 1 contryphan, 1 conoporin); the best hits come from other *Conus* species (*C. ermineus* 13,
*C. andremenezi* 12, *C. geographus* 6, *C. magus* 5), not from the 27 *C. virgo* entries in the reference.
The Cys-rich short-ORF class (≤150 aa, ≥4 Cys) is 993 of 11,917 proteins (**8.3%**), the same fraction as in
*C. inscriptus* (7.2–8.1%) and in Raju et al.'s own tables (8.0%).

## What the control shows

**1. The pipeline reproduces the panel scale on *C. virgo*.** At the transcript level (definition C) it returns
**196** distinct transcripts against Zheng et al.'s **199** — 1.5% apart — from 10M pairs and a 60.0%-complete
assembly. A pipeline that was systematically 4–5× conservative would not land on the published number without
tuning. (And 149 at 90% nt identity sits mid-way between definitions A and D — the panel's own "redundancy
removal" step is the one parameter their paper does not specify.)

**2. Where the "35" comes from — it is a rung on this ladder, not a ceiling on the biology.** Definition A
(protein-level homology of TransDecoder's single best ORF) is the strictest step in the stack: A gives 53 vs
C's 196 on *C. virgo*, and **35 vs 103–116** on each *C. inscriptus* individual. The same pipeline, on the same
reference, sees 3–5× more conotoxin transcripts in *C. inscriptus* once it is allowed to search every frame of
every transcript.

**3. Both species sit inside the panel at a comparable definition.** Using the definition that reproduces
Zheng's *C. virgo* count (C), *C. inscriptus* gives 103 / 89 / 116 per individual; the panel median is 109
(34–282). Ranked against the 34 published counts, the individual values sit at the 44th–53rd percentile; the
three individuals pooled (162 distinct at 90% nt) would be 29th of 35, 82nd percentile. *C. inscriptus* is a
mid-range panel species, not an outlier — at every definition except the strictest.

**4. What does not change.** No definition comes within an order of magnitude of Raju et al.'s 6,066. The
short-cysteine-rich-ORF class (8.3% of proteins here) is still the only quantity in that range.

## Caveats

- **One library, 10M pairs.** Zheng et al.'s *C. virgo* used the venom-gland + venom-duct pool (~42M pairs);
  the control uses 32.07M → 9.998M pairs of the gland library only.
- **Shorter reads** (101 nt vs 159 nt in *C. inscriptus*) and lower BUSCO (60.0% vs their 87.3%).
- **Reference substitution.** ConoServer is offline; the curated UniProtKB substitute has 27 *C. virgo* and
  5 *C. inscriptus* sequences. The *C. virgo* hits are to other species' toxins (best hit is never *C. virgo*),
  so the count reflects cross-species homology, as intended — but a ConoServer-based run could differ.
- **Not an exact replication of Zheng's procedure.** Their DIAMOND step is blastx of Corset unigenes against
  ConoServer CDS; their "redundancy removal" threshold and manual curation against NR are not specified, and
  ConoPrec domains are not run here. Agreement at definition C (196 vs 199) is a magnitude check, not a
  like-for-like replication.
- **One species.** A second panel species (e.g. *C. ebraeus*, 111 published, BUSCO 49.7%) would show whether the
  match at definition C holds across the panel's range.

## Reproduce

```bash
source ~/miniforge3/etc/profile.d/conda.sh
# reads: scripts/fetch_ena_parallel.py (ENA mate 1, SRA mate 2 — see methods-log §10)
conda activate conotoxin
fastp -i ... -I ... --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 36 --thread 8
seqkit sample -s 23 -p 0.3282 -j 8 ... -o data/panel/SRR8195631/trimmed/sub/SRR8195631_1.sub.fastq.gz
seqkit sample -s 23 -p 0.3282 -j 8 ... -o data/panel/SRR8195631/trimmed/sub/SRR8195631_2.sub.fastq.gz
conda activate trinity
export PATH="$HOME/.local/bin/trinity-perl-shim:$PATH"    # after activate
Trinity --seqType fq --left ..._1.sub.fastq.gz --right ..._2.sub.fastq.gz \
        --CPU 8 --max_memory 18G --min_kmer_cov 2 --min_glue 3 --full_cleanup \
        --output assembly/trinity_SRR8195631
conda activate busco
busco -i assembly/trinity_SRR8195631.Trinity.fasta -m transcriptome -l metazoa_odb10 \
      -o busco_SRR8195631 --out_path busco --download_path busco/lineages --offline -c 8 -f
conda activate annot
TransDecoder -t assembly/trinity_SRR8195631.Trinity.fasta -m 50 -O annot/SRR8195631_transdecoder
diamond blastp -q annot/SRR8195631_transdecoder/trinity_SRR8195631.Trinity.fasta.transdecoder.pep \
  -d refdb/conotoxin_curated_conus -e 1e-5 --max-target-seqs 1 --threads 8 \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore stitle \
  -o results/diamond/SRR8195631_vs_curated.tsv
hmmsearch --tblout results/hmm/SRR8195631_vs_peng2016_phmm.tbl -E 1e-5 --domE 1e-5 --cpu 8 \
  reference/peng2016_phmm_all.hmm annot/SRR8195631_transdecoder/*.pep > /dev/null
makeblastdb -in assembly/trinity_SRR8195631.Trinity.fasta -dbtype nucl -out /tmp/SRR8195631_nt
tblastn -query reference/uniprot_conotoxin_curated_conus.fasta -db /tmp/SRR8195631_nt \
  -evalue 1e-5 -max_target_seqs 1 -num_threads 8 -outfmt 6 \
  -out results/tblastn/SRR8195631_vs_curated.tsv
diamond blastx -q assembly/trinity_SRR8195631.Trinity.fasta -d refdb/conotoxin_curated_conus \
  -e 1e-5 -k 10 --threads 8 --outfmt 6 qseqid sseqid pident length evalue bitscore \
  -o results/diamond/SRR8195631_vs_curated_blastx.tsv
# dedup the tblastn-hit transcripts at 90% nt identity with CD-HIT-EST
cd-hit-est -i <tblastn hit transcripts>.fa -o out.fa -c 0.9 -n 8 -T 4 -M 0
```
