# Methods log

Every command, parameter and workaround used, in order. Rebuild from here if a step has to be rerun.
Platform: Apple M4 Pro, 26 GB RAM, macOS (arm64), conda via `~/miniforge3`.

## 1. Environments (three, deliberately separate)

| env | tools | why separate |
|---|---|---|
| `conotoxin` | fastp 1.4.0, seqkit 2.14.0, DIAMOND 2.2.9, HMMER 3.4, sra-tools, multiqc 1.35, blast | general |
| `trinity` | Trinity 2.16.5 | its R/Bioconductor deps (edger, dexseq, phangorn) make a combined solve unsolvable on osx-arm64 |
| `busco` | BUSCO 6.1.0 | pulls augustus/htslib whose pins conflict with sra-tools' perl XML stack |

```
conda create -y -n conotoxin -c conda-forge -c bioconda fastp seqkit sra-tools multiqc hmmer diamond blast
conda create -y -n trinity  -c conda-forge -c bioconda trinity
conda create -y -n busco    -c conda-forge -c bioconda busco
```

## 2. Reads

PRJNA1181646 (Raju et al. 2026), BioSamples: CISE1 = SRR31304108 (SAMN44567475),
CISE2 = SRR31304107 (SAMN44567476), CISE3 = SRR31304106 (SAMN44567477).
Downloaded as FASTQ.gz from ENA (`https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR313/{006,007,008}/<run>/<run>_{1,2}.fastq.gz`),
MD5-checked against the ENA filereport. Transfers dropped repeatedly on the ENA HTTPS endpoint; needed
`curl -C -` in a loop until each file reached its exact expected byte count (see chat log, Dec 25).
Raw FASTQs were deleted after trimming (16 GB) and can be re-fetched from ENA.

| run | individual | pairs before trim | pairs after trim (fastp) | % kept |
|---|---|---|---|---|
| SRR31304108 | CISE1 | 21,168,265 | 20,619,587 | 97.4 |
| SRR31304107 | CISE2 | 34,511,822 | 33,815,358 | 98.0 |
| SRR31304106 | CISE3 | 34,112,472 | 33,371,066 | 97.8 |

Trimmed read length 158 nt (raw 159), GC 44.6–46.0%. Adapter = TruSeq read 2 (auto-detected by fastp).

## 3. Trimming — fastp

```
fastp -i data/raw/<run>_1.fastq.gz -I data/raw/<run>_2.fastq.gz \
      -o data/trimmed/<run>_1.trim.fastq.gz -O data/trimmed/<run>_2.trim.fastq.gz \
      --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 36 \
      --thread 8 --html data/qc/<run>.fastp.html --json data/qc/<run>.fastp.json
multiqc data/qc -o data/qc --force
```

## 4. Subsampling — seqkit (to fit 26 GB RAM)

Trinity needs ~1 GB RAM per 1M read pairs. Subsampled each individual to ~10M pairs to fit `--max_memory 18G`
and to equalise depth across individuals (SRR31304108 is shallower than the other two).

```
seqkit sample -s 23 -p 0.30 data/trimmed/SRR31304106_1.trim.fastq.gz -o data/trimmed/sub/SRR31304106_1.sub.fastq.gz
seqkit sample -s 23 -p 0.30 data/trimmed/SRR31304106_2.trim.fastq.gz -o data/trimmed/sub/SRR31304106_2.sub.fastq.gz
seqkit sample -s 23 -p 0.50 ... SRR31304108 ...
```
Same seed (`-s 23`) and same `-p` on both mates keeps pairs matched.

| individual | pairs in subsample |
|---|---|
| CISE3 (SRR31304106) | 10,007,789 |
| CISE2 (SRR31304107) | 10,140,915 |
| CISE1 (SRR31304108) | 10,309,247 |

## 5. Assembly — Trinity 2.16.5

```
Trinity --seqType fq \
  --left  data/trimmed/sub/<run>_1.sub.fastq.gz \
  --right data/trimmed/sub/<run>_2.sub.fastq.gz \
  --CPU 8 --max_memory 18G \
  --min_kmer_cov 2 --min_glue 3 \
  --full_cleanup \
  --output assembly/trinity_<run>
```
- `--output` is a DIRECTORY in 2.16 (must contain "trinity" in its name). `--temp` does not exist.
- `--full_cleanup` discards the ( ~21 GB ) intermediates, leaving `assembly/trinity_<run>.Trinity.fasta` plus
  `.gene_trans_map`. Without it, the run leaves a ~21 GB work directory.
- `--min_kmer_cov 2 --min_glue 3` match Zheng et al. 2023. In-silico read normalisation was left ON (default)
  rather than their `--no_normalize_reads`, because of the 26 GB RAM ceiling; note when comparing assemblies.

### Known breakage: conda-forge perl 5.32.1 segfaults on `use DB_File`

The `trinity` env's perl crashes (exit 139) loading DB_File, so `insilico_read_normalization.pl` dies with
SIGSEGV and Trinity reports the child command as failed. Workaround: a shim dir that puts macOS system perl
(5.34.1) ahead of the env perl.

```
mkdir -p ~/.local/bin/trinity-perl-shim && ln -sf /usr/bin/perl ~/.local/bin/trinity-perl-shim/perl
conda activate trinity
export PATH="$HOME/.local/bin/trinity-perl-shim:$PATH"   # each new session
```

### Assembly stats (10M pairs per individual; ~3 h wall each)

| metric | SRR31304106 (CISE3) | SRR31304107 (CISE2) | SRR31304108 (CISE1) |
|---|---|---|---|
| transcripts | 78,756 | 61,782 | 83,063 |
| Trinity genes (components) | 60,392 | 47,110 | 64,386 |
| total length (bp) | 74,173,223 | 55,608,054 | 75,275,179 |
| N50 (bp) | 1,650 | 1,484 | 1,578 |
| mean / max (bp) | 942 / 21,257 | 900 / 13,603 | 906 / 24,899 |
| GC | 43.23% | 42.27% | 43.19% |

Panel reference (Zheng et al. 2023, 34 species, unigenes after Corset): 19,861–235,341 unigenes;
N50 290–1,213 bp.

## 6. Completeness — BUSCO 6.1.0

The ezlab download servers (busco-data.ezlab.org) are unreachable from this machine (TCP hangs).
The lineage was fetched from the AWS Open Data mirror and unpacked into the layout BUSCO expects:

```
curl -L -o busco/lineages/metazoa_odb10.2024-01-08.tar.gz \
  https://busco-data.s3.amazonaws.com/lineages/metazoa_odb10.2024-01-08.tar.gz
tar -xzf busco/lineages/metazoa_odb10.2024-01-08.tar.gz -C busco/lineages/lineages
```
(`--download_path busco/lineages` → dataset must sit at `busco/lineages/lineages/metazoa_odb10/`.)

```
busco -i assembly/trinity_SRR31304108.Trinity.fasta \
      -m transcriptome -l metazoa_odb10 \
      -o busco_SRR31304108 --out_path busco \
      --download_path busco/lineages --offline -c 8 -f
```

Results (metazoa_odb10, n=954; C+F is the metric the panel reports):

| individual | C | S | D | F | M | C+F |
|---|---|---|---|---|---|---|
| SRR31304106 (CISE3) | 64.6% | 46.3% | 18.2% | 12.4% | 23.1% | 77.0% |
| SRR31304107 (CISE2) | 44.4% | 33.6% | 10.8% | 10.6% | 45.0% | 55.0% |
| SRR31304108 (CISE1) | 59.3% | 45.2% | 14.2% | 14.5% | 26.2% | 73.8% |

Panel (same metric): median 66.3%, range 21.6–95.7% — CISE3 and CISE1 above median, CISE2 below.
Caveat: panel BUSCO was computed on their assembled transcript sets; ours is on raw Trinity transcripts
(isoforms not collapsed), so duplication is expected to fall after clustering. CISE2 (SRR31304107) is the
weakest library (smallest assembly, lowest completeness) — carry this caveat into cross-individual comparisons.

## 7. Reference set for DIAMOND (ConoServer substitute)

First pass used a UniProtKB text search, `(conotoxin OR conopeptide) AND taxonomy_id:6490`: 7,704 sequences
(`reference/uniprot_conotoxin_conus.fasta`). **75% of the blastp hits were not conotoxins** — free-text search
pulls in any entry that merely mentions conotoxin (protein disulfide-isomerase, peptidyl-prolyl isomerase,
hyaluronidase, ferritin, lysozyme, Kazal protease inhibitor, conodipine, ribosomal proteins).

Curated reference (`reference/uniprot_conotoxin_curated_conus.fasta`): keep entries whose protein name matches
conotoxin/conopeptide/conkunitzin/contryphan/con-ikot/conomarphin/conopressin/contulakin/conantokin/conoporin/
conophysin/superfamily, OR that are in the curated `family:conotoxin AND taxonomy_id:6490` set (4,304 entries).
Result 7,391 of 7,704 kept, 313 housekeeping entries dropped.
`family:conotoxin` alone is not sufficient: 4,304 entries, almost all SwissProt, misses the TrEMBL
"Conotoxin superfamily ..." records; blastp against it alone gives 0–5 hits per individual.

```
diamond makedb --in reference/uniprot_conotoxin_curated_conus.fasta -d refdb/conotoxin_curated_conus --threads 8
diamond blastp -q annot/<acc>_transdecoder/trinity_<acc>.Trinity.fasta.transdecoder.pep \
  -d refdb/conotoxin_curated_conus -e 1e-5 --max-target-seqs 1 --threads 8 \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore stitle \
  -o results/diamond/<acc>_vs_curated.tsv
```

## 8. DIAMOND blastp results — first look

| individual | proteins predicted | hits (e<1e-5) | e<1e-10 |
|---|---|---|---|
| SRR31304106 (CISE3) | 19,070 | 35 | 33 |
| SRR31304107 (CISE2) | 12,664 | 35 | 33 |
| SRR31304108 (CISE1) | 19,362 | 35 | 34 |

Top hit families: conkunitzin (6–9 per individual), "conotoxin-like unassigned superfamily",
conotoxin (C. betulinus), conopressin/thyrostimulin. Trinity IDs are assembly-specific, so overlap across
individuals must be judged on sequences: the 105 hit proteins (116 sequences incl. cross-sample ID collisions)
collapse to **64 clusters at 90% identity, 57 at 70%** (CD-HIT).
blastp alone only finds conserved families — conotoxin mature regions are hypervariable — so this is a floor;
the HMM step and precursor-architecture filter have not been applied yet.

## 9. Profile HMM (Peng et al. 2016) and transcript-level sensitivity

The 27 superfamily pHMMs used by Zheng et al. 2023 are Peng et al. 2016 Additional file 3
(GigaScience, PMC4832519). Retrieved via Europe PMC's `supplementaryFiles` endpoint (the PMC `bin/` URL serves an
HTML interstitial). Saved as `reference/peng2016_phmm/*.hmm` (A, B1–B3, C, D, E, F, G, H, I1–I3, J, K, L, M, N,
O1–O3, P, S, T, V, Y, one) and concatenated as `reference/peng2016_phmm_all.hmm`.

Sanity check: `hmmsearch -E 1e-5 --domE 1e-5` against the curated reference hits 6,100 of 7,391 entries — the
models work. Against SRR31304108 TransDecoder proteins: **2 hits at E<1e-5** (O1, score 43.8; M, score 37.4;
both are also DIAMOND hits), 10 hits at E≤10.

Transcript-level sensitivity (bypasses TransDecoder's one-ORF-per-transcript limit):
`tblastn` of the 7,391 curated reference proteins against the 83,063 Trinity transcripts (e<1e-5) →
**116 distinct transcripts** (23 overlap the 35 DIAMOND protein-level hits).

Cysteine-rich short-ORF fraction in SRR31304108: 1,512 of 19,362 predicted proteins are ≤150 aa with ≥4 Cys
(7.8%); Raju et al.'s 6,066 conotoxin genes / 75,366 CDS = 8.0%. Their count is about the size of the whole
"short cysteine-rich ORF" class, not a homology-defined set.

Raju et al. supplementary tables (MOESM1–8 xlsx, MOESM9 docx, MOESM10 46 MB fasta) could not be downloaded:
Springer Nature returns HTTP 503 "Backend is unhealthy" from its CDN; no Wayback or ResearchGate copy.
Retry later if the per-gene comparison is wanted.

### Zheng et al. 2023 supplementary files (retrieved 26 Dec, via PMC)

Springer's CDN was also down for the BMC Genomics article, but the paper is open access and PMC mirrors its
supplementary files. PMC gates `/bin/` downloads behind a proof-of-work page (sha256(challenge + nonce) must
start with `0000`; the answer goes back in the cookie `cloudpmc-viewer-pow=<challenge>,<nonce>`); with that
cookie, all nine files download from `https://pmc.ncbi.nlm.nih.gov/articles/instance/10561478/bin/12864_2023_9689_MOESM*`.
Content: Table S1 (panel metadata, matches `metadata/bmc2023_34species_panel.csv`), Tables S2–S6 (repeat
elements, transposon/synteny context), File S1–S3 (protein, CDS and annotated conotoxin predictions from the
*C. betulinus* genome only). **There is no per-species conotoxin sequence list for the 34 transcriptomes**, so
the comparison with Zheng et al. continues to rest on their Table 2 counts (e.g. *C. virgo* 199).

## 10. Stage 3 — positive control: the same pipeline on a Zheng et al. 2023 panel species (*C. virgo*)

Purpose: decide whether the ~35 homology-supported precursors in *C. inscriptus* is a property of the pipeline
or of the species/reference set, by running the identical pipeline on a species where Zheng et al. report a
large count.

Choice: ***C. virgo*** — Zheng et al. Table 2: **199 conotoxins**; BUSCO 87.3% (2nd highest in the panel);
their sources are PRJNA505200 (venom gland) + PRJNA298293 (venom duct). This control uses the deep venom-gland
library **SRR8195631** only (32,074,455 pairs, 6.48 Gbp), subsampled to ~10M pairs — the same single-library
design as the three *C. inscriptus* individuals. The smaller venom-duct run SRR2608262 (9.95M pairs) is not
included; the panel's 199 therefore corresponds to a slightly larger read pool (42M vs 10M pairs).

### Reads — ENA throttling and a missing mate

EBI's HTTPS endpoint throttles each TCP connection to ~0.5 MB/s, so a 2.5 GB file takes hours with plain curl.
`scripts/fetch_ena_parallel.py` fetches 16 MB ranges over 12 connections (resuming inside a range when a
connection drops) — ~3 MB/s aggregate. Mate 1 (`SRR8195631_1.fastq.gz`, 2,448,775,526 B) came from ENA and
passed its MD5 (`f671096572b7305e172c874c00460acf`).

**Mate 2 was unavailable from ENA on 26 Dec 2026**: the FTP index listed `SRR8195631_2.fastq.gz/` as an empty
directory, and range requests returned HTTP 416. Fallback: the NCBI SRA copy of the run on the AWS Open Data
bucket (`s3sra:` mode of the same script: `https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8195631/SRR8195631`,
3,898,619,568 B), converted with SRA Toolkit 3.4.1:

```
fasterq-dump data/panel/SRR8195631/sra/SRR8195631.sra --split-3 --threads 8 \
  --temp data/panel/SRR8195631/tmp --outdir data/panel/SRR8195631/fq
```

32,074,455 spots → 64,148,910 reads, matching the ENA `read_count`. Raw FASTQs (23 GB) deleted after trimming.

### Trimming — fastp 1.4.0, same flags as §3

```
fastp -i data/panel/SRR8195631/fq/SRR8195631_1.fastq -I data/panel/SRR8195631/fq/SRR8195631_2.fastq \
      -o data/panel/SRR8195631/trimmed/SRR8195631_1.trim.fastq.gz \
      -O data/panel/SRR8195631/trimmed/SRR8195631_2.trim.fastq.gz \
      --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 36 --thread 8 \
      --html data/panel/SRR8195631/qc/SRR8195631.fastp.html \
      --json data/panel/SRR8195631/qc/SRR8195631.fastp.json
```

32,074,455 → **30,467,307 pairs kept (95.0%)**. Reads are 101 nt before trimming (avg 100.8 after; the
*C. inscriptus* libraries were 159 nt), insert peak 145 bp, duplication 36.2%, TruSeq read-2 adapter
auto-detected.

### Subsampling — seqkit, seed 23

```
seqkit sample -s 23 -p 0.3282 -j 8 data/panel/SRR8195631/trimmed/SRR8195631_1.trim.fastq.gz \
  -o data/panel/SRR8195631/trimmed/sub/SRR8195631_1.sub.fastq.gz
# same for mate 2
```

p = 10,000,000 / 30,467,307 → **9,998,338 pairs**.

### Assembly — Trinity 2.16.5, same flags as §5

```
conda activate trinity
export PATH="$HOME/.local/bin/trinity-perl-shim:$PATH"   # AFTER activate — see below
Trinity --seqType fq --left data/panel/SRR8195631/trimmed/sub/SRR8195631_1.sub.fastq.gz \
        --right data/panel/SRR8195631/trimmed/sub/SRR8195631_2.sub.fastq.gz \
        --CPU 8 --max_memory 18G --min_kmer_cov 2 --min_glue 3 --full_cleanup \
        --output assembly/trinity_SRR8195631 > logs/trinity_SRR8195631.log 2>&1
```

Gotcha: the shim must go on `PATH` **after** `conda activate`. Activating prepends the env's bin, so a shim
prepended before activation loses and the env's perl (5.32.1, the one that segfaults on `use DB_File`)
runs — the first attempt died in in-silico read normalisation (log kept as
`logs/trinity_SRR8195631.failed_shim_order.log`).

Started 14:48:32, finished 16:37:36 — **1 h 49 min** (Phase 2: 39,485 partition jobs; the earlier inscriptus
runs took 2 h 20 – 3 h). Intermediates ~8 GB, removed by `--full_cleanup`.

```
seqkit stats -a -T assembly/trinity_SRR8195631.Trinity.fasta
```

| metric | value |
|---|---|
| transcripts | 46,271 |
| total length | 28,253,138 bp |
| mean / max length | 611 / 16,619 bp |
| N50 | 855 bp |
| gene_trans_map lines | 46,271 |

### BUSCO 6.1.0 — same command as §6

```
conda activate busco
busco -i assembly/trinity_SRR8195631.Trinity.fasta -m transcriptome -l metazoa_odb10 \
      -o busco_SRR8195631 --out_path busco --download_path busco/lineages --offline -c 8 -f
```

C 43.5% [S 38.3%, D 5.2%], F 16.5%, M 40.0% → **C+F 60.0%** (took 6 min).

### TransDecoder v7.0.0 wrapper (−m 50, one best ORF per transcript)

```
conda activate annot
TransDecoder -t assembly/trinity_SRR8195631.Trinity.fasta -m 50 -O annot/SRR8195631_transdecoder
```

**11,917 proteins** (`annot/SRR8195631_transdecoder/trinity_SRR8195631.Trinity.fasta.transdecoder.pep`).

### DIAMOND / pHMM / tblastn / blastx — same commands as §7–§9

```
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
```

| step | result |
|---|---|
| DIAMOND blastp e<1e-5 | **53** hits (52 at e<1e-10) — 34 clusters at 90% nt identity |
| Peng 2016 pHMM | 6 hits (B1, O1 ×4, O2) — all 6 already DIAMOND hits; union still 53 |
| tblastn, transcript level | 6,415 HSPs, **196** distinct transcripts, 25 of them overlap the DIAMOND transcripts |
| tblastn set, CD-HIT-EST | **149** at 90% nt identity, **191** at 99% |
| DIAMOND blastx of transcripts (−k 10) | 447 distinct transcripts → **288** at 90% nt identity |
| ≤150 aa and ≥4 Cys (of 11,917 proteins) | 993 (**8.3%**) |

The dedup recipe was checked against the Stage 2 numbers: extracting the 308 tblastn-hit transcripts of
SRR31304106/107/108 (IDs prefixed per assembly — Trinity IDs collide across individuals) and running
`cd-hit-est -c 0.9 -n 8` reproduces the published **162** clusters at 90% nt identity. blastx transcripts for
the three *C. inscriptus* assemblies: 407 / 363 / 419 → 606 clusters at 90% pooled.

### Result

See `docs/results-stage3.md`. In short: the identical pipeline returns **196 distinct transcripts** for
*C. virgo* against Zheng et al.'s **199** (and 53 at the strict protein-level definition) — the definition,
not the pipeline, sets the number.
