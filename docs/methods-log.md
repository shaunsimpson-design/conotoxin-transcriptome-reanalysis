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
