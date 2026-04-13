# TypeTE WDL Pipeline Operation Guide

## Table of Contents

1. [Overview](#1-overview)
2. [System Requirements](#2-system-requirements)
3. [Installation](#3-installation)
4. [Input Data Preparation](#4-input-data-preparation)
5. [Configuration](#5-configuration)
6. [Running the Pipeline](#6-running-the-pipeline)
7. [Pipeline Steps Explained](#7-pipeline-steps-explained)
8. [Output Files](#8-output-files)
9. [Using xTea VCF Input](#9-using-xtea-vcf-input)
10. [Using CRAM Files](#10-using-cram-files)
11. [Parameter Tuning](#11-parameter-tuning)
12. [Troubleshooting](#12-troubleshooting)
13. [Migration from Legacy Pipeline](#13-migration-from-legacy-pipeline)

---

## 1. Overview

TypeTE is a pipeline for genotyping mobile element insertions (MEI), specifically Alu elements. This WDL-based version replaces the original Shell+Perl pipeline with a Cromwell-compatible workflow that supports:

- **CRAM input** in addition to BAM
- **xTea VCF format** in addition to MELT VCF
- **Reduced dependencies** (PICARD, bamUtil, seqtk, BioPerl removed)
- **Python 3** (Python 2.7 no longer required)
- **Parallel execution** via WDL scatter for read extraction and genotyping
- **Parameterized configuration** (no hardcoded paths or values)

### Pipeline Flow

```
VCF → Parse → MakeList → Split → ExtractReads(parallel) → IdentifyMEI
  → Assemble & Orient → CreateInput → CreateAlleles
  → GenotypeSample(parallel) → MergeVCF → Final VCF
```

---

## 2. System Requirements

### Software Dependencies

| Tool | Version | Purpose |
|------|---------|---------|
| **Cromwell** | ≥85 | WDL workflow executor |
| **Java** | ≥11 | Required by Cromwell |
| **samtools** | ≥1.10 | BAM/CRAM operations (replaces PICARD, bamUtil, seqtk) |
| **bedtools** | ≥2.27.1 | Genomic interval operations |
| **BWA** | ≥0.5.9 | Read alignment for genotyping |
| **BLAST+** | ≥2.6.0 | Sequence alignment for TE detection |
| **SPAdes** | ≥3.5.0 | De novo assembly |
| **dipSPAdes** | (bundled with SPAdes) | Diploid assembly |
| **Minia** | ≥2.0 | K-mer based assembly |
| **CAP3** | any | Contig assembly |
| **GNU Parallel** | any | Parallel job execution |
| **Python** | ≥3.6 | Genotyping scripts |
| **pysam** | ≥0.15 | Python BAM/CRAM library |
| **bgzip + tabix** | (from htslib) | VCF compression and indexing |

### Removed Dependencies (no longer needed)

- ~~PICARD Tools~~ → replaced by `samtools view -N`
- ~~bamUtil~~ → replaced by `samtools fastq`
- ~~seqtk~~ → replaced by `samtools fasta`
- ~~BioPerl~~ → replaced by `samtools faidx`
- ~~Python 2.7~~ → migrated to Python 3
- ~~Perl~~ → replaced by Bash + Python 3

### Hardware Recommendations

- **CPU**: ≥4 cores (set via `cpu` parameter)
- **RAM**: ≥16 GB (more for large cohorts)
- **Disk**: Intermediate files require ~5x the size of input BAM/CRAM files

---

## 3. Installation

### 3.1 Clone the Repository

```bash
git clone https://github.com/Mirror-fish/TypeTE-WDL.git
cd TypeTE-WDL
```

### 3.2 Install Cromwell

```bash
# Download Cromwell JAR
wget https://github.com/broadinstitute/cromwell/releases/download/85/cromwell-85.jar

# Verify it works
java -jar cromwell-85.jar --version
```

### 3.3 Install Bioinformatics Tools via Conda (Recommended)

```bash
conda create -n typete python=3.9 \
    samtools=1.17 \
    bedtools=2.31.0 \
    bwa=0.7.17 \
    blast=2.14.0 \
    spades=3.15.5 \
    parallel \
    htslib \
    pysam \
    -c bioconda -c conda-forge

conda activate typete
```

Minia and CAP3 may need to be installed separately:

```bash
# Minia - download from https://github.com/GATB/minia
# CAP3 - download from https://seq.cs.iastate.edu/cap3.html
```

### 3.4 Make Scripts Executable

```bash
chmod +x scripts/*.sh
```

### 3.5 Docker Installation (Recommended)

Using Docker avoids installing any dependencies on the host system. A pre-configured
Dockerfile is included in the repository.

#### Build the image

```bash
git clone https://github.com/Mirror-fish/TypeTE-WDL.git
cd TypeTE-WDL
docker build -t typete-wdl:latest .
```

The build uses a multi-stage approach:
1. **Builder stage** - compiles CAP3 and Minia from source
2. **Runtime stage** - installs samtools, bedtools, BWA, BLAST+, SPAdes, pysam, Cromwell via Conda

All tools are verified at build time. The final image includes everything needed to run the pipeline.

#### Prepare data directory

Organize your data on the host as follows (the layout is a suggestion, not a requirement):

```
/your/data/
├── input/
│   ├── mei_calls.vcf          # xTea or MELT VCF
│   ├── bam_table.tsv           # sample_name<TAB>path_to_bam_or_cram
│   └── bams/                   # BAM/CRAM files
│       ├── HG00096.cram
│       └── HG00096.cram.crai
├── reference/
│   ├── genome.fa               # Reference genome (+ .fai index)
│   ├── genome.fa.fai
│   ├── hg38_repeatmasker.bed   # RepeatMasker track
│   ├── repbase_consensus.fa    # Repbase consensus sequences
│   ├── te_library/             # TE consensus FASTA per family
│   ├── te_list.tsv
│   └── repbase/
└── output/                     # Pipeline will write results here
```

> **Note**: Paths inside `bam_table.tsv` must use **container paths** (e.g. `/data/input/bams/HG00096.cram`), not host paths.

#### Edit the Docker inputs template

A ready-to-use inputs template with container paths is provided at
`wdl/inputs/TypeTE_NRef.docker.inputs.json`. Copy and edit it:

```bash
cp wdl/inputs/TypeTE_NRef.docker.inputs.json my_inputs.json
# Edit my_inputs.json — update file names to match your data
```

Key differences from the standard template:
- Tool paths are pre-filled (`spades_dir`, `minia_dir`, `cap3_dir`, `blast_dir`)
- Data paths use `/data/` prefix (matching the bind mount)

#### Run the pipeline

```bash
docker run --rm \
    -v /your/data:/data \
    typete-wdl:latest \
    java -jar /opt/cromwell/cromwell.jar run \
        /opt/typete/wdl/TypeTE_NRef.wdl \
        -i /data/my_inputs.json
```

Replace `/your/data` with the actual path on your host machine.

#### Interactive mode (debugging)

```bash
docker run --rm -it -v /your/data:/data typete-wdl:latest bash
```

This drops you into a shell inside the container with all tools available.

#### Resource limits

For large cohorts, allocate sufficient memory to the container:

```bash
docker run --rm \
    --cpus=8 --memory=32g \
    -v /your/data:/data \
    typete-wdl:latest \
    java -Xmx28g -jar /opt/cromwell/cromwell.jar run \
        /opt/typete/wdl/TypeTE_NRef.wdl \
        -i /data/my_inputs.json
```

#### Singularity (HPC clusters)

If your cluster uses Singularity instead of Docker:

```bash
# Convert Docker image to Singularity SIF
singularity build typete-wdl.sif docker://typete-wdl:latest

# Or build from a local Docker image
docker save typete-wdl:latest -o typete-wdl.tar
singularity build typete-wdl.sif docker-archive://typete-wdl.tar

# Run
singularity exec --bind /your/data:/data typete-wdl.sif \
    java -jar /opt/cromwell/cromwell.jar run \
        /opt/typete/wdl/TypeTE_NRef.wdl \
        -i /data/my_inputs.json
```

---

## 4. Input Data Preparation

### 4.1 VCF File (MEI calls)

The pipeline accepts two VCF formats:

**xTea format** (auto-detected):
```
#CHROM  POS  ID  REF  ALT          QUAL  FILTER  INFO                                    FORMAT  SAMPLE
chr1    5874228  .  A  <INS:ME:ALU>  .    PASS    SVTYPE=INS:ME:ALU;SVLEN=186;TSD=+AAAGAAAATTAGG;STRAND=+  GT  0/1
```

**MELT format** (auto-detected):
```
#CHROM  POS  ID  REF  ALT          QUAL  FILTER  INFO                                     FORMAT  SAMPLE
1       5874228  .  A  <INS:ME:ALU>  .   PASS    SVTYPE=ALU;TSD=AAAGAAAATTAGG;MEINFO=AluYa5,4,281,+  GT  0/1
```

Both plain `.vcf` and compressed `.vcf.gz` are supported.

### 4.2 BAM/CRAM Files

- Each sample must have an indexed alignment file (`.bam` + `.bai`, or `.cram` + `.crai`)
- All files should be in one directory
- For CRAM files, the reference genome used for compression must be provided

### 4.3 BAM Table

A tab-separated file mapping sample names to alignment file names:

```
# bam_table.tsv (no header, tab-separated)
HG00096    HG00096.final.cram
NA07056    NA07056.mapped.ILLUMINA.bwa.CEU.low_coverage.20130415.bam
NA11830    NA11830.mapped.ILLUMINA.bwa.CEU.low_coverage.20130415.bam
```

Column 1 = sample name (must match VCF sample names)
Column 2 = BAM/CRAM file name (relative to `bam_path`)

### 4.4 Reference Genome

- FASTA format, indexed with `samtools faidx`
- Must match the genome used for alignment
- For GRCh38 data, use the GRCh38 reference

```bash
# Index if not already done
samtools faidx GRCh38_full_analysis_set_plus_decoy_hla.fa
```

### 4.5 RepeatMasker Resources

The pipeline includes pre-built resources in the `Ressources/` directory:

| File | Description |
|------|-------------|
| `RepeatMasker_Alu_hg38.bed` | RepeatMasker Alu track for GRCh38 |
| `RepeatMasker_Alu_hg19.bed` | RepeatMasker Alu track for hg19 |
| `refinelib` | TE consensus sequences (FASTA) |
| `Ref_MEI.fasta` | Reference MEI sequences |

Choose the RepeatMasker track matching your reference genome version.

---

## 5. Configuration

### 5.1 Edit the Inputs JSON

Copy the template and fill in your paths:

```bash
cp wdl/inputs/TypeTE_NRef.inputs.json my_inputs.json
```

Edit `my_inputs.json`:

```json
{
    "TypeTE_NRef.vcf_file": "/data/HG00096.final_ALU.vcf",
    "TypeTE_NRef.bam_table": "/data/bam_table.tsv",
    "TypeTE_NRef.bam_path": "/data/cram_files/",
    "TypeTE_NRef.genome": "/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa",
    "TypeTE_NRef.genome_index": "/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa.fai",
    "TypeTE_NRef.rm_track": "/path/to/TypeTE_cram/Ressources/RepeatMasker_Alu_hg38.bed",
    "TypeTE_NRef.rm_fasta": "/path/to/TypeTE_cram/Ressources/refinelib",
    "TypeTE_NRef.project_name": "HG00096_ALU_genotype",
    "TypeTE_NRef.output_dir": "/output/HG00096_results",

    "TypeTE_NRef.individual_nb": 1,
    "TypeTE_NRef.cpu": 4,
    "TypeTE_NRef.window_size": 250,
    "TypeTE_NRef.flank_size": 500,

    "TypeTE_NRef.samtools": "samtools",
    "TypeTE_NRef.bedtools": "bedtools",
    "TypeTE_NRef.bwa": "bwa",
    "TypeTE_NRef.spades_dir": "/path/to/SPAdes/bin",
    "TypeTE_NRef.minia_dir": "/path/to/minia/bin",
    "TypeTE_NRef.cap3_dir": "/path/to/cap3",
    "TypeTE_NRef.blast_dir": "/path/to/ncbi-blast/bin",
    "TypeTE_NRef.bgzip": "bgzip",
    "TypeTE_NRef.tabix": "tabix",
    "TypeTE_NRef.parallel": "parallel"
}
```

### 5.2 Parameter Descriptions

| Parameter | Default | Description |
|-----------|---------|-------------|
| `vcf_file` | (required) | Input VCF with MEI calls (xTea or MELT format) |
| `bam_table` | (required) | Sample-to-BAM/CRAM mapping table |
| `bam_path` | (required) | Directory containing BAM/CRAM files |
| `genome` | (required) | Reference genome FASTA |
| `genome_index` | (required) | Reference genome .fai index |
| `rm_track` | (required) | RepeatMasker Alu BED file |
| `rm_fasta` | (required) | TE consensus sequences directory |
| `project_name` | (required) | Project identifier |
| `output_dir` | (required) | Output directory (will be created) |
| `individual_nb` | 1 | Individuals per parallel chunk |
| `cpu` | 3 | CPU cores for assembly and genotyping |
| `window_size` | 250 | bp window around breakpoint for read extraction |
| `flank_size` | 500 | bp flanking sequence for allele construction |
| `samtools` | "samtools" | Path to samtools binary |
| `bedtools` | "bedtools" | Path to bedtools binary |
| `bwa` | "bwa" | Path to BWA binary |
| `spades_dir` | (required) | Directory containing spades.py |
| `minia_dir` | (required) | Directory containing minia binary |
| `cap3_dir` | (required) | Directory containing cap3 binary |
| `blast_dir` | (required) | Directory containing blastn/makeblastdb |

---

## 6. Running the Pipeline

### 6.1 Standard Run with Cromwell

```bash
java -jar cromwell-85.jar run \
    wdl/TypeTE_NRef.wdl \
    -i my_inputs.json
```

### 6.2 Run with Cromwell Server (for monitoring)

```bash
# Start Cromwell server
java -jar cromwell-85.jar server &

# Submit workflow
curl -X POST "http://localhost:8000/api/workflows/v1" \
    -F workflowSource=@wdl/TypeTE_NRef.wdl \
    -F workflowInputs=@my_inputs.json \
    -F workflowDependencies=@wdl_deps.zip
```

To create the dependencies zip:

```bash
cd wdl && zip -r ../wdl_deps.zip tasks/ && cd ..
```

### 6.3 Run Individual Steps Manually (for debugging)

You can run each script independently:

```bash
# Step 1: Parse VCF
./scripts/parse_xTea_vcf.sh input.vcf project_name output_dir/

# Step 3: Extract reads
./scripts/extract_reads.sh \
    --genome ref.fa \
    --bam-table bam_table.tsv \
    --input-file split_file.txt \
    --bam-path /data/bams/ \
    --output-path output/ \
    --window-size 250

# Step 5: Assembly and orientation
./scripts/assemble_orient.sh \
    --read-dir output/orientTE \
    --genome-dir output/ExtractGenomicsequences \
    --te-dir output/Repbase_intersect/TE_sequences \
    --te-list output/Repbase_intersect/position_and_TE \
    --spades /path/to/SPAdes/bin \
    --minia /path/to/minia/bin \
    --cap3 /path/to/cap3 \
    --blast /path/to/blast/bin \
    --cpus 4 \
    --output-path output/assembly

# Step 7: Genotyping
python3 scripts/genotype/create_alternative_alleles.py \
    --allelefile output/project.allele \
    --allelebase output/ \
    --bwa bwa

python3 scripts/genotype/process_sample.py \
    --allelefile output/project.allele \
    --allelebase output/ \
    --samplename HG00096 \
    --bwa bwa \
    --bam /data/cram_files/HG00096.final.cram \
    --reference /ref/GRCh38.fa
```

---

## 7. Pipeline Steps Explained

### Step 1: ParseVCF

Parses input VCF (xTea or MELT format) into a standardized internal format.

- **Script**: `scripts/parse_xTea_vcf.sh`
- **Input**: VCF file
- **Output**: `<project>.input` — space-separated table of variant coordinates
- **Format detection**: Automatic. If `MEINFO=` is found in INFO fields, MELT mode is used; otherwise xTea mode.

### Step 2: MakeList

Creates a cross-product of individuals × MEI coordinates.

- **Input**: BAM table + parsed input table
- **Output**: `file.list.txt` — each individual paired with every MEI locus

### Step 3: SplitFile

Splits the list into chunks for parallel processing.

- **Input**: file.list.txt + `individual_nb` parameter
- **Output**: Array of split files, each containing `individual_nb` individuals

### Step 4: ExtractReads (parallel)

Extracts mapped and discordant reads around each MEI breakpoint.

- **Script**: `scripts/extract_reads.sh`
- **Parallelism**: One WDL task per split file (scatter)
- **CRAM support**: Auto-detects file format; adds `-T reference` for CRAM
- **Key outputs per locus**:
  - IGV BAM files
  - Discordant reads (FASTA)
  - Paired-end reads split into R1/R2/Unpaired (FASTA)
  - Genomic flanking sequences

### Step 5: IdentifyMEI

Identifies the TE subfamily by intersecting discordant read mapping positions with the RepeatMasker track.

- **Input**: Discordant read BAMs + RepeatMasker BED
- **Output**: `position_and_TE` — locus-to-TE-subfamily mapping

### Step 6: AssembleAndOrient

De novo assembles reads per locus and determines TE insertion orientation.

- **Script**: `scripts/assemble_orient.sh`
- **Assembler chain**: SPAdes → dipSPAdes → Minia → CAP3 (tries each, uses first successful result)
- **Orientation**: Determined by comparing BLAST strand of TE consensus vs genomic sequence
- **TSD detection**: K-mer comparison (size 4–24) of flanking sequences
- **Outputs**:
  - `genomeloc.strand.prediction.5.1.txt` — orientation and TSD per locus
  - Full-length and partial TE FASTA sequences

### Step 7: CreateInput

Constructs reference (TE-absent) and alternative (TE-present) allele sequences for genotyping.

- **Input**: Parsed coordinates, assembly predictions, genomic sequences
- **Output**: `.allele` file with ref/alt sequences per locus

### Step 8: CreateAlleles

Creates BWA indices for each locus allele pair.

- **Script**: `scripts/genotype/create_alternative_alleles.py`
- **Output**: Indexed FASTA files in `locusAlleles/` directory

### Step 9: GenotypeSample (parallel)

Maps each sample's reads to allele sequences and calculates genotype likelihoods.

- **Script**: `scripts/genotype/process_sample.py`
- **Parallelism**: One WDL task per sample (scatter)
- **Method**: BWA alignment → fragment counting → Li et al. genotype likelihood model
- **Output**: Per-sample VCF with GT, GQ, PL, AD fields

### Step 10: MergeVCF

Merges all individual VCFs into a single project-level VCF.

- **Output**: `<project>.TypeTE.vcf.gz` — final compressed, indexed VCF

---

## 8. Output Files

### Final Output

| File | Description |
|------|-------------|
| `<project>.TypeTE.vcf.gz` | Merged genotyped VCF for all samples |
| `<project>.TypeTE.vcf.gz.tbi` | Tabix index |

### Intermediate Files

| Directory | Contents |
|-----------|----------|
| `parsed_vcf/` | Standardized input table |
| `extracted_reads/IGV/` | Per-locus BAM files for IGV viewing |
| `extracted_reads/orientTE/` | Per-locus reads for assembly |
| `extracted_reads/ExtractGenomicsequences/` | Genomic flanking sequences |
| `identify_mei/` | RepeatMasker intersection results |
| `assembly/Assembled_TEreads/` | Assembly output per locus |
| `assembly/genomeloc.strand.prediction.*.txt` | Orientation predictions |
| `locusAlleles/` | BWA-indexed allele sequences |
| `samples/<name>/` | Per-sample genotyping results |

### VCF Format

The output VCF contains:

```
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Genotype Quality">
##FORMAT=<ID=PL,Number=3,Type=Float,Description="Phred-scaled likelihoods for AA,AB,BB">
##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Allelic depths for ref and alt">
```

Genotypes:
- `0/0` — homozygous reference (TE absent)
- `0/1` — heterozygous (TE present on one allele)
- `1/1` — homozygous alternative (TE present on both alleles)
- `.` — no data (insufficient reads)

---

## 9. Using xTea VCF Input

The pipeline natively supports xTea output. Key differences handled automatically:

| Field | xTea | MELT | How TypeTE handles it |
|-------|------|------|-----------------------|
| SVTYPE | `INS:ME:ALU` | `ALU` | Extracts TE type from both formats |
| TSD | `+AAAGAAAATTAGG` | `AAAGAAAATTAGG` | Strips +/- prefix |
| MEINFO | absent | `AluYa5,4,281,+` | Uses `AluUndef` when absent |
| STRAND | present | in MEINFO | Reads from STRAND field for xTea |
| Chromosomes | `chr1` | `1` | Preserves original naming |

### Example with Your xTea VCF

```json
{
    "TypeTE_NRef.vcf_file": "/data/HG00096.final_ALU.vcf",
    "TypeTE_NRef.bam_table": "/data/bam_table.tsv",
    "TypeTE_NRef.bam_path": "/data/cram_files/",
    "TypeTE_NRef.genome": "/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa",
    "TypeTE_NRef.rm_track": "/path/to/Ressources/RepeatMasker_Alu_hg38.bed",
    ...
}
```

The `bam_table.tsv` for a single-sample run:

```
HG00096	HG00096.final.cram
```

---

## 10. Using CRAM Files

CRAM support is built into every step. No special flags needed — the pipeline auto-detects CRAM files by their `.cram` extension and automatically adds `-T <reference>` to all samtools operations.

### Requirements for CRAM

1. CRAM files must be indexed (`.crai` file alongside `.cram`)
2. The reference genome specified in `genome` must be the same one used to create the CRAM files
3. The reference genome must be indexed with `samtools faidx`

### Generating CRAM index (if missing)

```bash
samtools index HG00096.final.cram
```

### Mixed BAM/CRAM input

The pipeline supports mixed BAM and CRAM files in the same run. Each file is detected independently.

---

## 11. Parameter Tuning

### `window_size` (default: 250)

Controls the genomic region extracted around each breakpoint: `[pos - window, pos + window]`.

- **Increase** (e.g., 500) if your reads have large insert sizes or if you're missing reads at breakpoints
- **Decrease** (e.g., 150) to reduce processing time and disk usage for high-coverage data

### `flank_size` (default: 500)

Controls flanking sequence length for allele construction.

- **Increase** if BWA alignment is ambiguous (e.g., repetitive flanks)
- Typically no need to change

### `individual_nb` (default: 1)

Number of individuals per parallel read-extraction chunk.

- **Set to 1** for maximum parallelism (one chunk per individual)
- **Increase** to reduce the number of parallel jobs (useful on shared clusters)
- Rule of thumb: `individual_nb × cpu ≈ total available cores`

### `cpu` (default: 3)

CPUs allocated to assembly (SPAdes) and other multi-threaded steps.

- **Match to available cores** divided by the number of parallel jobs

### Assembly Behavior

The pipeline tries 4 assemblers in order and uses the first successful result:

1. **SPAdes** (paired-end mode) — best for most cases
2. **dipSPAdes** (diploid mode) — handles heterozygous insertions
3. **Minia** (k-mer assembly) — fast, works with low coverage
4. **CAP3** (overlap assembly) — fallback for small datasets

---

## 12. Troubleshooting

### "samtools view" fails on CRAM files

Ensure:
- The reference genome FASTA is the exact one used for CRAM encoding
- The `.fai` index exists alongside the FASTA
- The CRAM file has a `.crai` index

```bash
samtools quickcheck HG00096.final.cram
samtools view -T ref.fa HG00096.final.cram chr1:1-100
```

### Assembly fails for all loci

Check:
- SPAdes is callable: `python3 /path/to/SPAdes/bin/spades.py --test`
- Input reads exist in `orientTE/` directory
- Sufficient disk space for assembly output

### Empty genotyping output

Check:
- BAM table sample names match VCF sample column
- BAM/CRAM files exist at `bam_path/<filename>`
- BWA version supports `bwa aln` + `bwa sampe` (version ≤0.7.17)

### VCF merge fails

Ensure `bgzip` and `tabix` are in PATH, or specify full paths in inputs JSON.

### Python errors

Verify Python 3 and pysam:
```bash
python3 -c "import pysam; print(pysam.__version__)"
```

### Checking intermediate results

Each step produces files that can be inspected:

```bash
# Check parsed VCF
head output/parsed_vcf/project.input

# Check assembly predictions
cat output/assembly/genomeloc.strand.prediction.5.1.txt

# Check allele file
head output/project.allele

# Check individual genotype
cat output/samples/HG00096/HG00096.lksummary
```

---

## 13. Migration from Legacy Pipeline

### What Changed

| Legacy | New WDL Pipeline |
|--------|------------------|
| `run_TypeTE_NRef.sh` | `wdl/TypeTE_NRef.wdl` |
| `parameterfile_NRef.init` | `wdl/inputs/TypeTE_NRef.inputs.json` |
| `input_from_melt.sh` | `scripts/parse_xTea_vcf.sh` (also supports xTea) |
| `makelist_v1.0.pl` | WDL task `MakeList` (bash) |
| `02_splitfile_jt_v3.0_pipeline.pl` | WDL task `SplitFile` (bash) |
| `03_processbam_forreadextract_v15.0.pl` | `scripts/extract_reads.sh` |
| `identify_mei_from_RM.sh` | WDL task `IdentifyMEI` (bash) |
| `04_orientTE_extractTE_v5.0_pipeline.pl` | `scripts/assemble_orient.sh` |
| `de_novo_create_input_v3.sh` | WDL task `CreateInput` (bash) |
| `insertion-genotype/*.py` (Python 2) | `scripts/genotype/*.py` (Python 3) |

### Compatibility

- The legacy pipeline scripts are still in the repository root — they are not modified or deleted
- The new WDL pipeline produces output in the same format (VCF with GT/GQ/PL/AD)
- Allele file format is identical
- The new pipeline can process the same MELT VCF files the legacy pipeline accepted

### Converting `parameterfile_NRef.init` to Inputs JSON

Map each variable:

```
# parameterfile_NRef.init          →  inputs.json key
VCF="..."                          →  "TypeTE_NRef.vcf_file"
BAMPATH="..."                      →  "TypeTE_NRef.bam_path"
BAMFILE="..."                      →  "TypeTE_NRef.bam_table"
GENOME="..."                       →  "TypeTE_NRef.genome"
RM_TRACK="..."                     →  "TypeTE_NRef.rm_track"
RM_FASTA="..."                     →  "TypeTE_NRef.rm_fasta"
OUTDIR="..."                       →  "TypeTE_NRef.output_dir"
PROJECT="..."                      →  "TypeTE_NRef.project_name"
individual_nb="..."                →  "TypeTE_NRef.individual_nb"
CPU="..."                          →  "TypeTE_NRef.cpu"
PARALLEL="..."                     →  "TypeTE_NRef.parallel"
PICARD="..."                       →  (removed — no longer needed)
BEDTOOLS="..."                     →  "TypeTE_NRef.bedtools"
SEQTK="..."                        →  (removed — no longer needed)
BAMUTILS="..."                     →  (removed — no longer needed)
SPADES="..."                       →  "TypeTE_NRef.spades_dir"
MINIA="..."                        →  "TypeTE_NRef.minia_dir"
CAP3="..."                         →  "TypeTE_NRef.cap3_dir"
BLAST="..."                        →  "TypeTE_NRef.blast_dir"
BWA="..."                          →  "TypeTE_NRef.bwa"
BGZIP="..."                        →  "TypeTE_NRef.bgzip"
TABIX="..."                        →  "TypeTE_NRef.tabix"
```
