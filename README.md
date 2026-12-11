# distiller-nf (DSL2 v0.4.0)

## Modular, high-performance Hi-C & Micro-C mapping pipeline (Nextflow DSL2)

`distiller-nf` aligns paired-end Hi-C / Micro-C sequencing reads, parses chimeric walks into `.pairs`, removes PCR/optical duplicates, generates multi-resolution `.cool` / `.mcool` (and optional `.hic`) contact matrices, and aggregates QC into **MultiQC**.

### Highlights in v0.4.0 (DSL2 & Fat-Node Modernization)

- **Modern Nextflow DSL2 (`>=23.04`–`26.x+`, Java 17/21):** Full modular DSL2 workflow (`distiller_dsl2.nf` / `main.nf`) with per-library `groupKey` streaming (no global batch barrier between mapping and deduplication) and automatic MultiQC generation even when `library_groups` is omitted.
- **Modernized Dependencies (`environment.yml` & `mambaorg/micromamba` Docker image):** Python 3.11, `pairtools >=1.1.3`, `cooler >=0.10.3` (`0.12.x`), `hictk >=2.2`, `bwa 0.7.19`, `bwa-mem2 2.3`, `minimap2`, `bowtie2`, `samtools >=1.20`, `fastp`, `seqkit`, `sra-tools >=3.1.1`, `multiqc >=1.25`, Intel ISA-L (`igzip`), `lz4`, and `zstd` (`conda-forge` + `bioconda` only).
- **High-Throughput Multi-Core & Fat-Node Optimizations (`-profile fatnode` / `-profile fatnode_docker`):**
  - **Parallel SIMD FASTQ chunking:** Simultaneous R1/R2 splitting using `igzip` (`~5.4x` faster) with `publish_intermediates = false` by default to eliminate multi-terabyte scratch copies.
  - **Partitioned thread budgets & in-RAM sorting:** Explicit CPU partitioning across `fastp`, aligner, and `pairtools sort`, `lz4`/`zst` ephemeral chunks, and `/dev/shm` / SSD temporary directories.
  - **Coordinate-band sharded parallel deduplication (`dedup.sharded: true`):** Parallelizes `pairtools merge + dedup` across $N$ genomic coordinate bands with lookback halos (`>10x` faster deduplication, working equally well on single-chromosome bacterial genomes and multi-chromosome eukaryotes).
  - **C++ `hictk` matrix & ICE balancing engine (`bin.engine: 'hictk'`):** Produces 100% pixel-exact, `cooler`-compatible `.cool`/`.mcool` matrices (`r = 1.0` ICE weights) `2.3x` faster with `~9x` lower RAM than `cooler`, plus optional `.hic` export (`bin.make_hic: true`).

---

### Quick Start

#### 1. Create the Mamba/Conda Environment (Recommended on Local / Fat-Node Servers)

```bash
mamba env create -f environment.yml -n distiller-modern
```

#### 2. Run on a Fat Node (e.g., 256 CPUs / 1 TB RAM)

Put Nextflow's `-work-dir` on fast local SSD (e.g., `/mnt/ssd/work/<run>`) while reading FASTQs and publishing final outputs (`pairs_library`, `coolers_library`, `multiqc`) to your project directory:

```bash
nextflow run /path/to/distiller-nf/distiller_dsl2.nf \
  -params-file project.yml \
  -profile fatnode \
  --conda_env /home/ilya/miniconda3/envs/distiller-modern \
  -work-dir /mnt/ssd/tmp/nf_work_myrun
```

Or run containerized with Docker (`-profile fatnode_docker`):

```bash
cd docker && bash build.sh && cd ..
nextflow run /path/to/distiller-nf/distiller_dsl2.nf \
  -params-file project.yml \
  -profile fatnode_docker \
  -work-dir /mnt/ssd/tmp/nf_work_myrun
```

### Benchmarking & Output Concordance Validation

See [`benchmarks/BENCHMARK_REPORT.md`](benchmarks/BENCHMARK_REPORT.md) for detailed empirical benchmarks and concordance validation on a 256-CPU / 1 TB RAM node (~1.15B Micro-C read pairs binned to 10 bp resolution: **2h 21m $\rightarrow$ 52m 20s**, 3.0$\times$ fewer CPU-hours, $r > 0.99993$ at 10 bp).

Use `benchmarks/compare_outputs.py` to verify exact `.dedup.stats` and multi-resolution `.mcool` pixel & ICE weight concordance against reference runs:

```bash
python benchmarks/compare_outputs.py \
  --ref-stats ref/sample.dedup.stats \
  --cand-stats new/sample.dedup.stats \
  --ref-mcool ref/sample.mapq_30.10.mcool \
  --cand-mcool new/sample.mapq_30.10.mcool
```
