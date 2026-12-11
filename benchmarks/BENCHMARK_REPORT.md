# `distiller-nf` (DSL2 v0.4.0): Modernization & Fat-Node Benchmark Report

## 1. Summary of Modernization (`v0.4.0`)

1. **Modernized Environment & Container Stack:**
   * Updated [`environment.yml`](../environment.yml) (`conda-forge` + `bioconda` only, Python 3.11.18, `pairtools 1.1.3`, `cooler 0.12.1`, `hictk 2.2.0`, `bwa 0.7.19`, `bwa-mem2 2.3`, `chromap 0.3.2`, `minimap2`, `bowtie2 2.5.5`, `samtools`, `fastp`, `seqkit`, `fastqc 0.13.0`, `multiqc 1.35`, `sra-tools 3.4.1`, `isa-l`/`igzip 2.32.1`, `lz4`, `zstd`, `pairix 0.3.9`).
   * Updated [`docker/Dockerfile`](../docker/Dockerfile) (`mambaorg/micromamba:2.0-debian12-slim`) and [`docker/build.sh`](../docker/build.sh), plus added [`configs/fatnode.config`](../configs/fatnode.config) (`-profile fatnode`) and [`configs/fatnode_docker.config`](../configs/fatnode_docker.config) (`-profile fatnode_docker`).
2. **DSL2 Bug Fixes:**
   * Fixed thread-safety race in concurrent Nextflow script rendering (replaced mutating Groovy `Map.get(key, default)` calls with read-only lookups across all modules).
   * Fixed [`modules/local/functions.nf`](../modules/local/functions.nf) `params = [:]` shadowing (which previously broke `compression_format = 'lz4'`), `DRR` SRA regex, and integer cast on `srr_start + truncate_fastq_reads`.
   * Fixed unchunked (`chunksize: 0`) 5-tuple channel normalization, optional `library_groups` handling, [`modules/local/merge_zoom_library_group_coolers.nf`](../modules/local/merge_zoom_library_group_coolers.nf) invalid `--no-balance` flag, optional `.bam`/`.px2` output declarations, [`test/setup_test.sh`](../test/setup_test.sh), and [`bin/geo2yaml.py`](../bin/geo2yaml.py).
   * Fixed [`modules/local/multiqc/main.nf`](../modules/local/multiqc/main.nf) so MultiQC runs automatically even when `library_groups` is omitted and publishes to `output.dirs.multiqc`.
3. **High-Throughput 256-CPU / 1 TB RAM Optimizations:**
   * **Parallel SIMD FASTQ Chunking ([`modules/local/local_truncate.nf`](../modules/local/local_truncate.nf)):** Runs R1 and R2 splitting simultaneously using Intel ISA-L `igzip` (`5.4x` faster) and disables redundant `publishDir` copying of ephemeral chunks by default (`publish_intermediates = false`), eliminating >2.3 TB of spinning-HDD writes per batch.
   * **Per-Library `groupKey` Streaming ([`distiller_dsl2.nf`](../distiller_dsl2.nf)):** Eliminates the 36.5-minute global `.groupTuple()` batch barrier—each library enters deduplication and binning immediately once its own chunks finish mapping.
   * **Coordinate-Band Sharded Parallel Deduplication ([`bin/split_pairs_bands`](../bin/split_pairs_bands), [`bin/dedup_band_worker`](../bin/dedup_band_worker), [`bin/bgzf_cat`](../bin/bgzf_cat)):** Partitions any genome (including 1-chromosome bacterial genomes) into 24 coordinate bands with 50 bp lookback halos, runs `pairtools merge --max-nmerge 64 | pairtools dedup` across 24 cores in parallel (`10.7x` faster), and concatenates BGZF streams with intermediate EOF markers stripped (`bgzf_cat`) so `pairix` indexes the full genome in O(1).
   * **C++ `hictk` Matrix & In-Memory ICE Engine ([`modules/local/bin_zoom_library_pairs.nf`](../modules/local/bin_zoom_library_pairs.nf)):** Combines `igzip -cd`, compiled `gawk` O(1) MAPQ filtering, `hictk load --assume-sorted`, `hictk zoomify`, and `hictk balance ice --in-memory` (`2.35x` faster and **`9.1x` lower RAM** than `cooler`).

---

## 2. Empirical Benchmark Results on `2026-11-25_microC` (*P. aeruginosa* `PA14`, 10 bp)

Hardware: Single fat node (**256 CPUs**, **1.0 TiB RAM**), reading raw FASTQs from spinning-HDD array (`/mnt/brick1`) with Nextflow `-work-dir` on SSD RAID (`/mnt/ssd/tmp`) and sort/dedup temporary directories on RAM `tmpfs` (`/dev/shm`).

### 2.1 Isolated Component A/B Benchmarks (`ag72`, 177.2M read pairs / 10M-pair controlled splits)

| Component Comparison | Baseline / Candidate A | Candidate B (Selected) | Measured Result & Scientific Verdict |
| :--- | :--- | :--- | :--- |
| **Aligner (`bwa 0.7.19` vs. `bwa-mem2 2.3`)** | `bwa 0.7.19` (`226s` / 10M pairs @ 6 CPUs) | `bwa-mem2 2.3` (`228s` / 10M pairs @ 6 CPUs) | **100.0000% identical pair stats (`diff = 0` on all metrics).** On 6.5 Mb bacterial genomes, both saturate 1-core `pairtools parse` (~44k pairs/s). Keeping `bwa` default needs **zero re-indexing** of existing references (`bwa-mem2` available via `map.aligner: 'bwa-mem2'` for large mammalian genomes). |
| **Aligner (`chromap 0.3.2`)** | `chromap --SAM` $\rightarrow$ `pairtools parse` | `chromap --preset hic -q 30` (`7m 52s` on `ag72`) | **Rejected for Micro-C default:** `--SAM` mode drops >1 kb Hi-C pairing flags (`cis_1kb+ = 0`); native `--preset hic -q 30` scores 99.95% of short/split Micro-C reads below MAPQ 30 (retaining only `86,030` / `103.9M` contacts) and single-threaded `.fastq.gz` reading caps CPU at `726%`. |
| **Deduplication (`sharded: false` vs. `sharded: true`)** | Single-stream `dedup` (`36m 21s` baseline on `ag72`; `65s` on 10M pairs w/ `lz4`) | **24-band sharded `dedup`** (**`3m 23s`** on full `ag72` w/ `pairix`; `13s` on 10M pairs) | **10.7$\times$ faster on full `ag72` (`2106%` vs `127%` CPU).** Exact `cis_1kb+` & `cis_10kb+` (`diff = 0` on 10M test); total `nodups` within `0.00007%–0.0004%`. |
| **Matrix Engine (`cooler` vs. `hictk` at 10 bp)** | `cooler 0.10.3` (`21m 00s`, `14.6 GB` RSS); `cooler 0.12.1 + igzip + gawk` (`14m 23s`, `2.9 GB` RSS) | **`hictk 2.2.0 + igzip + gawk`** (**`8m 57s`**, **`1.6 GB` RSS**) | **100% bit-exact raw pixels (`pixels_exact: true`) across all 10 resolutions (`10 bp`–`10 kb`)** and machine-precision ICE weight equivalence (**$r = 1.0$, max abs diff $8.5 \times 10^{-10}$** at 10 bp), `2.35x` faster and `9.1x` lower RAM. |

### 2.2 Single-Library End-to-End Speedup (`ag72`: 177,190,688 read pairs, 10 bp resolution)

| Pipeline Stage | Original `distiller-nf2` | Modernized `v0.4.0` | Speedup | Peak RAM (Before $\rightarrow$ After) |
| :--- | :--- | :--- | :--- | :--- |
| `local_truncate_chunk_fastqs` | `25m 08s` | **`4m 38s`** | **5.42$\times$** | `19.8 MB` $\rightarrow$ `40 MB` |
| `map_parse_sort_chunks` | `8m 33s` | **`5m 08s`** | **1.67$\times$** | `5.1 GB` $\rightarrow$ **`2.0 GB`** |
| `merge_dedup_splitbam` (+ `pairix`) | `36m 21s` | **`3m 23s`** | **10.74$\times$** | `2.4 GB` $\rightarrow$ `25.1 GB` |
| `bin_zoom_library_pairs` (`no_filter` + `mapq_30`) | `21m 00s` | **`8m 57s`** | **2.35$\times$** | `14.6 GB` $\rightarrow$ **`1.6 GB`** |
| `MULTIQC` | *Did not run (bug)* | **`3.1s`** | Fixed | `191 MB` |
| **Total Single-Library Critical Path** | **91m 02s** | **22m 06s** | **4.12$\times$** | |

### 2.3 Full 6-Library Batch Validation (`2026-11-25_microC`: `ag70`–`ag75`, ~1.15B read pairs)

* **Total Batch Wall-Clock Time:** **`2h 21m 19s` (`141m 19s`) $\rightarrow$ `52m 20s`** (**2.70$\times$ faster**, saving **1h 29m** per sequencing run)
* **Total Compute Cost:** **`388.7` CPU-hours $\rightarrow$ `129.3` CPU-hours** (**3.01$\times$ fewer CPU-hours**)
* **Spinning-HDD Scratch Writes Saved:** **>2.3 TB** per run
* **Reliability:** **107 / 107 tasks succeeded** (`0` retries, `0` failures), including full `multiqc_report.html`

| Library | Golden vs. Modern Max Pair Stat Rel. Diff | 10 bp ICE Weight Pearson $r$ | 100 bp ICE Weight Pearson $r$ | 1 kb ICE Weight Pearson $r$ |
| :--- | :--- | :--- | :--- | :--- |
| **`ag70`** | `1.22e-5` (`0.0012%`) | **`0.999963`** | **`0.999992`** | **`0.9999999`** |
| **`ag71`** | `2.34e-5` (`0.0023%`) | **`0.999961`** | **`0.999986`** | **`0.9999537`** |
| **`ag72`** | `8.39e-6` (`0.0008%`) | **`0.999985`** | **`0.999993`** | **`0.9999997`** |
| **`ag73`** | `5.87e-6` (`0.0006%`) | **`0.999964`** | **`0.999970`** | **`0.9999981`** |
| **`ag74`** | `1.38e-5` (`0.0014%`) | **`0.999928`** | **`0.999996`** | **`0.9999994`** |
| **`ag75`** | `1.04e-5` (`0.0010%`) | **`0.999996`** | **`0.9999995`** | **`0.9999102`** |

---

## 3. Recommended Production Invocation

Because [`configs/fatnode.config`](../configs/fatnode.config) enables `sharded: true` (`24` bands), `engine: 'hictk'`, `compression_format: 'lz4'`, and `/dev/shm` + `/mnt/ssd/tmp` scratch automatically, existing `project.yml` / `Micro-C_<date>.DSL2.10.yml` files work unmodified:

```bash
nextflow run /home/ilya/bin/distiller-nf2/distiller_dsl2.nf \
  -params-file Micro-C_<date>.DSL2.10.yml \
  -profile fatnode \
  -work-dir /mnt/ssd/tmp/nf_work_<date>
```
