### 0.4.0 (2026-12-11) ###

* Complete Nextflow DSL2 modernization (`>=23.04`–`26.x+`), fixing `local_truncate`, unchunked tuple staging, optional `library_groups`, `merge_zoom` `--no-balance`, thread-safe parameter lookups, and always-on `MultiQC` reporting.
* Modernize `environment.yml` and `docker/Dockerfile` (`mambaorg/micromamba:2.0-debian12-slim`, Python 3.11, `pairtools>=1.1.3`, `cooler>=0.10.3`, `hictk>=2.2`, `bwa-mem2>=2.3`, `isa-l`/`igzip`, `lz4`, `zstd`, `multiqc>=1.25`).
* Add `-profile fatnode` and `-profile fatnode_docker` tuned for high-core servers (256 CPUs / 1 TB RAM) with `/dev/shm` & SSD scratch usage and `lz4` ephemeral chunk compression.
* Parallelize paired-end FASTQ chunking with `igzip` and skip publishing ephemeral chunks by default (`publish_intermediates = false`).
* Unblock per-library streaming between `map_parse_sort` and `merge_dedup` via dynamic `groupKey`.
* Add coordinate-band sharded parallel deduplication (`dedup.sharded: true`, `bin/split_pairs_bands`, `bin/dedup_band_worker`) for >10x faster deduplication on both single-contig bacterial and multi-chromosome genomes.
* Add C++ `hictk` binning, zoomification, in-memory ICE balancing (`bin.engine: 'hictk'`), compiled `gawk` MAPQ filtering fast-path, selective per-filter balancing (`bin.balance_filters`), and optional `.hic` v9 export (`bin.make_hic: true`).
* Add `benchmarks/compare_outputs.py` concordance validator and GitHub Actions CI.

### 0.3.3 (2019-07-24) ###

* upgrade dependencies in docker environment
* set up deployment via CI

### 0.3.2 (2019-04-05) ###

* bugfixes in cooler

### 0.3.1 (2019-01-03) ###

* bugfixes in cooler, fastqc task and apt.list

### 0.3.0 (2019-01-02) ###

A major update of the pipeline and the config syntax.
* Simplify and speed up the pipeline by merging several groups of processes.
* Greatly reduce the storage requirements down to ~2x of the fastq.gz size.
* Introduce custom pair filtering during binning.
* Make .mcools with custom resolutions.
* Speed up the .sra->.fastq.gz conversion.
* Rename multiple config options.
* Switch from pbgzip to native bgzip multithreading.
* Allow users to change the location of the temp files.
* Post the list of the packages inside the docker on github.
