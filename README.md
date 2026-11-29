# DingoLift

DingoLift (`0.1.0rc1`) is a `GPL-3.0` Rust-accelerated derivative of [Liftoff 1.6.3](https://github.com/agshumate/Liftoff) for lifting eukaryotic gene annotations between strain and reference genome assemblies. It installs side-by-side alongside stock `liftoff` under the `dingolift` package and `dingolift` CLI with zero module shadowing and zero required third-party Python dependencies.

## What DingoLift changes relative to Liftoff 1.6.3

- **In-memory Rust GFF3/GTF feature store (`gff_store.rs`)**: parses plain or gzipped GFF3 and GTF files directly into memory without building a disk-backed `gffutils` SQLite database. Supplying an existing `gffutils` database with `-db` remains supported via Python's built-in `sqlite3`.
- **Rust FASTA, SAM/PAF CIGAR projection, DAG liftover, ORF validation, and polish alignment (`lift_core.rs`)**:
  - Zero-copy `mmap` FASTA slicing with optional `.fai` reading and zero writes to read-only reference directories.
  - Native SAM and PAF CIGAR block projection and exon-overlap filtering with zero `pysam` or `libhts` linkage.
  - Exact Liftoff alignment chaining DAG and Dijkstra shortest-path coordinate projection in Rust.
  - Parallel `rayon` CDS translation and ORF status verification (`matches_ref_protein`, `valid_ORF`, `missing_start_codon`, `missing_stop_codon`, `inframe_stop_codon`, `partial_ORF`).
  - Built-in semi-global affine-gap exon polishing (`-polish`) matching Liftoff's `sg_dx` scoring scheme without compiling `parasail`.
- **Alignment reuse (`--reuse-alignment <SAM_OR_PAF>`)**: skips redundant `minimap2` alignment on iterative strain annotation runs, and automatically reuses the primary alignment for `-copies` when `-flank 0`.
- **Advisory memory budget (`--memory-budget <SIZE>`)**: parses budgets such as `512M`, `2G`, or `4GiB` to tune `minimap2` `-I` / `-K` batch sizes and bound worker concurrency while preserving explicit `-mm2_options`.
- **Aligner auto-detection**: honors `-m <PATH>` when provided, otherwise auto-detects `whippetmap` or `minimap2`.
- **Pure-Python fallback (`DINGOLIFT_FORCE_PYTHON=1`)**: routes every accelerated stage through pure Python standard library implementations for parity auditing and portability checks.

## Usage

```bash
# Standard whole-genome gene annotation transfer
dingolift -g ref.gff3 -o lifted.gff3 -u unmapped.txt -p 4 target.fa ref.fa

# Find extra gene copies and polish broken ORFs with an advisory memory budget
dingolift -g ref.gff3 -o lifted.gff3 -copies -sc 0.95 -polish --memory-budget 2G -p 4 target.fa ref.fa

# Reuse an existing SAM or PAF alignment without re-running minimap2
dingolift -g ref.gff3 -o lifted.gff3 --reuse-alignment existing.sam target.fa ref.fa

# Force pure-Python fallback
DINGOLIFT_FORCE_PYTHON=1 dingolift -g ref.gff3 -o lifted.gff3 target.fa ref.fa
```

## License and attribution

DingoLift preserves the original GNU General Public License v3.0 (`LICENSE`) and upstream attribution to Alaina Shumate and Steven L. Salzberg (Liftoff v1.6.3, commit `35a4e5536414c4ac3b49873f427388d54bc24fd7`). See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for full license terms and bundled Cargo crate notices.
