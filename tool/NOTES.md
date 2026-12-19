# LoomDBG

LoomDBG (v0.1.0) is an original C++17 CPU metagenomic DNA assembler for paired-end Illumina sequencing reads.

## Algorithm

LoomDBG performs iterative multi-k de Bruijn graph assembly over quality-aware preprocessed Illumina reads, followed by exact dead-end overlap stitching, paired-end repeat resolution, local gap closing, conservative N-scaffolding, circular self-overlap trimming, and shift-invariant containment deduplication.

### Preprocessing and representation

- Paired-end Illumina reads are loaded in deterministic batches of 8,192 pairs. Each pair is tested for ungapped innie overlap (`ov in [15, Lmin]`, requiring exact match for `ov < 20` and at most `max(1, ov/10)` mismatches otherwise) and dovetail overlap (`ov in [20, Lmin-1]`, up to `max(1, ov/10)` mismatches). Innie matches emit a single Phred-aware consensus sequence; dovetail matches emit the error-corrected insert (when `>= 35 bp`) and record 3' 12-mer overhangs to detect adapters de novo.
- When a consensus 12-mer overhang occurs at least `max(50, n_pairs/1000)` times (with at least 50 dovetail pairs), it is trimmed from the 3' ends of unmerged pairs (allowing up to 1 mismatch for a 12-bp hit or exact 6-9 bp suffix-prefix matches). Unmerged mates also undergo terminal `Q <= 2` and `N` trimming, and internal `N` runs are split into segments of at least 35 bp.
- Preprocessed bases are stored in a byte-aligned 2-bit packed representation (`ReadStore`) alongside 2-bit quantized Phred scores (`0`: `<15` or `N`, `1`: `15-24`, `2`: `25-32`, `3`: `>=33`). Fixed-width canonical `Kmer<W>` types (`W in {1, 2, 4, 8}`) support odd `k` up to 255 using a 16-bit lookup table for reverse complements and open-addressing hash tables (`FlatHashMap`).

### Iterative multi-k de Bruijn graph and cleaning

- An adaptive odd `k` schedule is selected from `{21, 33, 49, 71, 99, 131, 165, 195, 223}` bounded above by `min(195, p95_len - 12)` (falling back to `max(21, p90_len - 6)` when `p95_len - 12 < 51`). A diagnostic `k=21` coverage spectrum (`1/64` hash-sampled) is logged; `low_cov_mode` is diagnostic only and does not branch assembly thresholds.
- At each `k`, canonical `(k+1)`-mer edges are counted across 64 hash partitions in RAM-bounded passes, keeping edges with multiplicity `>= 2` plus edges carried forward from the previous iteration's cleaned unitigs (free singletons are disallowed by default via `singleton_min_qbin = 4` to suppress PCR chimera bridges).
- Surviving edges populate a 64-shard canonical `k`-mer vertex table (`NodeInfo`). At `k <= 33`, strict dead-end-to-dead-end mercy k-mer rescue (`mercy_mode = 1`, `mercy_min_qbin = 0`) recovers read-supported paths strictly connecting an `out_deg == 0` node to an `in_deg == 0` node; for `k > k0` (`k=33`), gaps must satisfy `p - last_solid <= k - 10` to require at least 10 bp of solid overlap and limit chimeric bridging.
- Unitig compaction runs in two deterministic stages:
  - Pass A walks maximal non-branching paths in parallel without splitting unitigs or racing on visited bits. Each bidirected path is emitted exactly once via canonical endpoint ownership (`!(last_e.revcomp(k+1) < first_e)`), while relaxed atomic OR writes to `vis_out`/`vis_in` record visited edges solely for Pass B after the thread barrier. If an interior `1-in-1-out` walk encounters an exact even-length palindromic `(k+1)`-mer apex (`ne == ne.revcomp(k+1)`), it marks that edge and breaks cleanly to avoid emitting chimeric inverted fold-back contigs (`S + rc(S)`).
  - Pass B runs single-threaded after Pass A joins to emit isolated pure circular cycles (`force_cycle && !is_circ` paths are discarded) with deterministic start rotation.
- Unitigs are sorted by `(length desc, sequence asc)`, connected by exact `k`-bp overlaps, and iteratively simplified for up to 6 rounds via dead-end tip removal, simple bubble merging (banded Levenshtein identity `>= 0.88`), weak chimeric bridge pruning, first-`k`-only tiny island removal, and chain recompaction.

### Post-DBG stitching, repeat resolution, and finalization

- `stitch_unique_dead_end_overlaps` performs a single-pass prefix-seed scan over exact dead-end suffix-prefix overlaps in `[35, k-1]` (and `[max(31, 35), k-1]` after gap closing). Candidates are rejected if either endpoint has competing dead-end hits, if coverage differs by more than `4x` for `ov < 50`, or if the overlap's start or end 31-mer occurs more than twice anywhere in the unitig graph (preventing stitching across multi-copy repeats).
- `AnchorIndex` indexes unique 31-mers in 32 shards to map unmerged read pairs and auto-detect FR/RF orientation and robust trimmed/IQR insert-size statistics. FR libraries proceed to resolution (RF libraries are detected and skipped).
- Up to 3 iterations of `resolve_repeats_pe` resolve distinct 2-in-2-out repeat unitigs of length `<= ins_max - 20` with unanimous bijection or `>= 5:1` dominant pair support (subject to coverage-ratio consistency), attaching the repeat sequence to each incoming flank and deleting the standalone repeat node to keep duplication close to `1.0`.
- `close_gaps_and_scaffold` enforces mutual-best zero-competitor dead-end pairing and coverage ratio `<= 3.5`, attempting: (1) direct PE-confirmed overlap (`>= 10 bp` for `>= 2` links, `>= 12 bp` for `1` link); (2) local directed DBG gap filling over `k in {25, 21, 31}` accepting only unique paths consistent with `g_med` (`g_med in [-150, 600]` for `>= 2` links, or `<= 400` for `1` link); and (3) conservative `N`-gap scaffolding (`>= 2` links, `1 <= g_med <= 450`, `g_sd <= 100`, coverage ratio `<= 2.5`).
- Pure circular self-loops trim their trailing `k`-bp overlap. `deduplicate_and_circularize` trims residual exact self-overlaps of length `25..min(500, L/2)` on contigs `>= 1000 bp` and drops shorter contigs whose shift-invariant `1/8` hash-sampled 31-mers (`>= 15` samples) are `>= 96%` contained in longer contigs.
- Contigs of length `>= 500 bp` are written deterministically in FASTA format (`>contig_<i> len=<L>`, 80 bases per line), sorted by length descending then sequence lexicographically ascending.

## Workflow

Inputs: `run.sh <manifest.tsv> <out.fa> <threads>`, where `manifest.tsv` is tab-separated with header `sample`, `tech`, `files` (comma-separated FASTQ paths relative to the manifest, optionally gzip-compressed; R1 then R2 for paired-end Illumina). Output: FASTA contigs (`>= 500 bp`) written to `<out.fa>` (parent directories are created if absent).

Stages and source files inside `assemble/`:
1. `tool.json`: declares name `LoomDBG`, version `0.1.0`, and execution profile `{"device": "cpu", "sequence_type": "dna", "read_technologies": ["illumina"]}`.
2. `build.sh`: compiles `src/main.cpp` (including all headers under `src/`) into `bin/loomdbg` using `${CXX:-g++} -std=c++17 -O3 -pthread -DNDEBUG -Wall -Wextra -Wno-unused-result`.
3. `run.sh`: validates arguments, builds `bin/loomdbg` via `build.sh` if missing, creates the output parent directory if needed, and runs `bin/loomdbg <manifest.tsv> <out.fa> <threads>` with no environment overrides.
4. `src/main.cpp`: CLI entrypoint, optional `LOOM_*` ablation flags (defaults fixed for production), adaptive `k` schedule, multi-k loop, post-DBG resolution pipeline, and FASTA export.
5. `src/common.hpp`: 2-bit DNA utilities, `mix64`, 16-bit reverse-complement LUT, templated `Kmer<W>` (`W=1,2,4,8`), `FlatHashMap`, `ReadStore`, and `UnitigGraph`.
6. `src/io.hpp`: `read_manifest`, buffered 1 MiB `FastqReader` (streaming `.gz` inputs via `fork`/`execvp("gzip", "-dc", ...)` with `/usr/bin/gzip` fallback), and deterministic `write_fasta`.
7. `src/preprocess.hpp`: batched multi-threaded paired-end innie merging, dovetail overlap insert recovery, de novo 12-mer adapter detection/trimming, low-quality tail trimming, and internal N-splitting.
8. `src/dbg.hpp`: hash-partitioned `(k+1)`-mer counting, sharded `NodeInfo` construction, strict dead-end mercy rescue, wait-free palindrome-breaking Pass A and single-threaded Pass B unitig compaction, `k`-bp graph construction, iterative graph cleaning, and `k=21` coverage-spectrum estimation.
9. `src/resolve.hpp`: `AnchorIndex`, paired-end mapping and insert-size estimation, 2-in-2-out repeat resolution, PE-overlap/local-DBG/`N`-scaffold gap closing, repeat-safe unique dead-end overlap stitching, circular self-overlap trimming, and containment deduplication.

External dependencies: standard C++17 library, POSIX pthreads, and system `gzip -dc` for `.gz` FASTQ decompression. No external bioinformatics tools, NumPy/SciPy calls, pretrained weights, or parameter files are used.

## References

- Pevzner, P. A., Tang, H., & Waterman, M. S. (2001). An Eulerian path approach to DNA fragment assembly. *PNAS*, 98(17), 9748-9753.
- Zerbino, D. R., & Birney, E. (2008). Velvet: algorithms for de novo short read assembly using de Bruijn graphs. *Genome Research*, 18(5), 821-829.
- Magoc, T., & Salzberg, S. L. (2011). FLASH: fast length adjustment of short reads to improve genome assemblies. *Bioinformatics*, 27(21), 2957-2963.
- Bankevich, A., et al. (2012). SPAdes: a new genome assembly algorithm and its applications to single-cell sequencing. *Journal of Computational Biology*, 19(5), 455-477.
- Peng, Y., Leung, H. C. M., Yiu, S. M., & Chin, F. Y. L. (2012). IDBA-UD: a de novo assembler for single-cell and metagenomic sequencing data with highly uneven depth. *Bioinformatics*, 28(11), 1420-1428.
- Li, D., Liu, C. M., Luo, R., Sadakane, K., & Lam, T. W. (2015). MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. *Bioinformatics*, 31(10), 1674-1676.
- Nurk, S., Meleshko, D., Korobeynikov, A., & Pevzner, P. A. (2017). metaSPAdes: a new versatile metagenomic de novo assembler. *Genome Research*, 27(5), 824-834.
- Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884-i890.

## Development results

All builds and runs below were executed in scratch copies outside `assemble/` on the 8-core CPU host (64 GiB RAM limit, `ulimit -v 33554432` KiB per process). Official `minimap2` and the `benches` Python module are not installed in this environment, so **official `minimap2`-backed Scorer 5.0.0 metrics were not measured**. Instead, local quality metrics were measured with a separate custom C++ evaluator (`eval/self_score`, outside `assemble/`) implementing the Scorer 5.0.0 sparse-minimizer chaining (`k=19, w=100, MAX_GAP=1000, MAX_BW=1000, MIN_CHAIN_LEN=200, dv<=0.1`), overlap clipping, circular origin wrap, decoy handling, and `asm_quality` formulas from `../score.py`.

### Build and toolchain checks

- Default toolchain `/opt/nbb-agent-env/bin/g++` (conda-forge GCC 15.3.0): `scratch/build_copy/build.sh` compiled `bin/loomdbg` (`1.2 MiB`) cleanly with zero warnings.
- System compiler `/usr/bin/g++` (GCC 8.5.0): `CXX=/usr/bin/g++ scratch/build_gcc8/build.sh` failed because `/usr/include/c++` is not installed (`fatal error: algorithm: No such file or directory`).

### Supplied development set (`../dev/mini/`, Zymo D6300 subset)

Dataset: 661,773 paired-end `2x151 bp` Illumina reads (`reads_1.fastq.gz`, `reads_2.fastq.gz`), 8 bacterial genomes (`30,996,159 bp` total). Preprocessing merged `469,091` innie pairs (`70.9%`), recovered `102,512` dovetail adapter read-through inserts (`15.5%`, detecting `R1=AGATCGGAAGAG` and `R2=AGATCGGAAGAG` de novo and trimming 985 unmerged pairs), and left `90,105` unmerged pairs (`13.6%`), yielding `134,149,639 bp` (`~4.3x` mean depth; `k=21` median coverage `4`).

Commands for the final locked build (`final_pal_1.fa`, `final_pal_2.fa`, `final_pal_t4.fa`):

```bash
rm -rf scratch/build_copy && cp -r assemble scratch/build_copy && scratch/build_copy/build.sh
bash -c 'ulimit -v 33554432; exec timeout 300 /usr/bin/time -v scratch/build_copy/run.sh ../dev/mini/manifest.tsv scratch/runs/final_pal_1.fa 8'
./eval/self_score ../dev/mini/refs scratch/runs/final_pal_1.fa 5
bash -c 'ulimit -v 33554432; exec timeout 300 scratch/build_copy/run.sh ../dev/mini/manifest.tsv scratch/runs/final_pal_2.fa 8'
cmp scratch/runs/final_pal_1.fa scratch/runs/final_pal_2.fa
bash -c 'ulimit -v 33554432; exec timeout 420 /usr/bin/time -v scratch/build_copy/run.sh ../dev/mini/manifest.tsv scratch/runs/final_pal_t4.fa 4'
cmp scratch/runs/final_pal_1.fa scratch/runs/final_pal_t4.fa
sha256sum scratch/runs/final_pal_1.fa scratch/runs/final_pal_2.fa scratch/runs/final_pal_t4.fa
```

Final locked metrics on `../dev/mini/` (`eval/self_score`):

- `asm_quality`: `0.01945` (`chain_accuracy=0.48482`, `chain_contiguity=0.04011`)
- `chain_reference_fraction`: `0.65501` (`20,302,782 / 30,996,159 bp`)
- `chain_duplication_ratio`: `1.00094` (`target_ov=19,180`, `query_ex=4,712`)
- `chain_divergence`: `0.00113`
- `chain_gross_breaks`: `71` (`3.50 /Mbp`, `f_breaks=0.74088`)
- `placement_eff`: `0.90704` (`placed=20,324,137`, `nonred=20,300,245`, `total=22,380,695 bp`)
- `j_log_t`: `0.12505` (`j_log_t^1.5=0.04422`), `chain_block_count=17,776`
- `n_contigs (>=500)`: `17,903` (`min=500`, `max=50,314`, `max_block=50,115`, `N50/NG50=1,421/997`, `NA50/NGA50=1,381/799`, `N_bases=16,420`, exact palindromes `0`, invalid chars `0`)
- Post-DBG operations: `stitch=1,508 (rejected_repeat=625)` + `57 (rejected_repeat=497)`; `lib=0 orient=FR n=33,844 med=326 p5=209 p95=521 sd=64.5`; `resolved_2x2=0 (cands=1)`; `pe_overlap=439`, `local_asm=136`, `n_scaffold=279`; `circular_trimmed=3`.
- Runtime and memory:
  - 8 threads run 1: `175.53s` internal (`2:55.68` wall, `378%` CPU, user `630.95s`, sys `34.04s`), peak RSS `11,730,672 KiB` (`11.19 GiB`).
  - 8 threads run 2: `166.43s` internal.
  - 4 threads: `187.45s` internal (`3:07.63` wall, `304%` CPU, user `546.43s`, sys `24.76s`), peak RSS `12,045,560 KiB` (`11.49 GiB`).
- Determinism: `final_pal_1.fa`, `final_pal_2.fa`, and `final_pal_t4.fa` are byte-for-byte identical (SHA-256 `52180bf84ea333fb1409bbe0c43e9c12c565ad852b9e175e679e12bed7263b5f`).

Per-species coverage and duplication on `../dev/mini/` (`final_pal_1.fa`):

| Species | Coverage | Duplication | Placed / Ref (bp) |
| --- | ---: | ---: | ---: |
| `Bacillus_subtilis` | `0.6672` | `1.0008` | `2,699,074 / 4,045,677` |
| `Enterococcus_faecalis` | `0.8494` | `1.0014` | `2,416,834 / 2,845,392` |
| `Escherichia_coli` | `0.5450` | `1.0008` | `2,657,031 / 4,875,441` |
| `Lactobacillus_fermentum` | `0.8635` | `1.0014` | `1,645,256 / 1,905,333` |
| `Listeria_monocytogenes` | `0.8243` | `1.0011` | `2,466,492 / 2,992,342` |
| `Pseudomonas_aeruginosa` | `0.5051` | `1.0004` | `3,430,837 / 6,792,330` |
| `Salmonella_enterica` | `0.5905` | `1.0011` | `2,840,068 / 4,809,318` |
| `Staphylococcus_aureus` | `0.7864` | `1.0009` | `2,147,190 / 2,730,326` |

Key saved ablations on `../dev/mini/` (re-scored with `./eval/self_score ../dev/mini/refs scratch/runs/<name>.fa 0`):

| Run | Key change | `asm_quality` | Ref frac | Dup | Breaks (/Mbp) | N50 / NA50 | Max contig |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `baseline` | `Q>=25` singletons, legacy interior mercy, no stitch/resolve | `0.00860` | `0.62491` | `1.00386` | `193 (9.96)` | `1155 / 1096` | `16807` |
| `c2_mercy` | `cnt>=2`, legacy interior mercy | `0.00612` | `0.56698` | `1.00304` | `249 (14.17)` | `1115 / 1045` | `16514` |
| `c2_nomercy` | `cnt>=2`, no mercy | `0.00601` | `0.36213` | `1.00086` | `8 (0.71)` | `869 / 801` | `19211` |
| `c2_strict_mercy` | Strict dead-end mercy (all `k`, `Q>=15`) | `0.01587` | `0.65766` | `1.00167` | `122 (5.98)` | `1374 / 1330` | `39471` |
| `r5_mk0_res` | Mercy `k0`-only + stitch + resolve + dedup | `0.01688` | `0.61929` | `1.00104` | `65 (3.39)` | `1298 / 1252` | `39471` |
| `r6c` | Allow `mercy_qbin=0` at `k0` | `0.01772` | `0.63189` | `1.00089` | `67 (3.42)` | `1336 / 1290` | `50314` |
| `r7a` | Enable `N`-scaffold (`min=2`) | `0.01791` | `0.63177` | `1.00089` | `65 (3.32)` | `1344 / 1303` | `50314` |
| `r8a` | Enable 1-link local gap fill | `0.01801` | `0.63312` | `1.00090` | `66 (3.36)` | `1352 / 1313` | `50314` |
| `r10a` | Repeat-safe stitch (`mercy_max_k=0`) | `0.01837` | `0.63138` | `1.00086` | `58 (2.96)` | `1344 / 1304` | `50314` |
| `r10b` | `mercy_max_k=33`, `mercy_kgt0_ov=16` | `0.01922` | `0.65270` | `1.00094` | `71 (3.51)` | `1410 / 1371` | `50314` |
| `final_pal_1` | Locked defaults (`mercy_max_k=33`, `ov=10`, wait-free palindrome-breaking Pass A) | `0.01945` | `0.65501` | `1.00094` | `71 (3.50)` | `1421 / 1381` | `50314` |

Note on Pass A correctness fix: replacing atomic `vis` claiming in Pass A initially eliminated unitig-split orientation races but allowed walks to cross exact even-length palindromic `(k+1)`-mer apexes, creating 88 exact palindromic fold-back contigs (`final_det_1.fa`, `150` breaks, `asm_quality=0.01456`). Adding the explicit `ne == ne.revcomp(k+1)` break in `walk_unitig_pass_a` eliminated all 88 palindromic fold-backs (`0` remaining) and restored `asm_quality=0.01945` with byte-for-bit determinism across runs and thread counts.

### Synthetic non-overlapping benchmark (separate from supplied dev data)

Because `../dev/mini/` is heavily overlapping (`70.9%` innie, `15.5%` dovetail) and low depth (`~4.3x`), an additional synthetic dataset (`scratch/synth_nonov/manifest.tsv`, `1,072,816` non-overlapping `2x150 bp` pairs, insert `450±55 bp`, `0.3%` substitution errors, uneven depth `10x-50x` across 4 bacteria plus a `1 Mbp` circular `d1.decoy` at `15x` with one `300 bp` internal repeat) was generated to exercise repeat resolution, non-overlapping scaffolding, and decoy separation.

Command:

```bash
bash -c 'ulimit -v 33554432; exec timeout 360 /usr/bin/time -v scratch/build_copy/run.sh scratch/synth_nonov/manifest.tsv scratch/runs/final_synth_nonov.fa 8'
./eval/self_score scratch/synth_nonov/refs scratch/runs/final_synth_nonov.fa 5
```

Result (`final_synth_nonov.fa`, locked defaults):

- `asm_quality`: `0.37345` (`chain_accuracy=0.87619`, `chain_contiguity=0.42622`; `self_score` retains `d1.decoy` in its `14,556,777 bp` denominator, while bacterial coverage is `13,239,010 / 13,556,777 = 0.97656`)
- `chain_duplication_ratio`: `1.00020` (`target_ov=2,700`, `query_ex=441`), `chain_divergence`: `0.00033`
- `chain_gross_breaks`: `5` (`0.38 /Mbp`, `f_breaks=0.96360`)
- `placement_eff`: `0.99626`, `j_log_t`: `0.56777`, `n_contigs=405`, `N50/NG50=88,512/84,782`, `NA50/NGA50=77,747/63,751`, `max=472,497/395,872`, `N_bases=968`, `pal=0`, `bad_chars=0`
- Operations: `stitch=20 (rejected_repeat=670)` + `0 (rejected_repeat=550)`, `resolved_2x2=2`, `pe_overlap=106`, `local_asm=33`, `n_scaffold=33`, `circular_trimmed=3`, `circular=2`.
- Per-species coverage (duplication): `Bacillus_subtilis 0.9851 (1.0000)`, `Escherichia_coli 0.9769 (1.0003)`, `Lactobacillus_fermentum 0.9434 (1.0004)`, `Staphylococcus_aureus 0.9863 (1.0001)`, `d1.decoy 0.0000` (excluded as pure decoy, zero cross-chimeras).
- Runtime and memory: `160.37s` internal (`2:40.54` wall, `558%` CPU, user `869.15s`, sys `27.12s`), peak RSS `6,159,764 KiB` (`5.87 GiB`).
- Tradeoff note: the prior `mercy_max_k=0` run (`synth_nonov_v2.fa`) scored slightly higher on this higher-depth synthetic set (`asm_quality=0.38336`, `N50=96,407`, `NA50=84,479`, `max=538,659`, `breaks=5`, `dup=1.00018`); locking `mercy_max_k=33` favors the supplied low-depth `../dev/mini/` data (`0.01945` vs `0.01837`) with the same break count (`5`) and lower runtime on `synth_nonov`.

### Functional edge cases

Verified on the final locked binary (`scratch/build_copy/run.sh`, 4 threads):
- Multi-sample manifest mixing one plain overlapping pair (`1,200 bp`) and one gzipped non-overlapping pair (`1,500 bp`, insert `380 bp`) with a non-existent nested output parent directory: exited 0, created directory, emitted `>contig_1 len=1490` and `>contig_2 len=1200`.
- Single-file Illumina fallback (`single2.tsv`): exited 0, emitted `>contig_1 len=1260`.
- Empty FASTQ input (`empty.tsv`): exited 0, wrote 0-byte FASTA.
- `tool.json` validated against JSON syntax and schema constraints.

### Unmeasured quantities

- Official `minimap2`-backed Scorer 5.0.0 scores (unmeasured: `minimap2` is unavailable in this environment).
- Single-thread (`threads=1`) and `>8`-thread scaling on `../dev/mini/` (unmeasured to stay within the session time budget; 4-thread and 8-thread runs were measured).
- Real high-depth (`>=20x`), large-scale (`>10 Gbp`), non-overlapping, mixed-library, `RF`/mate-pair, `ont`, and `hifi` metagenomes (unmeasured: only `../dev/mini/` Illumina paired-end data was supplied).
- Memory behavior beyond the `ulimit -v 33554432` KiB cap and runtime under alternate host CPUs (unmeasured).

## Limits

- Declares and supports only CPU DNA Illumina libraries (`read_technologies: ["illumina"]`). Long-read `ont` and `hifi` inputs and mixed-technology manifests are unsupported and omitted from `tool.json`.
- Building offline requires a C++17 toolchain with standard library headers on `PATH` (or via `CXX`); the host's `/usr/bin/g++` lacks `/usr/include/c++`, whereas `/opt/nbb-agent-env/bin/g++` succeeds. Gzip decompression requires `gzip` in `PATH` or `/usr/bin/gzip`.
- On very low-depth metagenomes such as `../dev/mini/` (`~4.3x` mean effective depth), contiguity is strongly bounded by uncovered sequencing gaps, leaving `N50=1,421` and `65.5%` reference coverage despite low duplication (`1.00094`).
- Allowing `mercy_min_qbin=0` at `k <= 33` helps recover low-depth dropouts on `../dev/mini/` but slightly trades off `N50` on the higher-depth synthetic benchmark and can bridge low-level PCR chimeras or closely related inter-species shared k-mers (`71` gross breaks on `../dev/mini/`).
- Repeat resolution only handles clean 2-in-2-out FR repeats up to `ins_max - 20`; RF mate-pair libraries are detected during insert estimation but skipped during repeat resolution and gap closing.
- Conservative `N`-scaffolding introduces estimated gap lengths (`16,420` `N` bases on `../dev/mini/`), which can carry insert-size variance.
- `stitch_unique_dead_end_overlaps` stores global 31-mer graph counts keyed by 64-bit hashes without exact full-key comparison (negligible collision risk at bacterial graph sizes).
- Peak RSS on `../dev/mini/` is `~11.2-11.5 GiB` under the 64 GiB session cap; very large metagenomes trigger multi-pass hash-partitioned counting (`target_pass_bytes=2.0e9`), which bounds edge-counter memory at the cost of extra read passes.
- `eval/self_score` is a local approximation and may differ from official `minimap2` Scorer 5.0.0 alignments, especially near divergent regions or short repeats.
