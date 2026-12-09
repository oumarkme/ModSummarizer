# RESULTS

## 2026-12-09 (v0.3.0): faster CRAM reading, same counts

* Counts after the rewrite of the read path still match modkit 0.6.4: 150 of 150 files (fixed 0.75
  and no filtering), 75 of 75 (estimated threshold), and fixed 0.66 and 0.9 on a 20 kb region.
* Old and new versions gave identical summary and sites sheets for 3 CRAM samples and 1 BAM
  (5 Mb, estimated threshold), and for 6 CRAM variants made with samtools (3.0, 3.1, archive,
  no reference, bzip2 and lzma, 4 slices per container).
* Time for 5 Mb of one ONT sample (summary only, best of 5): old 2.7 s; new 2.15 s on 1 thread and
  1.27 s on 3 threads. `samtools view -c` took 0.35 s. Decompressing blocks was 1.65 s of the old
  1.98 s of reading; the pileup took 0.14 s. BAM time did not change (1.33 s).
* Caveat: the `mv` (move table) tag is the other large block and is still decompressed.

## 2026-12-09: counts and speed against modkit 0.6.4 (v0.1.0)

* **Per-position counts, 25 ONT samples** (23 adaptive sampling, 2 WGS), hg38, one 208 bp region
  with 19 CpGs, `--cpg --combine-strands --phased`, 5mC and 5hmC: all 150 bedMethyl files
  (25 samples x 3 haplotype tracks x filter `C:0.75` and no filtering) were identical in rows and
  in all eight count columns. Command: `scripts/compare_modkit.sh`.
* **One sample, 20 kb region**: identical at `C:0.75` with strands combined, strands apart, and
  every cytosine position (up to 1,446 rows per track).
* **One WGS sample, 1 Mb region** (2,238 reads): identical (28,254 combined rows). Wall time 1.0 s
  and peak memory 57 MB, against 2.4 s (about 0.5 s of it container start) and 756 MB for
  `modkit pileup -t 4`. WSL2, 6 logical CPUs, files on a network share, warm cache.
* **Input formats**: BAM with `.bai`, BAM with `.csi`, and reference-based CRAM 3.1 gave the same
  counts as the source CRAM (written without reference).
* **Estimated threshold** (10th percentile, per sample and region): the threshold and all counts
  were identical to modkit for 25 samples x 3 tracks (75 files), and for the 20 kb region when
  modkit read every read (`--sampling-frac 1.0`). With its default sampling, modkit used 74 of 94
  reads on the 20 kb region and its threshold differed (0.752 against 0.744). Seven fixed
  thresholds (0.5 to 0.99) and the read-edge filter (50 bases) also matched.
* Caveats: parity was tested on ONT `dorado` calls (`C+h?`, `C+m?`). Implicit-mode (`.`) tags,
  6mA, and ChEBI codes have unit tests only. Other motifs, every-position counting, combined
  modifications, per-modification thresholds, and soft masking matched modkit in a code review on
  one sample, not on all 25.
