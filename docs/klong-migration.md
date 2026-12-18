# Klong migration and test plan

Klong retains the MEGAHIT SdBG core and builds on its k-mer counting,
iterative edge extraction, and graph utilities. The project name and the
native initial assembly, extension, and flanking workflow belong in the Klong
documentation. Preserve MEGAHIT citations, copyright notices, and third-party
licenses through the migration.

## Stages

| Stage | Changes | Verification before advancing |
| --- | --- | --- |
| 0. Record the baseline | Keep a Release build from `b9b6a768` and record its options and test results. Retain the supplied E. coli reads and reference in `test_run/`. | Run the full suite and the built-in smoke test. Assemble E. coli and retain the log, final contigs, and reference alignments. |
| 1. Rename the native project | Use `klong` for the installed executable and `klong_core` for the development target. Update help, version output, package paths, container and CI entry points, and current usage docs. Keep the existing native checkpoint format and test-harness variables during the transition. | Verify a clean build and install, subcommand dispatch, both gzip backends, and continuation of a run made by the previous binary. Compare the E. coli assembly and runtime with Stage 0. |
| 2. Remove mercy k-mers | Remove the mercy options and trace candidate generation and consumption through the native workflow, `count`, `read2sdbg`, and `seq2sdbg`. Retain the shared solid-edge and graph paths. For native checkpoints made with mercy enabled, invalidate the first affected stage and its dependent stages before continuing. | Confirm old default checkpoints still resume and old mercy-enabled checkpoints rebuild affected graphs. Exercise both normal graph construction and `--kmin-1pass`; compare retained binary edge data and E. coli assembly results against a mercy-disabled baseline. Check the baseline and candidate logs for changes in graph construction time and peak memory. |
| 3. Remove other unused code | Audit compiled entry points, state and file formats, tests, and vendor dependencies. Port any remaining regression tests from the historical Python launcher before retiring it and its old packaging helper. Remove each independently verifiable group in a separate change. | Run targeted tests for the affected subsystem, the full suite, and the same E. coli comparison after each group. Include applicable older checkpoint fixtures and both default and optional paths. |
| 4. Prepare the Klong release | Review remaining legacy names and compatibility paths, pick a Klong release version, and update distribution metadata. | Build and test a fresh install and container from the release candidate. Verify the bundled toy data and reference results, record performance measurements, and check package contents and upstream attribution. |

## Run the regression suite

From the repository root, build both targets, then run the test harness under
`test_run/`.

```sh
cmake -S . -B test_run/rebrand-release -DCMAKE_BUILD_TYPE=Release
cmake --build test_run/rebrand-release --target klong klong_core native_fastq_converter --parallel 8
cd test_run
env TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1 \
  MEGAHIT_TEST_NATIVE="$PWD/rebrand-release/klong" \
  MEGAHIT_TEST_CORE="$PWD/rebrand-release/klong_core" \
  KLONG_TEST_FASTQ_CONVERTER="$PWD/rebrand-release/native_fastq_converter" \
  KLONG_TEST_PIGZ="$PWD/rebrand-release/optional-pigz-native/pigz" \
  python3 -m unittest discover -s ../tests -v
```

For the optional checks, set `MEGAHIT_TEST_NATIVE_ZLIB` to a separate Klong
build with `BUNDLED_PIGZ=OFF`. `KLONG_TEST_PIGZ` supplies the compressor
executable for the direct converter test.
Set `MEGAHIT_TEST_LEGACY_CMAKE` to CMake 3.10.3. The assembly and core
comparison binaries can be built from `40a4b5e` and `1880d0e` and supplied
through `MEGAHIT_TEST_ASSEMBLY_BASELINE` and `MEGAHIT_TEST_BASELINE_CORE`,
respectively.

## Repeat the E. coli comparison

Use the paired reads and the K-12 MG1655 reference (NC_000913.3) under
`/vol/spool/klong/test_run`. Keep the old binary and the candidate in
different build directories. Run each with the same Release build settings,
k-mer preset, thread count, memory limit, and correction mode. Use distinct
output directories for each run.

```sh
cd /vol/spool/klong/test_run
binary=/absolute/path/to/assembler
run_dir=$(mktemp -d "$PWD/ecoli-check.XXXXXX")
/usr/bin/time -o "$run_dir/resources.txt" -f '%e seconds, %M KiB peak RSS' \
  "$binary" -1 "$PWD/Ecoli_pairend1.fq.gz" -2 "$PWD/Ecoli_pairend2.fq.gz" \
  --presets 1 --no-lighter -t 14 -m 8000000000 -o "$run_dir/assembly" \
  > "$run_dir/assembly.log" 2>&1
"$binary" minimap2 -x asm5 -t 8 --secondary=no \
  "$PWD/GCF_000005845.2_ASM584v2_genomic.fna" \
  "$run_dir/assembly/final.contigs.fa" > "$run_dir/contigs-to-reference.paf" \
  2> "$run_dir/minimap2.log"
```

For changes intended to preserve assembly behavior, compare the final FASTAs
byte-for-byte first. If they differ, compare sequence multisets after
normalizing strand, order, and the start position of circular contigs. Inspect
any remaining sequence or metadata differences. Record contig count, assembled
bases, N50, and the union of aligned reference intervals. Repeat the baseline
when investigating nondeterministic output. Use `--keep-tmp-files` on both
runs when comparing intermediate edges or graph files.

Alternate baseline and candidate runs on the same host without concurrent
benchmarks. Record wall time and peak RSS and compare repeated measurements.
For a regression, use the workflow logs to check preprocessing, SdBG
construction, assembly, mapping, and consensus separately. E. coli is the
small regression fixture. Use a representative larger dataset when making a
claim about performance at scale.

The initial Stage 0 E. coli run assembled 309,440 pairs into 109 contigs
totaling 4,575,668 bp, with N50 of 105,877 bp. Alignment spans covered
4,571,002 of 4,641,652 reference bases (98.48%).

In the Stage 1 comparison, two baseline runs and two Klong runs produced the
same normalized contig sequences and 98.48% reference coverage to two decimal
places. The baseline repeats differed in one circular contig's coverage
annotation. The median wall times were 43.63 s for the baseline and 42.00 s
for Klong. Peak RSS ranged from 132 to 133 MiB for both binaries.

Stage 2 compared the preset 1 workflow and the one-pass graph path. For the
one-pass comparison, replace `--presets 1` with
`--k-list 61,81,101 --kmin-1pass` and check for
`Build first graph in one pass` in the log. This shared schedule has no
reduction k below 61, so it actually invokes `read2sdbg`.

Both paths produced identical normalized contig sequences and counting
histograms before and after the removal. Solid-edge and SdBG payloads matched
byte-for-byte when compared by logical bucket, accounting for worker shard
assignment. Preset 1 took 43.61 s before and 40.34 s after. The one-pass
median over two runs per binary was 16.95 s before and 15.93 s after.
A run created by the Stage 1 binary with mercy enabled reused its reduction
and extension checkpoints, rebuilt flanking, and matched a fresh Stage 2
preset 1 assembly after sequence normalization.

Stage 3 retired the Python launcher and its two packaging helpers. Native
regressions cover compressed FLASH input, missing and failed exports, the
zlib and pigz conversion paths, Minimap2 primary-alignment behavior, and
contig-end mapping recovery. The converter test driver is built only for
testing. The native checkpoint rejection test still covers the retired
Python format.

The Stage 2 and Stage 3 production executables had identical SHA-256
checksums. Preset 1 produced the same normalized E. coli contigs, N50 of
105,877 bp, and 98.48% reference coverage in both runs. Wall times were
41.13 s and 40.04 s with the same peak RSS of 133 MiB.
