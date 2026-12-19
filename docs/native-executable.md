# Native Executable

The installed `klong` is a compiled Linux ELF executable. Its workflow
driver is C++11 and its assembly core is linked directly into the same file.
It does not execute or link Python, extract a Python launcher, or require a
separate installed `klong_core`. Build-time Python is not required either.
The optional regression tests use Python to invoke the native executable and
its linked tools. The historical Python launcher and packager were retired.

## Dependencies

Build dependencies are a C/C++11 compiler, CMake 3.5+, GNU Make, OpenMP, zlib development
headers, bzip2 development headers, Rust/Cargo 1.94 or newer, and `patch`. Install Rust with Cargo alongside the system packages.

```sh
sudo apt-get install -y git build-essential cmake patch zlib1g-dev libbz2-dev
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . -- -j4
./klong --version
./klong --native-info
```

Normal builds are dynamically linked against standard C/C++ runtime, OpenMP,
zlib, and bzip2 libraries. `STATIC_BUILD=ON` retains the static-link option for
the C++ executable where static dependency libraries are available.
The default extension workflow combines streaming local assembly with Endmap
and consensus. Endmap maps the merged and unmerged FLASH exports from paired
libraries and pipes SAM through `refsort` into consensus. Flanking carries
forward Endmap consensus from flanking assemblies below k100. Use
`--endmap-consensus-input bam` to save a BAM checkpoint with bundled SAMtools
before decoding it through `refsort`. `--keep-tmp-files` keeps the checkpoint
after assembly completes.
`--no-endmap-flanking-consensus` limits these inputs to
extension. `--no-extension-consensus` selects streaming local assembly and
SdBG during extension. Changing the extension consensus input mode or mapper
on `--continue` rebuilds the extension and flanking stages and reuses the initial assembly.

Select `--extension-consensus-mapper minimap2` to use Minimap2 with
extension-only coordinate-sorted BAM consensus. On a continued run, use
`--extension-consensus --extension-consensus-mapper endmap --endmap-flanking-consensus --endmap-consensus-input stream`
to enable the current default workflow explicitly. See
[strict contig-end mapping](contig-end-consensus.md#strict-contig-end-mapping)
for the overlap rules and standalone command.

`--samtools-consensus` selects Minimap2 and reference-sorted BAM
consensus. `--no-samtools-consensus` selects Minimap2
and unsorted SAM. Continuation uses the saved workflow unless you override it.

SAMtools and HTSlib are statically linked from the vendored release in
`src/vendor/samtools`. The bundled build is configured for local SAM/BAM
processing with zlib. Run `klong samtools --version` to check its version
and compiled features.
With `-DBUNDLED_SAMTOOLS=OFF`, BAM consensus uses an installed `samtools` on `PATH`.

The patched GGCAT helper is embedded in the installed executable and unpacked
to an owned runtime directory when initial counting needs it. The pinned
source and edge-weight patch are under `src/vendor/ggcat`. Use `-DBUNDLED_GGCAT=OFF` to build a legacy-only executable.
`klong_core` is available as an explicit
development/test build target but the production workflow invokes its own executable with `--core`.
Native subcommands can also be run as `klong minimap2 ...`, `klong flash ...`,
or `klong endconsensus ...`.

New runs write to `./klong_out` by default. To resume an earlier native run
in the old default directory, use `klong --continue -o megahit_out`.
The checkpoint format is shared between the two native binaries.

## Initial Counting and Read Library

GGCAT counts and compacts the selected reads in one run per graph k. The
unitig FASTA and its 16-bit edge weights feed the initial SdBG directly.
For a multi-k initial assembly schedule, Klong also packs these weights into edge
records for edge reduction. `--count-backend legacy` selects
the original counter. Older native runs keep their original backend on
resume. Changing the backend rebuilds counts and downstream stages while
reusing the read library. Explicit `--kmin-1pass` keeps the native one-pass
builder on schedules without a separate initial assembly phase. Klong retries an affected
count with its legacy counter if GGCAT stalls during bucketing or joins.

The selected raw or Lighter-corrected reads and FLASH exports feed both
initial counting and binary-library construction. Later read-local assembly
uses `reads.lib.bin` and `reads.lib.lib_info` for read sequences and library
grouping. Iterative edge extraction uses `reads.lib.bin` to scan reads.
Both read-based stages are used for later flanking rounds above k100.
Through k100, iterative edges are opt-in with `--flanking-read-edges`.
Legacy automatic k selection also reads the library metadata.
Minimap2 consensus uses the FLASH-derived FASTA manifest.

## Compression

Pigz's vendored C source is compiled in an isolated optional CMake sub-build.
The resulting binary is embedded as bytes in the native executable and unpacked
to an owned temporary directory only when parallel compression is requested.
That temporary directory is removed on normal completion and handled failures.
The assembly core is linked, not extracted. No system pigz or PATH lookup is used.

If pigz cannot build, `BUNDLED_PIGZ=OFF` is set, unpacking is unavailable, or only
one thread is requested, gzip FASTA is written using native zlib at level 1.
There is no Python gzip fallback. Failed compression removes the partial export.
Gzip/bzip2 input decompression also uses native libraries, streamed through owned
FIFOs when constructing the binary read library. FASTA formatting is native.

## Read Preprocessing

Lighter correction is off by default. Pass `--lighter` to correct FASTQ
reads before FLASH or binary-library creation. When enabled, the default
parameters are `-K 17 5000000`. Lighter infers the sampling rate for
17-mers using a genome size of 5,000,000 bases.

Use `-K KMER GENOME_SIZE` to set the k-mer length and numeric genome
size, or `-k KMER GENOME_SIZE ALPHA` to supply a fixed sampling rate.
With `-k KMER auto ALPHA`, each correction job sizes its Bloom filters
from `ceil(total read bases / (7 / ALPHA))`, counting both mates of a
paired library. On `--continue`, the run retains its saved Lighter
setting and parameters unless you override them.
Separate mates are corrected together; an interleaved file or single-end file
is one job. Lighter does not trim or discard reads. As with FLASH, the driver
divides the worker budget between concurrent jobs and queues the rest. Each
Lighter job gets at least two workers, even when Klong is run with `-t 1`.
FASTA bypasses correction. Use `--no-lighter` to disable correction on a
previously enabled run. Changing the correction setting on resume rebuilds
the read library and downstream stages.
Corrected FASTQs and per-library logs are in `tmp/lighter` under the run's
scratch directory; `--keep-tmp-files` keeps them after a successful run.

Paired FASTQ input then runs through FLASH before `reads.lib.bin` is built. This is
enabled by default (`--merge-pairs` remains accepted). Each pair contributes either
one merged sequence, or its two unmerged mates as separate single-end sequences.
The mates of a successfully merged pair are not added again. Single-end
`-r` inputs also enter the binary library.

Each paired library exports gzip FASTA under `OUT_DIR/tmp/flash/`:

- `library.N.merged.fa.gz`
- `library.N.unmerged.1.fa.gz`
- `library.N.unmerged.2.fa.gz`

`assembly_inputs.json` lists nonempty exports used both for binary-library
construction and for consensus mapping during extension and after the first
flanking round. Empty exports
are still valid gzip files, but are omitted from that list. `merged.json` separately
lists merged exports for provenance, including empty ones. Consensus does not add
the original `-r` libraries. All FLASH-derived binary libraries are marked single-end.
These exports/manifests survive normal cleanup, including with custom scratch.

With multiple paired libraries, FLASH runs independent jobs concurrently. One
interleaved input is a job, and two separate mates form one job. The driver
divides `-t` FLASH workers across concurrent jobs, reserving at least
`--flash-min-workers` workers per job (default: 2), and queues the rest. For
example, `-t 14` runs up to seven jobs. If `-t` is below the minimum, one
job runs at a time with the available workers. Concurrent jobs write gzip FASTA
directly to avoid spooling all the raw FASTQ outputs at once. Manifests keep the
original library order. Single-job runs and runs with bzip2 input use the existing
serial preprocessing path.

Separate and interleaved paired FASTQ, gzip, and bzip2 input are supported.
`--no-merge-pairs` keeps the mate-based library structure and disables
FLASH-based consensus; Lighter can still correct FASTQ. Use it for paired FASTA,
which FLASH does not support.
The built-in `--test` uses bundled FASTA libraries and skips FLASH.

Incomplete older FLASH-enabled runs rebuild their exports, binary library, and
downstream stages under the versioned preprocessing checkpoint. Completed runs
remain completed on `--continue`; use a fresh output directory to rebuild them.

## Workflow And Resume

The default schedule starts with initial assembly at `61`, followed by cut-out
extension at `21,31,41` and flanking at `81,101,121,141`.

```sh
klong -1 R1.fq.gz -2 R2.fq.gz --merge-pairs -o output \
  --initial-k 61 --extension-k-list 21,31,41 \
  --flanking-k-list 81,101,121,141
```

`--initial-k` accepts one odd k-mer size from 15 to 255. Extension and flanking
lists must use odd values in the same range, in strictly increasing order
with adjacent steps of at most 40. The initial assembly seeds the next phase.
Each extension round uses streaming local assembly at its configured k, then
builds and assembles an SdBG from the cut-out ends and the outward local
extensions. With `--extension-consensus`, the graph also receives outward
consensus extensions generated from the same source assembly using the FLASH
read exports. Extension consensus is enabled by default. The resulting
contigs seed the next extension round. The first flanking graph uses the
pooled `.contigs.fa` files from the initial and extension SdBG assemblies.
With Endmap flanking consensus enabled, it also receives the saved Endmap
extensions from the initial assembly that seeded the first extension round.
Between flanking SdBG rounds, Klong runs streaming
local assembly. Flanking targets above k100 also receive iterative read edges.
Final contigs are filtered and merged in C++ without shell pipelines.

The default `--endmap-flanking-consensus` generates consensus after each flanking
assembly below k100 that has a following round. It maps reads to cut-outs
from that assembly's ends and passes the consensus extensions to the next SdBG
alongside the local assembly candidates. For preset 2, consensus from the
assembled k81 contigs feeds k101. The option uses the cut-out extension
workflow with Endmap and sorted BAM. On continuation, changing the option
invalidates the flanking and final checkpoints. Runs whose first flanking graph
included an extra initial consensus input rebuild flanking on continuation.

The optional Minimap2 workflow supplies consensus extensions through k100.
When using that workflow, pass
`--no-debug-first-flanking-consensus` to skip Minimap2 consensus only at the
first flanking k. With this flag, a first k above 100 uses local assembly
instead. Use `--no-local` to disable both methods. `--continue` retains the saved
first-round setting unless you explicitly pass the off flag; in that case it
rebuilds affected flanking graphs and reuses earlier checkpoints when possible.

Use `--presets 1`, `--presets 2`, or `--presets 3` to select a k-mer
schedule. Lighter is off by default in all three presets. Use `--lighter`
to enable it with any preset.

| Preset | Dataset | Initial assembly | Extension | Flanking |
| --- | --- | --- | --- | --- |
| 1 | Normal | 51 | 21,31,41 | 61,81,101,121,141 |
| 2 | Large or complex | 61 | 21,31,41 | 81,101,121,141 |
| 3 | Reads shorter than 100 nt | 51 | 21,31,41 | 61,75,95 |

Phase-specific options override the corresponding preset values in either CLI
order. Numbered presets cannot be combined with legacy shared-list flags.
Preset 3 is selected explicitly; it does not detect or trim short reads.

The shared-list options `--k-list` and `--k-min/--k-max/--k-step` use entries
up to k60 for initial assembly and the full list for flanking.
A phase-specific option overrides that phase regardless of CLI option order. When
choosing a custom schedule without a numbered preset or an explicit flanking anchor mode, include
`--extension-k-list` to run a separate extension phase; omitting it skips extension.
Explicit phase lists and the new defaults are not shortened based on read length.
Klong saves all three lists in `options.json`. Continuation restores lists
unless the command line overrides them. A new shared list replaces the saved
initial assembly and flanking lists unless a phase-specific option is also
passed for that phase. Klong accepts the legacy `--initial-k-list` and
`--reduction-k-list` options for existing multi-k commands. These lists accept
adjacent steps of at most 28. For legacy `--reduction-end-anchors`, use
`--initial-end-anchors`.
Klong reads the former option names in saved runs and reuses their checkpoints.
Older native runs without these fields retain their historical shared-list behavior.
To resume a native run made with a former named preset, use `--continue`
with its existing output directory. Klong reads the effective schedule from
the saved options.

Klong no longer generates mercy k-mers or writes candidate-read files.
Runs saved with mercy disabled continue from their existing checkpoints.
If a saved run used mercy, Klong rebuilds the affected graph stages on
`--continue` and reuses the earlier unaffected work.

### Experimental End Anchors

End anchoring is off by default. Standard flanking builds each SdBG from
the complete prior contigs, not stitched anchors. This also applies with
`--flanking-consensus-only`: consensus still uses read mapping at real contig
ends, but those mapping windows do not replace the full graph inputs. To
switch an earlier anchored run to the standard workflow, start in a fresh
output directory and omit the end-anchor and `--anchor-*` options.

`--extension-k-list` runs the cut-out workflow between initial assembly and flanking.

```sh
klong -1 R1.fq.gz -2 R2.fq.gz -o extended \
  --initial-k 51 --extension-k-list 21,31,41 \
  --flanking-k-list 31,41,61,81,101,121,141 \
  --flanking-consensus-only --keep-tmp-files
```

The default extension rounds use separate 290 nt ends for long contigs and
whole contigs of 580 nt or less. Local extensions must contain the seed end
and add sequence outward. The extension mapper uses noncircular references
of at least 75 nt. Contigs without an extension stay available in the
initial assembly and earlier extension assemblies. Local candidates are written
separately to `kN.local.fa`. The first flanking k pools the initial and extension
SdBG assemblies, including contigs shorter than the first flanking k.
It also receives the saved initial Endmap extensions when Endmap flanking
consensus is enabled.
Each subsequent flanking k uses the preceding flanking assembly in full.
The k lists can overlap
or restart at a smaller k; extension has separate `intermediate_contigs/extension/` and
`tmp/extension/` directories. The flag does not require
`--flanking-end-anchors` and cannot be combined with
`--flanking-stitched-anchors`.

Without a separate extension list, `--flanking-end-anchors` uses separate
ends in the intermediate flanking graphs, then reintroduces the complete
contigs for the second-to-last graph:

```sh
klong -1 R1.fq.gz -2 R2.fq.gz -o anchored \
  --initial-k-list 31,41,51 --flanking-end-anchors \
  --flanking-consensus-only --keep-tmp-files
```

The `kN.end-contigs.fa` backbone contains the first and last 290 nt of each contig
longer than 580 nt as separate FASTA records, and all contigs of 580 nt or
less. There is no artificial join.
The unsplit long contigs are saved in `kN.cut-out.contigs.fa` alongside
their source assembly. Each FASTA passed to SdBG has a matching `.info` file.

For the second-to-last flanking graph, Klong pools the full contigs from
all preceding flanking assemblies and the initial assembly that seeded
flanking, if present. The pool, including short contigs, goes into
`kN.last-assembly.contigs.fa`, where `N` is the second-to-last flanking k.
When enabled for that k, consensus or local assembly runs on the pool to produce
`kN.last-assembly.local.fa`. The last graph uses the complete assembly output
from kN, not the pool, plus fresh local contigs from that output in `kN.local.fa`.
With only one flanking k, the
sole round uses the complete seed assembly if there is one.

There is no post-assembly anchor matcher. If iterative read edges are
enabled, each transition indexes its own backbone. `--no-local` skips both
consensus and local assembly without changing the backbone.

`--flanking-stitched-anchors` selects the previous matching workflow instead.
Each stitched-mode flanking end anchor is 290 nt. Contigs longer than 580 nt supply one
stitched record with the first and last 290 nt. Contigs at or below 580 nt
supply their full sequence to the same SdBG and can extend through consensus
edges. Circular contigs are retained unchanged. Reads are still
mapped to real contig ends. The extension SdBG receives stitched anchors,
trimmed outward consensus, and, for later iterations when enabled, iterative
edges indexed from the stitched anchors. It does not receive previous bubble
or additional-contig sequences.

The synthetic FASTA and raw SdBG unitigs are scratch files under
`tmp/flanking/kN/`; `--keep-tmp-files` retains them. Flanking uses the raw
unitigs by default. The matcher selects one best full hit per anchor, on
either strand, favoring fewer substitutions and then longer unitigs.
Ties are resolved deterministically rather than rejected. Non-overlapping
hits on the same unitig are restored together: each anchor is replaced with
its full original in the matching orientation, and the intervening sequences
are copied once. A contig without a selected placement is retained unchanged.
An unselected stitched-anchor junction or an ambiguous base can still stop a
bridge. There is no independent validation of joins. The usual final length
filter still applies.
Restoration packs DNA at two bits per base. Exact 16-base seeds identify
candidates for full packed comparisons; OpenMP scans batches of candidates
with up to `-t` workers. The best hit is chosen across all batches and both
strands before the restored FASTA is written in source order.
Repetitive anchors may be hard to recover intact at low k, so this mode can
preserve contiguity at the cost of accepting fewer extensions.

Add `--anchor-max-mismatches 0` to stitched flanking or initial assembly anchors to report approximate
matches without changing restoration. Overlapping 12-base seeds find
candidates on both strands; packed comparisons count substitutions over the
ungapped overlap. `kN.anchor-matches.tsv` is written next to the restored
contigs. It reports the best full match and best fragment when found, including
the aligned length, substitutions, and unaligned bases separately. A fragment
requires at least 24 aligned bases, and reported matches have at least 90%
identity. A no-hit result can mean there was no shared seed, not that every
base mismatched. This search is also parallel by candidate sequence, but a
repetitive seed can generate many candidate offsets before deduplication.
It does not model indels or stitch across candidates.

Values `1` through `8` also allow restoration from a best full
placement within that substitution limit, provided both outer k-mers match
exactly. Partial hits never trigger restoration, and the original contig
sequence is always inserted unchanged.

For a gapped alternative, use `--flanking-stitched-anchors --anchor-min-identity 30`
with graph threading off. Exact matches still win at 100%. Otherwise, the
bundled Edlib aligner aligns the whole anchor, on both strands, to a substring
of each eligible raw unitig. The best edit-distance alignment from each search
is ranked by identity: identical bases divided by all alignment columns,
including substitutions and gaps. Restoration replaces the aligned **target**
span with the original contig, so insertions and deletions do not shift the
splice coordinates. `kN.anchor-alignments.tsv` reports identity, target span,
gaps, and whether the hit was restored. The mode is parallel by anchor but is
more expensive than exact matching. A 30% cutoff can accept unrelated
alignments and should be used experimentally. Do not combine this option with
`--anchor-max-mismatches` or `--anchor-graph-thread`.

`--anchor-graph-report` checks whether each complete anchor spells an exact
path in the cleaned SdBG, including across unitig boundaries. The assembler
looks up the first k-mer, then follows the surviving edge that matches each
next base. Queries run in parallel without building a separate unitig index.
The `kN.anchor-graph-paths.tsv` report beside the restored contigs shows the
matched prefix length and branch crossings. A full path does not establish
that an outward extension is unique. The report itself does not change restoration.
The report uses the graph snapshot that produces the primary `.contigs.fa`,
not the later `.addi.fa` for non-final iterations.

`--anchor-graph-thread` is off by default. It writes
both the graph path report and `kN.anchor-threaded.fa`. In flanking, only
stitched anchors are threaded. Restoration matches those against the threaded
FASTA, and matches whole contigs of 580 nt or less against the raw SdBG
unitigs. These shorter contigs are marked `raw_unitig` in the graph path
report. Short and long placements are evaluated separately; a complete
stitched-anchor match in a raw unitig also blocks copying through that anchor
during short-contig restoration.
In the threaded FASTA, several records can cover the same exact anchor path.
When one exact hit contains every other hit at the aligned anchor position,
restoration uses the anchor's own exported record and
does not count the other copies as competing placements. Conflicting paths
and repeated hits within one record remain ambiguous. Other records retain
their own anchors and are not removed from the FASTA.
Use `--no-anchor-graph-thread` to explicitly select raw-unitig restoration,
or `--anchor-graph-report` to keep only the TSV. Neither flag enables end-anchor
assembly by itself. A FASTA record is emitted only when the graph spells the
full anchor. Its sequence is spelled from the graph, with any left or right
flank extended through unique links until a branch, dead end, or edge reuse.
The FASTA retains synthetic stitches: only the restored contigs with their
original interiors reinserted are carried forward. During multi-k initial
assembly, threaded paths are diagnostic only and restoration continues
to use the raw unitigs.

`--initial-end-anchors` applies the same restoration to the descending part of
multi-k initial assembly. Each smaller k's SdBG uses the preceding larger-k
contig anchors and the target k's `reduced_edges`, without consensus or
iterative read edges. Anchor length is at least 100 nt and covers the maximum
of both configured k lists. Unitigs with no anchor match stay in the raw graph
assembly and are not exported or carried into the next round. This flag
can be used independently of either flanking mode.
Klong keeps initial assembly anchors and raw unitigs under `tmp/kN/assembly_graph/`
when using `--keep-tmp-files`.

Through flanking k100, `--flanking-consensus-only` (the default) skips iterative
`.edges.*` generation in flanking and extension and ignores stale edge files.
Use `--flanking-read-edges` to include iterative edges in those rounds. Consensus
uses the merged and unmerged FLASH exports. Without those exports, or with
`--no-local`, consensus contributes no sequences.

For flanking k greater than 100, both settings use iterative read edges and the
legacy `local` assembler, except the first round uses consensus by default
instead of `local`. `local` uses the binary read library and the preceding
full contigs to write `.local.fa` and `.info`. The graph combines those sequences,
the iterative `(k+1)`-mer edges, and its retained contigs. `--no-local` disables
local assembly but leaves iterative edges enabled. For a first flanking seed,
iterative edges require a preceding assembly and an increasing k step of at most
40.

Contigs shorter than 580 bp are retained whole and may extend on both sides.
Contigs of 580 bp or longer produce separate 290 bp `|start` and `|end` references,
each eligible only for outward extension.
Before mapping, the reference records are sorted by sequence, eligible end,
then header. This keeps Minimap2's target order stable when parallel assembly
writes the same contigs in a different order. The original assembly FASTAs
are not reordered. An unchanged sorted reference keeps its mapping cache.

Consensus mappings use `-x sr -a -Y --secondary=no --frag=no --sam-outward-only -t N -I 55G`.
Minimap2 builds one index per consensus reference and reads the FLASH FASTA
exports sequentially against that index without concatenating them on disk.
The mapping workers select primary alignments with a soft clip beyond an
eligible reference end. Only those records are written to
`flank_mapping/reads.sam`; unmapped reads and other alignments are not
serialized. No additional MAPQ or minimum read-support threshold is applied.
Ambiguous reads can still contribute at the selected primary placement,
including MAPQ 0 placements.

Each extended FASTA record has `multi=N`, where N counts reads contributing valid
outward A/C/G/T votes for that reference end, including minority votes. Reads
merely aligning inside the reference are not counted. This is one multiplicity
for the whole extended record, not per-base extension coverage. It is capped at
65,535 for binary edge storage; `support_reads` preserves the uncapped count.
`consensus.tsv` retains primary/overhang counts; the compatibility column
`secondary_reads` is always zero. For workflow SAMs, `primary_reads` counts only
the primary alignments retained by the outward filter. `overhang_reads` counts
reads with valid outward base votes and is used for multiplicity.

The consensus engine uses the workflow CPU count for SAM ranges and bounded
parallel consensus calling; ordered output is byte-identical across thread
counts. Standalone syntax is `klong endconsensus -t N ends.fa extended.fa
stats.tsv input.sam ...` (omit `-t` for one worker). See
[consensus details](contig-end-consensus.md) for memory behavior and measurements.

The workflow uses `endconsensus --independent-reads` because its filtered SAM
has at most one primary record per read. This preserves separate votes from
reads that happen to share a name across libraries. With an ordinary SAM,
omit that flag and group alignments by query name: a query then contributes
at most once per reference end within its group. Each standalone input SAM
is treated as a separate read library.

The versioned consensus checkpoint forces incomplete older runs to regenerate
consensus and downstream stages; changed mapping parameters invalidate cached
per-library SAMs. Already completed runs still remain completed on `--continue`;
use a fresh output directory to rebuild them with the new consensus behavior.

**Multi-k initial assembly.** For a list such as `21,31,41,51`,
count read edges in ascending order and reduce each smaller k against the next
larger's read-counted edges. All reductions finish before any SdBG is built.
Assemble k51 directly from its counted edges. Then build k41 from the k51 main
contigs and k41 reduced edges, k31 from the k41 main contigs and k31 reduced
edges, and k21 from the k31 main contigs and k21 reduced edges. These steps use
the normal `seq2sdbg` contig input, including contig-header multiplicities, and
standard assembly cleaning. No `merged_edges`, mapping, consensus, or iterative
read-edge extraction is used during the descent.

Edge reduction uses bounded block I/O, packed-word operations, and chunk-based
workers. Its Bloom allocation receives the workflow memory budget. Surviving reduced edges
are exactly deduplicated using buffers sized by `--merge-sort-memory`. See
[Edge Reduction Performance](reduction-performance.md) for parameters and benchmarks.
Assembly skips unused depth inference, uses thread-private histograms, avoids
no-change refreshes, and checks changed-only output before sequence reconstruction.
See [Assembly Performance](assembly-performance.md) for details and comparison commands.
`--merge-index` and `--merge-dedup` are accepted for native CLI and checkpoint
compatibility but no longer affect the workflow. The standalone core merge
remains available. Incomplete runs with older forward-merge checkpoints reuse
eligible count stages and rebuild the changed stages without reading old
`merged_edges`. Completed runs remain completed on `--continue`; use a fresh
output directory to rebuild them with this behavior.

Native runs write `options.json` with `workflow_driver: native-cpp-v1` and
`checkpoints.native.json`. Resume validates input paths, sizes, and modification
times, then reuses completed stages with existing outputs:

```sh
klong --continue -o OUT_DIR
```

Explicit options override saved values; omitted options keep their saved values.
Resource options such as `-t` and `-m` apply to any remaining work and do not
invalidate completed stages. Changes that affect assembly results invalidate
dependent checkpoints, even when the previous run finished. For example:

```sh
klong --continue -o OUT_DIR -t 16 --flanking-k-list 81,101,121,141,161 --prune-depth 1
```

Changing the final flanking k can also change the minimum standalone contig
length in earlier assembly rounds. Klong reruns those rounds if that threshold
changes. Use a fresh output directory to change read libraries or move the
temporary workspace.

For example, if flanking k21 assembled successfully but
`intermediate_contigs/flanking/k21.local.fa` or its `.info` is missing, resume
keeps the k21 assembly and starts with its consensus step. Existing read
mappings are reused if they still match the reference and queries. The log
names the first stage being rerun and any missing output that triggered it.
New assemblies also write a `kN.assembly-complete.json` receipt after the
assembler exits successfully. If the driver was interrupted before marking
that assembly checkpoint, it can recover the assembly when the preceding
checkpoints and the receipt's assembly arguments, graph and output signatures still match.
Incomplete or changed outputs are not recovered from a receipt.

A missing stage output causes that stage and subsequent stages to rerun.
Stage artifacts are retained
until successful final cleanup for resume safety; peak temporary disk usage can
therefore be higher than with the historical per-round cleanup. `--keep-tmp-files`
preserves all scratch; otherwise exported consensus/mapping/merged FASTA files
survive the final cleanup as before.

Legacy Python checkpoint numbers are not compatible. A native executable refuses
to resume those runs rather than silently interpreting their checkpoints. Use a
fresh output directory when changing drivers. Existing running processes are
unaffected by replacing the installed executable.

## Validation

`tests/test_native_workflow.py` copies only the ELF into an isolated directory
and runs it with empty PATH and invalid Python environment variables. It checks
paired/interleaved compressed input, merged/unmerged binary reads, local consensus
publication, standalone output, native gzip/bzip2 decompression including
concatenated streams, and native resume. Set `MEGAHIT_TEST_NATIVE_ZLIB` to also
exercise an executable built with pigz disabled. Python is used only to drive
these tests; the spawned workflows do not use Python.

The native JSON manifests use vendored nlohmann/json 3.11.3 (MIT license in
`src/vendor/nlohmann/LICENSE.MIT`), avoiding an additional installed JSON library.
