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
The default `local-consensus` workflow combines streaming local assembly with
positional consensus from MEGAHIT-derived read recruitment. The recruiter
reads the packed FLASH library and keeps up to three reads per end and
overlap length. Klong joins the initial consensus tails to the main contigs
before local assembly. Select `--extension-consensus-mapper local` for
k-mer walks or `--extension-consensus-mapper endmap` to use Endmap with
`refsort`. Use
`--endmap-consensus-input bam` to save a BAM checkpoint with bundled SAMtools
before decoding it through `refsort`. `--keep-tmp-files` keeps the checkpoint
after assembly completes.
`--no-endmap-flanking-consensus` skips consensus after low-k flanking
assemblies. `--no-extension-consensus` selects streaming local assembly and
SdBG during extension. Changing the extension consensus input mode or mapper
on `--continue` rebuilds the extension and flanking stages and can reuse the
initial assembly when its checkpoints are still available.

Select `--extension-consensus-mapper minimap2` to use Minimap2 with
extension-only coordinate-sorted BAM consensus. On a continued run, use
`--extension-consensus --extension-consensus-mapper local-consensus --endmap-flanking-consensus`
to enable the current default workflow explicitly. For Endmap's overlap rules
and standalone command, see [strict contig-end mapping](contig-end-consensus.md#strict-contig-end-mapping).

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

## Scaffolding

Klong runs its native scaffolder after the last contig assembly and before
temporary read files are removed. It reads the same intermediate FASTAs used
for the contig export. A short contig can therefore contribute to a scaffold
even when it falls below `--min-contig-len` on its own. Klong applies that
cutoff independently to both exports. `--out-prefix sample` produces
`sample.contigs.fa` and `sample.scaffolds.fa`. Unjoined contigs are retained
in the scaffold output when they reach the cutoff. The `contigs=` field in
each scaffold header gives the number of source contigs.

All presets enable scaffolding for new runs. `--no-scaffold` disables it.
`--continue` preserves the saved setting, including contig-only behavior for
older runs. `klong --continue --scaffold -o out` can add scaffolds to a
completed run with its intermediate contigs and original inputs available.
Klong rebuilds the packed library if cleanup removed it. Changing only the
scaffolding options reuses completed contig assembly.

### Consensus on intermediate scaffolds

Use `--scaffold-before-k 101` with preset 1 or 2 to scaffold k81 contigs,
call consensus at scaffold ends and build the k101 SdBG from those sequences.
For example, to enable this on a saved run and keep intermediate results, use

```sh
klong --continue -o out --scaffold-before-k 101 --keep-tmp-files
```

The target must have a predecessor in the flanking k list. The option
requires the paired-read FLASH workflow with extension graphs and
`local-consensus` or `endmap`. It enables consensus for that specific
transition independently of the usual below-k100 switch. Other flanking
transitions keep their original inputs. Use `--scaffold-before-k 0` to
disable the experiment, which is off by default. The separate
`--no-scaffold` switch controls the final scaffold export.

For the k81 to k101 transition, Klong performs these steps.

1. Scaffold `intermediate_contigs/flanking/k81.contigs.fa` with the selected
   depth filter and scaffold seed lengths. By default `k81.local.fa` can
   resolve gaps in supported links. The intermediate `k81.scaffolds.fa`
   keeps all lengths, including sequences shorter than the export cutoff.
   That cutoff still sets the minimum starting length for depth walks.
2. Recruit reads to the outer 290 nt at each end or to the whole sequence
   if shorter than 580 nt. Save consensus under
   `tmp/flanking/k101/scaffold-consensus/`. Only outward extensions are
   applied. Scaffold interiors and closed loops are preserved.
3. Write `k81.scaffold.consensus.contigs.fa` beside the intermediate
   scaffolds. This file supplies both `iterate -c` and `seq2sdbg --contig`.
   The graph receives iterative edges, with no second copy of the local
   records or consensus tails. The k101 graph reader requires at least
   102 bases after extension.

Each intermediate FASTA has a matching `.info` file. Unjoined contigs
retain their graph flags and multiplicity. A joined scaffold receives a
single multiplicity, the mean of its component multiplicities weighted
by original component lengths. This approximates coverage along a joined
sequence. Read depth used to choose scaffold links is separate.

On resume, Klong can reuse the previous graph and its local assembly when
their checkpoints and inputs are available. Changing the intermediate
scaffold settings reruns the affected transition and subsequent graphs.
The original graph contigs are preserved.

### Local assembly evidence

All three presets enable local bridging with MetaHipMer2-style depth
filtering for new runs. To apply these settings to an older run, use

```sh
klong --continue -o out --scaffold --scaffold-depth mhm2 --scaffold-bridge-local
```

Klong reuses a matching local assembly or generates `kN.scaffold.local.fa`
from the last graph contigs. A local record identifies its parent by the
local mapper's ordinal, which skips loops and contigs shorter than 200 nt.
The strand identifies the end. Klong checks both orientations and requires
an exact terminal overlap of at least 31 nt that occurs only once in the
parent across both orientations. Contained records add nothing. Compatible
tails contribute the longest extension. Conflicting tails are discarded.

- With `--scaffold-bridge-local`, mapping and depth estimation use the
  original contigs. Local records never enter the seed index or the graph
  as separate sequences. They add no read votes. A link needs at least
  three inward-facing pairs and at least two distinct mapped starts.
  If the mate overhangs leave a gap, Klong tries compatible local
  tails from one or both ends. The two sides must meet in a unique exact
  overlap of at least 31 nt and pass the usual insert-size and graph checks.
  If either end has a link resolved from reads alone, Klong excludes
  competing local bridges at that end before the depth walk. Ambiguous
  direct overlaps stay unresolved. Only the gap sequence of an accepted
  join is inserted.
  A surviving end keeps its evidence across rounds, including reversals.
  Per-round logs list resolved spans and accepted local joins. These joins
  are included in the span total.
- With `--scaffold-extend-local`, Klong appends tails directly to a separate
  `kN.extended.contigs.fa` before mapping. Each parent occurs once. The
  original graph FASTA and `final.contigs.fa` are preserved in both modes.

Local bridging is on by default and pre-extension is off. Enabling one
disables the other, including on resume. Use `--no-scaffold-bridge-local`
or `--no-scaffold-extend-local` to turn the corresponding mode off.
`--no-local` disables both. The depth mode is selected separately.

### Alignment depth

With the default `--scaffold-depth mhm2`, Klong re-estimates mean alignment
depth on the current sequences during every scaffolding round.
`--scaffold-depth multiplicity` uses the graph FASTA's end multiplicities.
To restore the previous behavior, use `--scaffold-depth multiplicity
--no-scaffold-bridge-local`.

In read-depth mode, a sparse index covers the interior as well as both ends.
Interior alignments only contribute to depth. The mapper counts aligned
bases once per placement, then divides by the sequence length. This uses
one 64-bit accumulator per contig and reuses the bounded mapping batches.
Interior seeds increase index memory. No per-base coverage array or alignment file is needed.

Klong uses the MetaHipMer2 walk depth tolerance of 10% of the mean of the
two depths, bounded between 5 and 15 coverage units. Walks start on contigs
at least `--min-contig-len` bases long, longest first. Shorter contigs can
still join a walk. A contig with depth above 10 cannot start a walk if its
depth exceeds every neighbor and twice their mean. A search looks up to five
levels ahead for a compatible flank and stops exploring a mismatched
candidate below half the walk depth. Competing viable branches require a
threefold lead in read support and a consistent reverse choice. Klong uses
its own ungapped alignments, link evidence and overlap checks. In
particular, a merged FLASH read contributes one observation across its
aligned length. Results can differ from MetaHipMer2.

### Link evidence

This is a Klong implementation inspired by MetaHipMer2. Each round indexes
sparse, outward-facing seeds within 512 bases of each end, maps reads in
both orientations, and joins selected paths. The next round indexes the
new sequences. `--scaffold-k-list` takes strictly decreasing odd seed lengths
from 15 through 255 and defaults to `95,47,31`. These are mapping seeds.
The rounds do not build another SdBG.

- **Splints** come from individual reads, including FLASH products and either
  mate, reaching across the junction. The mapper checks the full aligned
  arms with an exact seed and at most one substitution per 50 aligned bases.
  At least 31 bases must extend past each boundary. Overlapping contig bases
  must agree exactly. Positive gaps require consistent length and a base
  consensus from the bridging reads.
- **Spans** come from inward-facing paired reads, including unmerged FLASH
  mates. The mapper estimates insert length from same-contig pairs when
  enough are available. It checks a proposed gap against the estimate and
  requires a unique exact overlap of at least 31 bases between the ends,
  including any supported mate tails. Unresolved gaps stay split. The
  scaffolder never inserts placeholder Ns.
- A link requires at least three supporting splints or three supporting
  spans and distinct mapped starts. A pair contributes at most one vote.
  Consensus bases need at least two votes and two-thirds agreement.
  Conflicting gap lengths are rejected. In multiplicity mode,
  branches, cycles and junctions with a greater than threefold difference
  in known end multiplicities are left unjoined.
  Repeats and closely related strains can still produce incorrect joins.
  Use the contig FASTA for comparisons that require the original assembly.

### Memory and logs

One process shares the contig sequences and seed index across OpenMP workers.
Reads are streamed from the packed library in batches of up to 65,536 reads
with an 8 Mi-base target checked at pair boundaries. The graph retains
support counts and bounded gap votes. Each end admits at most four candidate
neighbors before it is excluded. No alignment file or full read collection
is held in memory. Peak RAM scales with assembled sequence, indexed seeds
and candidate links. Local bridging streams local records once and retains
at most one compatible tail per parent end. It uses no additional seed
index. The optional local extension step runs in a separate process. It
groups local records by parent in memory and streams the parent
FASTA, releasing each group after use. The graph-builder `--memory` setting
does not cap scaffolding RAM. The workflow log reports per-round joins,
bases filled and trimmed, final N50, elapsed seconds and peak process RSS
in KiB.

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
one merged sequence in a single-end library or its two unmerged mates in a
paired-end library. Local assembly can use the mate relationship to recruit an
unmerged read when its partner aligns near an eligible contig end. Single-end
`-r` inputs also enter the binary library.

Each paired library exports gzip FASTA under `OUT_DIR/tmp/flash/`:

- `library.N.merged.fa.gz`
- `library.N.unmerged.1.fa.gz`
- `library.N.unmerged.2.fa.gz`

`assembly_inputs.json` lists nonempty exports used both for binary-library
construction and for consensus mapping during extension and after the first
flanking round. Empty gzip exports are omitted from that list. `merged.json`
lists merged exports for provenance, including empty ones. The consensus and
k-mer walk recruiters qualify each read by its own outward alignment.
Minimap2 and Endmap consensus read the FLASH exports from the manifest.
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

When continuing an incomplete run, Klong reuses valid FLASH exports and
rebuilds older packed libraries that stored unmerged mates separately. Assembly
stages then run from the new packed library. Completed runs remain completed
on `--continue`; use a fresh output directory to rebuild them.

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
With the default mapper and paired-read FLASH exports, the joined initial
contigs supply the first local assembly and the cut-out ends for the first
extension graph. At later extension rounds, Klong supplies contig ends,
anchored outward local assembly from `kN.local.fa`, and the separately
computed consensus to the graph builder. With preset 2, the k81 pool
combines the initial k61 SdBG contigs with the k21, k31, and k41 SdBG
contigs. The pooled FASTA retains all lengths. The graph builder reads
contigs with at least k + 1 bases.
Enable `--pooled-flanking-consensus` to apply the selected end extension
method to the pool before building the first flanking graph. The default is off.
After the pooled graph, flanking rounds receive the previous local assembly
as a separate graph input. Targets above k100 also receive iterative read
edges from the main contigs. The usual final export uses the SdBG contig
outputs and applies the minimum-length filter.

The default `--endmap-flanking-consensus` applies end extension below k100
when there is a following flanking round. For preset 2, the k101 graph
receives separate inputs for the k81 main contigs, local assembly, and
consensus. The k-mer walk mode extends the main contigs and supplies local
assembly separately. Changing either
flanking consensus setting on continuation
invalidates the flanking and final checkpoints and reuses earlier stages
when their checkpoints are available.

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
