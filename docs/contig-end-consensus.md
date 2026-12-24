# Contig-End Mapping, Graph Walks, and Consensus

The native workflow handles mapping, consensus, and checkpoints in C++.
New paired-read runs use local read recruitment and k-mer graph walks
alongside streaming local assembly in the extension graphs. Recruitment uses
the packed paired-read FLASH exports. The first flanking graph uses the pooled
initial and extension contigs. With `--pooled-flanking-consensus`, Klong extracts
ends from that pool and extends the backbone before building the first graph.
This option is off by default. Flanking assemblies below k100
can extend the next graph's backbone when there is a following round.
Use `--no-endmap-flanking-consensus`
to skip these later flanking rounds or `--no-extension-consensus` to run
extension with streaming local assembly and SdBG alone.

## Strict contig-end mapping

Select `--extension-consensus-mapper endmap` for strict ungapped mapping.
Endmap accepts outward
overlaps of at least 20 bases by default. The substitution limits are zero
through 39 aligned bases, one at 40–78 bases, two at 79–117 bases, and three
from 118 bases onward.
Aligned positions require A, C, G, or T on both sides. A read receives one SAM
alignment when it has a unique best placement across both strands. Longer
overlaps rank first, followed by fewer substitutions.

```sh
klong endmap -t 16 -o reads.sam ends.fa reads.fq.gz
```

The standalone command accepts plain or gzip FASTA and FASTQ. Use
`--min-overlap N` to change the minimum, with 19 as the lowest supported value.
The mapper indexes up to four disjoint 19-base seeds at each eligible end.
Every overlap covers one more seed than its allowed substitutions, leaving at
least one seed intact. An exact-seed prefilter and minimizer buckets narrow the
candidate set before the mapper verifies the overlap. It packs reference
bases and maps bounded read batches in parallel. `--targets FILE` writes the
dictionary of mapped reference names and lengths separately from the SAM so
the extension workflow can hand a compact dictionary to samtools.

## Local recruitment and consensus

The default `--extension-consensus-mapper local-consensus` sends grouped
alignments to the positional consensus caller. The local assembly mapper
recruits from the packed FLASH read library using 31-base seeds, a minimum
clipped overlap of 75 bases, and a similarity threshold of 0.8. Each placement
must overhang one eligible side of the reference.

The initial assembly's consensus tails are attached to the full initial
contigs in `kN.consensus.extend.contigs.fa`. This file supplies the
first local assembly and the ends for the first extension graph. Later
rounds normally supply their consensus extensions separately to the graph
builder. With [`--scaffold-before-k 101`](native-executable.md#consensus-on-intermediate-scaffolds),
the k81 scaffolds receive outward consensus at their free ends. The extended
scaffolds supply the k101 graph together with their iterative edges.
The first flanking pool uses the original initial SdBG contigs and the
contigs from the extension graphs.

Select `--extension-consensus-mapper local` to use the same recruiter with
k-mer walks. Continued runs use their saved mapper unless explicitly changed.

A separate directed k-mer graph is built from the recruited read tails at
each end, starting at k23. Each traversed edge needs support from at least
two distinct reads. The first edge must cross the aligned contig boundary.
The walk tries a larger k at a fork and a smaller k at a dead end, in steps
of four within k15–k31. It stops before an unresolved fork or repeat and
limits the extension to the length covered by at least two read overhangs.
Klong appends accepted walks to the input contigs or cut-out ends, preserving
their original sequence and multiplicity. Read-local assembly writes a
separate FASTA. The main contigs supply the next cut-out or walk and the
next SdBG's `--contig` input. The SdBG reads the local candidates through
`--local_contig`. The first flanking pool uses only the main contigs.
The adaptive k rule follows the local graph
walks described for [MetaHipMer2](https://www.osti.gov/servlets/purl/1896672#page=4).

The walker works directly from packed reads. Reference ends and accepted
extensions are stored in `local-walk/ends.fa` and `local-walk/walks.tsv` under
the target k's scratch directory. The first walk uses `initial-local-walk/`.
Use `--keep-tmp-files` to retain those scratch files. The intermediate
contig directory stores the raw SdBG results as `kN.contigs.fa`, the result
after a walk as `kN.kwalk.extend.contigs.fa`, and local candidates as
`kN.local.fa`.

Recruitment retains up to three reads per end and overlap length. Use
`--recruit-max-reads-per-end 3` to additionally cap the total at three per
end, preferring longer overlaps. The default value of zero applies the
per-overlap limit alone. These options apply to both local recruitment modes.

Use `--recruit-keep-all` to remove the per-overlap-length limit. With
`--recruit-max-reads-per-end 0`, all qualifying outward placements contribute
to the selected extension method. Excess buffered placements spill to disk by
contig partition.

## Minimap2 contig-end mapping

With Minimap2 consensus enabled, the default k schedule starts at k61 and runs cut-out
extension at k21, k31, and k41, then flanks at k81, k101, k121, and k141.
The first flanking graph pools full contigs from initial assembly and
extension. Subsequent flanking
targets above k100 use local de Bruijn graph assembly and iterative read edges.

During extension and after the first flanking graph through k100, consensus runs:

1. Extract contig ends from the graph's contig input or from the full
   assembly before cutting out ends in the extension phase.
2. Stream all merged and unmerged FLASH gzip FASTA exports listed in
   `assembly_inputs.json` through one Minimap2 invocation. The same index is
   reused for every query file. Parallel mapping workers retain only primary
   alignments with outward soft clips; rejected reads are not written to SAM.
3. Build outward consensus extensions in native C++.
4. Publish extended records as the transition's `.local.fa` and `.info` file.
5. Build the next SdBG with the previous assembly and the new local-contig
   input, following the configured flanking list. At these k values, iterative
   read edges are off by default; `--flanking-read-edges` enables them.

Contigs from initial assembly seed only the first
flanking graph. Later graphs use the previous flanking assembly and local
sequences from it, even when the next flanking k equals an initial assembly k.

With `--flanking-end-anchors`, rounds before the last two use separate 290 nt
end fragments and full contigs of 580 nt or less as the backbone. The
second-to-last round pools the preceding full assemblies as its backbone,
and the final round uses only the assembly produced by the second-to-last
round as its backbone. Where the workflow builds consensus or local assembly,
those reads are selected using the corresponding full backbone.

With `--extension-k-list`, the cut-out rounds run separately before
flanking. The first flanking round uses the pool of full assemblies from
extension and the initial assembly that seeded it. Later flanking rounds use
the preceding flanking assembly in full. Flanking seed graphs through k100 have no `.local.fa`;
later graphs use consensus through k100 and local assembly above k100.

Flanking uses
`intermediate_contigs/flanking/kN.*` and `tmp/flanking/kN/` to avoid overwriting
initial assembly and extension outputs. Final contigs are merged from the flanking
phase. Exported contig ends, consensus files, and alignments survive normal
scratch cleanup.

FLASH preprocessing is enabled by default and runs before binary-library
construction. Merged sequences and both unmerged mates are used as single-end
assembly inputs, and the same exports supply consensus. `--no-merge-pairs`
disables this preprocessing and FLASH-based consensus; without these inputs the
consensus FASTA is empty and its info file is `0 0`. High-k local assembly
is independent of the FLASH exports. `--no-local` disables local-contig
publication and graph input entirely. Custom lists start flanking at the first flanking k,
which can differ from the smallest initial assembly k used as the source.
Workflows without an initial assembly list follow their increasing-k path.

## Files

```text
tmp/k21/k21.contig_ends.fa
tmp/k21/k21.contig_ends.extended.fa
tmp/k21/k21.contig_ends.extended.fa.info
tmp/k21/flank_mapping/reads.sam
tmp/k21/flank_mapping/mapping.json
tmp/k21/flank_mapping/consensus.tsv
tmp/k21/flank_mapping/consensus.json
intermediate_contigs/k21.local.fa
intermediate_contigs/k21.local.fa.info
```

The default handoff source is `intermediate_contigs/k21.contigs.fa`. Contigs >=580 bases produce
`original_name|start` and `original_name|end` fragments of 290 bases. Shorter
contigs retain the entire original sequence and header. Extracted fragments
remain in the original contig orientation. All output above remains under the
output directory even with a custom scratch directory and survives normal
temporary-file cleanup.

The extended FASTA contains only records with at least one added base. Original
flank sequence is retained inside each emitted record; records with no extension
are omitted. Headers begin with `flag=0 multi=N` for graph-reader compatibility,
where N is the number of reads contributing outward votes, capped at 65,535.
They also report uncapped `support_reads`, `reference_length`, `left_extension`,
`right_extension`, and the new `len`. This is one multiplicity per record, not
per-base pileup depth. The TSV still covers all reference fragments
for diagnostics, including those omitted from the FASTA.

`k21.local.fa` and its `.info` file are copies of the extended FASTA and its
`.info`. Each info file stores `<record_count> <sum_of_sequence_lengths>` followed
by a newline. Zero extensions produce an empty FASTA and `0 0` metadata. The
next graph builder applies its usual minimum sequence length of next_k + 1.

## Endmap Streaming Consensus

Endmap pipes its SAM output through `refsort` to `endconsensus` by default.
It emits the reference dictionary in FASTA order followed by unique outward
alignments. Consensus reads the original FASTA alongside the grouped
alignments and releases each reference's vote arrays after writing its
consensus. The statistics include every FASTA reference.

On a fresh run, `--endmap-consensus-input` selects Endmap unless a mapper is
explicitly selected. Use `--endmap-consensus-input bam` to stage the filtered SAM and write a
compressed `reads.bam` with a dictionary of the references with hits. SAMtools
decodes the BAM with `view -h` into `refsort`, which pipes the grouped SAM into
consensus. The BAM and mapping manifest can be reused on `--continue`.
Use `--keep-tmp-files` to retain them after assembly completes. Older Endmap
runs with BAM consensus resume in BAM mode and can reuse their raw BAM.

Use `--endmap-consensus-input stream` to select the direct pipeline on
continuation. `--samtools-consensus` still selects Minimap2 and
coordinate-sorted BAM, with up to 16 sorting threads and 256 MiB per thread.
`--no-samtools-consensus` selects Minimap2 and unsorted SAM.

### Group SAM by reference

`klong refsort` reads SAM from standard input and writes SAM in `@SQ` order.
It groups alignments by their target reference and preserves the fields of
each alignment. It sets `GO:reference` in the output header. Positions within
each reference group may be in any order.

```sh
set -o pipefail
mkdir -p scratch
klong endmap -t 16 ends.fa flash_reads.fa.gz |
  klong refsort -t 16 --tmp-dir scratch |
  klong endconsensus --reference-sorted --independent-reads ends.fa extended.fa consensus.tsv -
```

For a saved BAM, start the pipe with `klong samtools view -@ 7 -h reads.bam`
to pass its reference dictionary to the sorter.
For consensus, the dictionary must follow the input FASTA order.
The total working budget at startup is the smaller of 60 GiB and available
memory. Available memory accounts for Linux host RAM and remaining space
under detected cgroup v2 memory limits. `--memory-mib` can lower the budget,
with a minimum of 8 MiB. The sorter estimates dictionary and alignment-buffer
sizes and spills sorted batches to anonymous files in the scratch directory
as needed. Its process RSS also includes the runtime and I/O buffers.

## Consensus Algorithm

The `endconsensus` core subcommand streams SAM and uses the project's two-bit
`SeqPackage` representation for read sequences, with native 64-bit A/C/G/T
counters for each overhang position. SAM text is parsed once; no Python
per-base pileup or external consensus package is used. References and FASTA
output remain strings to preserve their original sequence, including any Ns.

The native workflow forwards its CPU count to `endconsensus -t N`. Standalone
calls retain a one-worker default when `-t` is omitted. `--threads N` and
`--num-cpu-threads N` are also accepted before the positional arguments.

The workflow runs `endconsensus --independent-reads` and splits the filtered
SAM at line boundaries; each retained record belongs to an independent read.
For ordinary standalone SAMs, the default splits at query-group boundaries
to preserve per-query deduplication.
Each worker uses its own input stream and packed-read scratch space. Shared
vote arrays/counters use 4,096 sharded locks rather than one complete pileup
per worker. Final consensus strings are computed in bounded blocks of 1,024
references, then FASTA, TSV, and info records are written in reference order.
Thread count does not change the consensus rules or output bytes. Worker parse
errors are collected before output files are opened; error locations in later
ranges use byte offsets. Parallel input files must support seeking.

On the saved E. coli k21 mappings, median consensus time over three repeats was
0.391 s before and 0.103 s with eight workers (3.78x). A single-SAM synthetic
workload with one million query groups took 2.169 s before and 0.375 s with
eight workers (5.79x). These are consensus-only, cached-file measurements, not
whole-assembly speedups. All FASTA, TSV, and `.info` hashes matched exactly.
Reproduce with `tests/benchmark_consensus.py`; performance depends on I/O,
reference distribution, and contention at highly covered ends.

Only mapped primary records vote. Secondary and supplementary alignments are
excluded to avoid repeatedly voting from alternative alignments of a read.
Reverse-strand SAM SEQ is already reverse-complemented by the aligner; it must
not be reverse-complemented a second time.

Leading and trailing soft clips are projected onto reference coordinates from
their aligned anchors. Only bases projected outside the reference contribute.
CIGAR M, =, and X consume both coordinates; I consumes query coordinates only;
D/N consumes reference coordinates only. H/P add no observed bases. Internal
insertions/deletions therefore do not shift the trailing-clip coordinate
incorrectly, but they are not themselves assembled into an indel consensus.

`|start` fragments extend to the left only; `|end` fragments extend to the right
only. Intact short contigs can extend on both sides. This avoids duplicating
known internal contig sequence at the artificial cut edges of the 290-base
fragments.

From each physical boundary outward, the base with the largest count wins.
Five A votes versus four G votes yields A. A unique plurality is sufficient;
no majority fraction or quality weighting is imposed. N and other ambiguous
read bases do not vote. Extension stops at the first uncovered position or
tie for the largest count. Bases beyond that stop are not appended.

## Scope and Limitations

This is a naive, single-pass overhang consensus, not a full variation-aware
assembly or polishing tool. One supporting read is sufficient in this initial
implementation. MAPQ is not filtered, base qualities are not weighted, and
misaligned or repetitive reads can produce incorrect extensions. There is no
iterative remapping beyond the reach of the currently aligned read overhangs.

Extended fragments are not spliced back into full original contigs. Instead,
they replace the standard local-contig contribution to the next SdBG. The
exact iterative-edge extractor still uses original reads and contig/bubble
sequences; `reads.lib.bin` remains unchanged.

Mapping and consensus have independent completion records. Input/reference
changes invalidate reuse; unchanged extraction preserves its timestamp so
mapping reuse remains possible. This does not fix the separately documented
pre-existing full-workflow initial assembly resume issue. Use a fresh output
directory to apply the new local algorithm to runs completed with legacy local
assembly checkpoints. The extended-only algorithm version invalidates older
unfiltered consensus completion records when consensus is executed again.

## Standalone Use and Tests

```sh
klong_core endconsensus ends.fa extended.fa consensus.tsv library.0.sam library.1.sam
cmake --build build --target end_consensus_test
```

The command pools votes across all supplied SAM files and writes
`extended.fa.info` automatically. The launcher publishes all output artifacts
after successful processing.
