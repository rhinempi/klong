# Klong

Klong is a native short-read assembler built on [MEGAHIT](https://github.com/voutcn/megahit).
It uses MEGAHIT's succinct de Bruijn graph (SdBG) assembly core and iterative
edge extraction, with GGCAT for initial read counting and compaction. Klong runs
initial assembly, extension, and flanking. Each preset uses one k-mer size for
initial assembly. Custom initial schedules can use multiple sizes with edge
reduction. With paired-read FLASH exports, the default end extension method
uses MEGAHIT-derived local recruitment and positional consensus. Klong joins
the initial consensus tails to the contigs before local assembly. Later
rounds supply consensus separately to the SdBG. The first flanking graph
uses the pooled main contigs from initial assembly and each extension round.
Use `--pooled-flanking-consensus` to
extend the pooled contig ends before the first flanking graph. The selected
extension method also applies after flanking assemblies below k100. Klong includes
optimizations for edge deduplication and graph cleaning.

[Native workflow and options](docs/native-executable.md) ·
[Contig-end consensus](docs/contig-end-consensus.md) ·
[Migration and test plan](docs/klong-migration.md)

## Build from source

### Prerequisites

-   For building: zlib and bzip2 development headers, CMake &gt;= 3.5, GNU Make, C/C++11 compilers with OpenMP, Rust/Cargo 1.94 or newer, and `patch`.
-   For running: standard OS shared libraries (C/C++ runtime, OpenMP, zlib, bzip2). Endmap, FLASH, Minimap2, SAMtools, the GGCAT helper, and optional pigz are built with Klong. Python is only needed for the optional regression-test harness.

Install Rust with Cargo, then install the system packages on Ubuntu/Debian.

```sh
sudo apt-get update
sudo apt-get install -y git build-essential cmake patch zlib1g-dev libbz2-dev
```

```sh
git clone --branch master https://github.com/rhinempi/klong.git
cd klong
git log -1 --oneline
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . -- -j4
./klong --version
# Optional toy-data validation:
cmake --build . --target simple_test
# Optional installation to a user-owned directory:
# Add -DCMAKE_INSTALL_PREFIX="$HOME/.local" to the configure command, then:
# cmake --build . --target install
```

The executable is `build/klong`, with the patched GGCAT helper embedded.
Cargo fetches the locked GGCAT dependencies on the first build.
Use `-DBUNDLED_GGCAT=OFF` for a legacy-only build without Rust.
SAMtools and HTSlib link directly into `build/klong` from vendored source.
Run `./klong samtools --version` to check the bundled version.
Configure with `-DBUNDLED_SAMTOOLS=OFF` to use an installed `samtools` on `PATH`.

Pigz is compiled and embedded by default;
if its optional build fails, the executable still builds and uses native zlib gzip.
The build commands above and pigz helper also work with CMake older than 3.13.
No submodule initialization or separate FLASH, Minimap2, or pigz installation is needed.

### Local container build

```sh
docker build -t klong .
docker run --rm klong --test
```

## Usage

```sh
klong -1 reads_1.fq.gz -2 reads_2.fq.gz --presets 1 -o out
klong --12 interleaved.fq.gz -o out-interleaved
klong -r reads.fq.gz -o out-single
klong --continue -o out
```

New runs write `final.contigs.fa` and `final.scaffolds.fa` in the output
directory (default `./klong_out`). Both exports use a minimum length of
500 nt. Change it with `--min-contig-len N`.

After contigging, Klong uses individual reads and paired reads to join
unambiguous contig ends. Scaffolding leaves the contig FASTA intact.
Use `--no-scaffold` for a contig-only run or `--scaffold-k-list 47,31`
to change the default 95,47,31 seed lengths. New runs use
`--scaffold-depth mhm2` and `--scaffold-bridge-local` by default. Klong
estimates read depth each round and uses matching local assembly sequences
to resolve gaps supported by paired reads. The original contigs remain the
mapping targets. Use `--no-scaffold-bridge-local` to skip local evidence or
`--scaffold-depth multiplicity` to use graph multiplicity. The optional
`--scaffold-extend-local` mode extends the mapping targets before
scaffolding and disables local bridging. See the
[scaffolding details](docs/native-executable.md#scaffolding) for the join
criteria and memory usage.
For the experimental k81 to k101 transition, add `--scaffold-before-k 101`
to preset 1 or 2. Klong builds intermediate scaffolds, extends their ends
by consensus and uses the resulting FASTA for the k101 graph. See
[consensus on intermediate scaffolds](docs/native-executable.md#consensus-on-intermediate-scaffolds).

Use `klong --help` for option details. Use `--keep-tmp-files` to retain
the intermediate graphs, mappings, and consensus files for inspection.

- `--presets 1` selects the normal k-mer schedule. Preset 2 is the default
  schedule and suits large or complex datasets. Preset 3 uses a shorter
  schedule for reads under 100 nt.
- Initial counting defaults to GGCAT. Use `--count-backend legacy` to select the original counter.
- Lighter correction is opt-in with every preset. Use `--lighter` to
  enable it with default parameters `-K 17 5000000`.
- Paired FASTQ libraries are merged with bundled FLASH by default. Both
  the merged reads and the unmerged mates feed the binary library and
  contig-end recruitment. Local assembly can use the pairing of unmerged
  mates. Use `--no-merge-pairs` for paired FASTA.
- Local recruitment retains up to three reads per end and overlap length.
  Use `--extension-consensus-mapper local` for k-mer walks or
  `--extension-consensus-mapper endmap` for Endmap. Use
  `--endmap-consensus-input bam` in a fresh run for reusable Endmap alignments.
  Use `--no-endmap-flanking-consensus` to skip read-based end extension after low-k flanking assemblies,
  or `--no-extension-consensus` for extension with streaming local assembly and SdBG alone.
- Core utilities are available as subcommands, including `klong minimap2`,
  `klong flash`, and `klong contig2fastg`. Edge reports are opt-in through
  `prefixbf --human_readable 1` or `KLONG_HUMAN_READABLE_OUTPUT=1` for direct
  core edge writers.

## Upstream attribution

Klong is derived from MEGAHIT. The upstream implementation and assembly
methods are described in the following publications.

-   Li, D., Liu, C-M., Luo, R., Sadakane, K., and Lam, T-W., (2015) MEGAHIT: An ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. *Bioinformatics*, doi: 10.1093/bioinformatics/btv033 \[PMID: [25609793](http://www.ncbi.nlm.nih.gov/pubmed/25609793)\].
-   Li, D., Luo, R., Liu, C.M., Leung, C.M., Ting, H.F., Sadakane, K., Yamashita, H. and Lam, T.W., 2016. MEGAHIT v1.0: A Fast and Scalable Metagenome Assembler driven by Advanced Methodologies and Community Practices. Methods.

## License

Klong is distributed under the GNU General Public License, version 3.
See [LICENSE](LICENSE). Bundled dependencies retain their license notices.
