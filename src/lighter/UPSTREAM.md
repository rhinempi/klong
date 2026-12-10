Lighter is vendored from https://github.com/mourisl/Lighter, tag v1.1.3
(commit d8621db12352895662404b38a4b61862eaf60f6a). The upstream license and
Bloom-filter header notices are retained. The native build compiles the Lighter
entry point as `main_lighter` and runs it in a separate MEGAHIT subprocess.
Local changes validate four-line FASTQ records and bound output formatting.
The bundled `-k KMER auto ALPHA` form counts read bases during the quality
scan to size the Bloom filters from the supplied alpha.
