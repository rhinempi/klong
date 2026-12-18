# GGCAT 2.2.0

The archive contains the upstream MIT-licensed GGCAT 2.2.0 release from
[algbio/ggcat](https://github.com/algbio/ggcat/releases/tag/v2.2.0). Its SHA-256
is `4432dacfbab4817f410ebbc74ccea576c3291fdc4e764b2769d81b3fe1929b2e`.

Klong applies `edge-weights.patch` before building the CLI with Cargo's locked
dependencies. The patch exports positional k-mer multiplicities, preserves
Klong's read normalization, and reports stalled unitig joins so Klong can
retry the affected count with the legacy counter.
