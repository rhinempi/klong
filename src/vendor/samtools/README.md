# SAMtools 1.25

`samtools-1.25.tar.bz2` is the [upstream release archive](https://github.com/samtools/samtools/releases/tag/1.25).
It includes HTSlib 1.25 and the upstream license notices.

CMake verifies the archive's SHA-256 digest and builds the two static libraries
using the upstream configure scripts and Makefiles. `cmake/samtools-klong.mk`
renames the SAMtools entry point for linking into Klong.
