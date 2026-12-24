#ifndef KLONG_LOCALASM_END_WALK_H
#define KLONG_LOCALASM_END_WALK_H

#include <cstdint>
#include <string>
#include <vector>

#include "idba/sequence.h"

struct EndWalkRead {
  Sequence bases;
  uint32_t overlap;
};

// Reads are oriented from the contig into the overhang.
std::string WalkContigEnd(const std::string &reference, bool left,
                          const std::vector<EndWalkRead> &reads);

#endif
