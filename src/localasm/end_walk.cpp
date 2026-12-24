#include "end_walk.h"

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>

#include "parallel_hashmap/phmap.h"

namespace {

constexpr unsigned kMinWalkK = 15;
constexpr unsigned kInitialWalkK = 23;
constexpr unsigned kMaxWalkK = 31;
constexpr unsigned kWalkStep = 4;
constexpr uint32_t kSupported = std::numeric_limits<uint32_t>::max();
using Support = std::array<uint32_t, 4>;

enum class Stop { DeadEnd, Fork, Repeat, Limit };

struct Trial {
  std::string extension;
  Stop stop;
};

unsigned Base(char base) {
  switch (base) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
  }
}

void Observe(uint32_t &support, uint32_t read_id) {
  // Distinct reads must support an edge. Repeated occurrences in one read
  // leave the edge at depth one, and depth two is sufficient for the walk.
  if (support != read_id && support != kSupported)
    support = support ? kSupported : read_id;
}

Trial TryWalk(const std::string &reference, bool left, unsigned k,
              const std::vector<EndWalkRead> &reads, size_t max_extension) {
  if (reference.size() < k) return {{}, Stop::DeadEnd};
  uint64_t seed = 0;
  for (size_t i = 0; i < k; ++i) {
    const unsigned base = Base(reference[left ? k - 1 - i : reference.size() - k + i]);
    if (base > 3) return {{}, Stop::DeadEnd};
    seed = (seed << 2) | (left ? 3 - base : base);
  }

  const uint64_t mask = (uint64_t{1} << (2 * k)) - 1;
  Support boundary{};
  phmap::flat_hash_map<uint64_t, Support> graph;
  for (size_t i = 0; i < reads.size(); ++i) {
    const auto &read = reads[i];
    if (read.overlap < k) continue;
    const auto read_id = static_cast<uint32_t>(i + 1);
    uint64_t vertex = 0;
    for (auto j = read.overlap - k; j < read.overlap; ++j)
      vertex = (vertex << 2) | read.bases[j];
    if (vertex == seed) Observe(boundary[read.bases[read.overlap]], read_id);
    for (auto j = read.overlap; j < read.bases.size(); ++j) {
      const auto base = read.bases[j];
      Observe(graph[vertex][base], read_id);
      vertex = ((vertex << 2) | base) & mask;
    }
  }

  std::string extension;
  uint64_t vertex = seed;
  phmap::flat_hash_set<uint64_t> visited;
  visited.insert(vertex);
  while (extension.size() < max_extension) {
    const auto next = graph.find(vertex);
    if (next == graph.end()) return {std::move(extension), Stop::DeadEnd};
    const auto &support = extension.empty() ? boundary : next->second;
    const auto base = std::find(support.begin(), support.end(), kSupported);
    if (base == support.end()) return {std::move(extension), Stop::DeadEnd};
    if (std::find(base + 1, support.end(), kSupported) != support.end())
      return {std::move(extension), Stop::Fork};
    const auto code = static_cast<unsigned>(base - support.begin());
    vertex = ((vertex << 2) | code) & mask;
    if (!visited.insert(vertex).second) return {std::move(extension), Stop::Repeat};
    extension += "ACGT"[left ? 3 - code : code];
  }
  return {std::move(extension), Stop::Limit};
}

}  // namespace

std::string WalkContigEnd(const std::string &reference, bool left,
                          const std::vector<EndWalkRead> &reads) {
  if (reads.size() < 2) return {};
  if (reads.size() >= kSupported)
    throw std::runtime_error("Too many recruited reads at one contig end");
  size_t max_extension = 0, second_extension = 0;
  for (const auto &read : reads) {
    const size_t overhang = read.bases.size() - read.overlap;
    second_extension = std::max(second_extension, std::min(max_extension, overhang));
    max_extension = std::max(max_extension, overhang);
  }

  int direction = 0;
  std::string accepted;
  for (unsigned k = kInitialWalkK;;) {
    auto trial = TryWalk(reference, left, k, reads, second_extension);
    const auto shorter_end = accepted.begin() + std::min(accepted.size(), trial.extension.size());
    const auto common = std::mismatch(accepted.begin(), shorter_end, trial.extension.begin()).first;
    if (common != shorter_end) {
      accepted.erase(common, accepted.end());
      break;
    }
    if (trial.extension.size() > accepted.size()) accepted = std::move(trial.extension);
    if (trial.stop == Stop::Fork && direction >= 0 && k < kMaxWalkK) {
      k += kWalkStep;
      direction = 1;
    } else if (trial.stop == Stop::DeadEnd && direction <= 0 && k > kMinWalkK) {
      k -= kWalkStep;
      direction = -1;
    } else {
      break;
    }
  }
  if (left) std::reverse(accepted.begin(), accepted.end());
  return accepted;
}
