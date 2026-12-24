#include "scaffolding.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include "definitions.h"
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>
#include <sys/resource.h>

#include "parallel_hashmap/phmap.h"
#include "platform.h"
#include "sequence/io/sequence_lib.h"

namespace native {
namespace {

// A port is a physical contig end. Even = left, odd = right. All mapping
// coordinates face outwards, including the two mates of an FR fragment.
using Port = uint32_t;
constexpr Port missing = UINT32_MAX;
constexpr int window = 512;
constexpr int margin = 31;
constexpr int max_degree = 4;
constexpr unsigned min_support = 3;
constexpr int unknown = INT_MAX;

struct Contig {
  std::string bases;
  size_t pieces = 1;
  // Graph multiplicity is independent of the alignment depth used to walk.
  // Keep the original contribution through every round, including reversals.
  double weighted_multi = 0;
  uint64_t source_bases = 0;
  unsigned flag = 0;
  // Indices of outward-facing evidence at the two surviving physical ends.
  Port local[2] = {missing, missing};
  double depth[2] = {};  // end multiplicities or the per-round mean alignment depth
};
using Contigs = std::vector<Contig>;

char complement(char c) {
  switch (c) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    default: return 'N';
  }
}

std::string rc(const std::string &s) {
  std::string result(s.size(), ' ');
  std::transform(s.rbegin(), s.rend(), result.begin(), complement);
  return result;
}

// Distance zero is the last base at this end.
char base(const std::string &s, Port end, size_t distance) {
  return end & 1 ? s[s.size() - 1 - distance] : complement(s[distance]);
}

std::string tail(const Contigs &seqs, Port end, size_t n) {
  const auto &s = seqs[end / 2].bases;
  n = std::min(n, s.size());
  return end & 1 ? s.substr(s.size() - n) : rc(s.substr(0, n));
}

// Local assembly numbers its reference sequences after excluding loops and
// sequences below the local mapper's length threshold. The ID in >lc_N is
// this zero-based position, not the numeric suffix of a graph FASTA name.
struct LocalTails {
  std::string sequence;
  bool conflict = false;

  void propose(const std::string &candidate) {
    const size_t common = std::min(sequence.size(), candidate.size());
    if (sequence.compare(0, common, candidate, 0, common)) {
      conflict = true;
    } else if (candidate.size() > sequence.size()) {
      sequence = candidate;
    }
  }

  void check(const std::string &parent, bool right, const std::string &local) {
    if (conflict || local.size() <= margin || parent.size() < margin) return;
    const auto reverse = rc(local);
    if (parent.find(local) != std::string::npos || parent.find(reverse) != std::string::npos) return;
    const auto anchor = right ? parent.substr(parent.size() - margin) : rc(parent.substr(0, margin));
    for (const std::string *candidate : {&local, &reverse}) {
      for (size_t pos = candidate->find(anchor); pos != std::string::npos;
           pos = candidate->find(anchor, pos + 1)) {
        const auto overlap = pos + margin;
        if (overlap >= candidate->size() || overlap > parent.size()) continue;
        size_t i = 0;
        while (i < overlap && base(parent, right, i) == (*candidate)[overlap - 1 - i]) ++i;
        if (i != overlap) continue;
        // A terminal match can also occur inside a tandem repeat. Reusing
        // such an anchor may append an extra copy of the repeat.
        const auto match = candidate->substr(0, overlap);
        const auto inverted = rc(match);
        const auto &forward = right ? match : inverted;
        const auto &backward = right ? inverted : match;
        const auto expected = right ? parent.size() - overlap : 0;
        if (parent.find(forward) != expected ||
            parent.find(forward, expected + 1) != std::string::npos ||
            parent.find(backward) != std::string::npos) continue;
        propose(candidate->substr(overlap));
      }
    }
  }
};

Port local_port(const std::string &header) {
  unsigned id, strand, part;
  if (std::sscanf(header.c_str(), ">lc_%u_strand_%u_id_%u", &id, &strand, &part) != 3 ||
      id >= UINT32_MAX / 2 || strand > 1)
    throw Error("Expected local assembly origin and strand in " + header);
  return 2 * id + strand;
}

bool local_parent(const std::string &header, const std::string &s) {
  const auto pos = header.find(" flag=");
  unsigned flag = pos == std::string::npos ? 0 : std::strtoul(header.c_str() + pos + 6, nullptr, 10);
  return s.size() >= 200 && !(flag & contig_flag::kLoop);
}

// These tails never enter the mapping index. Stream local records once,
// keeping just the compatible outward sequence per eligible end. The
// indices follow their physical ends when a scaffold is reversed or joined.
struct LocalBridges {
  std::vector<LocalTails> tails;

  void load(const std::string &path, const std::vector<Port> &parents, Contigs &seqs) {
    size_t records = 0, conflicts = 0;
    read_fasta(path, [&](const std::string &header, const std::string &s) {
      ++records;
      const auto p = local_port(header);
      if (p / 2 >= parents.size()) throw Error("Local assembly origin outside the supplied parent FASTA");
      auto &parent = seqs[parents[p / 2]];
      auto &id = parent.local[p & 1];
      if (id == missing) {
        LocalTails proposal;
        proposal.check(parent.bases, p & 1, s);
        if (!proposal.conflict && proposal.sequence.empty()) return;
        id = tails.size();
        tails.emplace_back(std::move(proposal));
      } else {
        if (tails[id].conflict) return;
        tails[id].check(parent.bases, p & 1, s);
      }
      if (tails[id].conflict) {
        ++conflicts;
        tails[id].sequence.clear();
      }
    });
    std::cerr << "Scaffold local bridges: " << records << " records, "
              << tails.size() - conflicts << " usable ends, " << conflicts
              << " conflicting ends skipped\n";
  }

  // Never override bases already supported by mate overhangs.
  bool extend(const Contigs &seqs, Port end, std::string &arm) const {
    Port id = seqs[end / 2].local[end & 1];
    if (id == missing) return false;
    const auto &s = tails[id].sequence;
    if (s.size() <= arm.size() || s.compare(0, arm.size(), arm) != 0) return false;
    arm = s;
    return true;
  }
};

struct Hit {
  Port end = missing;
  int distance = 0;  // read start to contig boundary, possibly past read end
  bool interior = false;
  bool valid() const { return end != missing; }
};
struct Mapping {
  Hit forward, reverse;
};

// The index is shared and read-only during mapping. Store just a few seeds
// per end, including interior seeds for pairs that stop short of the end.
class EndIndex {
  static constexpr uint64_t radix = 131;
  const Contigs &seqs;
  int k, range;
  uint64_t power = 1;
  phmap::flat_hash_map<uint64_t, uint64_t> seeds;
  // Most read windows are far from an end. A compact membership filter
  // avoids a random hash-table probe for each of those windows.
  std::vector<uint64_t> present;

  size_t word(uint64_t hash) const {
    return (hash >> 6) & (present.size() - 1);
  }
  static uint64_t mask(uint64_t hash) { return uint64_t(1) << (hash & 63); }

 public:
  EndIndex(const Contigs &seqs, int k, int range, int stride, bool depth)
      : seqs(seqs), k(k), range(range) {
    for (int i = 0; i < k; ++i) power *= radix;
    size_t count = 0;
    // Both query strands are searched. One strand of interior seeds
    // suffices to measure coverage between the existing two end windows.
    const int last = range / stride * stride;
    auto max_offset = [&](Port p) {
      auto len = seqs[p / 2].bases.size();
      if (len > size_t(INT_MAX / 2)) throw Error("Contig exceeds scaffold coordinate range");
      int stop = int(len) - k;
      if (depth && (p & 1) && stop > 2 * last) return stop - last - 1;
      return std::min(stop, last);
    };
    for (Port p = 0; p < 2 * seqs.size(); ++p) {
      int stop = max_offset(p);
      if (stop >= 0) count += 1 + stop / stride;
    }
    seeds.reserve(count);
    size_t words = 1;
    while (words < count / 8 && words < (1u << 23)) words *= 2;
    present.resize(words);
    for (Port p = 0; p < 2 * seqs.size(); ++p) {
      const auto &s = seqs[p / 2].bases;
      for (int d = 0, stop = max_offset(p); d <= stop; d += stride) {
        uint64_t hash = 0;
        for (int i = k - 1; i >= 0; --i) hash = hash * radix + base(s, p, d + i);
        present[word(hash)] |= mask(hash);
        auto inserted = seeds.emplace(hash, (uint64_t(p) << 32) | unsigned(d));
        if (!inserted.second) inserted.first->second = UINT64_MAX;
      }
    }
  }

  Hit find(const std::string &read) const {
    Hit hit;
    uint64_t hash = 0;
    for (int i = 0; i < int(read.size()); ++i) {
      hash = hash * radix + read[i];
      if (i < k - 1) continue;
      if (i >= k) hash -= power * read[i - k];
      if (!(present[word(hash)] & mask(hash))) continue;
      auto it = seeds.find(hash);
      if (it == seeds.end() || it->second == UINT64_MAX) continue;
      Port p = it->second >> 32;
      int d = i + 1 + uint32_t(it->second);
      if (hit.end == p && hit.distance == d) continue;
      const auto &s = seqs[p / 2].bases;
      if (size_t(d) > s.size()) continue;
      // Verify the exact seed and the entire aligned arm. Hash collisions
      // can only lose candidates, never establish a join.
      const int arm = std::min<int>(d, read.size());
      int errors = 0;
      bool ok = true;
      for (int j = 0; j < arm; ++j) {
        if (read[j] == base(s, p, d - j - 1)) continue;
        if ((j > i - k && j <= i) || ++errors > arm / 50) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      if (hit.valid()) return Hit{};  // ambiguous position or orientation
      hit.end = p;
      hit.distance = d;
      hit.interior = int(uint32_t(it->second)) > range;
    }
    return hit;
  }
};

std::string unpack(const SeqPackage::SeqView &read) {
  std::string s(read.length(), ' ');
  for (unsigned i = 0; i < read.length(); ++i) s[i] = "ACGT"[read.base_at(i)];
  return s;
}

// Consensus columns exist only for bridging bases, never for whole contigs.
struct Pile {
  std::vector<std::array<uint8_t, 4>> votes;

  void add(const SeqPackage::SeqView &read, int pos, int n, bool reverse = false) {
    if (n <= 0) return;
    if (votes.size() < size_t(n)) votes.resize(n);
    for (int i = 0; i < n; ++i) {
      auto b = reverse ? 3 - read.base_at(pos + n - i - 1) : read.base_at(pos + i);
      auto &v = votes[i][b];
      if (v != 255) ++v;
    }
  }

  std::string consensus() const {
    std::string s;
    for (const auto &column : votes) {
      auto best = std::max_element(column.begin(), column.end());
      int total = std::accumulate(column.begin(), column.end(), 0);
      if (*best < 2 || 3 * *best < 2 * total) break;
      s += "ACGT"[best - column.begin()];
    }
    return s;
  }
};

// Estimate the insert distribution separately per library from inward-facing
// pairs anchored to the same sequence. Use robust quantiles to limit outliers.
struct Inserts {
  std::vector<int> sample;
  int median = 0, tolerance = 0;

  void observe(Hit a, Hit b, int length) {
    if (median || !a.valid() || a.end != b.end || a.distance <= b.distance) return;
    sample.push_back(a.distance - b.distance + length);
    if (sample.size() == 512) {
      std::sort(sample.begin(), sample.end());
      median = sample[256];
      tolerance = std::max(30, sample[486] - sample[25]);
    }
  }
};

struct Evidence {
  uint32_t splints = 0, spans = 0, calibrated = 0;
  int gap = unknown;
  int first_start = -1;
  bool distinct = false, conflict = false;
  int64_t predicted = 0, tolerance = 0;
  Pile bridge, overhang[2];

  void observe_start(int start) {
    if (first_start < 0) first_start = start;
    if (first_start != start) distinct = true;
  }
  bool supported() const { return distinct && (splints >= min_support || spans >= min_support); }
};

// Only one observation per molecule. Keep the two physical ends in a
// canonical order so that reverse-complement reads vote for the same bases.
class Links {
  phmap::flat_hash_map<uint64_t, uint32_t> ids;
  std::vector<uint8_t> degree;
  std::deque<Evidence> edges;

  Evidence *get(Port p, Port q) {
    if (degree[p] > max_degree || degree[q] > max_degree) return nullptr;
    auto key = (uint64_t(std::min(p, q)) << 32) | std::max(p, q);
    auto found = ids.find(key);
    if (found != ids.end()) return &edges[found->second];
    ++degree[p];
    ++degree[q];
    if (degree[p] > max_degree || degree[q] > max_degree) return nullptr;
    if (edges.size() == UINT32_MAX) throw Error("Too many scaffold links");
    ids.emplace(key, edges.size());
    edges.emplace_back();
    return &edges.back();
  }

  bool splint(const SeqPackage::SeqView &read, const Mapping &m) {
    const auto a = m.forward, b = m.reverse;
    int len = read.length();
    if (!a.valid() || !b.valid() || a.end / 2 == b.end / 2 ||
        std::max(a.distance, b.distance) > len - margin) return false;
    int gap = len - a.distance - b.distance;
    if (gap > window || gap < -window) return false;
    if (auto *e = get(a.end, b.end)) {
      if (e->gap != unknown && e->gap != gap) e->conflict = true;
      e->gap = gap;
      bool flip = a.end > b.end;
      e->observe_start(flip ? b.distance : a.distance);
      ++e->splints;
      if (!e->conflict) e->bridge.add(read, a.distance, gap, flip);
    }
    return true;
  }

 public:
  explicit Links(size_t ports) : degree(ports) {}

  void add(const SeqPackage &batch, size_t i, const Mapping *m, bool paired, Inserts &ins) {
    const auto first = batch.GetSeqView(i);
    if (!paired) {
      splint(first, m[0]);
      return;
    }
    const auto second = batch.GetSeqView(i + 1);
    auto a = m[0].forward, b = m[1].forward;
    ins.observe(a, m[1].reverse, second.length());
    ins.observe(b, m[0].reverse, first.length());
    if (splint(first, m[0]) || splint(second, m[1])) return;
    if (!a.valid() || !b.valid() || a.end / 2 == b.end / 2) return;
    auto *e = get(a.end, b.end);
    if (!e) return;
    bool flip = a.end > b.end;
    e->observe_start(flip ? b.distance : a.distance);
    ++e->spans;
    if (ins.median) {
      ++e->calibrated;
      e->predicted += ins.median - a.distance - b.distance;
      e->tolerance += ins.tolerance;
    }
    e->overhang[flip].add(first, a.distance, std::min(window, int(first.length()) - a.distance));
    e->overhang[!flip].add(second, b.distance, std::min(window, int(second.length()) - b.distance));
  }

  template <typename Visit>
  void supported(const Visit &visit) const {
    for (const auto &entry : ids) {
      Port a = entry.first >> 32, b = uint32_t(entry.first);
      const auto &edge = edges[entry.second];
      if (degree[a] <= max_degree && degree[b] <= max_degree && edge.supported())
        visit(a, b, edge);
    }
  }
};

// A span requires a unique suffix/prefix match. Search mate overhangs
// first. Only try local evidence if reads alone leave the gap unresolved.
enum class SpanMatch { None, Unique, Ambiguous };

SpanMatch match_span(const std::string &left, const std::string &right,
                     const std::string &first, const std::string &second,
                     const Evidence &edge, int limit, int &gap, std::string &fill) {
  const auto x = left + first;
  const auto y = rc(second) + right;
  const int added = first.size() + second.size();
  gap = unknown;
  for (int n = std::min(x.size(), y.size()); n >= margin; --n) {
    int candidate = added - n;
    if (candidate < -limit || candidate > window) continue;
    if (edge.calibrated && std::abs(edge.predicted - int64_t(candidate) * edge.calibrated) > edge.tolerance)
      continue;
    if (x.compare(x.size() - n, n, y, 0, n)) continue;
    if (gap != unknown) return SpanMatch::Ambiguous;
    gap = candidate;
    if (gap > 0) fill = (x + y.substr(n)).substr(left.size(), gap);
  }
  if (gap == unknown) return SpanMatch::None;
  if (edge.splints && gap != edge.gap) return SpanMatch::Ambiguous;
  return SpanMatch::Unique;
}

bool resolve(const Contigs &seqs, Port a, Port b, const Evidence &edge,
             int &gap, std::string &fill, bool alignment_depth,
             const LocalBridges *local, bool &bridged) {
  if (edge.conflict) return false;
  // A collapsed repeat may have apparently unique endpoints but much
  // greater depth than either flank. Keep this check local to the junction.
  double da = seqs[a / 2].depth[a & 1], db = seqs[b / 2].depth[b & 1];
  if (!alignment_depth && da > 0 && db > 0 && std::max(da, db) > 3 * std::min(da, db)) return false;
  const auto left = tail(seqs, a, window);
  const auto right = rc(tail(seqs, b, window));
  const int limit = int(std::min(left.size(), right.size())) - margin;
  if (edge.splints >= min_support) {
    gap = edge.gap;
    if (gap < -limit) return false;
    if (gap < 0 && left.compare(left.size() - size_t(-gap), -gap, right, 0, -gap)) return false;
    if (gap > 0) {
      fill = edge.bridge.consensus();
      if (int(fill.size()) != gap) return false;
    }
    return true;
  }
  auto first = edge.overhang[0].consensus();
  auto second = edge.overhang[1].consensus();
  const auto direct = match_span(left, right, first, second, edge, limit, gap, fill);
  if (direct == SpanMatch::Unique) return true;
  if (!local || direct == SpanMatch::Ambiguous) return false;
  const bool longer_a = local->extend(seqs, a, first);
  const bool longer_b = local->extend(seqs, b, second);
  if (!longer_a && !longer_b) return false;
  if (match_span(left, right, first, second, edge, limit, gap, fill) != SpanMatch::Unique)
    return false;
  // A minority of single reads may cross a span-supported gap. Do not
  // contradict those bases or introduce unknown bases from a local record.
  static const char alphabet[] = "ACGT";
  if (fill.find_first_not_of(alphabet) != std::string::npos) return false;
  for (size_t i = 0; i < fill.size() && i < edge.bridge.votes.size(); ++i) {
    const auto &v = edge.bridge.votes[i];
    if (!v[std::strchr(alphabet, fill[i]) - alphabet]) return false;
  }
  bridged = true;
  return true;
}

struct Join {
  Port peer = missing;
  int gap = 0;
  uint32_t fill_index = 0;
  bool splint = false, bridged = false;
};

// Compare coverage with the current walk, using the MetaHipMer2 thresholds.
// Search through an intermediate high-depth vertex for a compatible flank.
bool depth_match(double depth, double walk) {
  const double tolerance = std::max(5.0, std::min(15.0, 0.1 * (depth + walk) / 2));
  return std::abs(depth - walk) <= tolerance;
}

class DepthWalk {
  struct Arc {
    Join link;
    uint32_t next;
    uint64_t support;
  };
  const Contigs &seqs;
  std::vector<uint32_t> heads;
  std::vector<Arc> arcs;
  std::vector<uint8_t> visited;
  struct Bridge {
    Port source;
    Join link;
    uint64_t support;
  };
  std::vector<Bridge> bridges;

  double depth(Port p) const { return seqs[p / 2].depth[0]; }

  bool viable(Port start, double walk) const {
    // At most five levels and a frontier of fewer than 100 candidates.
    std::array<Port, 100> current, next;
    std::array<uint32_t, 500> seen;
    size_t used = 0;
    current[0] = start;
    unsigned count = 1;
    for (int level = 0; level < 5 && count; ++level) {
      unsigned n = 0;
      for (unsigned j = 0; j < count; ++j) {
        Port p = current[j];
        // Use a search-local visited set. Trying a competing walk earlier
        // must not make an ambiguous branch appear unique.
        if (std::find(seen.begin(), seen.begin() + used, p / 2) != seen.begin() + used) continue;
        seen[used++] = p / 2;
        if (depth_match(depth(p), walk)) return true;
        if (depth(p) < walk / 2) continue;
        for (auto i = heads[p ^ 1]; i != missing; i = arcs[i].next) {
          Port q = arcs[i].link.peer;
          if (n < next.size()) next[n++] = q;
        }
      }
      if (n == next.size()) return false;
      std::copy_n(next.begin(), n, current.begin());
      count = n;
    }
    return false;
  }

  uint32_t choose(Port p, double walk, Port back = missing) const {
    uint32_t best = missing;
    uint64_t first = 0, second = 0;
    for (auto i = heads[p]; i != missing; i = arcs[i].next) {
      const auto &arc = arcs[i];
      if (arc.link.peer != back && !viable(arc.link.peer, walk)) continue;
      if (arc.support > first) {
        second = first;
        first = arc.support;
        best = i;
      } else {
        second = std::max(second, arc.support);
      }
    }
    return first >= 3 * second ? best : missing;
  }

  bool high_depth_start(Port p) const {
    if (depth(p) <= 10) return false;
    double sum = 0;
    unsigned count = 0;
    for (auto end : {p, Port(p ^ 1)}) {
      for (auto i = heads[end]; i != missing; i = arcs[i].next) {
        auto other = depth(arcs[i].link.peer);
        if (other >= depth(p)) return false;
        sum += other;
        ++count;
      }
    }
    return count && depth(p) > 2 * sum / count;
  }

  void add_arc(Port p, const Join &link, uint64_t support) {
    if (arcs.size() == missing) throw Error("Too many scaffold graph arcs");
    arcs.push_back({link, heads[p], support});
    heads[p] = arcs.size() - 1;
  }

  void connect(Port p, Join link, uint64_t support) {
    Port q = link.peer;
    add_arc(p, link, support);
    link.peer = p;
    add_arc(q, link, support);
  }

 public:
  explicit DepthWalk(const Contigs &c)
      : seqs(c), heads(2 * c.size(), missing), visited(c.size()) {}

  void add(Port p, const Join &link, uint64_t support) {
    if (link.bridged) bridges.push_back({p, link, support});
    else connect(p, link, support);
  }

  void select(std::vector<Join> &graph, size_t minimum) {
    // A local alternative must never turn a read-resolved end into a fork.
    // Test both ends before inserting any bridges so competing bridges
    // are still evaluated together, independently of input order.
    bridges.erase(std::remove_if(bridges.begin(), bridges.end(), [&](const Bridge &b) {
      return heads[b.source] != missing || heads[b.link.peer] != missing;
    }), bridges.end());
    for (const auto &b : bridges) connect(b.source, b.link, b.support);
    std::vector<Port> starts;
    for (Port p = 0; p < heads.size(); p += 2) {
      if (heads[p] == missing && heads[p ^ 1] == missing) continue;
      if (seqs[p / 2].bases.size() >= minimum && !high_depth_start(p)) starts.push_back(p);
    }
    std::sort(starts.begin(), starts.end(), [&](Port a, Port b) {
      size_t x = seqs[a / 2].bases.size(), y = seqs[b / 2].bases.size();
      return x == y ? a < b : x > y;
    });
    for (Port start : starts) {
      if (visited[start / 2]) continue;
      visited[start / 2] = 1;
      for (auto p : {start, Port(start ^ 1)}) {
        double walk = depth(start);
        // Keep links through depth outliers provisional until we actually
        // reach a compatible flank. Do not retain a partial repeat crossing.
        std::vector<Port> pending;
        while (true) {
          auto i = choose(p, walk);
          if (i == missing) break;
          const auto &link = arcs[i].link;
          Port q = link.peer;
          if (visited[q / 2]) break;
          auto reverse = choose(q, walk, p);
          if (reverse == missing || arcs[reverse].link.peer != p) break;
          graph[p] = link;
          graph[q] = arcs[reverse].link;
          visited[q / 2] = 1;
          if (depth_match(depth(q), walk)) {
            walk = depth(q);
            pending.clear();
          } else {
            pending.push_back(p);
          }
          p = q ^ 1;
        }
        for (Port prev : pending) {
          Port q = graph[prev].peer;
          visited[q / 2] = 0;
          graph[prev] = graph[q] = Join{};
        }
      }
    }
  }
};

Contigs join(Contigs &seqs, const Links &links, int k, bool alignment_depth, int min_length,
             const LocalBridges *local) {
  std::unique_ptr<DepthWalk> walk;
  if (alignment_depth) walk.reset(new DepthWalk(seqs));
  // In multiplicity mode a branch invalidates the link. Include unresolved
  // supported competitors here, before choosing a sequence for each link.
  std::vector<uint8_t> degree;
  if (!walk) {
    degree.resize(2 * seqs.size());
    links.supported([&](Port a, Port b, const Evidence &) {
      ++degree[a];
      ++degree[b];
    });
  }
  std::vector<Join> graph(2 * seqs.size());
  // Store the sequence once per filled gap, with no string allocated for
  // the many unmatched ends or the exact-overlap joins.
  std::vector<std::string> fills;
  size_t candidates = 0, rescued = 0;
  links.supported([&](Port a, Port b, const Evidence &edge) {
    ++candidates;
    // Circular graph components have no free ends. seq2sdbg uses their flag
    // to restore the wraparound sequence at the next k.
    if ((seqs[a / 2].flag | seqs[b / 2].flag) & contig_flag::kLoop) return;
    if (!walk && (degree[a] != 1 || degree[b] != 1)) return;
    Join j;
    std::string fill;
    if (!resolve(seqs, a, b, edge, j.gap, fill, alignment_depth, local, j.bridged)) return;
    if (j.bridged) ++rescued;
    if (j.gap > 0) {
      j.fill_index = fills.size();
      fills.emplace_back(std::move(fill));
    }
    j.peer = b;
    j.splint = edge.splints >= min_support;
    if (walk) {
      walk->add(a, j, uint64_t(edge.splints) + edge.spans);
    } else {
      graph[a] = graph[b] = j;
      graph[b].peer = a;
    }
  });
  if (walk) {
    walk->select(graph, min_length);
    walk.reset();
  }

  // Prevent a short internal contig being consumed by two overlaps.
  for (Port p = 0; p < graph.size(); p += 2) {
    auto &l = graph[p], &r = graph[p + 1];
    if (l.peer == missing || r.peer == missing) continue;
    if (size_t(std::max(0, -l.gap) + std::max(0, -r.gap)) < seqs[p / 2].bases.size()) continue;
    graph[l.peer].peer = graph[r.peer].peer = missing;
    l.peer = r.peer = missing;
  }

  Contigs next;
  next.reserve(seqs.size());
  size_t splints = 0, spans = 0, filled = 0, trimmed = 0;
  size_t bridged = 0, local_bases = 0;
  for (Port entry = 0; entry < graph.size(); ++entry) {
    if (graph[entry].peer != missing || seqs[entry / 2].bases.empty()) continue;
    next.emplace_back();
    auto &dest = next.back();
    dest.pieces = 0;
    dest.depth[0] = seqs[entry / 2].depth[entry & 1];
    dest.local[0] = seqs[entry / 2].local[entry & 1];
    int skip = 0;
    for (Port p = entry; ; ) {
      auto &src = seqs[p / 2];
      dest.pieces += src.pieces;
      dest.weighted_multi += src.weighted_multi;
      dest.source_bases += src.source_bases;
      dest.flag = dest.pieces == 1 ? src.flag : 0;
      dest.depth[1] = src.depth[1 - (p & 1)];
      dest.local[1] = src.local[1 - (p & 1)];
      if (p & 1) {
        auto reversed = rc(src.bases);
        src.bases.swap(reversed);
      }
      if (dest.bases.empty()) dest.bases.swap(src.bases);
      else dest.bases.append(src.bases, skip, std::string::npos);
      std::string().swap(src.bases);
      const auto &j = graph[p ^ 1];
      if (j.peer == missing) break;
      if (j.bridged) {
        ++bridged;
        local_bases += std::max(0, j.gap);
      }
      if (j.splint) ++splints;
      else ++spans;
      if (j.gap > 0) {
        const auto &fill = fills[j.fill_index];
        if ((p ^ 1) < j.peer) dest.bases += fill;
        else dest.bases += rc(fill);
        filled += fill.size();
      }
      skip = std::max(0, -j.gap);
      trimmed += skip;
      p = j.peer;
    }
  }
  // No free end means a cycle. Preserve each sequence once, unchanged.
  for (auto &s : seqs)
    if (!s.bases.empty()) next.emplace_back(std::move(s));
  if (local)
    std::cerr << "Local bridges k=" << k << ": " << rescued << " resolved spans, "
              << bridged << " accepted joins, " << local_bases << " gap bases filled\n";
  std::cerr << "Scaffolding k=" << k << ": " << candidates << " supported links, "
            << splints << " splint joins, " << spans << " span joins, " << filled
            << " gap bases filled, " << trimmed << " overlapping bases trimmed, "
            << next.size() << " sequences\n";
  return next;
}

void map_reads(const std::string &path, const SequenceLibCollection &libs,
               const EndIndex &index, Links &links, int threads, Contigs &seqs,
               bool alignment_depth) {
  BinaryReader reader(path + ".bin");
  SeqPackage batch;
  std::vector<Mapping> mapped;
  std::vector<uint64_t> aligned(alignment_depth ? seqs.size() : 0);
  for (size_t id = 0; id < libs.size(); ++id) {
    const auto &lib = libs.GetLib(id);
    const bool paired = lib.IsPaired();
    Inserts ins;
    for (size_t left = lib.seq_count(); left; ) {
      size_t count = reader.ReadBatch(&batch, std::min<size_t>(left, 65536), 8u << 20);
      if (!count || (paired && count % 2)) throw Error("Incomplete packed scaffold library");
      mapped.resize(count);
      // Read-only parallel search. Reduce in input order for reproducible
      // votes and a single graph independent of the worker count.
#pragma omp parallel for num_threads(threads) schedule(static)
      for (int i = 0; i < int(count); ++i) {
        auto view = batch.GetSeqView(i);
        auto s = unpack(view);
        mapped[i].forward = index.find(s);
        mapped[i].reverse = index.find(rc(s));
      }
      if (alignment_depth) {
        for (size_t i = 0; i < count; ++i) {
          auto &a = mapped[i].forward;
          auto &b = mapped[i].reverse;
          const int length = batch.GetSeqView(i).length();
          // The sum of interval lengths divided by contig length is the
          // mean pileup. A fully mapped read can hit both end windows.
          if (a.valid() && b.valid() && a.end / 2 == b.end / 2) {
            if (a.end != b.end && int64_t(a.distance) + b.distance ==
                int64_t(seqs[a.end / 2].bases.size()) + length)
              aligned[a.end / 2] += length;
          } else {
            if (a.valid()) aligned[a.end / 2] += std::min(length, a.distance);
            if (b.valid()) aligned[b.end / 2] += std::min(length, b.distance);
          }
          // Interior observations can never propose scaffold links.
          if (a.interior) a = Hit{};
          if (b.interior) b = Hit{};
        }
      }
      for (size_t i = 0; i < count; i += paired ? 2 : 1)
        links.add(batch, i, &mapped[i], paired, ins);
      left -= count;
    }
  }
  if (reader.ReadBatch(&batch, 1, 1)) throw Error("Extra records in packed scaffold library");
  if (alignment_depth) {
    size_t covered = 0;
    for (size_t i = 0; i < seqs.size(); ++i) {
      auto &s = seqs[i];
      s.depth[0] = s.depth[1] = double(aligned[i]) / s.bases.size();
      covered += aligned[i] != 0;
    }
    std::cerr << "Scaffold alignment depth measured on " << covered << "/" << seqs.size()
              << " contigs, " << std::accumulate(aligned.begin(), aligned.end(), uint64_t(0))
              << " aligned bases\n";
  }
}

}  // namespace

void extend_scaffold_contigs(const std::string &source, const std::string &local,
                             const std::string &output) {
  if (output == source || output == local) throw Error("Scaffold extension needs a separate output");
  // Only retain local records. The usually much larger backbone is streamed.
  phmap::flat_hash_map<Port, std::vector<std::string>> candidates;
  size_t records = 0;
  read_fasta(local, [&](const std::string &header, const std::string &s) {
    candidates[local_port(header)].push_back(s);
    ++records;
  });

  std::ofstream out(output + ".tmp");
  if (!out) throw Error("Cannot create " + output + ".tmp");
  size_t count = 0, changed = 0, ends = 0, conflicts = 0;
  uint64_t added = 0, bases = 0;
  uint32_t id = 0;
  read_fasta(source, [&](const std::string &header, const std::string &s) {
    LocalTails tails[2];
    if (local_parent(header, s)) {
      if (id >= UINT32_MAX / 2) throw Error("Too many local assembly references");
      for (unsigned side = 0; side < 2; ++side) {
        auto it = candidates.find(2 * id + side);
        if (it == candidates.end()) continue;
        auto &tail = tails[side];
        for (const auto &candidate : it->second) tail.check(s, side, candidate);
        candidates.erase(it);
        if (tail.conflict) {
          ++conflicts;
          tail.sequence.clear();
        }
        ends += !tail.sequence.empty();
      }
      ++id;
    }
    const size_t extra = tails[0].sequence.size() + tails[1].sequence.size();
    changed += extra != 0;
    added += extra;
    bases += s.size() + extra;
    ++count;
    std::string name = header;
    auto len = name.find(" len=");
    if (extra && len != std::string::npos) {
      auto start = len + 5;
      name.replace(start, name.find_first_not_of("0123456789", start) - start,
                   std::to_string(s.size() + extra));
    }
    out << name << '\n' << rc(tails[0].sequence) << s << tails[1].sequence << '\n';
  });
  out.close();
  if (!out) throw Error("Cannot write " + output);
  if (!candidates.empty()) throw Error("Local assembly origin outside the supplied parent FASTA");
  replace(output + ".tmp", output);
  atomic_text(output + ".info", std::to_string(count) + " " + std::to_string(bases) + "\n");
  std::cerr << "Scaffold local extension: " << records << " local records, " << changed
            << " of " << count << " contigs extended, " << ends << " ends, " << added
            << " bases added, " << conflicts << " conflicting ends skipped\n";
}

void scaffold(const std::string &library, const std::string &output,
              int min_length, int threads, const std::vector<int> &ks,
              const std::vector<std::string> &inputs, bool alignment_depth,
              const std::string &local_path, bool graph_input) {
  auto start = std::chrono::steady_clock::now();
  if (threads <= 0 || min_length < 0 || ks.empty()) throw Error("Invalid scaffold options");
  SequenceLibCollection libs(library);
  libs.ReadMetadata();
  Contigs seqs;
  LocalBridges local;
  std::vector<Port> parents;
  for (size_t i = 0; i < inputs.size(); ++i) {
    read_fasta(inputs[i], [&](const std::string &header, const std::string &s) {
      if (s.empty()) return;
      if (seqs.size() >= UINT32_MAX / 2) throw Error("Too many contigs for scaffold index");
      // Earlier saved graph outputs precede the matching parent FASTA.
      if (!local_path.empty() && i + 1 == inputs.size() && local_parent(header, s))
        parents.push_back(seqs.size());
      seqs.emplace_back();
      seqs.back().bases = s;
      auto pos = header.find(" multi=");
      if (pos != std::string::npos)
        seqs.back().depth[0] = seqs.back().depth[1] = std::strtod(header.c_str() + pos + 7, nullptr);
      if (graph_input) {
        const auto flag = header.find(" flag=");
        if (flag == std::string::npos || pos == std::string::npos)
          throw Error("Scaffolding for an SdBG requires flag and multi fields: " + header);
        auto &c = seqs.back();
        c.flag = std::stoul(header.substr(flag + 6));
        c.source_bases = s.size();
        c.weighted_multi = c.depth[0] * c.source_bases;
      }
    });
  }
  if (!local_path.empty()) {
    local.load(local_path, parents, seqs);
    std::vector<Port>().swap(parents);
  }
  for (int k : ks) {
    if (k < 15 || k > 255) throw Error("Invalid scaffold seed size");
    if (seqs.size() < 2) break;
    int stride = 80, range = -1;
    for (size_t i = 0; i < libs.size(); ++i) {
      const auto &lib = libs.GetLib(i);
      int extra = int(lib.GetMaxLength()) - k;
      if (extra < 0) continue;
      range = std::max(range, lib.IsPaired() ? window : std::min(window, extra));
      stride = std::min(stride, std::max(24, extra + 1));
    }
    if (range < 0) continue;
    Links links(2 * seqs.size());
    {
      EndIndex index(seqs, k, range, stride, alignment_depth);
      map_reads(library, libs, index, links, threads, seqs, alignment_depth);
    }
    seqs = join(seqs, links, k, alignment_depth, min_length, local_path.empty() ? nullptr : &local);
  }

  std::ofstream out(output + ".tmp");
  std::vector<size_t> lengths;
  uint64_t total = 0;
  for (const auto &s : seqs) {
    // Keep the usual walk seed cutoff, but leave the graph input unfiltered.
    if (!graph_input && s.bases.size() < size_t(min_length)) continue;
    lengths.push_back(s.bases.size());
    total += s.bases.size();
    out << ">scaffold_" << lengths.size();
    if (graph_input)
      out << " flag=" << s.flag << " multi=" << std::fixed << std::setprecision(4)
          << s.weighted_multi / s.source_bases;
    out << " len=" << s.bases.size()
        << " contigs=" << s.pieces << '\n' << s.bases << '\n';
  }
  out.close();
  if (!out) throw Error("Cannot write " + output);
  replace(output + ".tmp", output);
  if (graph_input)
    atomic_text(output + ".info", std::to_string(lengths.size()) + " " + std::to_string(total) + "\n");
  std::sort(lengths.rbegin(), lengths.rend());
  uint64_t n50 = 0, cumulative = 0;
  for (auto len : lengths) {
    cumulative += len;
    if (cumulative >= (total + 1) / 2) { n50 = len; break; }
  }
  struct rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  std::cerr << lengths.size() << " scaffolds, total " << total << " bp, N50 " << n50
            << " bp, elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
            << " seconds, peak RSS " << usage.ru_maxrss << " KiB\n";
}
}  // namespace native
