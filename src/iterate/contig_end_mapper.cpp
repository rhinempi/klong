#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "sequence/io/fastx_reader.h"

namespace {

constexpr int kSeedLength = 19;
constexpr int kMinimizerLength = 15;
constexpr int kOneMismatchLength = 40;
constexpr int kTwoMismatchLength = 79;
constexpr int kThreeMismatchLength = 118;
constexpr std::array<int, 4> kEndSeedOffsets{{0, kSeedLength, kTwoMismatchLength - kSeedLength,
                                               kThreeMismatchLength - kSeedLength}};
constexpr size_t kBuckets = 1 << 14;
constexpr uint64_t kSeedMask = (1ULL << (2 * kSeedLength)) - 1;

int MaxMismatches(int length) {
  return (length >= kOneMismatchLength) + (length >= kTwoMismatchLength) + (length >= kThreeMismatchLength);
}

uint64_t Mix(uint64_t value) {
  value ^= value >> 30;
  value *= 0xbf58476d1ce4e5b9ULL;
  value ^= value >> 27;
  value *= 0x94d049bb133111ebULL;
  return value ^ (value >> 31);
}

size_t Bucket(uint64_t seed) {
  constexpr auto mask = (1ULL << (2 * kMinimizerLength)) - 1;
  auto minimizer = seed & mask;
  for (int i = kMinimizerLength; i < kSeedLength; ++i) {
    seed >>= 2;
    minimizer = std::min(minimizer, seed & mask);
  }
  return Mix(minimizer) & (kBuckets - 1);
}

uint8_t BaseCode(char ch) {
  static const auto codes = [] {
    std::array<uint8_t, 256> table;
    table.fill(4);
    for (uint8_t i = 0; i < 4; ++i) {
      table["ACGT"[i]] = i;
      table["acgt"[i]] = i;
    }
    return table;
  }();
  return codes[static_cast<unsigned char>(ch)];
}

bool EndsWith(const char *text, size_t length, const std::string &suffix) {
  return length >= suffix.size() &&
         suffix.compare(0, suffix.size(), text + length - suffix.size(), suffix.size()) == 0;
}

kseq_t *Next(FastxReader &reader, const std::string &path) {
  const int status = kseq_read(reader.kseq_reader_);
  if (status >= 0) return reader.kseq_reader_;
  int error = Z_OK;
  gzerror(reader.fp_, &error);
  if (status != -1 || (error != Z_OK && error != Z_STREAM_END))
    throw std::runtime_error("Failed to read FASTA/FASTQ: " + path);
  return nullptr;
}

struct Reference {
  size_t sequence_offset, name_offset;
  int length;
  bool left, right;
};

// Store the 38-bit seed, strand, side and two-bit seed number in three words.
struct SeedHit {
  uint32_t low, high_and_flags, reference;

  SeedHit(uint64_t key, uint32_t id, unsigned flags)
      : low(key), high_and_flags((key >> 32) << 4 | flags), reference(id) {}
  uint64_t key() const { return (uint64_t(high_and_flags >> 4) << 32) | low; }
  unsigned flags() const { return high_and_flags & 15; }
};

struct Match {
  uint32_t reference{};
  int ref_begin{}, query_begin{}, length{}, mismatches{};
  bool reverse{}, ambiguous{};
};

class EndIndex {
 public:
  EndIndex(const std::string &path, int min_overlap, int threads) : min_overlap_(min_overlap) {
    FastxReader reader(path);
    while (auto record = Next(reader, path)) {
      if (record->seq.l < static_cast<size_t>(min_overlap)) continue;
      if (record->seq.l > static_cast<size_t>(std::numeric_limits<int>::max()) ||
          references_.size() == std::numeric_limits<uint32_t>::max())
        throw std::runtime_error("Reference exceeds endmap coordinate range");
      const auto name = record->name.s;
      const auto length = record->name.l;
      if (!length || name[0] == '*' || name[0] == '=') throw std::runtime_error("Invalid SAM reference name");
      references_.push_back({bases_.size(), names_.size(), static_cast<int>(record->seq.l),
                             !EndsWith(name, length, "|end") && !EndsWith(name, length, "|cut_end"),
                             !EndsWith(name, length, "|start") && !EndsWith(name, length, "|cut_start")});
      names_.append(name, length);
      names_.push_back('\0');
      max_reference_length_ = std::max(max_reference_length_, references_.back().length);
      for (size_t pos = 0; pos < record->seq.l; pos += 2) {
        const auto first = BaseCode(record->seq.s[pos]);
        const auto second = pos + 1 < record->seq.l ? BaseCode(record->seq.s[pos + 1]) : 4;
        bases_.push_back((first << 4) | second);
      }
    }
    Build(threads);
  }

  size_t references() const { return references_.size(); }
  size_t seeds() const { return hits_.size(); }
  const char *name(size_t id) const { return names_.data() + references_[id].name_offset; }
  int length(size_t id) const { return references_[id].length; }

  Match Map(const std::string &sequence) const {
    Match best;
    const int query_length = sequence.size();
    const int maximum = std::min(query_length - 1, max_reference_length_);
    if (maximum < min_overlap_ || hits_.empty()) return best;
    uint64_t forward = 0, reverse = 0;
    int valid_bases = 0;
    for (int i = 0; i < query_length; ++i) {
      const auto code = BaseCode(sequence[i]);
      if (code > 3) { valid_bases = 0; continue; }
      forward = ((forward << 2) | code) & kSeedMask;
      reverse = (reverse >> 2) | (uint64_t(3 - code) << (2 * (kSeedLength - 1)));
      if (++valid_bases < kSeedLength) continue;
      const auto key = std::min(forward, reverse);
      const auto hash = Mix(key);
      const auto mask = FilterMask(hash);
      if ((filter_[hash & (filter_.size() - 1)] & mask) != mask) continue;
      const auto bucket = Bucket(key);
      const auto end = hits_.begin() + buckets_[bucket + 1];
      const auto begin = std::lower_bound(hits_.begin() + buckets_[bucket], end, key,
                                         [](const SeedHit &hit, uint64_t value) { return hit.key() < value; });
      for (auto hit = begin; hit != end && hit->key() == key; ++hit) {
        Test(*hit, sequence, i - kSeedLength + 1, forward > reverse, best);
        if (best.ambiguous && best.length == maximum && !best.mismatches) return best;
      }
    }
    return best;
  }

 private:
  uint8_t Base(const Reference &ref, int pos) const {
    return (bases_[ref.sequence_offset + pos / 2] >> (pos % 2 == 0 ? 4 : 0)) & 15;
  }

  template <class Function>
  void ForSeeds(size_t first, size_t last, const Function &emit) const {
    for (size_t id = first; id < last; ++id) {
      const auto &ref = references_[id];
      const auto blocks = static_cast<unsigned>(MaxMismatches(ref.length) + 1);
      for (unsigned side = 0; side < 2; ++side) {
        if (!(side == 0 ? ref.left : ref.right)) continue;
        // Each tier covers one more disjoint seed than the allowed mismatches.
        for (unsigned block = 0; block < blocks; ++block) {
          const int offset = kEndSeedOffsets[block];
          const int start = side == 0 ? offset : ref.length - offset - kSeedLength;
          uint64_t forward = 0, reverse = 0;
          int i = 0;
          for (; i < kSeedLength; ++i) {
            const auto code = Base(ref, start + i);
            if (code > 3) break;
            forward = (forward << 2) | code;
            reverse |= uint64_t(3 - code) << (2 * i);
          }
          if (i == kSeedLength) emit(std::min(forward, reverse), id, (side << 3) | (block << 1) | (forward > reverse));
        }
      }
    }
  }

  static uint64_t FilterMask(uint64_t hash) {
    return (1ULL << (hash >> 58)) | (1ULL << ((hash >> 52) & 63)) | (1ULL << ((hash >> 46) & 63));
  }

  void Build(int threads) {
    const int partitions = std::min<size_t>(threads, std::max<size_t>(1, references_.size()));
    std::vector<size_t> positions(partitions * kBuckets);
#pragma omp parallel for num_threads(partitions) schedule(static)
    for (int i = 0; i < partitions; ++i) {
      auto counts = positions.data() + i * kBuckets;
      ForSeeds(references_.size() * i / partitions, references_.size() * (i + 1) / partitions,
               [&](uint64_t key, uint32_t, unsigned) { ++counts[Bucket(key)]; });
    }
    for (size_t b = 0; b < kBuckets; ++b) {
      size_t next = buckets_[b];
      for (int i = 0; i < partitions; ++i) {
        auto &position = positions[i * kBuckets + b];
        const auto count = position;
        position = next;
        next += count;
      }
      buckets_[b + 1] = next;
    }
    hits_.resize(buckets_.back(), SeedHit(0, 0, 0));
#pragma omp parallel for num_threads(partitions) schedule(static)
    for (int i = 0; i < partitions; ++i) {
      auto offsets = positions.data() + i * kBuckets;
      ForSeeds(references_.size() * i / partitions, references_.size() * (i + 1) / partitions,
               [&](uint64_t key, uint32_t ref, unsigned flags) {
                 hits_[offsets[Bucket(key)]++] = SeedHit(key, ref, flags);
               });
    }
    size_t words = 1;
    while (words < hits_.size() / 4) words *= 2;
    filter_.resize(words);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
    for (size_t b = 0; b < kBuckets; ++b) {
      auto first = hits_.begin() + buckets_[b], last = hits_.begin() + buckets_[b + 1];
      std::sort(first, last, [](const SeedHit &x, const SeedHit &y) { return x.key() < y.key(); });
      uint64_t previous = kSeedMask + 1;
      for (auto hit = first; hit != last; ++hit) {
        if (hit->key() == previous) continue;
        previous = hit->key();
        const auto hash = Mix(previous);
        const auto bits = FilterMask(hash);
#pragma omp atomic update
        filter_[hash & (words - 1)] |= bits;
      }
    }
  }

  void Test(const SeedHit &hit, const std::string &query, int seed_start, bool seed_reverse, Match &best) const {
    const auto &ref = references_[hit.reference];
    const bool right = hit.flags() & 8;
    const int offset = kEndSeedOffsets[(hit.flags() >> 1) & 3];
    const bool reverse = seed_reverse != bool(hit.flags() & 1);
    const int query_size = query.size();
    const int oriented_seed = reverse ? query_size - seed_start - kSeedLength : seed_start;
    const int ref_seed = right ? ref.length - offset - kSeedLength : offset;
    const int start = ref_seed - oriented_seed;
    if (right ? start <= ref.length - query_size : start >= 0) return;
    const int r = std::max(0, start), q = std::max(0, -start);
    const int span = std::min(ref.length - r, query_size - q);
    if (span < min_overlap_ || span < best.length) return;
    if (span == best.length && hit.reference == best.reference && r == best.ref_begin &&
        q == best.query_begin && reverse == best.reverse) return;
    int budget = MaxMismatches(span);
    if (span == best.length) budget = std::min(budget, best.mismatches);
    int mismatches = 0;
    for (int i = 0; i < span; ++i) {
      const auto target = Base(ref, r + i);
      const auto base = BaseCode(query[reverse ? query_size - 1 - q - i : q + i]);
      if (target > 3 || base > 3) return;
      mismatches += target != (reverse ? 3 - base : base);
      if (mismatches > budget) return;
    }
    if (span == best.length && mismatches == best.mismatches) {
      best.ambiguous = true;
    } else {
      best.reference = hit.reference;
      best.ref_begin = r;
      best.query_begin = q;
      best.length = span;
      best.mismatches = mismatches;
      best.reverse = reverse;
      best.ambiguous = false;
    }
  }

  int min_overlap_, max_reference_length_{0};
  std::vector<uint8_t> bases_;
  std::string names_;
  std::vector<Reference> references_;
  std::array<size_t, kBuckets + 1> buckets_{};
  std::vector<SeedHit> hits_;
  std::vector<uint64_t> filter_;
};

struct Read {
  std::string name, sequence, quality, sam;
  Match match;
};

void FormatSam(Read &read, const EndIndex &index) {
  const auto &match = read.match;
  if (!match.length || match.ambiguous) return;
  auto &sam = read.sam;
  sam = read.name + (match.reverse ? "\t16\t" : "\t0\t") + index.name(match.reference) +
        '\t' + std::to_string(match.ref_begin + 1) + "\t255\t";
  if (match.query_begin) sam += std::to_string(match.query_begin) + 'S';
  sam += std::to_string(match.length) + 'M';
  const auto right = read.sequence.size() - match.query_begin - match.length;
  if (right) sam += std::to_string(right) + 'S';
  sam += "\t*\t0\t0\t";
  if (match.reverse) {
    for (auto it = read.sequence.rbegin(); it != read.sequence.rend(); ++it) sam.push_back("TGCAN"[BaseCode(*it)]);
  } else {
    sam += read.sequence;
  }
  sam.push_back('\t');
  if (read.quality.empty()) sam.push_back('*');
  else if (match.reverse) sam.append(read.quality.rbegin(), read.quality.rend());
  else sam += read.quality;
  sam += "\tNM:i:" + std::to_string(match.mismatches) + '\n';
}

int PositiveInteger(const std::string &value) {
  size_t end;
  const auto result = std::stoi(value, &end);
  if (end != value.size() || result <= 0) throw std::runtime_error("Invalid positive integer: " + value);
  return result;
}

}  // namespace

int main_contig_end_mapper(int argc, char **argv) {
  try {
    const auto start = std::chrono::steady_clock::now();
    const auto usage = "Usage: endmap [-t threads] [--min-overlap N] [--targets FILE] [-o SAM] ends.fa reads.fq ...\n"
                       "Map unique outward ungapped overlaps of at least 20 bases by default. Allow up to one, two,\n"
                       "or three substitutions at 40, 79, and 118 aligned bases respectively.\n"
                       "--targets writes the mapped SAM dictionary as a two-column TSV.\n";
    std::string out_path = "-", targets;
    int threads = 1, min_overlap = 20, first = 1;
    for (; first < argc && argv[first][0] == '-' && argv[first][1]; ++first) {
      const std::string option = argv[first];
      if (option == "--") { ++first; break; }
      if (option == "--help" || option == "-h") { std::cout << usage; return 0; }
      if (first + 1 >= argc) throw std::runtime_error("Missing argument for " + option);
      const std::string value = argv[++first];
      if (option == "-t") threads = PositiveInteger(value);
      else if (option == "--min-overlap") min_overlap = PositiveInteger(value);
      else if (option == "-o") out_path = value;
      else if (option == "--targets") targets = value;
      else throw std::runtime_error("Unknown option: " + option);
    }
    if (argc - first < 2) throw std::runtime_error(usage);
    if (min_overlap < kSeedLength) throw std::runtime_error("--min-overlap must be at least 19");
    threads = std::min(threads, std::max(1, omp_get_num_procs()));
    const EndIndex index(argv[first], min_overlap, threads);
    const auto indexed = std::chrono::steady_clock::now();
    std::cerr << "End mapper index: " << index.references() << " targets, " << index.seeds()
              << " terminal seeds in " << std::chrono::duration<double>(indexed - start).count() << " seconds\n";
    std::ofstream sam_file;
    if (out_path != "-") {
      sam_file.open(out_path);
      if (!sam_file) throw std::runtime_error("Cannot write SAM: " + out_path);
    }
    auto &sam = out_path == "-" ? std::cout : sam_file;
    sam << "@HD\tVN:1.6\tSO:unsorted\n";
    if (targets.empty()) {
      for (size_t id = 0; id < index.references(); ++id)
        sam << "@SQ\tSN:" << index.name(id) << "\tLN:" << index.length(id) << '\n';
    }
    std::vector<uint8_t> mapped_targets(targets.empty() ? 0 : index.references());
    std::vector<Read> batch;
    constexpr size_t records_per_batch = 32768, bytes_per_batch = 8 << 20;
    batch.reserve(records_per_batch);
    size_t total = 0, mapped = 0, ambiguous = 0;
    for (int i = first + 1; i < argc; ++i) {
      FastxReader reader(argv[i]);
      bool eof = false;
      while (!eof) {
        batch.clear();
        size_t bytes = 0;
        while (batch.size() < records_per_batch && bytes < bytes_per_batch) {
          const auto record = Next(reader, argv[i]);
          if (!record) { eof = true; break; }
          if (record->seq.l > static_cast<size_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Read exceeds endmap coordinate range");
          if (!record->name.l || record->name.s[0] == '@' || record->name.l > 254)
            throw std::runtime_error("Invalid SAM query name");
          bytes += record->name.l + record->seq.l + record->qual.l;
          batch.emplace_back();
          auto &read = batch.back();
          read.name.assign(record->name.s, record->name.l);
          read.sequence.assign(record->seq.s, record->seq.l);
          if (record->qual.l) read.quality.assign(record->qual.s, record->qual.l);
        }
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64) if(batch.size() >= 128 && threads > 1)
        for (size_t j = 0; j < batch.size(); ++j) {
          batch[j].match = index.Map(batch[j].sequence);
          FormatSam(batch[j], index);
        }
        total += batch.size();
        for (const auto &read : batch) {
          if (read.match.ambiguous) ++ambiguous;
          if (read.sam.empty()) continue;
          sam << read.sam;
          ++mapped;
          if (!mapped_targets.empty()) mapped_targets[read.match.reference] = 1;
        }
        if (!sam) throw std::runtime_error("Error writing alignments");
      }
    }
    sam.flush();
    if (!sam) throw std::runtime_error("Error writing alignments");
    if (!targets.empty()) {
      std::ofstream dictionary(targets);
      for (size_t id = 0; id < mapped_targets.size(); ++id)
        if (mapped_targets[id]) dictionary << index.name(id) << '\t' << index.length(id) << '\n';
      dictionary.close();
      if (!dictionary) throw std::runtime_error("Cannot write target dictionary: " + targets);
    }
    std::cerr << "End mapper: " << total << " reads, " << mapped << " unique outward alignments, "
              << ambiguous << " ambiguous reads in "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " seconds\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "endmap: " << error.what() << '\n';
    return 1;
  }
}
