#ifndef MEGAHIT_LOCALASM_MAPPING_RESULT_H
#define MEGAHIT_LOCALASM_MAPPING_RESULT_H

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <deque>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>
#include "hash_mapper.h"
#include "parallel_hashmap/phmap.h"

class MappingResultCollector {
 public:
  struct Candidate {
    uint64_t rank;
    uint64_t read_offset;
    uint32_t overlap() const { return (rank >> 50) + 1; }
    bool reverse() const { return (rank >> 44) & 1; }
  };
  using EndCandidates = std::vector<Candidate>;
  enum : size_t { kContigsPerPartition = 512, kBufferedGroups = 1u << 21 };

  MappingResultCollector(size_t n_ref, const std::string &output,
                         size_t buffered_groups = kBufferedGroups, bool keep_all = false)
      : counts_(n_ref * 2),
        partitions_((n_ref + kContigsPerPartition - 1) / kContigsPerPartition),
        spill_prefix_(output + ".reads.XXXXXX"),
        groups_per_partition_(std::max<size_t>(1, buffered_groups /
                               std::max<size_t>(1, partitions_.size()))),
        keep_all_(keep_all) {}

  ~MappingResultCollector() {
    if (spill_dir_.empty()) return;
    for (size_t i = 0; i < partitions_.size(); ++i) {
      if (partitions_[i].spilled) std::remove(SpillPath(i).c_str());
    }
    rmdir(spill_dir_.c_str());
  }

  unsigned AddSingle(const MappingRecord &rec, int32_t contig_len,
                     int32_t read_len, int32_t local_range, uint64_t offset,
                     uint8_t outward_ends = 3) {
    if (rec.contig_to < local_range && rec.query_from != 0 &&
        rec.query_to == read_len - 1) {
      if (!(outward_ends & 1)) return 0;
      Add(rec.contig_id, 0, EncodeMappingRead(
          rec.contig_to, 0, rec.mismatch, rec.strand, rec.query_id), offset);
      return 1;
    }
    if (rec.contig_from + local_range >= contig_len &&
        rec.query_to < read_len - 1 && rec.query_from == 0) {
      if (!(outward_ends & 2)) return 0;
      Add(rec.contig_id, 1, EncodeMappingRead(
          contig_len - 1 - rec.contig_from, 0, rec.mismatch, rec.strand,
          rec.query_id), offset);
      return 1;
    }
    return 0;
  }

  unsigned AddMate(const MappingRecord &rec1, const MappingRecord &rec2,
                   int32_t contig_len, uint64_t mate_id, int32_t local_range,
                   uint64_t mate_offset, uint8_t outward_ends = 3) {
    if (rec2.valid && rec2.contig_id == rec1.contig_id) return 0;

    if (rec1.contig_to < local_range && rec1.strand == 1) {
      if (!(outward_ends & 1)) return 0;
      Add(rec1.contig_id, 0, EncodeMappingRead(
          rec1.contig_to, 1, rec1.mismatch, rec1.strand, mate_id), mate_offset);
      return 1;
    }
    if (rec1.contig_from + local_range >= contig_len && rec1.strand == 0) {
      if (!(outward_ends & 2)) return 0;
      Add(rec1.contig_id, 1, EncodeMappingRead(
          contig_len - 1 - rec1.contig_from, 1, rec1.mismatch, rec1.strand,
          mate_id), mate_offset);
      return 1;
    }
    return 0;
  }

  unsigned AddOutward(const MappingRecord &rec, int32_t length, int32_t read_length,
                      uint64_t offset, uint8_t outward_ends) {
    const int32_t left_clip = rec.strand ? read_length - 1 - rec.query_to : rec.query_from;
    const int32_t right_clip = rec.strand ? rec.query_from : read_length - 1 - rec.query_to;
    const auto span = rec.contig_to - rec.contig_from + 1;
    if (span > 16384) return 0;
    if ((outward_ends & 1) && rec.contig_from == 0 && left_clip && !right_clip) {
      Add(rec.contig_id, 0, EncodeMappingRead(span - 1, 0, rec.mismatch, rec.strand, rec.query_id), offset);
      return 1;
    }
    if ((outward_ends & 2) && rec.contig_to + 1 == length && right_clip && !left_clip) {
      Add(rec.contig_id, 1, EncodeMappingRead(span - 1, 0, rec.mismatch, rec.strand, rec.query_id), offset);
      return 1;
    }
    return 0;
  }

  // Write bounded partial selections between batches, outside the mapping threads.
  void SpillFullPartitions() {
    for (size_t i = 0; i < partitions_.size(); ++i) {
      auto &partition = partitions_[i];
      const auto buffered = keep_all_ ? partition.placements.size() : partition.groups.size();
      if (buffered <= groups_per_partition_) continue;
      if (spill_dir_.empty()) {
        std::vector<char> path(spill_prefix_.begin(), spill_prefix_.end());
        path.push_back(0);
        const char *directory = mkdtemp(path.data());
        if (!directory) throw std::runtime_error("Cannot create " + spill_prefix_);
        spill_dir_ = directory;
      }
      const auto path = SpillPath(i);
      partition.spilled = true;
      std::ofstream out(path, std::ios::binary | std::ios::app);
      if (keep_all_) {
        out.write(reinterpret_cast<const char *>(partition.placements.data()),
                  partition.placements.size() * sizeof(Placement));
      } else {
        for (const auto &group : partition.groups) {
          out.write(reinterpret_cast<const char *>(&group.first), sizeof(group.first));
          out.write(reinterpret_cast<const char *>(&group.second), sizeof(group.second));
        }
      }
      out.close();
      if (!out) throw std::runtime_error("Cannot write " + path);
      decltype(partition.groups){}.swap(partition.groups);
      decltype(partition.placements){}.swap(partition.placements);
      ++spills_;
    }
  }

  size_t partition_count() const { return partitions_.size(); }
  size_t spills() const { return spills_; }

  std::vector<EndCandidates> TakePartition(size_t i, size_t min_reads) {
    auto &partition = partitions_[i];
    const size_t first_end = i * kContigsPerPartition * 2;
    std::vector<EndCandidates> ends(
        std::min<size_t>(kContigsPerPartition * 2, counts_.size() - first_end));
    if (keep_all_) {
      for (size_t j = 0; j < ends.size(); ++j) {
        const auto count = counts_[first_end + j];
        if (count > min_reads) ends[j].reserve(count);
      }
      auto append = [&](const Placement &placement) {
        if (placement.end >= ends.size()) throw std::runtime_error("Invalid spilled read placement");
        if (counts_[first_end + placement.end] > min_reads)
          ends[placement.end].push_back(placement.candidate);
      };
      if (partition.spilled) {
        const auto path = SpillPath(i);
        std::ifstream in(path, std::ios::binary);
        Placement placement;
        while (in.read(reinterpret_cast<char *>(&placement), sizeof(placement))) append(placement);
        FinishSpill(i, in);
      }
      for (const auto &placement : partition.placements) append(placement);
      decltype(partition.placements){}.swap(partition.placements);
      return ends;
    }
    if (partition.spilled) {
      const auto path = SpillPath(i);
      std::ifstream in(path, std::ios::binary);
      uint64_t key;
      BestCandidates candidates;
      while (in.read(reinterpret_cast<char *>(&key), sizeof(key))) {
        if (!in.read(reinterpret_cast<char *>(&candidates), sizeof(candidates))) {
          throw std::runtime_error("Truncated local assembly candidates: " + path);
        }
        auto &group = partition.groups[key];
        for (auto candidate : candidates.reads) group.Insert(candidate);
      }
      FinishSpill(i, in);
    }
    for (const auto &group : partition.groups) {
      const auto end = group.first >> kGroupingBits;
      if (counts_[first_end + end] <= min_reads) continue;
      for (auto candidate : group.second.reads) {
        if (candidate.rank != kEmptyRank) ends[end].push_back(candidate);
      }
    }
    decltype(partition.groups){}.swap(partition.groups);
    return ends;
  }

 private:
  enum : uint64_t { kEmptyRank = UINT64_MAX, kGroupingBits = 16 };

  struct BestCandidates {
    std::array<Candidate, 3> reads{{
        {kEmptyRank, 0}, {kEmptyRank, 0}, {kEmptyRank, 0}}};

    void Insert(Candidate candidate) {
      for (auto &read : reads) {
        if (candidate.rank < read.rank) std::swap(read, candidate);
      }
    }
  };

  struct Placement {
    uint64_t end;
    Candidate candidate;
  };

  struct Partition {
    std::mutex mutex;
    phmap::flat_hash_map<uint64_t, BestCandidates> groups;
    std::vector<Placement> placements;
    bool spilled{false};
  };

  void Add(size_t contig_id, uint8_t strand, uint64_t rank, uint64_t offset) {
    auto &partition = partitions_[contig_id / kContigsPerPartition];
    const uint64_t end = (contig_id % kContigsPerPartition) * 2 + strand;
    // Keep the original grouping key, which includes the mate bit.
    const uint64_t key = (end << kGroupingBits) | (rank >> (44u + 1u + 4u));
    std::lock_guard<std::mutex> guard(partition.mutex);
    ++counts_[contig_id * 2 + strand];
    if (keep_all_) partition.placements.push_back({end, {rank, offset}});
    else partition.groups[key].Insert({rank, offset});
  }

  std::string SpillPath(size_t partition) const {
    return spill_dir_ + "/" + std::to_string(partition);
  }

  void FinishSpill(size_t partition, std::ifstream &in) {
    const auto path = SpillPath(partition);
    if (!in.eof() || in.bad() || in.gcount() != 0) throw std::runtime_error("Cannot read " + path);
    in.close();
    if (std::remove(path.c_str()) != 0) throw std::runtime_error("Cannot remove " + path);
    partitions_[partition].spilled = false;
  }

  static uint64_t EncodeMappingRead(uint32_t contig_offset, uint8_t is_mate,
                                    uint32_t mismatch, uint8_t strand,
                                    uint64_t read_id) {
    assert(contig_offset <= (1u << 14u));
    assert(strand <= 1);
    uint64_t ret = contig_offset;
    ret = (ret << 1u) | is_mate;
    ret = (ret << 4u) | std::min(mismatch, 15u);
    ret = (ret << 1u) | strand;
    return (ret << 44u) | read_id;
  }

  std::vector<size_t> counts_;
  std::deque<Partition> partitions_;
  std::string spill_prefix_, spill_dir_;
  size_t groups_per_partition_;
  bool keep_all_;
  size_t spills_{0};
};

#endif  // MEGAHIT_LOCALASM_MAPPING_RESULT_H
