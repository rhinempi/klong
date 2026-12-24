#include "local_assemble.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <exception>
#include <fcntl.h>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unistd.h>
#include <string>
#include <utility>
#include <vector>

#include <omp.h>
#include "idba/contig_graph.h"
#include "idba/hash_graph.h"
#include "idba/sequence.h"
#include "kmlib/kmbit.h"

#include "end_walk.h"
#include "hash_mapper.h"
#include "mapping_result_collector.h"
#include "sequence/io/contig/contig_writer.h"
#include "sequence/io/sequence_lib.h"
#include "utils/histgram.h"
#include "utils/utils.h"

namespace {

static const int kMaxLocalRange = 650;
using TInsertSize = std::pair<double, double>;

void LaunchIDBA(const std::deque<Sequence> &reads, const Sequence &contig_end,
                std::deque<Sequence> &out_contigs,
                std::deque<ContigInfo> &out_contig_infos, uint32_t mink,
                uint32_t maxk, uint32_t step, ContigGraph &contig_graph) {
  int local_range = contig_end.size();
  HashGraph hash_graph;
  out_contigs.clear();
  out_contig_infos.clear();

  uint32_t max_read_len = 0;

  for (auto &read : reads) {
    max_read_len = std::max(max_read_len, read.size());
  }

  for (uint32_t kmer_size = mink; kmer_size <= std::min(maxk, max_read_len);
       kmer_size += step) {
    hash_graph.clear();
    hash_graph.set_kmer_size(kmer_size);

    for (auto &read : reads) {
      if (read.size() < kmer_size) continue;

      const Sequence seq(read);
      hash_graph.InsertKmers(seq);
    }

    auto histgram = hash_graph.coverage_histgram();
    double mean =
        histgram.percentile(1 - 1.0 * local_range / hash_graph.num_vertices());
    double threshold = mean;

    hash_graph.InsertKmers(contig_end);

    for (const auto &out_contig : out_contigs)
      hash_graph.InsertUncountKmers(out_contig);

    hash_graph.Assemble(out_contigs, out_contig_infos);

    contig_graph.clear();
    contig_graph.set_kmer_size(kmer_size);
    contig_graph.Initialize(out_contigs, out_contig_infos);
    contig_graph.RemoveDeadEnd(kmer_size * 2);

    contig_graph.RemoveBubble();
    contig_graph.IterateCoverage(kmer_size * 2, 1, threshold);

    contig_graph.Assemble(out_contigs, out_contig_infos);

    if (out_contigs.size() == 1) {
      break;
    }
  }
}

TInsertSize EstimateInsertSize(const HashMapper &mapper, const SequenceLib &lib,
                               BinaryReader &reader, SeqPackage &batch) {
  if (!lib.IsPaired()) return {};

  Histgram<int> insert_hist;
  const size_t sample_size = 1u << 18;
  const auto lib_offset = reader.position();
  size_t processed_reads = 0;
  while (insert_hist.size() < sample_size && processed_reads < lib.seq_count()) {
    const auto count = std::min(sample_size, lib.seq_count() - processed_reads);
    if (reader.ReadBatch(&batch, count, std::numeric_limits<size_t>::max()) != count) {
      throw std::runtime_error("Incomplete paired read library");
    }
    processed_reads += count;

#pragma omp parallel for
    for (size_t i = 0; i < count; i += 2) {
      auto seq1 = batch.GetSeqView(i);
      auto seq2 = batch.GetSeqView(i + 1);
      auto rec1 = mapper.TryMap(seq1);
      auto rec2 = mapper.TryMap(seq2);
      if (rec1.valid && rec2.valid && rec1.contig_id == rec2.contig_id &&
          rec1.strand != rec2.strand) {
        int insert_size;
        if (rec1.strand == 0) {
          insert_size = rec2.contig_to + seq2.length() - rec2.query_to -
                        (rec1.contig_from - rec1.query_from);
        } else {
          insert_size = rec1.contig_to + seq1.length() - rec1.query_to -
                        (rec2.contig_from - rec2.query_from);
        }

        if (insert_size >= (int)seq1.length() && insert_size >= (int)seq2.length()) {
          insert_hist.insert(insert_size);
        }
      }
    }
  }

  reader.Seek(lib_offset);
  insert_hist.Trim(0.01);
  if (insert_hist.size() == 0) return {};
  return {insert_hist.mean(), insert_hist.sd()};
}

int32_t LocalRange(const SequenceLib &lib, const TInsertSize &insert_size) {
  int32_t local_range = lib.GetMaxLength() - 1;

  if (lib.IsPaired() && insert_size.first >= lib.GetMaxLength()) {
    local_range = std::min(2 * insert_size.first,
                           insert_size.first + 3 * insert_size.second);
  }

  if (local_range > kMaxLocalRange) {
    local_range = kMaxLocalRange;
  }

  return local_range;
}

void MapReadBatch(const HashMapper &mapper, const SeqPackage &batch,
                  const std::vector<uint64_t> &offsets, size_t first_read,
                  bool paired, int32_t local_range, MappingResultCollector &collector,
                  size_t &num_mapped, size_t &num_added, bool recruit_outward) {
  size_t mapped = 0, added = 0;
  const size_t stride = paired ? 2 : 1;
#pragma omp parallel for reduction(+ : mapped, added)
  for (size_t i = 0; i < batch.seq_count(); i += stride) {
    auto seq1 = batch.GetSeqView(i);
    auto rec1 = mapper.TryMap(seq1);
    rec1.query_id = first_read + i;

    MappingRecord rec2{};
    unsigned len2 = 0;
    if (paired) {
      auto seq2 = batch.GetSeqView(i + 1);
      rec2 = mapper.TryMap(seq2);
      rec2.query_id = first_read + i + 1;
      len2 = seq2.length();
    }

    if (rec1.valid) {
      ++mapped;
      auto contig_len = mapper.refseq().GetSeqView(rec1.contig_id).length();
      const auto outward_ends = mapper.outward_ends(rec1.contig_id);
      if (recruit_outward) {
        added += collector.AddOutward(rec1, contig_len, seq1.length(), offsets[i], outward_ends);
      } else {
        added += collector.AddSingle(rec1, contig_len, seq1.length(),
                                     local_range, offsets[i], outward_ends);
      }
      if (paired && !recruit_outward) {
        added += collector.AddMate(rec1, rec2, contig_len, rec2.query_id,
                                   local_range, offsets[i + 1], outward_ends);
      }
    }
    if (rec2.valid) {
      ++mapped;
      auto contig_len = mapper.refseq().GetSeqView(rec2.contig_id).length();
      const auto outward_ends = mapper.outward_ends(rec2.contig_id);
      if (recruit_outward) {
        added += collector.AddOutward(rec2, contig_len, len2, offsets[i + 1], outward_ends);
      } else {
        added += collector.AddSingle(rec2, contig_len, len2, local_range, offsets[i + 1], outward_ends);
        added += collector.AddMate(rec2, rec1, contig_len, rec1.query_id,
                                   local_range, offsets[i], outward_ends);
      }
    }
  }
  num_mapped += mapped;
  num_added += added;
}

class PackedReads {
 public:
  explicit PackedReads(const std::string &path) : fd_(open(path.c_str(), O_RDONLY)) {
    if (fd_ == -1) throw std::runtime_error("Cannot open " + path);
  }

  ~PackedReads() { close(fd_); }
  PackedReads(const PackedReads &) = delete;
  PackedReads &operator=(const PackedReads &) = delete;

  void Get(uint64_t offset, Sequence &sequence) const {
    // One positional read covers the usual short-read and FLASH lengths.
    std::array<uint32_t, 24> buffer;
    auto bytes = Read(buffer.data(), sizeof(buffer), offset);
    if (bytes < sizeof(uint32_t)) throw std::runtime_error("Cannot fetch packed read length");
    const auto length = buffer[0];
    const auto words = DivCeiling(length, SeqPackage::kBasesPerWord);
    const auto encoded_bytes = words * sizeof(uint32_t);
    const auto *bases = buffer.data() + 1;
    std::vector<uint32_t> long_read;
    if (bytes - sizeof(uint32_t) < encoded_bytes) {
      long_read.resize(words);
      if (Read(long_read.data(), encoded_bytes, offset + sizeof(uint32_t)) != encoded_bytes) {
        throw std::runtime_error("Cannot fetch packed read bases");
      }
      bases = long_read.data();
    }

    // BinaryReader represents an empty record as a single A.
    sequence.resize(std::max(length, 1u));
    if (length == 0) sequence[0] = 0;
    for (uint32_t i = 0; i < length; ++i) {
      const auto shift = 2 * (SeqPackage::kBasesPerWord - 1 - i % SeqPackage::kBasesPerWord);
      sequence[i] = (bases[i / SeqPackage::kBasesPerWord] >> shift) & 3u;
    }
  }

 private:
  size_t Read(void *output, size_t bytes, uint64_t offset) const {
    auto *buffer = static_cast<char *>(output);
    size_t read = 0;
    while (read < bytes) {
      const auto result = pread(fd_, buffer + read, bytes - read, offset + read);
      if (result < 0 && errno == EINTR) continue;
      if (result < 0) throw std::runtime_error("Cannot fetch packed read");
      if (result == 0) break;
      read += result;
    }
    return read;
  }

  int fd_;
};

void RankRecruitedReads(MappingResultCollector::EndCandidates &candidates, size_t count) {
  std::partial_sort(candidates.begin(), candidates.begin() + count, candidates.end(),
                    [](const MappingResultCollector::Candidate &a,
                       const MappingResultCollector::Candidate &b) {
    return a.overlap() != b.overlap() ? a.overlap() > b.overlap() : a.rank < b.rank;
  });
}

void WriteRecruitedSam(const LocalAsmOption &opt, const HashMapper &mapper,
                       const PackedReads &packed_reads, MappingResultCollector &collector) {
  FastxReader reference(opt.contig_file);
  std::ios::sync_with_stdio(false);
  std::cout << "@HD\tVN:1.6\tSO:unsorted\n";
  size_t emitted = 0;
  for (size_t partition = 0; partition < collector.partition_count(); ++partition) {
    auto ends = collector.TakePartition(partition, 0);
    std::vector<std::string> names(ends.size() / 2), sam(names.size());
    const auto first_id = partition * MappingResultCollector::kContigsPerPartition;
    for (auto &name : names) {
      auto record = reference.ReadNext();
      if (!record) throw std::runtime_error("Incomplete consensus reference");
      name.assign(record->name.s, record->name.l);
    }

    std::exception_ptr failure;
#pragma omp parallel for reduction(+ : emitted) schedule(dynamic, 8)
    for (size_t i = 0; i < names.size(); ++i) {
      try {
        Sequence read;
        const auto length = mapper.refseq().GetSeqView(first_id + i).length();
        for (size_t side = 0; side < 2; ++side) {
          auto &candidates = ends[i * 2 + side];
          const auto count = opt.max_reads_per_end ?
              std::min<size_t>(candidates.size(), opt.max_reads_per_end) : candidates.size();
          // Prefer the longest overlap, then the original recruitment rank.
          if (!opt.recruit_keep_all || count < candidates.size()) RankRecruitedReads(candidates, count);
          for (size_t j = 0; j < count; ++j) {
            const auto &candidate = candidates[j];
            packed_reads.Get(candidate.read_offset, read);
            if (candidate.reverse()) read.ReverseComplement();
            const auto overlap = candidate.overlap();
            const auto clip = std::to_string(read.size() - overlap) + 'S';
            const auto match = std::to_string(overlap) + 'M';
            const auto cigar = side == 0 ? clip + match : match + clip;
            const auto position = side == 0 ? 1 : length - overlap + 1;
            sam[i] += std::to_string(candidate.read_offset) + (candidate.reverse() ? "\t16\t" : "\t0\t") +
                      names[i] + '\t' + std::to_string(position) + "\t255\t" + cigar +
                      "\t*\t0\t0\t" + read.str() + "\t*\n";
          }
          emitted += count;
        }
      } catch (...) {
#pragma omp critical(recruitment_read_error)
        {
          if (!failure) failure = std::current_exception();
        }
      }
    }
    if (failure) std::rethrow_exception(failure);
    for (const auto &records : sam) std::cout << records;
    if (!std::cout) throw std::runtime_error("Cannot write recruited alignments");
  }
  std::cout.flush();
  if (!std::cout) throw std::runtime_error("Cannot flush recruited alignments");
  xinfo("Recruited consensus alignments: {}\n", emitted);
}

void WriteRecruitedWalks(const LocalAsmOption &opt, const PackedReads &packed_reads,
                         MappingResultCollector &collector) {
  FastxReader reference(opt.contig_file);
  std::ofstream output(opt.output_file);
  if (!output) throw std::runtime_error("Cannot open " + opt.output_file);
  size_t extended = 0, bases = 0;
  for (size_t partition = 0; partition < collector.partition_count(); ++partition) {
    auto ends = collector.TakePartition(partition, 1);
    std::vector<std::string> names(ends.size() / 2), anchors(names.size());
    std::vector<std::array<std::string, 2>> walks(names.size());
    for (size_t i = 0; i < names.size(); ++i) {
      const auto record = reference.ReadNext();
      if (!record) throw std::runtime_error("Incomplete contig-end walk reference");
      if (ends[2 * i].size() < 2 && ends[2 * i + 1].size() < 2) continue;
      names[i].assign(record->name.s, record->name.l);
      anchors[i].assign(record->seq.s, record->seq.l);
    }
    std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 8)
    for (size_t i = 0; i < names.size(); ++i) {
      if (names[i].empty()) continue;
      try {
        std::vector<EndWalkRead> reads;
        for (size_t side = 0; side < 2; ++side) {
          auto &candidates = ends[i * 2 + side];
          const auto count = opt.max_reads_per_end ?
              std::min<size_t>(candidates.size(), opt.max_reads_per_end) : candidates.size();
          if (count < 2) continue;
          if (count < candidates.size()) RankRecruitedReads(candidates, count);
          reads.resize(count);
          for (size_t j = 0; j < count; ++j) {
            const auto &candidate = candidates[j];
            auto &read = reads[j];
            packed_reads.Get(candidate.read_offset, read.bases);
            read.overlap = candidate.overlap();
            if (read.overlap >= read.bases.size()) throw std::runtime_error("Invalid recruited overlap");
            if (candidate.reverse() != (side == 0)) read.bases.ReverseComplement();
          }
          walks[i][side] = WalkContigEnd(anchors[i], side == 0, reads);
        }
      } catch (...) {
#pragma omp critical(recruitment_walk_error)
        {
          if (!failure) failure = std::current_exception();
        }
      }
    }
    if (failure) std::rethrow_exception(failure);
    for (size_t i = 0; i < walks.size(); ++i) {
      const auto added = walks[i][0].size() + walks[i][1].size();
      if (!added) continue;
      output << names[i] << '\t' << walks[i][0] << '\t' << walks[i][1] << '\n';
      ++extended;
      bases += added;
    }
  }
  output.close();
  if (!output) throw std::runtime_error("Cannot write " + opt.output_file);
  xinfo("Local k-mer walks: {} references extended, {} bases added\n", extended, bases);
}

std::string OutwardExtension(Sequence &contig, const std::string &anchor, bool extend_right) {
  for (int orientation = 0; orientation < 2; ++orientation) {
    if (orientation) contig.ReverseComplement();
    const auto sequence = contig.str();
    const auto match = extend_right ? sequence.find(anchor) : sequence.rfind(anchor);
    if (match == std::string::npos) continue;
    if (extend_right && match + anchor.size() < sequence.size()) return sequence.substr(match);
    if (!extend_right && match > 0) return sequence.substr(0, match + anchor.size());
  }
  return {};
}

void AssembleAndOutput(const HashMapper &mapper, const PackedReads &packed_reads,
                       MappingResultCollector &collector, int32_t local_range,
                       unsigned max_read_length, const LocalAsmOption &opt) {
  const size_t min_num_reads = max_read_length > 0 ? local_range / max_read_length : 1;
  xinfo("Minimum number of reads to do local assembly: {}\n", min_num_reads);

  Sequence seq, contig_end;
  ContigGraph contig_graph;
  std::deque<Sequence> reads, out_contigs;
  std::deque<ContigInfo> out_contig_infos;
  ContigWriter writer(opt.output_file);

  struct EndWork {
    size_t end;
    MappingResultCollector::EndCandidates candidates;
  };
  // Keep the worker pool busy across partition boundaries. Stop filling the
  // batch before the next partition once either scheduling limit is reached.
  constexpr size_t partitions_per_batch = 16;
  constexpr size_t candidate_bytes_per_batch = 32u << 20;
  std::vector<EndWork> work;
  for (size_t partition = 0; partition < collector.partition_count();) {
    work.clear();
    size_t candidate_bytes = 0;
    const auto last_partition =
        std::min(partition + partitions_per_batch, collector.partition_count());
    while (partition < last_partition && candidate_bytes < candidate_bytes_per_batch) {
      auto ends = collector.TakePartition(partition, min_num_reads);
      const auto first_end = partition * MappingResultCollector::kContigsPerPartition * 2;
      for (size_t i = 0; i < ends.size(); ++i) {
        if (ends[i].empty()) continue;
        candidate_bytes += ends[i].capacity() * sizeof(MappingResultCollector::Candidate);
        work.push_back({first_end + i, std::move(ends[i])});
      }
      ++partition;
    }
    if (work.empty()) continue;

    std::exception_ptr failure;
#pragma omp parallel for private(contig_graph, seq, contig_end, reads, \
                                 out_contigs, out_contig_infos) schedule(dynamic, 4)
    for (size_t i = 0; i < work.size(); ++i) {
      auto &candidates = work[i].candidates;
      const auto cid = work[i].end / 2;
      const auto strand = work[i].end % 2;
      auto contig_view = mapper.refseq().GetSeqView(cid);
      const int length = contig_view.length();

      std::sort(candidates.begin(), candidates.end(),
                [](const MappingResultCollector::Candidate &a,
                   const MappingResultCollector::Candidate &b) { return a.rank < b.rank; });
      reads.clear();
      try {
        for (const auto &candidate : candidates) {
          packed_reads.Get(candidate.read_offset, seq);
          reads.push_back(seq);
        }
      } catch (...) {
#pragma omp critical(local_assembly_read_error)
        {
          if (!failure) failure = std::current_exception();
        }
        continue;
      }

      contig_end.clear();
      const int start = strand == 0 ? 0 : std::max(0, length - local_range);
      const int end = strand == 0 ? std::min(local_range, length) : length;
      for (int j = start; j < end; ++j) {
        contig_end.Append(contig_view.base_at(j));
      }

      LaunchIDBA(reads, contig_end, out_contigs, out_contig_infos, opt.kmin,
                 opt.kmax, opt.step, contig_graph);

      const auto anchor = opt.extend_ends ? contig_end.str() : std::string();
      const auto min_length = std::max(opt.min_contig_len, opt.kmax);
      for (size_t j = 0; j < out_contigs.size(); ++j) {
        if (out_contigs[j].size() <= min_length) continue;
        const auto sequence = opt.extend_ends ?
            OutwardExtension(out_contigs[j], anchor, strand != 0) : out_contigs[j].str();
        if (sequence.size() > min_length)
          writer.WriteLocalContig(sequence, cid, strand, j, opt.extend_ends);
      }
    }
    if (failure) std::rethrow_exception(failure);
  }
}

}  // namespace

void RunLocalAssembly(const LocalAsmOption &opt) {
  SimpleTimer timer;
  timer.start();
  HashMapper mapper;
  const bool recruit_outward = opt.recruit_sam || opt.recruit_walk;
  mapper.LoadAndBuild(opt.contig_file, opt.min_contig_len, opt.seed_kmer,
                      opt.sparsity, opt.extend_ends, recruit_outward);
  mapper.SetMappingThreshold(opt.min_mapping_len, opt.similarity);
  timer.stop();
  xinfo("Hash mapper construction time elapsed: {}\n", timer.elapsed());
  if (opt.extend_ends && mapper.refseq().seq_count() == 0) {
    ContigWriter writer(opt.output_file);
    return;
  }

  SequenceLibCollection libraries(opt.lib_file_prefix);
  libraries.ReadMetadata();
  MappingResultCollector collector(mapper.refseq().seq_count(), opt.output_file,
                                   MappingResultCollector::kBufferedGroups, opt.recruit_keep_all);
  const auto reads_path = opt.lib_file_prefix + ".bin";
  unsigned max_read_length = 0;
  int32_t max_local_range = 0;
  {
    BinaryReader reader(reads_path);
    SeqPackage batch;
    std::vector<uint64_t> offsets;
    size_t first_read = 0;
    const size_t max_batch_reads = 1u << 20;
    const size_t max_batch_bases = 1u << 27;

    timer.reset();
    timer.start();
    for (size_t lib_id = 0; lib_id < libraries.size(); ++lib_id) {
      const auto &lib = libraries.GetLib(lib_id);
      const auto insert_size = recruit_outward ? TInsertSize{} : EstimateInsertSize(mapper, lib, reader, batch);
      if (lib.IsPaired() && !recruit_outward) {
        xinfo("Lib {}, insert size: {.2} sd: {.2}\n",
              lib_id, insert_size.first, insert_size.second);
      }
      const auto local_range = LocalRange(lib, insert_size);
      max_local_range = std::max(max_local_range, local_range);

      size_t processed = 0;
      size_t mapped = 0, added = 0;
      while (processed < lib.seq_count()) {
        const auto limit = std::min(max_batch_reads, lib.seq_count() - processed);
        const auto count = reader.ReadBatch(&batch, limit, max_batch_bases, &offsets);
        if (count == 0 || (lib.IsPaired() && count % 2 != 0)) {
          throw std::runtime_error("Incomplete packed read library");
        }
        max_read_length = std::max(max_read_length, batch.max_length());
        MapReadBatch(mapper, batch, offsets, first_read, lib.IsPaired(),
                     local_range, collector, mapped, added, recruit_outward);
        collector.SpillFullPartitions();
        processed += count;
        first_read += count;
      }
      xinfo("Lib {}: total {} reads, aligned {}, added {} reads to {}\n",
            lib_id, lib.seq_count(), mapped, added, opt.recruit_walk ? "local k-mer walks" :
            opt.recruit_sam ? "consensus" : "local assembly");
    }
    if (reader.ReadBatch(&batch, 1, 1) != 0) {
      throw std::runtime_error("Extra records in packed read library");
    }
    timer.stop();
    xinfo("Read streaming and mapping time elapsed: {} ({} candidate spills)\n",
          timer.elapsed(), collector.spills());
  }

  timer.reset();
  timer.start();
  const PackedReads packed_reads(reads_path);
  if (opt.recruit_walk) {
    WriteRecruitedWalks(opt, packed_reads, collector);
    timer.stop();
    xinfo("Recruited k-mer walk time elapsed: {}\n", timer.elapsed());
    return;
  }
  if (opt.recruit_sam) {
    WriteRecruitedSam(opt, mapper, packed_reads, collector);
    timer.stop();
    xinfo("Recruited alignment output time elapsed: {}\n", timer.elapsed());
    return;
  }
  AssembleAndOutput(mapper, packed_reads, collector, max_local_range,
                    max_read_length, opt);
  timer.stop();
  xinfo("Local assembly time elapsed: {}\n", timer.elapsed());
}
