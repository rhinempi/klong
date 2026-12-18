#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "definitions.h"
#include "utils/utils.h"
#include "sequence/io/edge/edge_writer.h"
#include "sequence/io/fastx_reader.h"
#include "sequence/kmer.h"

int main_pack_unitig_edges(int argc, char **argv) {
  if (argc != 4) {
    std::cerr << "Usage: pack-unitig-edges <graph k> <weighted fasta> <edge prefix>\n";
    return 2;
  }
  try {
    const int k = std::stoi(argv[1]);
    if (k < 9 || k > static_cast<int>(kMaxK)) throw std::runtime_error("Invalid graph k");
    const unsigned edge_length = k + 1;
    const unsigned sequence_words = DivCeiling(edge_length * 2, 32);
    const unsigned edge_words = DivCeiling(edge_length * 2 + kBitsPerMul, 32);
    const std::string fasta = argv[2], prefix = argv[3];
    std::ifstream weights(fasta + ".weights", std::ios::binary);
    std::ifstream info(fasta + ".info");
    uint64_t expected_records, expected_bases;
    if (!weights || !(info >> expected_records >> expected_bases))
      throw std::runtime_error("Cannot read weighted unitig sidecars for " + fasta);

    FastxReader reader(fasta);
    SeqPackage sequence;
    std::vector<uint16_t> window_weights;
    std::vector<uint32_t> packed(edge_words, 0);
    EdgeWriter writer;
    writer.SetKmerSize(k);
    writer.SetFilePrefix(prefix);
    writer.SetUnordered();
    writer.InitFiles();
    uint64_t records = 0, bases = 0, edges = 0;

    while (auto *record = reader.ReadNext()) {
      if (record->seq.l < edge_length)
        throw std::runtime_error("Weighted unitig is shorter than one graph edge");
      const size_t windows = record->seq.l - k;
      window_weights.resize(windows);
      if (!weights.read(reinterpret_cast<char *>(window_weights.data()), windows * sizeof(uint16_t)))
        throw std::runtime_error("Truncated weighted unitig edge counts");
      sequence.Clear();
      sequence.AppendReversedStringSequence(record->seq.s, record->seq.l);
      const auto read = sequence.GetSeqView(0);
      const auto address = read.raw_address();
      GenericKmer edge(address.first, address.second, edge_length);
      GenericKmer rc(edge);
      rc.ReverseComplement(edge_length);
      for (size_t offset = 0; offset < windows; ++offset) {
        const auto &canonical = edge.cmp(rc, edge_length) <= 0 ? edge : rc;
        std::copy_n(canonical.data(), sequence_words, packed.data());
        if (edge_words > sequence_words) packed.back() = 0;
        // The packed edge is reversed relative to the FASTA and its sidecar.
        packed.back() |= window_weights[windows - 1 - offset];
        writer.WriteUnordered(packed.data());
        if (offset + 1 < windows) {
          const auto base = read.base_at(offset + edge_length);
          edge.ShiftAppend(base, edge_length);
          rc.ShiftPreappend(3 - base, edge_length);
        }
      }
      ++records;
      bases += record->seq.l;
      edges += windows;
    }
    if (records != expected_records || bases != expected_bases || weights.peek() != EOF)
      throw std::runtime_error("Weighted unitig sequences and sidecars disagree");
    writer.Finalize();
    std::ifstream shard(prefix + ".edges.0", std::ios::binary | std::ios::ate);
    if (!shard || static_cast<uint64_t>(shard.tellg()) != edges * edge_words * sizeof(uint32_t))
      throw std::runtime_error("Failed to write the packed unitig edges");
    return 0;
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
