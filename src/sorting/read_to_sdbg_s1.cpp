/*
 *  MEGAHIT
 *  Copyright (C) 2014 - 2015 The University of Hong Kong & L3 Bioinformatics
 * Limited
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/* contact: Dinghua Li <dhli@cs.hku.hk> */

#include "read_to_sdbg.h"

#include <algorithm>

#include "sequence/copy_substr.h"
#include "sequence/kmer.h"
#include "utils/utils.h"

namespace {  // helper functions

/**
 * @brief encode read_id and its offset in one int64_t
 */
inline int64_t EncodeOffset(int64_t read_id, int offset, int strand,
                            const SeqPackage &p) {
  return ((p.GetSeqView(read_id).full_offset_in_pkg() + offset) << 1) | strand;
}

// helper: see whether two lv2 items have the same (k-1)-mer
inline bool IsDiffKMinusOneMer(uint32_t *item1, uint32_t *item2,
                               int64_t spacing, int kmer_k) {
  // mask extra bits
  int chars_in_last_word = (kmer_k - 1) % kCharsPerEdgeWord;
  int num_full_words = (kmer_k - 1) / kCharsPerEdgeWord;

  if (chars_in_last_word > 0) {
    uint32_t w1 = item1[num_full_words * spacing];
    uint32_t w2 = item2[num_full_words * spacing];

    if ((w1 >> (kCharsPerEdgeWord - chars_in_last_word) * kBitsPerEdgeChar) !=
        (w2 >> (kCharsPerEdgeWord - chars_in_last_word) * kBitsPerEdgeChar)) {
      return true;
    }
  }

  for (int i = num_full_words - 1; i >= 0; --i) {
    if (item1[i * spacing] != item2[i * spacing]) {
      return true;
    }
  }

  return false;
}

inline uint64_t ComposeUint64(uint32_t *read_info_ptr) {
  return (static_cast<uint64_t>(*read_info_ptr) << 32u) | *(read_info_ptr + 1);
}

inline uint8_t ExtractHeadTail(const uint32_t *item, int64_t spacing,
                               int words_per_substring) {
  return *(item + spacing * (words_per_substring - 1)) &
         ((1 << 2 * Read2SdbgS1::kBWTCharNumBits) - 1);
}

}  // namespace

// sorting core functions

int64_t Read2SdbgS1::Lv0EncodeDiffBase(int64_t read_id) {
  return EncodeOffset(read_id, 0, 0, seq_pkg_->package);
}

Read2SdbgS1::MemoryStat Read2SdbgS1::Initialize() {
  bool is_reverse = true;
  int64_t num_bases, num_reads;

  SequenceLibCollection seq_collection(opt_.read_lib_file);
  auto collection_size = seq_collection.GetSize();
  num_bases = collection_size.first;
  num_reads = collection_size.second;

  seq_pkg_->package.ReserveSequences(num_reads);
  seq_pkg_->package.ReserveBases(num_bases);

  seq_collection.Read(&seq_pkg_->package, is_reverse);
  seq_pkg_->package.BuildIndex();

  xinfo("{} reads, {} max read length, {} total bases\n",
        seq_pkg_->package.seq_count(), seq_pkg_->package.max_length(),
        seq_pkg_->package.base_count());

  words_per_substr_ = DivCeiling(
      (opt_.k - 1) * kBitsPerEdgeChar + 2 * kBWTCharNumBits, kBitsPerEdgeWord);
  xinfo("{} words per substring\n", words_per_substr_);

  if (opt_.solid_threshold > 1) {
    seq_pkg_->is_solid.reset(seq_pkg_->package.base_count());
  }

  // --- initialize stat ---
  edge_counter_.SetNumThreads(opt_.n_threads);
  int64_t memory_for_data = DivCeiling(seq_pkg_->is_solid.size(), 8) +
                            seq_pkg_->package.size_in_byte() +
                            edge_counter_.size_in_byte();

  return {
      num_reads,
      memory_for_data,
      words_per_substr_ + 2,
      2,
  };
}

void Read2SdbgS1::Lv0CalcBucketSize(int64_t seq_from, int64_t seq_to,
                                    std::array<int64_t, kNumBuckets> *out) {
  auto &bucket_sizes = *out;
  std::fill(bucket_sizes.begin(), bucket_sizes.end(), 0);
  GenericKmer k_minus1_mer, rev_k_minus1_mer;  // (k-1)-mer and its rc

  for (int64_t read_id = seq_from; read_id < seq_to; ++read_id) {
    auto seq_view = seq_pkg_->package.GetSeqView(read_id);
    auto read_length = seq_view.length();

    if (read_length < opt_.k + 1) {
      continue;
    }

    auto ptr_and_offset = seq_view.raw_address();
    int64_t offset = ptr_and_offset.second;
    const uint32_t *read_p = ptr_and_offset.first;

    k_minus1_mer.InitFromPtr(read_p, offset, opt_.k - 1);
    rev_k_minus1_mer = k_minus1_mer;
    rev_k_minus1_mer.ReverseComplement(opt_.k - 1);

    // the first one special handling
    bucket_sizes[k_minus1_mer.data()[0] >>
                 (kCharsPerEdgeWord - kBucketPrefixLength) *
                     kBitsPerEdgeChar]++;
    bucket_sizes[rev_k_minus1_mer.data()[0] >>
                 (kCharsPerEdgeWord - kBucketPrefixLength) *
                     kBitsPerEdgeChar]++;

    unsigned last_char_offset = opt_.k - 1;
    int c = seq_view.base_at(last_char_offset);
    k_minus1_mer.ShiftAppend(c, opt_.k - 1);
    rev_k_minus1_mer.ShiftPreappend(3 - c, opt_.k - 1);

    while (last_char_offset < read_length - 1) {
      int cmp = k_minus1_mer.cmp(rev_k_minus1_mer, opt_.k - 1);

      if (cmp > 0) {
        bucket_sizes[rev_k_minus1_mer.data()[0] >>
                     (kCharsPerEdgeWord - kBucketPrefixLength) *
                         kBitsPerEdgeChar]++;
      } else {
        bucket_sizes[k_minus1_mer.data()[0] >>
                     (kCharsPerEdgeWord - kBucketPrefixLength) *
                         kBitsPerEdgeChar]++;
      }

      c = seq_view.base_at(++last_char_offset);
      k_minus1_mer.ShiftAppend(c, opt_.k - 1);
      rev_k_minus1_mer.ShiftPreappend(3 - c, opt_.k - 1);
    }

    // last one special handling
    bucket_sizes[k_minus1_mer.data()[0] >>
                 (kCharsPerEdgeWord - kBucketPrefixLength) *
                     kBitsPerEdgeChar]++;
    bucket_sizes[rev_k_minus1_mer.data()[0] >>
                 (kCharsPerEdgeWord - kBucketPrefixLength) *
                     kBitsPerEdgeChar]++;
  }
}

void Read2SdbgS1::Lv1FillOffsets(OffsetFiller &filler, int64_t seq_from,
                                 int64_t seq_to) {
  GenericKmer k_minus1_mer, rev_k_minus1_mer;  // (k+1)-mer and its rc
  int key;

  for (int64_t read_id = seq_from; read_id < seq_to; ++read_id) {
    auto seq_view = seq_pkg_->package.GetSeqView(read_id);
    auto read_length = seq_view.length();

    if (read_length < opt_.k + 1) {
      continue;
    }

    auto ptr_and_offset = seq_view.raw_address();
    int64_t offset = ptr_and_offset.second;
    const uint32_t *read_p = ptr_and_offset.first;

    k_minus1_mer.InitFromPtr(read_p, offset, opt_.k - 1);
    rev_k_minus1_mer = k_minus1_mer;
    rev_k_minus1_mer.ReverseComplement(opt_.k - 1);

// ===== this is a macro to save some copy&paste ================
#define CHECK_AND_SAVE_OFFSET(offset, strand)                             \
  do {                                                                    \
    if (filler.IsHandling(key)) {                                         \
      filler.WriteNextOffset(                                             \
          key, EncodeOffset(read_id, offset, strand, seq_pkg_->package)); \
    }                                                                     \
  } while (0)
    // =========== end macro ==========================

    // the first one special handling
    key = k_minus1_mer.data()[0] >>
          (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
    CHECK_AND_SAVE_OFFSET(0, 0);
    key = rev_k_minus1_mer.data()[0] >>
          (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
    CHECK_AND_SAVE_OFFSET(0, 1);

    unsigned last_char_offset = opt_.k - 1;
    int c = seq_view.base_at(last_char_offset);
    k_minus1_mer.ShiftAppend(c, opt_.k - 1);
    rev_k_minus1_mer.ShiftPreappend(3 - c, opt_.k - 1);

    // shift the key char by char
    while (last_char_offset < read_length - 1) {
      int cmp = k_minus1_mer.cmp(rev_k_minus1_mer, opt_.k - 1);

      if (cmp > 0) {
        key = rev_k_minus1_mer.data()[0] >>
              (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
        CHECK_AND_SAVE_OFFSET(last_char_offset - opt_.k + 2, 1);
      } else if (cmp < 0) {
        key = k_minus1_mer.data()[0] >>
              (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
        CHECK_AND_SAVE_OFFSET(last_char_offset - opt_.k + 2, 0);
      } else {
        // a not-that-math-correct solution if the edge is palindrome, but works
        // well enough
        int prev = seq_view.base_at(last_char_offset - (opt_.k - 1));
        int next = seq_view.base_at(last_char_offset + 1);

        if (prev <= 3 - next) {
          key = rev_k_minus1_mer.data()[0] >>
                (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
          CHECK_AND_SAVE_OFFSET(last_char_offset - opt_.k + 2, 0);
        } else {
          key = rev_k_minus1_mer.data()[0] >>
                (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
          CHECK_AND_SAVE_OFFSET(last_char_offset - opt_.k + 2, 1);
        }
      }

      c = seq_view.base_at(++last_char_offset);
      k_minus1_mer.ShiftAppend(c, opt_.k - 1);
      rev_k_minus1_mer.ShiftPreappend(3 - c, opt_.k - 1);
    }

    // the last one special handling
    key = k_minus1_mer.data()[0] >>
          (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
    CHECK_AND_SAVE_OFFSET(last_char_offset - opt_.k + 2, 0);
    key = rev_k_minus1_mer.data()[0] >>
          (kCharsPerEdgeWord - kBucketPrefixLength) * kBitsPerEdgeChar;
    CHECK_AND_SAVE_OFFSET(last_char_offset - opt_.k + 2, 1);
  }

#undef CHECK_AND_SAVE_OFFSET
}

void Read2SdbgS1::Lv2ExtractSubString(OffsetFetcher &fetcher,
                                      SubstrPtr substr_ptr) {
  while (fetcher.HasNext()) {
    int64_t full_offset = fetcher.Next();
    auto seq_view = seq_pkg_->package.GetSeqViewByOffset(full_offset >> 1);
    unsigned strand = full_offset & 1;
    unsigned offset = (full_offset >> 1) - seq_view.full_offset_in_pkg();
    unsigned read_length = seq_view.length();
    unsigned num_chars_to_copy = opt_.k - 1;
    const unsigned head = offset > 0 ? seq_view.base_at(offset - 1) : kSentinelValue;
    const unsigned tail = offset + opt_.k - 1 < read_length
                              ? seq_view.base_at(offset + opt_.k - 1)
                              : kSentinelValue;

    auto ptr_and_offset = seq_view.raw_address();
    int start_offset = ptr_and_offset.second;
    const uint32_t *read_p = ptr_and_offset.first;
    int words_this_read = DivCeiling(start_offset + read_length, 16);

    if (strand == 0) {
      CopySubstring(substr_ptr, read_p, offset + start_offset,
                    num_chars_to_copy, 1, words_this_read, words_per_substr_);
      auto last_word = substr_ptr + int64_t(words_per_substr_ - 1) * 1;
      *last_word |= (head << kBWTCharNumBits) | tail;
    } else {
      CopySubstringRC(substr_ptr, read_p, offset + start_offset,
                      num_chars_to_copy, 1, words_this_read, words_per_substr_);
      auto last_word = substr_ptr + int64_t(words_per_substr_ - 1) * 1;
      *last_word |= ((tail == kSentinelValue ? kSentinelValue : 3 - tail)
                     << kBWTCharNumBits) |
                    (head == kSentinelValue ? kSentinelValue : 3 - head);
    }

    DecomposeUint64(substr_ptr + words_per_substr_, full_offset);
    substr_ptr += words_per_substr_ + 2;
  }
}

void Read2SdbgS1::Lv2Postprocess(int64_t from, int64_t to, int thread,
                                 uint32_t *substr) {
  const int stride = words_per_substr_ + 2;
  for (int64_t start = from; start < to;) {
    int64_t counts[1 << (2 * kBWTCharNumBits)]{};
    uint32_t *first = substr + start * stride;
    int64_t end = start;
    do {
      ++counts[ExtractHeadTail(substr + end * stride, 1, words_per_substr_)];
      ++end;
    } while (end < to && !IsDiffKMinusOneMer(first, substr + end * stride, 1, opt_.k));

    for (int64_t i = start; i < end;) {
      const auto bases = ExtractHeadTail(substr + i * stride, 1, words_per_substr_);
      const auto count = counts[bases];
      const auto edge_end = i + count;
      if ((bases >> kBWTCharNumBits) != kSentinelValue &&
          (bases & ((1 << kBWTCharNumBits) - 1)) != kSentinelValue) {
        edge_counter_.Add(count, thread);
        if (count >= opt_.solid_threshold) {
          for (int64_t j = i; j < edge_end; ++j) {
            const auto offset = ComposeUint64(substr + j * stride + words_per_substr_) >> 1;
            seq_pkg_->is_solid.set(offset - 1);
          }
        }
      }
      i = edge_end;
    }
    start = end;
  }
}

void Read2SdbgS1::Lv0Postprocess() {
  // --- stat ---
  xinfo("Total number of solid edges: {}\n",
        edge_counter_.GetNumSolidEdges(opt_.solid_threshold));
  std::ofstream counting_file(std::string(opt_.output_prefix) + ".counting");
  edge_counter_.DumpStat(counting_file);
}
