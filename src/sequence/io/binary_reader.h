//
// Created by vout on 5/11/19.
//

#ifndef MEGAHIT_BINARY_READER_H
#define MEGAHIT_BINARY_READER_H

#include <fstream>
#include <stdexcept>
#include "base_reader.h"

#include "utils/buffered_reader.h"

class BinaryReader : public BaseSequenceReader {
 public:
  explicit BinaryReader(const std::string &filename)
      : is_(filename), buf_(120) {
    if (!is_) {
      throw std::invalid_argument("Failed to open file " + filename);
    }
    reader_.reset(&is_);
  }

  int64_t Read(SeqPackage *pkg, int64_t max_num, int64_t max_num_bases,
               bool reverse) override {
    max_num = (max_num + 1) / 2 * 2;
    for (int64_t i = 0; i < max_num; ++i) {
      uint32_t read_len;
      if (!ReadSequence(pkg, reverse, &read_len)) {
        return i;
      }
      if (read_len >= max_num_bases && i % 2 == 1) {
        return i + 1;
      }
    }
    return max_num;
  }

  // Read at most max_reads, without rounding past a library boundary.
  // The base limit is checked at pair boundaries.
  size_t ReadBatch(SeqPackage *pkg, size_t max_reads, size_t max_bases,
                   std::vector<uint64_t> *offsets = nullptr) {
    pkg->Clear();
    if (offsets) offsets->clear();
    for (size_t i = 0; i < max_reads; ++i) {
      const auto offset = position_;
      uint32_t read_len;
      if (!ReadSequence(pkg, false, &read_len)) break;
      if (offsets) offsets->push_back(offset);
      if (i % 2 == 1 && pkg->base_count() >= max_bases) break;
    }
    return pkg->seq_count();
  }

  uint64_t position() const { return position_; }

  void Seek(uint64_t position) {
    is_.clear();
    is_.seekg(position);
    if (!is_) throw std::runtime_error("Cannot seek in packed read library");
    reader_.reset(&is_);
    position_ = position;
  }

 private:
  bool ReadSequence(SeqPackage *pkg, bool reverse, uint32_t *read_len) {
    const auto header_bytes = reader_.read(read_len);
    if (header_bytes == 0 && is_.eof() && !is_.bad()) return false;
    if (header_bytes != sizeof(*read_len)) {
      throw std::runtime_error("Cannot read packed read length");
    }
    const auto num_words = DivCeiling(*read_len, SeqPackage::kBasesPerWord);
    if (buf_.size() < num_words) buf_.resize(num_words);
    const auto bytes_read = reader_.read(buf_.data(), num_words);
    if (bytes_read != num_words * sizeof(buf_[0])) {
      throw std::runtime_error("Truncated packed read sequence");
    }
    position_ += header_bytes + bytes_read;
    if (reverse) {
      pkg->AppendReversedCompactSequence(buf_.data(), *read_len);
    } else {
      pkg->AppendCompactSequence(buf_.data(), *read_len);
    }
    return true;
  }

  std::ifstream is_;
  BufferedReader reader_;
  std::vector<SeqPackage::TWord> buf_;
  uint64_t position_{0};
};

#endif  // MEGAHIT_BINARY_READER_H
