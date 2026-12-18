#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <limits>
#include <memory>
#include <omp.h>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <unistd.h>

#include "kmlib/kmsort.h"

namespace {

constexpr size_t kMiB = 1024 * 1024;
constexpr size_t kMaxMemoryMiB = 60 * 1024;
constexpr size_t kBlockSize = 4 * kMiB;
constexpr size_t kBucketCount = 256;
constexpr size_t kMergeFanIn = 16;

using ReferenceIds = std::unordered_map<std::string, uint32_t>;
using Buckets = std::array<size_t, kBucketCount>;

struct Alignment {
  const char *line;
  uint32_t length;
  uint32_t reference;

  static constexpr int n_bytes = sizeof(reference);
  int kth_byte(int index) const { return (reference >> (index * 8)) & 255; }
  bool operator<(const Alignment &other) const { return reference < other.reference; }
};

struct Block {
  std::string text;
  size_t records = 0;
  std::vector<Alignment> alignments;
  Buckets offsets{};

  size_t Storage() const {
    // Budget one parsed entry and one entry in the shared sorted array.
    return text.capacity() + records * 2 * sizeof(Alignment) + sizeof(Block);
  }
};

void Write(FILE *output, const void *data, size_t length) {
  if (fwrite(data, 1, length, output) != length)
    throw std::runtime_error("Cannot write sorted alignments: " + std::string(std::strerror(errno)));
}

void Write(FILE *output, const std::string &text) {
  Write(output, text.data(), text.size());
}

constexpr char kHeaderOrder[] = "\tSO:unsorted\tGO:reference\n";

struct LineBuffer {
  char *data = nullptr;
  size_t capacity = 0;
  ~LineBuffer() { free(data); }
};

std::string ReadHeader(ReferenceIds &ids, size_t budget, size_t &dictionary_bytes) {
  LineBuffer line;
  bool first = true;
  ssize_t length;
  while ((length = getline(&line.data, &line.capacity, stdin)) >= 0) {
    std::string text(line.data, static_cast<size_t>(length));
    while (!text.empty() && (text.back() == '\n' || text.back() == '\r')) text.pop_back();
    if (text.empty()) throw std::runtime_error("Empty line in SAM input");
    if (first && text.compare(0, 4, "@HD\t") != 0)
      Write(stdout, std::string("@HD\tVN:1.6") + kHeaderOrder);
    if (text.front() != '@') return text + '\n';
    if (text.compare(0, 4, "@HD\t") == 0) {
      if (!first) throw std::runtime_error("SAM @HD must be the first line");
      std::string header("@HD");
      for (size_t field = 4; field < text.size();) {
        auto end = text.find('\t', field);
        if (text.compare(field, 3, "SO:") && text.compare(field, 3, "GO:") &&
            text.compare(field, 3, "SS:"))
          header += '\t' + text.substr(field, end == std::string::npos ? end : end - field);
        if (end == std::string::npos) break;
        field = end + 1;
      }
      Write(stdout, header + kHeaderOrder);
    } else {
      if (text.compare(0, 4, "@SQ\t") == 0) {
        auto begin = text.find("\tSN:");
        if (begin == std::string::npos) throw std::runtime_error("SAM @SQ is missing SN");
        begin += 4;
        auto name = text.substr(begin, text.find('\t', begin) - begin);
        if (name.empty() || name == "*") throw std::runtime_error("Invalid SAM reference name");
        dictionary_bytes += sizeof(ReferenceIds::value_type) + 6 * sizeof(void *) + name.size() + 1;
        if (dictionary_bytes > budget - kBlockSize)
          throw std::runtime_error("SAM reference dictionary exceeds the memory budget");
        if (ids.size() == std::numeric_limits<uint32_t>::max())
          throw std::runtime_error("Too many SAM references");
        if (!ids.emplace(std::move(name), static_cast<uint32_t>(ids.size())).second)
          throw std::runtime_error("Duplicate SAM reference in @SQ");
      }
      Write(stdout, text + '\n');
    }
    first = false;
  }
  if (ferror(stdin)) throw std::runtime_error("Cannot read SAM header");
  if (first) Write(stdout, std::string("@HD\tVN:1.6") + kHeaderOrder);
  return {};
}

Block ReadBlock(size_t limit) {
  Block block;
  const auto block_size = std::min(kBlockSize, limit / 4);
  block.text.reserve(block_size + 8192);
  block.text.resize(block_size);
  auto bytes = fread(&block.text[0], 1, block_size, stdin);
  if (ferror(stdin)) throw std::runtime_error("Cannot read SAM input");
  block.text.resize(bytes);
  if (bytes && block.text.back() != '\n') {
    // Finish the final line so parsing threads never need to share a record.
    int next;
    while ((next = getc_unlocked(stdin)) != EOF && next != '\n') {
      if (block.text.size() >= limit)
        throw std::runtime_error("SAM record exceeds the memory budget");
      block.text.push_back(static_cast<char>(next));
    }
    if (ferror(stdin)) throw std::runtime_error("Cannot read SAM input");
    block.text.push_back('\n');
  }
  block.records = std::count(block.text.begin(), block.text.end(), '\n');
  return block;
}

void ParseBlock(Block &block, const ReferenceIds &ids, size_t bucket_width) {
  block.alignments.reserve(block.records);
  const char *record = block.text.data();
  const char *end = record + block.text.size();
  std::string name;
  while (record < end) {
    const auto *newline = static_cast<const char *>(memchr(record, '\n', end - record));
    const auto *qname_end = static_cast<const char *>(memchr(record, '\t', newline - record));
    const auto *flag_end = qname_end ?
        static_cast<const char *>(memchr(qname_end + 1, '\t', newline - qname_end - 1)) : nullptr;
    const auto *name_end = flag_end ?
        static_cast<const char *>(memchr(flag_end + 1, '\t', newline - flag_end - 1)) : nullptr;
    if (!name_end || name_end == flag_end + 1)
      throw std::runtime_error("SAM alignment requires a reference in column 3");
    name.assign(flag_end + 1, name_end);
    uint32_t reference = static_cast<uint32_t>(ids.size());
    if (name != "*") {
      auto entry = ids.find(name);
      if (entry == ids.end())
        throw std::runtime_error("Unknown SAM reference " + name + "; supply the @SQ header (samtools view -h)");
      reference = entry->second;
    }
    const size_t length = newline + 1 - record;
    if (length > std::numeric_limits<uint32_t>::max())
      throw std::runtime_error("SAM alignment is too long");
    block.alignments.push_back({record, static_cast<uint32_t>(length), reference});
    ++block.offsets[reference / bucket_width];
    record = newline + 1;
  }
}

std::vector<Alignment> SortBatch(std::vector<Block> &blocks, const ReferenceIds &ids, int threads) {
  if (blocks.empty()) return {};
  const auto bucket_width = (ids.size() + kBucketCount) / kBucketCount;
  std::vector<std::exception_ptr> errors(blocks.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic) if(threads > 1)
  for (size_t i = 0; i < blocks.size(); ++i) {
    try { ParseBlock(blocks[i], ids, bucket_width); }
    catch (...) { errors[i] = std::current_exception(); }
  }
  for (const auto &error : errors) if (error) std::rethrow_exception(error);

  std::array<size_t, kBucketCount + 1> boundaries{};
  size_t count = 0;
  for (size_t bucket = 0; bucket < kBucketCount; ++bucket) {
    for (auto &block : blocks) {
      const auto size = block.offsets[bucket];
      block.offsets[bucket] = count;
      count += size;
    }
    boundaries[bucket + 1] = count;
  }
  std::vector<Alignment> sorted(count);
#pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
  for (size_t i = 0; i < blocks.size(); ++i) {
    auto &block = blocks[i];
    for (const auto &alignment : block.alignments)
      sorted[block.offsets[alignment.reference / bucket_width]++] = alignment;
    std::vector<Alignment>().swap(block.alignments);
  }
#pragma omp parallel for num_threads(threads) schedule(dynamic) if(threads > 1)
  for (size_t bucket = 0; bucket < kBucketCount; ++bucket) {
    kmlib::kmsort(sorted.begin() + boundaries[bucket], sorted.begin() + boundaries[bucket + 1]);
  }
  return sorted;
}

struct CloseFile {
  void operator()(FILE *file) const { fclose(file); }
};

using Run = std::unique_ptr<FILE, CloseFile>;

Run OpenRun(const std::string &scratch) {
  std::string name = scratch + "/klong-refsort-XXXXXX";
  const int fd = mkstemp(&name[0]);
  if (fd < 0)
    throw std::runtime_error("Cannot create reference-sort scratch file: " + std::string(std::strerror(errno)));
  // Removing the name immediately also cleans up interrupted pipeline runs.
  if (unlink(name.c_str()) != 0) {
    const int error = errno;
    close(fd);
    throw std::runtime_error("Cannot unlink reference-sort scratch file: " + std::string(std::strerror(error)));
  }
  Run file(fdopen(fd, "w+b"));
  if (!file) {
    close(fd);
    throw std::runtime_error("Cannot open reference-sort scratch stream");
  }
  return file;
}

void RewindRun(FILE *file) {
  if (fflush(file) != 0 || fseeko(file, 0, SEEK_SET) != 0)
    throw std::runtime_error("Cannot rewind reference-sort scratch stream");
}

struct Group {
  uint32_t reference;
  uint64_t bytes;
};

void WriteGroup(FILE *file, const Group &group) {
  Write(file, &group.reference, sizeof(group.reference));
  Write(file, &group.bytes, sizeof(group.bytes));
}

bool ReadGroup(FILE *file, Group &group) {
  const auto bytes = fread(&group.reference, 1, sizeof(group.reference), file);
  if (bytes == 0 && feof(file) && !ferror(file)) return false;
  if (bytes != sizeof(group.reference) ||
      fread(&group.bytes, 1, sizeof(group.bytes), file) != sizeof(group.bytes))
    throw std::runtime_error("Cannot read reference-sort scratch group");
  return true;
}

void WriteRun(FILE *file, const std::vector<Alignment> &sorted) {
  for (size_t start = 0, end; start < sorted.size(); start = end) {
    Group group{sorted[start].reference, 0};
    for (end = start; end < sorted.size() && sorted[end].reference == group.reference; ++end)
      group.bytes += sorted[end].length;
    WriteGroup(file, group);
    for (size_t i = start; i < end; ++i) Write(file, sorted[i].line, sorted[i].length);
  }
  RewindRun(file);
}

void MergeRuns(const std::vector<Run> &runs, FILE *output, bool keep_headers) {
  struct Entry {
    Group group;
    size_t run;
    bool operator<(const Entry &other) const {
      return group.reference == other.group.reference ? run > other.run : group.reference > other.group.reference;
    }
  };
  std::priority_queue<Entry> queue;
  for (size_t i = 0; i < runs.size(); ++i) {
    Entry entry{{}, i};
    if (ReadGroup(runs[i].get(), entry.group)) queue.push(entry);
  }
  std::vector<char> buffer(256 * 1024);
  while (!queue.empty()) {
    auto entry = queue.top();
    queue.pop();
    auto *source = runs[entry.run].get();
    if (keep_headers) WriteGroup(output, entry.group);
    for (auto remaining = entry.group.bytes; remaining;) {
      const auto bytes = std::min<uint64_t>(remaining, buffer.size());
      if (fread(buffer.data(), 1, bytes, source) != bytes)
        throw std::runtime_error("Cannot read reference-sort scratch alignments");
      Write(output, buffer.data(), bytes);
      remaining -= bytes;
    }
    if (ReadGroup(source, entry.group)) queue.push(entry);
  }
}

class SpillRuns {
 public:
  explicit SpillRuns(const std::string &directory) : directory_(directory) {}

  void Add(const std::vector<Alignment> &sorted) {
    auto run = OpenRun(directory_);
    WriteRun(run.get(), sorted);
    ++count_;
    for (size_t level = 0;; ++level) {
      if (levels_.size() == level) levels_.emplace_back();
      auto &runs = levels_[level];
      runs.push_back(std::move(run));
      if (runs.size() < kMergeFanIn) return;

      // Compact full levels to bound descriptors even with very many spills.
      run = OpenRun(directory_);
      MergeRuns(runs, run.get(), true);
      RewindRun(run.get());
      runs.clear();
    }
  }

  void Write() {
    std::vector<Run> remaining;
    for (auto &level : levels_)
      for (auto &run : level) remaining.push_back(std::move(run));
    MergeRuns(remaining, stdout, false);
  }

  size_t count() const { return count_; }

 private:
  const std::string &directory_;
  std::vector<std::vector<Run>> levels_;
  size_t count_ = 0;
};

void ReferenceSort(int threads, size_t budget, const std::string &scratch) {
  static char stdout_buffer[kMiB];
  setvbuf(stdout, stdout_buffer, _IOFBF, sizeof(stdout_buffer));
  ReferenceIds ids;
  size_t dictionary_bytes = 0;
  auto first = ReadHeader(ids, budget, dictionary_bytes);
  const auto available = budget - dictionary_bytes;
  std::vector<Block> blocks;
  size_t used = 0;
  SpillRuns spills(scratch);
  Block block;
  block.text = std::move(first);
  block.records = !block.text.empty();
  for (;; block = ReadBlock(available)) {
    if (block.text.empty()) {
      if (feof(stdin)) break;
      continue;
    }
    const auto storage = block.Storage();
    if (storage > available)
      throw std::runtime_error("SAM alignment block exceeds the memory budget");
    if (used > available - storage) {
      spills.Add(SortBatch(blocks, ids, threads));
      blocks.clear();
      used = 0;
    }
    used += storage;
    blocks.push_back(std::move(block));
  }
  if (spills.count()) {
    if (!blocks.empty()) spills.Add(SortBatch(blocks, ids, threads));
    blocks.clear();
    spills.Write();
  } else {
    for (const auto &record : SortBatch(blocks, ids, threads))
      Write(stdout, record.line, record.length);
  }
  if (fflush(stdout) != 0) throw std::runtime_error("Cannot flush sorted SAM");
  std::fprintf(stderr, "refsort: %d threads, %zu MiB budget, %zu references, %zu spilled runs\n",
               threads, budget / kMiB, ids.size(), spills.count());
}

const char kUsage[] = "Usage: klong refsort [-t threads] [--memory-mib MiB] [--tmp-dir DIR]\n"
                      "Read SAM with @SQ records on stdin and write reference-grouped SAM to stdout.\n"
                      "Defaults: 1 thread, the smaller of 60 GiB and available memory, TMPDIR or /tmp.\n"
                      "--memory-mib can lower the total working budget (8 to 61440 MiB).\n";

uint64_t HostAvailableMiB() {
  std::ifstream meminfo("/proc/meminfo");
  std::string key;
  while (meminfo >> key) {
    uint64_t kib;
    if (key == "MemAvailable:" && meminfo >> kib) return kib / 1024;
    meminfo.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
  }
  const long pages = sysconf(_SC_AVPHYS_PAGES);
  const long page_size = sysconf(_SC_PAGESIZE);
  if (pages < 0 || page_size <= 0) throw std::runtime_error("Cannot determine available memory");
  return static_cast<uint64_t>(pages) * page_size / kMiB;
}

uint64_t CgroupAvailableMiB(uint64_t available) {
  std::ifstream membership("/proc/self/cgroup");
  std::string line;
  while (std::getline(membership, line) && line.compare(0, 4, "0::/") != 0) {}
  if (!membership || line.find("/../") != std::string::npos) return available;

  const std::string mount = "/sys/fs/cgroup";
  auto group = mount + line.substr(3);
  if (group.back() == '/') group.pop_back();
  // An ancestor may have a limit even when the process's own cgroup is unlimited.
  for (;;) {
    uint64_t maximum, current;
    std::ifstream limit(group + "/memory.max"), usage(group + "/memory.current");
    if (limit >> maximum && usage >> current) {
      const auto remaining = maximum > current ? maximum - current : 0;
      available = std::min(available, remaining / kMiB);
    }
    if (group == mount) break;
    group.resize(group.find_last_of('/'));
  }
  return available;
}

size_t ReadNumber(const std::string &value) {
  if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
    throw std::runtime_error("Expected a positive integer: " + value);
  const auto number = std::stoull(value);
  if (!number || number > std::numeric_limits<size_t>::max())
    throw std::runtime_error("Integer out of range: " + value);
  return number;
}

}  // namespace

int main_reference_sort(int argc, char **argv) {
  try {
    int threads = 1;
    size_t budget_mib = kMaxMemoryMiB;
    const auto *tmp = std::getenv("TMPDIR");
    std::string scratch = tmp && *tmp ? tmp : "/tmp";
    for (int i = 1; i < argc; ++i) {
      const std::string option = argv[i];
      if (option == "-h" || option == "--help") {
        std::fputs(kUsage, stdout);
        return 0;
      }
      if (option != "-t" && option != "--memory-mib" && option != "--tmp-dir")
        throw std::runtime_error("Unknown option: " + option);
      if (++i == argc) throw std::runtime_error("Missing argument for " + option);
      if (option == "-t") {
        threads = std::min<size_t>(ReadNumber(argv[i]), std::max(1, omp_get_num_procs()));
      } else if (option == "--memory-mib") {
        auto mib = ReadNumber(argv[i]);
        if (mib < 8 || mib > kMaxMemoryMiB)
          throw std::runtime_error("--memory-mib must be between 8 and 61440 MiB");
        budget_mib = mib;
      } else {
        scratch = argv[i];
      }
    }
    budget_mib = std::min<uint64_t>(budget_mib, CgroupAvailableMiB(HostAvailableMiB()));
    if (budget_mib < 8) throw std::runtime_error("Available memory is below the minimum 8 MiB budget");
    if (budget_mib > std::numeric_limits<size_t>::max() / kMiB)
      throw std::runtime_error("Memory budget exceeds the address space; use a smaller --memory-mib");
    ReferenceSort(threads, budget_mib * kMiB, scratch);
    return 0;
  } catch (const std::exception &error) {
    std::fprintf(stderr, "refsort: %s\n", error.what());
    return 1;
  }
}
