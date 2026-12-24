#include "platform.h"
#include "end_anchors.h"

#include <algorithm>
#include <bzlib.h>
#include <chrono>
#include <cmath>
#include <ctime>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sched.h>
#include <signal.h>
#include <sstream>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#include <zlib.h>
#include "assembly/anchor_paths.h"
#include "definitions.h"
#include "minimap2/minimap.h"

#ifndef KLONG_LEGACY_COUNTER_DEFAULT
extern "C" const unsigned char klong_ggcat_begin[], klong_ggcat_end[];
#endif

namespace native {
namespace {
using Args = std::vector<std::string>;
constexpr char kEndmapVersion[] = "endmap-v2";
constexpr char kLocalWalkVersion[] = "local-end-walk-v5";
constexpr char kPairedFlashLibraryCheckpoint[] = "read-library-flash-paired-v1";
template <typename T> std::string number(T value) { std::ostringstream out; out << value; return out.str(); }
std::vector<std::string> split(const std::string &value, char separator = ',') {
  std::vector<std::string> result; std::stringstream stream(value); std::string item;
  while (std::getline(stream, item, separator)) {
    if (item.empty()) throw Error("Empty item in list: " + value);
    result.push_back(item);
  }
  if (result.empty() || value.back() == separator) throw Error("Empty list item: " + value);
  return result;
}
int integer(const std::string &value) {
  size_t used; long long result;
  try { result = std::stoll(value, &used); } catch (...) { throw Error("Invalid integer: " + value); }
  if (used != value.size() || result < std::numeric_limits<int>::min() || result > std::numeric_limits<int>::max())
    throw Error("Invalid integer: " + value);
  return static_cast<int>(result);
}
uint64_t lighter_genome_size(const std::string &value) {
  const char *error = "Lighter genome size must be a positive integer in bases";
  if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos) throw Error(error);
  uint64_t result;
  try { result = std::stoull(value); } catch (...) { throw Error(error); }
  if (!result || result > std::numeric_limits<uint64_t>::max() / 2) throw Error(error);
  return result;
}
double real(const std::string &value) {
  size_t used; double result;
  try { result = std::stod(value, &used); } catch (...) { throw Error("Invalid number: " + value); }
  if (used != value.size() || !std::isfinite(result)) throw Error("Invalid number: " + value);
  return result;
}
int cpu_count() {
  cpu_set_t set;
  if (sched_getaffinity(0, sizeof(set), &set) == 0) return std::max(1, CPU_COUNT(&set));
  return std::max<long>(1, sysconf(_SC_NPROCESSORS_ONLN));
}
struct Options {
  std::string out_dir, temp_dir, out_prefix, presets;
#ifdef KLONG_LEGACY_COUNTER_DEFAULT
  std::string count_backend = "legacy";
#else
  std::string count_backend = "ggcat";
#endif
  std::string merge_index = "hash";
  std::string merge_dedup = "sort";
  double merge_sort_memory = 128;
  double memory = 0.9, merge_similar = 0.95, prune_depth = 2,
         disconnect_ratio = 0.1, low_local_ratio = 0.2, flash_max_mismatch_density = 0.25;
  int min_contig_len = 500, assembly_min_contig_len = 200,
      k_min = 21, k_max = 141, k_step = 10, min_count = 2,
      max_tip_len = -1, bubble_level = 2, merge_len = 20, prune_level = 2,
      num_cpu_threads = 0, cleaning_rounds = 5, mem_flag = 1,
      flash_min_overlap = 10, flash_max_overlap = 65, flash_phred_offset = 33, flash_min_workers = 2;
  bool test_mode = false, continue_mode = false, force_overwrite = false,
       auto_k = true, set_list_by_min_max_step = false,
       no_local = false, keep_tmp_files = false, kmin_1pass = false,
       debug_assembly = false, merge_pairs = true, verbose = false, hw_accel = true;
  std::vector<int> k_list{21, 29, 39, 59, 79, 99, 119, 141};
  std::vector<int> initial_k_list, extension_k_list, flanking_k_list;
  bool scaffold = true;
  int scaffold_before_k = 0;
  bool scaffold_extend_local = false, scaffold_bridge_local = true;
  std::string scaffold_depth = "mhm2";
  std::vector<int> scaffold_k_list{95, 47, 31};
  bool legacy_k_list = false;
  bool initial_k_list_set = false, flanking_k_list_set = false;
  bool flanking_consensus_only = true;
  bool local_extension = true;
  bool extension_sdbg = true;
  bool extension_consensus = true;
  std::string extension_consensus_mapper = "local-consensus";
  int recruit_max_reads_per_end = 0;
  bool recruit_keep_all = false;
  std::string endmap_consensus_input = "stream";
  bool endmap_flanking_consensus = true;
  bool pooled_flanking_consensus = false;
  bool samtools_consensus = true;
  bool lighter = false;
  int lighter_k = 17;
  uint64_t lighter_genome_bases = 5000000;
  double lighter_alpha = 0;
  bool lighter_auto_genome = false;
  bool no_debug_first_flanking_consensus = false;
  bool flanking_end_anchors = false;
  bool flanking_stitched_anchors = false;
  bool initial_end_anchors = false;
  bool anchor_graph_report = false;
  bool anchor_graph_thread = false;
  int anchor_max_mismatches = -1;
  int anchor_min_identity = 0;
  Args pe1, pe2, pe12, se;
  NLOHMANN_DEFINE_TYPE_INTRUSIVE_WITH_DEFAULT(Options, out_dir, temp_dir, out_prefix, presets, count_backend, merge_index,
      merge_dedup, merge_sort_memory,
      memory, merge_similar, prune_depth, disconnect_ratio, low_local_ratio,
      flash_max_mismatch_density, min_contig_len, k_min, k_max, k_step, min_count,
      max_tip_len, bubble_level, merge_len, prune_level, num_cpu_threads, cleaning_rounds,
      mem_flag, flash_min_overlap, flash_max_overlap, flash_phred_offset, flash_min_workers, test_mode,
      auto_k, set_list_by_min_max_step, no_local, keep_tmp_files, kmin_1pass,
      debug_assembly, merge_pairs, lighter, lighter_k, lighter_genome_bases, verbose, hw_accel, k_list,
      initial_k_list, extension_k_list,
      flanking_k_list, legacy_k_list, initial_k_list_set, flanking_k_list_set,
      flanking_consensus_only, no_debug_first_flanking_consensus, flanking_end_anchors, flanking_stitched_anchors,
      initial_end_anchors, anchor_graph_report,
      anchor_graph_thread, anchor_max_mismatches, anchor_min_identity, pe1, pe2, pe12, se)
};
Json saved_options(const Options &options) {
  Json saved = options;
  saved["scaffold"] = options.scaffold;
  saved["scaffold_before_k"] = options.scaffold_before_k;
  saved["scaffold_depth"] = options.scaffold_depth;
  saved["scaffold_extend_local"] = options.scaffold_extend_local;
  saved["scaffold_bridge_local"] = options.scaffold_bridge_local;
  saved["scaffold_k_list"] = options.scaffold_k_list;
  saved["assembly_min_contig_len"] = options.assembly_min_contig_len;
  saved["local_extension"] = options.local_extension;
  saved["extension_sdbg"] = options.extension_sdbg;
  saved["extension_consensus"] = options.extension_consensus;
  saved["extension_consensus_mapper"] = options.extension_consensus_mapper;
  saved["recruit_max_reads_per_end"] = options.recruit_max_reads_per_end;
  saved["recruit_keep_all"] = options.recruit_keep_all;
  saved["endmap_consensus_input"] = options.endmap_consensus_input;
  saved["endmap_flanking_consensus"] = options.endmap_flanking_consensus;
  saved["pooled_flanking_consensus"] = options.pooled_flanking_consensus;
  saved["samtools_consensus"] = options.samtools_consensus;
  saved["lighter_alpha"] = options.lighter_alpha;
  saved["lighter_auto_genome"] = options.lighter_auto_genome;
  return saved;
}
struct AssemblyPreset {
  const char *description;
  int initial_k;
  std::vector<int> extension, flanking;
};

const AssemblyPreset assembly_presets[] = {
    {"Normal datasets", 51, {21, 31, 41}, {61, 81, 101, 121, 141}},
    {"Large or complex datasets (default)", 61, {21, 31, 41}, {81, 101, 121, 141}},
    {"Reads shorter than 100 nt", 51, {21, 31, 41}, {61, 75, 95}},
};
const auto &default_assembly_preset = assembly_presets[1];

std::string workflow_help() {
  std::ostringstream out;
  out << R"(Klong native C++ workflow (no Python runtime required)
Usage: klong [options] {-1 mates1 -2 mates2 | --12 interleaved | -r reads}

Inputs (repeatable, comma-separated; FASTA/FASTQ, plain/gzip/bzip2):
  -1 FILES  -2 FILES            Paired-end libraries
  --12 FILES                   Interleaved paired-end libraries
  -r, --read FILES             Single-end libraries

Lighter:
  --lighter / --no-lighter     Correct FASTQ before FLASH or library creation [off in all presets]
  -K KMER GENOME_SIZE          Infer the sampling rate [default when enabled: 17 5000000]
  -k KMER GENOME_SIZE|auto ALPHA  Set a fixed Lighter sampling rate

FLASH:
  --merge-pairs                Merge paired FASTQ before binary-library creation [on]
  --no-merge-pairs             Skip FLASH and keep separate mates (also for paired FASTA)
  --flash-min-workers N        Minimum FLASH workers per library, capped by -t [2]
  --flash-min-overlap N        Minimum overlap [10]
  --flash-max-overlap N        Overlap scoring length [65]
  --flash-max-mismatch-density X  Mismatch density [0.25]
  --flash-phred-offset N       Quality offset, 33 or 64 [33]

Contig-end extension:
  --local-extension            Extend contig ends with local assembly, then assemble an SdBG [default]
  --extension-consensus        Add read-based contig-end extensions [default with FLASH]
  --no-extension-consensus     Disable recruited graph walks and overhang consensus in extension
  --extension-consensus-mapper local|local-consensus|endmap|minimap2  End extension method [local-consensus]
  --recruit-max-reads-per-end N  Cap local recruitment per end [0, unlimited per end]
  --recruit-keep-all           Disable the three-per-overlap-length recruitment limit
  --endmap-consensus-input stream|bam  Pipe Endmap SAM directly to refsort or retain a BAM checkpoint [stream]
  --endmap-flanking-consensus   Extend ends from flanking assemblies below k100 [default]
  --no-endmap-flanking-consensus  Disable these later flanking end extensions
  --pooled-flanking-consensus  Extend pooled contig ends before the first flanking graph [off]
  --no-pooled-flanking-consensus  Disable end extension on the first pooled graph
  --no-debug-first-flanking-consensus  Skip first-round mapping when using Minimap2 consensus
  --no-local                   Disable read-based consensus and local assembly

Assembly:
  --initial-k N                Set the initial assembly k-mer size (odd, 15-255)
  --initial-end-anchors        Use end anchors during multi-k initial assembly [off by default]
  --extension-k-list LIST      Set the k-mer list for separate cut-out rounds
  --flanking-k-list LIST       Override the flanking k-mer list
  --flanking-consensus-only    Skip iterative read edges through flanking k100 [default]
  --flanking-read-edges        Include iterative edges in lower-k flanking and Minimap2 extension
  --samtools-consensus        Use Minimap2 with sorted BAM consensus
  --no-samtools-consensus     Use Minimap2 with unsorted SAM consensus
  --flanking-end-anchors       Use separate 290 nt ends and restore saved contigs before the last round
  --flanking-stitched-anchors  Opt into the older stitched-anchor workflow
  --anchor-graph-report        Report exact paths in the cleaned SdBG without changing restoration
  --anchor-graph-thread        Opt into threaded contigs for stitched-anchor restoration
  --no-anchor-graph-thread     In anchor mode, restore from raw SdBG unitigs [default]
  --anchor-max-mismatches N    Report short-seed matches; allow N substitutions in a full anchor (0-8)
  --anchor-min-identity PCT    Enable gapped flanking alignment at this minimum identity (e.g. 30)
  --k-list LIST                Legacy shared list: initial assembly k<=60, flanking all
  --k-min N --k-max N --k-step N  Override k-list; odd k, even step <=28
  --min-count N                Minimum edge multiplicity [2]
  --count-backend ggcat|legacy Initial read counter [ggcat in bundled builds]
  --merge-index fm|hash       Accepted for legacy option compatibility
  --merge-dedup bloom|sort    Accepted for legacy option compatibility
  --merge-sort-memory X       Reduced-edge sort record buffers in MiB [128]
  --min-contig-len N           Minimum exported contig and scaffold length [500 nt]
  --scaffold, --no-scaffold    Build a separate scaffolds FASTA after contigging [on]
  --scaffold-before-k N        Scaffold and extend ends by consensus before flanking k=N [0 off]
  --scaffold-k-list LIST       Decreasing odd scaffold seed lengths [95,47,31]
  --scaffold-depth MODE        Depth filter: mhm2 [default] or multiplicity
  --scaffold-extend-local      Extend parents with matching local tails before scaffolding
  --no-scaffold-extend-local   Skip local tail extension [default]
  --scaffold-bridge-local      Use local sequence for read-supported gaps [default]
  --no-scaffold-bridge-local   Skip local bridging
  --kmin-1pass --no-hw-accel
  --bubble-level N             Bubble cleaning intensity [2]
  --merge-level LENGTH,SIM     Complex bubble merging [20,0.95]
  --prune-level N --prune-depth X  [2,2]
  --disconnect-ratio X --low-local-ratio X  [0.1,0.2]
  --max-tip-len N --cleaning-rounds N --debug-assembly
  --presets 1|2|3              Select a k-mer schedule
)";
  for (size_t i = 0; i < sizeof(assembly_presets) / sizeof(assembly_presets[0]); ++i) {
    const auto &preset = assembly_presets[i];
    out << "      " << i + 1 << "  " << preset.description
        << "\n         Initial assembly k" << preset.initial_k
        << "   Extension " << Json(preset.extension).dump()
        << "   Flanking " << Json(preset.flanking).dump() << '\n';
  }
  out << R"(
Resources and output:
  -t, --num-cpu-threads N      [available logical CPUs]
  -m, --memory X               Bytes, or physical-memory fraction [0.9]
  --mem-flag N                 Counting and graph builder memory mode [1]
  -o, --out-dir DIR            [./klong_out]
  --out-prefix NAME --tmp-dir DIR --keep-tmp-files
  --continue                   Resume checkpoints; explicit options override saved values
  --force --verbose --test --no-human-readable-output
  -h, --help  -v, --version

Use --initial-k to override the preset's initial assembly k. Extension and
flanking follow their own lists with adjacent steps of at most 40.
Phase-specific options override the shared list for that phase.
With paired-read FLASH exports, consensus recruitment keeps up to three reads
per end and overlap length. The default local-consensus method joins the initial
consensus tails to the contigs before local assembly. Later rounds pass consensus
as a separate graph input. Use local to select k-mer walks. The first flanking
graph uses a pool of the main contigs.
BAM modes use bundled SAMtools by default.
Flanking assembles the pooled contigs and uses read-local assembly between
SdBG rounds. Flanking rounds above
k100 also use iterative read edges.
The final executable contains the assembly core, Lighter, FLASH, Minimap2,
and optional pigz; gzip fallback uses zlib.
Native checkpoints are separate from legacy Python checkpoints. Use a fresh
output directory when switching from the legacy driver.
)";
  return out.str();
}

Options parse(int argc, char **argv, Options opt = {}, bool warn_deprecated = true) {
  if (argc == 1) throw Error(workflow_help());
  Args pe1, pe2, pe12, se;
  bool preset_requested = false, shared_list_requested = false;
  bool initial_list_requested = false, extension_list_requested = false, flanking_list_requested = false;
  bool consensus_mapper_requested = false, endmap_input_requested = false;
  for (int i = 1; i < argc; ++i) {
    std::string key = argv[i], attached;
    if (key.compare(0, 2, "--") == 0) {
      auto position = key.find('=');
      if (position != std::string::npos) { attached = key.substr(position + 1); key.resize(position); }
    } else if (key.size() > 2 && key[0] == '-') { attached = key.substr(2); key.resize(2); }
    if (key == "--reduction-k-list") key = "--initial-k-list";
    if (key == "--reduction-end-anchors") key = "--initial-end-anchors";
    auto value = [&]() {
      if (!attached.empty()) { std::string result = attached; attached.clear(); return result; }
      if (++i >= argc) throw Error("Missing value for " + key);
      return std::string(argv[i]);
    };
    auto inputs = [&](Args &dest) { for (const auto &path : split(value())) dest.push_back(absolute(path)); };
    if (key == "-h" || key == "--help") { std::cout << workflow_help(); std::exit(0); }
    else if (key == "-v" || key == "--version") { std::cout << "Klong " PACKAGE_VERSION " (native)\n"; std::exit(0); }
    else if (key == "-1") inputs(pe1);
    else if (key == "-2") inputs(pe2);
    else if (key == "--12") inputs(pe12);
    else if (key == "-r" || key == "--read") inputs(se);
    else if (key == "-o" || key == "--out-dir") opt.out_dir = absolute(value());
    else if (key == "--tmp-dir") opt.temp_dir = absolute(value());
    else if (key == "--out-prefix") opt.out_prefix = value();
    else if (key == "--presets") {
      opt.presets = value();
      if (opt.presets != "1" && opt.presets != "2" && opt.presets != "3")
        throw Error("--presets must be 1, 2, or 3 (received " + opt.presets + ")");
      preset_requested = true;
    }
    else if (key == "--merge-index") {
      opt.merge_index = value();
      if (opt.merge_index != "fm" && opt.merge_index != "hash") throw Error("--merge-index must be fm or hash");
    }
    else if (key == "--merge-dedup") {
      opt.merge_dedup = value();
      if (opt.merge_dedup != "bloom" && opt.merge_dedup != "sort") throw Error("--merge-dedup must be bloom or sort");
    }
    else if (key == "--merge-sort-memory") {
      opt.merge_sort_memory = real(value());
      if (opt.merge_sort_memory < 0.0625 || opt.merge_sort_memory > 1048576)
        throw Error("--merge-sort-memory must be between 0.0625 and 1048576 MiB");
    }
    else if (key == "-t" || key == "--num-cpu-threads") opt.num_cpu_threads = integer(value());
    else if (key == "-m" || key == "--memory") opt.memory = real(value());
    else if (key == "--min-contig-len") opt.min_contig_len = integer(value());
    else if (key == "--scaffold") opt.scaffold = true;
    else if (key == "--scaffold-before-k") opt.scaffold_before_k = integer(value());
    else if (key == "--no-scaffold") opt.scaffold = false;
    else if (key == "--scaffold-depth") opt.scaffold_depth = value();
    else if (key == "--scaffold-extend-local") {
      opt.scaffold_extend_local = true;
      opt.scaffold_bridge_local = false;
    }
    else if (key == "--no-scaffold-extend-local") opt.scaffold_extend_local = false;
    else if (key == "--scaffold-bridge-local") {
      opt.scaffold_bridge_local = true;
      opt.scaffold_extend_local = false;
    }
    else if (key == "--no-scaffold-bridge-local") opt.scaffold_bridge_local = false;
    else if (key == "--scaffold-k-list") {
      opt.scaffold_k_list.clear();
      for (const auto &k : split(value())) opt.scaffold_k_list.push_back(integer(k));
    }
    else if (key == "--count-backend") opt.count_backend = value();
    else if (key == "--min-count") opt.min_count = integer(value());
    else if (key == "--mem-flag") opt.mem_flag = integer(value());
    else if (key == "--flash-min-workers") opt.flash_min_workers = integer(value());
    else if (key == "--flash-min-overlap") opt.flash_min_overlap = integer(value());
    else if (key == "--flash-max-overlap") opt.flash_max_overlap = integer(value());
    else if (key == "--flash-max-mismatch-density") opt.flash_max_mismatch_density = real(value());
    else if (key == "--flash-phred-offset") opt.flash_phred_offset = integer(value());
    else if (key == "--initial-k") {
      opt.initial_k_list = {integer(value())};
      opt.initial_k_list_set = initial_list_requested = true;
      opt.auto_k = false;
    }
    else if (key == "--initial-k-list" || key == "--extension-k-list" || key == "--flanking-k-list") {
      auto &list = key == "--initial-k-list" ? opt.initial_k_list :
                   key == "--extension-k-list" ? opt.extension_k_list : opt.flanking_k_list;
      if (key == "--initial-k-list") opt.initial_k_list_set = initial_list_requested = true;
      else if (key == "--flanking-k-list") opt.flanking_k_list_set = flanking_list_requested = true;
      else extension_list_requested = true;
      list.clear(); for (const auto &k : split(value())) list.push_back(integer(k));
      if (list.empty()) throw Error(key + " cannot be empty");
      opt.auto_k = false;
    }
    else if (key == "--k-list") {
      shared_list_requested = true;
      opt.legacy_k_list = true;
      opt.k_list.clear(); for (const auto &k : split(value())) opt.k_list.push_back(integer(k));
      std::sort(opt.k_list.begin(), opt.k_list.end()); opt.auto_k = false; opt.set_list_by_min_max_step = false;
    } else if (key == "--k-min" || key == "--k-max" || key == "--k-step") {
      shared_list_requested = true;
      opt.legacy_k_list = true;
      int k = integer(value());
      if (key == "--k-min") opt.k_min = k;
      else if (key == "--k-max") opt.k_max = k;
      else opt.k_step = k;
      opt.auto_k = false; opt.set_list_by_min_max_step = true;
    } else if (key == "--max-tip-len") opt.max_tip_len = integer(value());
    else if (key == "--bubble-level") opt.bubble_level = integer(value());
    else if (key == "--prune-level") opt.prune_level = integer(value());
    else if (key == "--prune-depth") opt.prune_depth = real(value());
    else if (key == "--disconnect-ratio") opt.disconnect_ratio = real(value());
    else if (key == "--low-local-ratio") opt.low_local_ratio = real(value());
    else if (key == "--cleaning-rounds") opt.cleaning_rounds = integer(value());
    else if (key == "--merge-level") {
      auto fields = split(value()); if (fields.size() != 2) throw Error("--merge-level requires LENGTH,SIMILARITY");
      opt.merge_len = static_cast<int>(real(fields[0])); opt.merge_similar = real(fields[1]);
    } else if (key == "--merge-pairs") opt.merge_pairs = true;
    else if (key == "--no-merge-pairs") opt.merge_pairs = false;
    else if (key == "--lighter") opt.lighter = true;
    else if (key == "--no-lighter") opt.lighter = false;
    else if (key == "-k" || key == "-K") {
      opt.lighter_k = integer(value());
      if (opt.lighter_k < 1 || opt.lighter_k > 32) throw Error(key + " k-mer length must be in [1,32]");
      const auto genome = value();
      if (key == "-K" && genome == "auto") throw Error("-K requires a numeric genome size; use -k KMER auto ALPHA");
      opt.lighter_auto_genome = key == "-k" && genome == "auto";
      opt.lighter_genome_bases = opt.lighter_auto_genome ? 5000000 : lighter_genome_size(genome);
      opt.lighter_alpha = key == "-k" ? real(value()) : 0;
      if (key == "-k" && (opt.lighter_alpha <= 0 || opt.lighter_alpha > 1))
        throw Error("-k alpha must be greater than 0 and at most 1");
    }
    else if (key == "--no-local") opt.no_local = true;
    else if (key == "--flanking-consensus-only") opt.flanking_consensus_only = true;
    else if (key == "--local-extension") opt.local_extension = opt.extension_sdbg = true;
    else if (key == "--extension-consensus") {
      opt.local_extension = opt.extension_sdbg = true;
      opt.extension_consensus = opt.samtools_consensus = true;
    }
    else if (key == "--no-extension-consensus") opt.extension_consensus = false;
    else if (key == "--extension-consensus-mapper") {
      opt.extension_consensus_mapper = value();
      consensus_mapper_requested = true;
    }
    else if (key == "--recruit-max-reads-per-end") opt.recruit_max_reads_per_end = integer(value());
    else if (key == "--recruit-keep-all") opt.recruit_keep_all = true;
    else if (key == "--endmap-consensus-input") {
      opt.endmap_consensus_input = value();
      endmap_input_requested = true;
    }
    else if (key == "--endmap-flanking-consensus") opt.endmap_flanking_consensus = true;
    else if (key == "--no-endmap-flanking-consensus") opt.endmap_flanking_consensus = false;
    else if (key == "--pooled-flanking-consensus") opt.pooled_flanking_consensus = true;
    else if (key == "--no-pooled-flanking-consensus") opt.pooled_flanking_consensus = false;
    else if (key == "--samtools-consensus" || key == "--no-samtools-consensus") {
      opt.local_extension = opt.extension_consensus = false;
      opt.samtools_consensus = key == "--samtools-consensus";
    }
    else if (key == "--flanking-read-edges") opt.flanking_consensus_only = false;
    else if (key == "--no-debug-first-flanking-consensus") opt.no_debug_first_flanking_consensus = true;
    else if (key == "--flanking-end-anchors") opt.flanking_end_anchors = true;
    else if (key == "--flanking-stitched-anchors") opt.flanking_stitched_anchors = true;
    else if (key == "--initial-end-anchors") opt.initial_end_anchors = true;
    else if (key == "--anchor-graph-report") opt.anchor_graph_report = true;
    else if (key == "--anchor-graph-thread") opt.anchor_graph_thread = true;
    else if (key == "--no-anchor-graph-thread") opt.anchor_graph_thread = false;
    else if (key == "--anchor-min-identity") {
      opt.anchor_min_identity = integer(value());
      if (opt.anchor_min_identity < 1 || opt.anchor_min_identity > 100)
        throw Error("--anchor-min-identity must be a percentage between 1 and 100");
    }
    else if (key == "--anchor-max-mismatches") {
      opt.anchor_max_mismatches = integer(value());
      if (opt.anchor_max_mismatches < 0 || opt.anchor_max_mismatches > 8)
        throw Error("--anchor-max-mismatches must be between 0 and 8");
    }
    else if (key == "--kmin-1pass") opt.kmin_1pass = true;
    else if (key == "--no-hw-accel") opt.hw_accel = false;
    else if (key == "--keep-tmp-files") opt.keep_tmp_files = true;
    else if (key == "--continue") opt.continue_mode = true;
    else if (key == "--force" || key == "-f") opt.force_overwrite = true;
    else if (key == "--verbose") opt.verbose = true;
    else if (key == "--test") opt.test_mode = true;
    else if (key == "--debug-assembly") opt.debug_assembly = true;
    else if (key == "--no-human-readable-output") {}
    else if (key == "--cpu-only" || key == "--no-low-local" || key == "--use-gpu") {
      if (warn_deprecated) std::cerr << "Ignoring deprecated option " << key << '\n';
    }
    else if (key == "--max-read-len" || key == "--gpu-mem" || key == "-l") {
      value();
      if (warn_deprecated) std::cerr << "Ignoring deprecated option " << key << '\n';
    } else throw Error("Unknown option: " + key);
    if (!attached.empty()) throw Error("Unexpected value for " + key);
  }
  if (!pe1.empty()) opt.pe1 = std::move(pe1);
  if (!pe2.empty()) opt.pe2 = std::move(pe2);
  if (!pe12.empty()) opt.pe12 = std::move(pe12);
  if (!se.empty()) opt.se = std::move(se);
  // Keep fresh commands that explicitly selected an Endmap input mode working.
  if (endmap_input_requested && !consensus_mapper_requested && !opt.continue_mode)
    opt.extension_consensus_mapper = "endmap";
  if (shared_list_requested || preset_requested) {
    opt.initial_k_list_set = initial_list_requested;
    opt.flanking_k_list_set = flanking_list_requested;
    if (!initial_list_requested) opt.initial_k_list.clear();
    if (!flanking_list_requested) opt.flanking_k_list.clear();
  }
  if (preset_requested) {
    if (shared_list_requested)
      throw Error("Numbered presets cannot be combined with --k-list or --k-min/--k-max/--k-step; use phase-specific overrides");
    opt.legacy_k_list = opt.set_list_by_min_max_step = opt.auto_k = false;
    opt.initial_k_list_set = opt.flanking_k_list_set = true;
    const auto &preset = assembly_presets[opt.presets.front() - '1'];
    if (!initial_list_requested) opt.initial_k_list = {preset.initial_k};
    if (!extension_list_requested) opt.extension_k_list = preset.extension;
    if (!flanking_list_requested) opt.flanking_k_list = preset.flanking;
  }
  return opt;
}
struct EarlyTerminate { int k; };

class Driver {
  enum class Phase { InitialAssembly, Extension, Flanking };
  enum class ConsensusMapper { Minimap2, Endmap, LocalConsensus, LocalWalk };
  ConsensusMapper extension_mapper() const {
    if (opt.extension_consensus_mapper == "endmap") return ConsensusMapper::Endmap;
    if (opt.extension_consensus_mapper == "local") return ConsensusMapper::LocalWalk;
    if (opt.extension_consensus_mapper == "local-consensus") return ConsensusMapper::LocalConsensus;
    return ConsensusMapper::Minimap2;
  }
  bool uses_local_recruitment() const {
    const auto mapper = extension_mapper();
    return mapper == ConsensusMapper::LocalWalk || mapper == ConsensusMapper::LocalConsensus;
  }
  static bool local_assembly_round(Phase target_phase, int k) {
    return target_phase == Phase::Flanking && k > 100;
  }
  bool first_flanking_round(Phase target_phase, int k) const {
    return target_phase == Phase::Flanking && k == opt.flanking_k_list.front();
  }
  bool use_consensus(Phase target_phase, int k) const {
    if (opt.no_local || opt.local_extension) return false;
    if (first_flanking_round(target_phase, k)) return !opt.no_debug_first_flanking_consensus;
    return !local_assembly_round(target_phase, k);
  }
  bool use_local_assembly(Phase target_phase, int k) const {
    if (opt.local_extension)
      return !opt.no_local && target_phase == Phase::Flanking && !first_flanking_round(target_phase, k);
    return !opt.no_local && local_assembly_round(target_phase, k) && !use_consensus(target_phase, k);
  }
  bool use_local_input(Phase target_phase, int k) const {
    return use_consensus(target_phase, k) || use_local_assembly(target_phase, k);
  }
  bool can_stream_flanking_consensus() const {
    return !opt.no_local && opt.local_extension && opt.extension_sdbg &&
        opt.extension_consensus && extension_mapper() != ConsensusMapper::Minimap2 &&
        !opt.extension_k_list.empty() && opt.merge_pairs && (!opt.pe1.empty() || !opt.pe12.empty());
  }
  bool joins_initial_consensus() const {
    return extension_mapper() == ConsensusMapper::LocalConsensus && !opt.initial_k_list.empty() &&
        can_stream_flanking_consensus();
  }
  bool use_streaming_flanking_consensus() const {
    return opt.endmap_flanking_consensus && can_stream_flanking_consensus();
  }
  bool use_pooled_flanking_consensus() const {
    return opt.pooled_flanking_consensus && can_stream_flanking_consensus();
  }
  bool use_iterative_edges(Phase target_phase, int from, int to, bool seeding = false) {
    if (seeding && opt.local_extension && !opt.no_local) return false;
    const bool high_k = local_assembly_round(target_phase, to);
    if (!seeding) return high_k || !opt.flanking_consensus_only;
    if (!high_k) return false;
    if (to > from && to - from <= 40) return true;
    log("Skip iterative edges at flanking k = " + number(to) + " from k = " + number(from) +
        ": iterate requires an increasing k step of at most 40");
    return false;
  }
  std::string graph_checkpoint(std::string name, Phase target_phase, int k, bool pooled_consensus = false) const {
    if (pooled_consensus) name += "-with-pooled-consensus";
    else if (first_flanking_round(target_phase, k) && use_consensus(target_phase, k)) name += "-with-first-round-consensus";
    else if (opt.local_extension && use_local_assembly(target_phase, k)) name += "-with-local-assembly";
    else if (local_assembly_round(target_phase, k)) name += "-local-assembly-and-iterative";
    else if (first_flanking_round(target_phase, k)) name += "-without-consensus";
    return name;
  }
  Options opt;
  struct ReadInputs { Args pe1, pe2, pe12, se; };
  ReadInputs reads;
  std::string executable, runtime_directory, input_workspace, pigz, ggcat;
  std::ofstream logfile;
  Json completed = Json::object();
  Json visited = Json::object();
  Phase assembly_phase = Phase::InitialAssembly;
  bool resume_valid = true;
  bool scaffold_only = false;
  uint64_t host_mem = 0;
  std::vector<pid_t> producers;
  Args fifos;
  std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();

  std::string phase() const {
    return assembly_phase == Phase::Flanking ? "flanking/" : assembly_phase == Phase::Extension ? "extension/" : "";
  }
  std::string contig_dir() const { return opt.out_dir + "/intermediate_contigs/" + phase(); }
  std::string contig(int k) const { return contig_dir() + "k" + number(k); }
  std::string graph(int k) const {
    std::string directory = opt.temp_dir + "/" + phase() + "k" + number(k);
    mkdirs(directory); return directory + "/" + number(k);
  }
  std::string initial_assembly_path(int k, const std::string &type) const {
    std::string directory = opt.temp_dir + "/k" + number(k) + "/" + type;
    mkdirs(directory); return directory + "/" + number(k);
  }
  std::string read_count(int k) const { return initial_assembly_path(k, "read_count"); }
  int initial_k() const {
    if (!opt.initial_k_list.empty()) return opt.initial_k_list.front();
    return opt.extension_k_list.empty() ? opt.flanking_k_list.front() : opt.extension_k_list.front();
  }
  std::string lib() const { return opt.temp_dir + "/reads.lib"; }
  std::string flash_library_prefix(size_t i) const {
    return opt.out_dir + "/tmp/flash/library." + number(i);
  }
  std::string ends(int k) const {
    return opt.out_dir + "/tmp/" + phase() + "k" + number(k) + "/k" + number(k) + ".contig_ends.fa";
  }
  std::string seed_ends(int k) const {
    // The following round can use ends(k) for a different assembly.
    return parent(ends(k)) + "/seed/k" + number(k) + ".contig_ends.fa";
  }
  std::string checkpoints() const { return opt.out_dir + "/checkpoints.native.json"; }
  std::string final_path() const {
    return opt.out_dir + "/" + (opt.out_prefix.empty() ? "final" : opt.out_prefix) + ".contigs.fa";
  }
  std::string scaffold_path() const {
    return opt.out_dir + "/" + (opt.out_prefix.empty() ? "final" : opt.out_prefix) + ".scaffolds.fa";
  }
  bool finished() const {
    return exists(opt.out_dir + "/done") && exists(final_path()) &&
           (!opt.scaffold || exists(scaffold_path()));
  }
  void log(const std::string &message, bool console = true) {
    std::time_t now = std::time(nullptr); std::tm stamp; localtime_r(&now, &stamp);
    char formatted[32]; std::strftime(formatted, sizeof(formatted), "%Y-%m-%d %H:%M:%S", &stamp);
    std::string line = std::string(formatted) + " - " + message;
    if (logfile) { logfile << line << '\n'; logfile.flush(); }
    if (console || opt.verbose) std::cerr << line << '\n';
  }
  void core(const Args &arguments, const std::string &message, bool verbose = false,
             const std::string &stdout_path = "", const std::vector<Args> &input_commands = {}) {
    log(message);
    Args command{"--core"}; command.insert(command.end(), arguments.begin(), arguments.end());
    for (const auto &input : input_commands) log("input command " + Json(input).dump(), false);
    log("command " + executable + " " + Json(command).dump(), false);
    logfile.flush();
    run(executable, command, [&](const std::string &line) { log(line, verbose); }, stdout_path, input_commands);
  }
  Args samtools_command(const Args &arguments) const {
#ifdef KLONG_BUNDLED_SAMTOOLS
    Args command{executable, "samtools"};
#else
    Args command{"samtools"};
#endif
    command.insert(command.end(), arguments.begin(), arguments.end());
    return command;
  }
  void samtools(const Args &arguments, const std::string &message) {
    log(message);
    const Args command = samtools_command(arguments);
    const Args args(command.begin() + 1, command.end());
    log("command " + command.front() + " " + Json(args).dump(), false);
    run(command.front(), args, [&](const std::string &line) { log(line); });
  }
  void check_samtools() const {
#ifndef KLONG_BUNDLED_SAMTOOLS
    if (!opt.merge_pairs || opt.no_local ||
        (opt.pe1.empty() && opt.pe12.empty())) return;
    const bool initial_seed = !opt.initial_k_list.empty();
    const bool endmap = opt.local_extension && opt.extension_sdbg && opt.extension_consensus &&
        extension_mapper() == ConsensusMapper::Endmap;
    const bool recruit = opt.local_extension && opt.extension_sdbg && opt.extension_consensus &&
        uses_local_recruitment();
    const bool extension_consensus = !recruit && (endmap ? opt.endmap_consensus_input == "bam" : opt.samtools_consensus) &&
        (!opt.local_extension || opt.extension_consensus) &&
        opt.extension_k_list.size() > (initial_seed ? 0u : 1u);
    const auto first_flanking_transition = opt.flanking_k_list.begin() +
        (initial_seed || !opt.extension_k_list.empty() ? 0 : 1);
    const bool flanking_consensus = (opt.samtools_consensus &&
        std::any_of(first_flanking_transition, opt.flanking_k_list.end(),
            [&](int k) { return use_consensus(Phase::Flanking, k); })) ||
        (endmap && opt.endmap_consensus_input == "bam" &&
         (use_pooled_flanking_consensus() || (use_streaming_flanking_consensus() &&
          opt.flanking_k_list.size() > 1 && opt.flanking_k_list.front() < 100)));
    if (!extension_consensus && !flanking_consensus) return;
    try {
      run("samtools", {"--version"}, [](const std::string &line) { std::cerr << line << '\n'; }, "/dev/null");
    } catch (const Error &error) {
      const auto fallback = endmap ? "Use --endmap-consensus-input stream for direct Endmap consensus. " :
          opt.extension_consensus ? "Use --no-extension-consensus to disable it. " :
              "Use --no-samtools-consensus to use unsorted SAM consensus. ";
      throw Error("BAM consensus requires a working samtools on PATH. " + std::string(fallback) + error.what());
    }
#endif
  }
  void checkpoint(const std::string &name, const Args &outputs, const std::function<void()> &action,
                  const std::function<bool()> &recover = {}) {
    const std::string key = phase() + name;
    if (opt.continue_mode && resume_valid) {
      const auto missing = std::find_if(outputs.begin(), outputs.end(), [](const std::string &path) {
        return !exists(path) || directory(path);
      });
      if (missing == outputs.end()) {
        if (completed.value(key, false)) {
          visited[key] = true;
          log("Reuse native checkpoint: " + key);
          return;
        }
        if (recover && recover()) {
          completed[key] = visited[key] = true;
          atomic_json(checkpoints(), completed);
          log("Recover completed native stage from outputs: " + key);
          return;
        }
      }
      log("Resume at native stage: " + key +
          (missing == outputs.end() ? " (no completion record)" : " (missing " + *missing + ")"));
    }
    if (opt.continue_mode) resume_valid = false;
    // Invalidate the old tail before work starts, so a failed rerun cannot
    // mistake partial files for outputs of an older completed checkpoint.
    completed = visited;
    atomic_json(checkpoints(), completed);
    action();
    for (const auto &path : outputs)
      if (!exists(path) || directory(path)) throw Error("Stage did not produce " + path);
    visited[key] = true;
    completed = visited;
    atomic_json(checkpoints(), completed);
  }
  Args graph_options(int k, const std::string &output, int from = 0) const {
    Args args{"--host_mem", number(host_mem), "--mem_flag", number(opt.mem_flag),
              "--output_prefix", output, "--num_cpu_threads", number(opt.num_cpu_threads),
              "-k", number(k), "--kmer_from", number(from)};
    return args;
  }
  void stop_producers() {
    for (pid_t pid : producers) {
      if (pid <= 0) continue;
      int status;
      if (waitpid(pid, &status, WNOHANG) == 0) {
        // A just-forked producer can still inherit the driver's SIGTERM handler.
        // Abort disposable FIFO writers even in that pre-exec window.
        kill(pid, SIGKILL);
        while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
      }
    }
    producers.clear();
    for (const auto &fifo : fifos) remove_file(fifo);
    fifos.clear();
    if (!input_workspace.empty()) { remove_tree(input_workspace); input_workspace.clear(); }
  }
  void validate() {
    if (opt.set_list_by_min_max_step) {
      if (opt.k_step <= 0 || opt.k_step > 28 || opt.k_step % 2 || opt.k_min > opt.k_max ||
          opt.k_min < 15 || opt.k_max > static_cast<int>(kMaxK) || opt.k_min % 2 == 0 || opt.k_max % 2 == 0)
        throw Error("k-step must be positive/even and <=28, with k-min <= k-max");
      opt.k_list.clear();
      for (int k = opt.k_min; k < opt.k_max; k += opt.k_step) opt.k_list.push_back(k);
      opt.k_list.push_back(opt.k_max);
    }
    if (opt.k_list.empty()) throw Error("k-list cannot be empty");
    for (size_t i = 0; i < opt.k_list.size(); ++i) {
      int k = opt.k_list[i];
      if (k < 15 || k > static_cast<int>(kMaxK) || k % 2 == 0) throw Error("All k values must be odd and in [15,255]");
      if (i && (k <= opt.k_list[i - 1] || k - opt.k_list[i - 1] > 28))
        throw Error("k-list must increase strictly, with adjacent difference <=28");
    }
    opt.k_min = opt.k_list.front(); opt.k_max = opt.k_list.back();
    if (opt.initial_k_list.empty()) {
      if (opt.legacy_k_list) {
        for (int k : opt.k_list) if (k <= 60) opt.initial_k_list.push_back(k);
      } else opt.initial_k_list = {default_assembly_preset.initial_k};
    }
    if (opt.flanking_k_list.empty())
      opt.flanking_k_list = opt.legacy_k_list ? opt.k_list : default_assembly_preset.flanking;
    if (!opt.continue_mode && !opt.legacy_k_list && !opt.initial_k_list_set && !opt.flanking_k_list_set &&
        opt.extension_k_list.empty() && !opt.flanking_end_anchors && !opt.flanking_stitched_anchors)
      opt.extension_k_list = default_assembly_preset.extension;
    auto check_list = [&](const std::vector<int> &list, const std::string &name, int max_step) {
      for (size_t i = 0; i < list.size(); ++i) {
        int k = list[i];
        if (k < 15 || k > static_cast<int>(kMaxK) || k % 2 == 0)
          throw Error(name + " values must be odd and in [15,255]");
        if (i && (k <= list[i - 1] || k - list[i - 1] > max_step))
          throw Error(name + " must increase strictly, with adjacent difference <=" + number(max_step));
      }
    };
    if (opt.no_local) {
      opt.scaffold_bridge_local = false;
      opt.scaffold_extend_local = false;
    }
    if (opt.scaffold_depth != "multiplicity" && opt.scaffold_depth != "mhm2")
      throw Error("--scaffold-depth must be multiplicity or mhm2");
    if (opt.scaffold_k_list.empty()) throw Error("--scaffold-k-list cannot be empty");
    int last_seed = 256;
    for (int k : opt.scaffold_k_list) {
      if (k < 15 || k >= last_seed || k % 2 == 0)
        throw Error("--scaffold-k-list requires strictly decreasing odd values in [15,255]");
      last_seed = k;
    }
    check_list(opt.initial_k_list, "initial assembly k", 28);
    check_list(opt.extension_k_list, "extension-k-list", 40);
    check_list(opt.flanking_k_list, "flanking-k-list", 40);
    if (opt.scaffold_before_k) {
      const auto &ks = opt.flanking_k_list;
      if (ks.size() < 2 || std::find(ks.begin() + 1, ks.end(), opt.scaffold_before_k) == ks.end())
        throw Error("--scaffold-before-k needs a non-first k in --flanking-k-list");
      if (!can_stream_flanking_consensus() || extension_mapper() == ConsensusMapper::LocalWalk)
        throw Error("--scaffold-before-k needs paired FLASH inputs, extension SdBG and local-consensus or endmap");
    }
    if (!opt.extension_k_list.empty()) {
      if (opt.flanking_stitched_anchors)
        throw Error("--extension-k-list cannot be used with --flanking-stitched-anchors");
      opt.flanking_end_anchors = true;
    }
    if (opt.flanking_end_anchors && opt.flanking_stitched_anchors)
      throw Error("Choose either --flanking-end-anchors or --flanking-stitched-anchors");
    if (opt.anchor_graph_report && !opt.flanking_stitched_anchors && !opt.initial_end_anchors)
      throw Error("--anchor-graph-report requires --flanking-stitched-anchors or --initial-end-anchors");
    if (opt.flanking_end_anchors && !opt.initial_end_anchors &&
        (opt.anchor_graph_thread || opt.anchor_max_mismatches >= 0))
      throw Error("Anchor matching options require --flanking-stitched-anchors or --initial-end-anchors");
    if (opt.anchor_min_identity && (!opt.flanking_stitched_anchors || opt.anchor_graph_thread || opt.anchor_max_mismatches >= 0))
      throw Error("--anchor-min-identity requires raw --flanking-stitched-anchors without --anchor-max-mismatches");
    if (opt.min_count <= 0 || opt.min_contig_len < 0 || opt.assembly_min_contig_len < 0)
      throw Error("Invalid minimum count/contig length");
    if (opt.extension_consensus_mapper != "minimap2" && opt.extension_consensus_mapper != "endmap" &&
        !uses_local_recruitment())
      throw Error("--extension-consensus-mapper must be local, local-consensus, endmap, or minimap2");
    if (opt.recruit_max_reads_per_end < 0)
      throw Error("--recruit-max-reads-per-end must be nonnegative");
    if (opt.endmap_consensus_input != "stream" && opt.endmap_consensus_input != "bam")
      throw Error("--endmap-consensus-input must be stream or bam");
    if (opt.count_backend != "ggcat" && opt.count_backend != "legacy")
      throw Error("--count-backend must be ggcat or legacy");
    if (opt.min_count == 1 && opt.count_backend == "legacy") opt.kmin_1pass = true;
    if (opt.memory <= 0 || !std::isfinite(opt.memory)) throw Error("Memory must be positive");
    if (opt.memory < 1) {
      long pages = sysconf(_SC_PHYS_PAGES), page_size = sysconf(_SC_PAGESIZE);
      if (pages <= 0 || page_size <= 0) throw Error("Cannot detect physical memory; pass a byte count with -m");
      host_mem = static_cast<uint64_t>(std::floor(opt.memory * pages * page_size));
    } else {
      if (opt.memory > static_cast<double>(std::numeric_limits<int64_t>::max())) throw Error("Memory byte count too large");
      host_mem = static_cast<uint64_t>(opt.memory);
    }
    if (!host_mem) throw Error("Memory byte count must be at least one");
    if (opt.num_cpu_threads < 0) throw Error("Thread count cannot be negative");
    if (opt.num_cpu_threads == 0 || opt.num_cpu_threads > cpu_count()) opt.num_cpu_threads = cpu_count();
    if (opt.prune_level < 0 || opt.prune_level > 3 || opt.merge_len < 0 ||
        opt.merge_similar < 0 || opt.merge_similar > 1 || opt.disconnect_ratio < 0 ||
        opt.disconnect_ratio > .5 || opt.low_local_ratio <= 0 || opt.low_local_ratio > .5 ||
        opt.cleaning_rounds <= 0) throw Error("Invalid assembly cleaning parameters");
    opt.bubble_level = std::max(0, std::min(2, opt.bubble_level));
    if (opt.prune_depth < 0 && opt.prune_level < 3) opt.prune_depth = opt.min_count;
    if (opt.flash_min_workers < 1) throw Error("--flash-min-workers must be at least 1");
    if (opt.flash_min_overlap < 1 || opt.flash_max_overlap < opt.flash_min_overlap ||
        opt.flash_max_mismatch_density < 0 || opt.flash_max_mismatch_density > 1 ||
        (opt.flash_phred_offset != 33 && opt.flash_phred_offset != 64)) throw Error("Invalid FLASH parameters");
    if (opt.out_prefix.find('/') != std::string::npos) throw Error("out-prefix must be a file name, not a path");
  }
  Json inputs_signature() const {
    Json result = Json::array();
    for (const auto *files : {&opt.pe1, &opt.pe2, &opt.pe12, &opt.se})
      for (const auto &path : *files) {
        if (path.find_first_of("\r\n") != std::string::npos) throw Error("Input paths cannot contain line breaks");
        result.push_back(signature(path));
      }
    return result;
  }
  enum class Rebuild { None, Scaffold, Final, ScaffoldInput, Flanking, Extension, Assembly, FirstGraph, Counts, Merge, Reads };
  static int standalone_minimum(const Options &options) {
    const int k = options.flanking_k_list.back();
    const int assembly_min = options.assembly_min_contig_len;
    if (options.max_tip_len >= 0) return std::max(options.max_tip_len + k - 1, assembly_min);
    return std::max(std::min(k * 3 - 1, int(assembly_min * 1.5)), assembly_min);
  }
  static int initial_anchor_length(const Options &options) {
    return std::max({100, options.flanking_k_list.back(), options.initial_k_list.back(),
                     options.extension_k_list.empty() ? 0 : options.extension_k_list.back()});
  }
  Rebuild resume_rebuild(const Options &previous, const Args &changes) const {
    auto changed = [&](std::initializer_list<const char *> keys) {
      for (const auto *key : keys) if (std::find(changes.begin(), changes.end(), key) != changes.end()) return true;
      return false;
    };
    if (changed({"lighter"}) || (opt.lighter && changed({"lighter_k", "lighter_genome_bases", "lighter_alpha",
                                                        "lighter_auto_genome"})))
      return Rebuild::Reads;
    if (changed({"merge_pairs", "flash_min_overlap", "flash_max_overlap", "flash_max_mismatch_density",
                 "flash_phred_offset"})) return Rebuild::Merge;
    const bool extension = !opt.extension_k_list.empty(), initial = !opt.initial_k_list.empty();
    const bool flanking_schedule = changed({"flanking_k_list"});
    if (changed({"min_count", "count_backend", "kmin_1pass", "initial_k_list"}) ||
        (opt.legacy_k_list && (opt.auto_k || previous.auto_k) && changed({"k_list", "auto_k", "legacy_k_list"})) ||
        (!initial && changed({"extension_k_list"})) ||
        (!initial && !extension && flanking_schedule))
      return Rebuild::Counts;
    const bool anchor_options = changed({"anchor_graph_report", "anchor_graph_thread",
                                         "anchor_min_identity", "anchor_max_mismatches"});
    if (changed({"assembly_min_contig_len", "max_tip_len", "bubble_level", "merge_len", "merge_similar", "prune_level",
                 "prune_depth", "cleaning_rounds", "disconnect_ratio", "low_local_ratio", "initial_end_anchors"}) ||
        previous.flanking_k_list.empty() || standalone_minimum(previous) != standalone_minimum(opt) ||
        (initial && opt.initial_end_anchors &&
         (anchor_options || initial_anchor_length(previous) != initial_anchor_length(opt))))
      return Rebuild::Assembly;
    if (changed({"extension_k_list"}) ||
        (extension && changed({"flanking_consensus_only", "no_local", "local_extension",
                                "extension_sdbg", "extension_consensus", "samtools_consensus"})) ||
        (extension && opt.extension_consensus && changed({"extension_consensus_mapper"})) ||
        (extension && opt.extension_consensus && uses_local_recruitment() &&
         changed({"recruit_max_reads_per_end", "recruit_keep_all"})) ||
        (extension && opt.extension_consensus && opt.extension_consensus_mapper == "endmap" &&
         changed({"endmap_consensus_input"})))
      return Rebuild::Extension;
    if (flanking_schedule || anchor_options ||
        changed({"flanking_end_anchors", "flanking_stitched_anchors", "flanking_consensus_only", "no_local",
                 "local_extension", "samtools_consensus", "endmap_flanking_consensus", "pooled_flanking_consensus"}) ||
        ((extension || initial) && !opt.no_local && changed({"no_debug_first_flanking_consensus"})))
      return extension || initial ? Rebuild::Flanking : Rebuild::Assembly;
    if (changed({"scaffold_before_k"}) ||
        (opt.scaffold_before_k && changed({"scaffold_k_list", "scaffold_depth", "scaffold_bridge_local",
                                           "scaffold_extend_local", "min_contig_len"})))
      return Rebuild::ScaffoldInput;
    if (changed({"out_prefix", "min_contig_len"})) return Rebuild::Final;
    return changed({"scaffold", "scaffold_k_list", "scaffold_depth", "scaffold_extend_local",
                    "scaffold_bridge_local"})
               ? Rebuild::Scaffold : Rebuild::None;
  }
  void invalidate_checkpoints(Rebuild from) {
    const auto starts = [](const std::string &key, const char *prefix) { return key.find(prefix) == 0; };
    const auto first_k = number(initial_k());
    for (auto it = completed.begin(); it != completed.end();) {
      const auto &key = it.key();
      const bool flanking = starts(key, "flanking/"), extension = starts(key, "extension/");
      const auto stage = key.substr(flanking ? 9 : extension ? 10 : 0);
      bool keep = false;
      if (from != Rebuild::Reads && key == lighter_checkpoint()) keep = true;
      else if (from != Rebuild::Reads && from != Rebuild::Merge &&
               (key == "read-library" || key == kPairedFlashLibraryCheckpoint ||
                key == "flash-assembly-inputs-v2")) keep = true;
      else if (from == Rebuild::FirstGraph) keep = !flanking && starts(stage, "count-k");
      else if (from == Rebuild::Assembly)
        keep = !flanking && (starts(stage, "count-k") || starts(stage, "reduce-counted-") ||
               starts(stage, "reverse-reduction-start-graph-") || stage == "sequence-graph-k" + first_k ||
               stage == "first-one-pass");
      else if (from == Rebuild::Extension) keep = !flanking && !extension && !starts(stage, "final-contigs-");
      else if (from == Rebuild::Flanking) keep = !flanking && !starts(stage, "final-contigs-");
      // Each route has distinct iterate and graph keys. The first missing
      // checkpoint invalidates the remainder, including downstream k values.
      else if (from == Rebuild::ScaffoldInput)
        keep = !starts(stage, "final-contigs-") && !starts(stage, "scaffold-input-");
      else if (from == Rebuild::Final) keep = !starts(stage, "final-contigs-");
      else if (from == Rebuild::Scaffold) keep = !starts(stage, "final-contigs-scaffold-");
      if (keep) ++it;
      else it = completed.erase(it);
    }
    atomic_json(checkpoints(), completed);
  }
  void setup(int argc, char **argv) {
    if (opt.out_dir.empty()) opt.out_dir = absolute("klong_out");
    if (opt.out_dir == "/") throw Error("The filesystem root cannot be an output directory");
    Options previous;
    Json saved_run;
    if (opt.continue_mode) {
      saved_run = read_json(opt.out_dir + "/options.json");
      if (saved_run.value("workflow_driver", std::string()) != "native-cpp-v1")
        throw Error("Legacy Python checkpoints cannot be resumed by the native driver; use a fresh output directory");
      const std::pair<const char *, const char *> renamed_options[] = {
          {"initial_k_list", "reduction_k_list"},
          {"initial_k_list_set", "reduction_k_list_set"},
          {"initial_end_anchors", "reduction_end_anchors"},
      };
      for (const auto &field : renamed_options)
        if (!saved_run.contains(field.first) && saved_run.contains(field.second))
          saved_run[field.first] = saved_run.at(field.second);
      previous = saved_run.get<Options>();
      previous.scaffold = saved_run.value("scaffold", false);
      previous.scaffold_before_k = saved_run.value("scaffold_before_k", 0);
      // Runs predating the depth option used graph multiplicity.
      previous.scaffold_depth = saved_run.value("scaffold_depth", std::string("multiplicity"));
      previous.scaffold_extend_local = saved_run.value("scaffold_extend_local", false);
      previous.scaffold_bridge_local = saved_run.value("scaffold_bridge_local", false);
      previous.scaffold_k_list = saved_run.value("scaffold_k_list", previous.scaffold_k_list);
      // Older checkpoints shared one minimum for graph assembly and FASTA export.
      previous.min_contig_len = saved_run.value("min_contig_len", 200);
      previous.assembly_min_contig_len =
          saved_run.value("assembly_min_contig_len", previous.min_contig_len);
      previous.count_backend = saved_run.value("count_backend", std::string("legacy"));
      previous.local_extension = saved_run.value("local_extension", false);
      previous.extension_sdbg = saved_run.value("extension_sdbg", !previous.local_extension);
      previous.extension_consensus = saved_run.value("extension_consensus", false);
      previous.extension_consensus_mapper = saved_run.value("extension_consensus_mapper", std::string("minimap2"));
      if (previous.extension_consensus_mapper == "local" && !saved_run.contains("local_end_walk_version"))
        previous.extension_consensus_mapper = "local-consensus";
      previous.recruit_max_reads_per_end = saved_run.value("recruit_max_reads_per_end", 0);
      previous.recruit_keep_all = saved_run.value("recruit_keep_all", false);
      previous.endmap_flanking_consensus = saved_run.value("endmap_flanking_consensus", false);
      previous.pooled_flanking_consensus = saved_run.value("pooled_flanking_consensus", false);
      previous.samtools_consensus = saved_run.value("samtools_consensus", false);
      previous.endmap_consensus_input = saved_run.value("endmap_consensus_input",
          std::string(previous.samtools_consensus ? "bam" : "stream"));
      const auto coverage = saved_run.value("lighter_coverage", 0.0);
      previous.lighter_alpha = saved_run.value("lighter_alpha", coverage ? 7.0 / coverage : 0.0);
      previous.lighter_auto_genome = previous.lighter_alpha && saved_run.value("lighter_auto_genome", false);
      previous.out_dir = opt.out_dir;
      if (!saved_run.contains("initial_k_list") && !saved_run.contains("flanking_k_list"))
        previous.legacy_k_list = true;
      // Checkpoints predating this option ran with iterative read edges.
      if (!saved_run.contains("flanking_consensus_only")) previous.flanking_consensus_only = false;
      if (!saved_run.contains("lighter")) previous.lighter = false;
      if (previous.lighter && !saved_run.contains("lighter_genome_bases"))
        previous.lighter_genome_bases = 5000000;
      if (!saved_run.contains("no_debug_first_flanking_consensus"))
        previous.no_debug_first_flanking_consensus = !saved_run.value("debug_first_flanking_consensus", false);
      if (!saved_run.contains("flanking_stitched_anchors") && previous.flanking_end_anchors) {
        previous.flanking_end_anchors = false;
        previous.flanking_stitched_anchors = true;
      }
      // Native runs predating this option used Bloom deduplication.
      if (!saved_run.contains("merge_dedup")) previous.merge_dedup = "bloom";
      opt = parse(argc, argv, previous, false);
      const auto scratch_name = base(previous.temp_dir);
      if (opt.temp_dir == parent(previous.temp_dir) &&
          (scratch_name.find("klong_tmp_") == 0 || scratch_name.find("megahit_tmp_") == 0))
        opt.temp_dir = previous.temp_dir;
      if (opt.pe1 != previous.pe1 || opt.pe2 != previous.pe2 || opt.pe12 != previous.pe12 ||
          opt.se != previous.se || opt.test_mode != previous.test_mode || opt.temp_dir != previous.temp_dir)
        throw Error("Cannot change read libraries, test mode, or the temporary directory on --continue; use a fresh output directory");
      if (exists(checkpoints())) completed = read_json(checkpoints());
    } else {
      if (exists(opt.out_dir) && !opt.force_overwrite) throw Error("Output directory already exists: " + opt.out_dir);
      mkdirs(opt.out_dir);
      if (opt.temp_dir.empty()) opt.temp_dir = opt.out_dir + "/tmp";
      else { mkdirs(opt.temp_dir); opt.temp_dir = temporary_directory(opt.temp_dir + "/klong_tmp_"); }
    }
    validate();
    if (opt.test_mode) opt.merge_pairs = false;  // The bundled test libraries are FASTA.
    // On resume, keep the test inputs recorded by the original executable.
    if (opt.test_mode && !opt.continue_mode) {
      Args candidates{parent(executable) + "/../test_data", parent(executable) + "/../share/klong/test_data",
                      KLONG_TEST_DATA_DIR};
      std::string data;
      for (const auto &candidate : candidates) if (exists(candidate + "/r1.il.fa.gz")) { data = absolute(candidate); break; }
      if (data.empty()) throw Error("Test data not found next to the executable or installation");
      opt.pe12 = {data + "/r1.il.fa.gz"};
      if (exists(data + "/r2.il.fa.bz2")) opt.pe12.push_back(data + "/r2.il.fa.bz2");
      opt.pe1 = {data + "/r3_1.fa"}; opt.pe2 = {data + "/r3_2.fa"};
      opt.se = {data + "/r4.fa", data + "/loop.fa"};
    }
    if (opt.pe1.size() != opt.pe2.size()) throw Error("Number of paired-end files does not match");
    if (opt.pe1.empty() && opt.pe12.empty() && opt.se.empty()) throw Error("No read libraries provided");
    Json fingerprint = inputs_signature();
    if (opt.continue_mode && saved_run.value("input_signatures", Json()) != fingerprint)
      throw Error("Input files changed since the native run; use a fresh output directory");
    Json saved = saved_options(opt);
    Args changes;
    if (opt.continue_mode) {
      const Json before = saved_options(previous);
      for (auto it = saved.begin(); it != saved.end(); ++it)
        if (before.at(it.key()) != it.value()) changes.push_back(it.key());
    }
    auto rebuild = opt.continue_mode ? resume_rebuild(previous, changes) : Rebuild::None;
    // Older runs could pass the initial Endmap extensions into the first flanking graph.
    bool pooled_initial_endmap = opt.continue_mode && saved_run.value("initial_endmap_flanking_input", false);
    for (auto it = completed.cbegin(); !pooled_initial_endmap && it != completed.cend(); ++it) {
      const auto &key = it.key();
      pooled_initial_endmap = key.find("flanking/cut-out-graph-k") == 0 && it.value() == true &&
          (key.find("-with-initial-endmap-consensus") != std::string::npos ||
           key.find("-with-endmap-consensus") != std::string::npos);
    }
    if (pooled_initial_endmap) rebuild = std::max(rebuild, Rebuild::Flanking);
    if (opt.extension_consensus && opt.extension_consensus_mapper == "endmap") {
      saved["extension_endmap_version"] = kEndmapVersion;
      if (opt.continue_mode && !opt.no_local && !opt.extension_k_list.empty() &&
          saved_run.value("extension_endmap_version", std::string()) != kEndmapVersion)
        rebuild = std::max(rebuild, Rebuild::Extension);
    }
    if (extension_mapper() == ConsensusMapper::LocalWalk) {
      saved["local_end_walk_version"] = kLocalWalkVersion;
      if (opt.continue_mode && can_stream_flanking_consensus() &&
          saved_run.value("local_end_walk_version", std::string()) != kLocalWalkVersion)
        rebuild = std::max(rebuild, Rebuild::Extension);
    }
    if (joins_initial_consensus()) {
      saved["joined_initial_consensus"] = true;
      if (opt.continue_mode && !saved_run.value("joined_initial_consensus", false))
        rebuild = std::max(rebuild, Rebuild::Extension);
    }
    const bool removing_legacy_mercy = opt.continue_mode && !saved_run.value("no_mercy", true);
    if (removing_legacy_mercy) {
      // Shared schedules could add mercy edges to the initial graph in either build mode.
      const bool shared_schedule = previous.initial_k_list.empty() && previous.extension_k_list.empty();
      // Older versions could also add them when the initial assembly and flanking shared a k.
      const bool matching_seed = previous.initial_k_list.size() == 1 &&
          (previous.flanking_k_list.empty() || previous.initial_k_list.front() == previous.flanking_k_list.front());
      bool rebuild_first_graph = shared_schedule;
      if (matching_seed) {
        const auto k = number(previous.initial_k_list.front());
        const auto clean_key = "sequence-graph-no-mercy-k" + k;
        if (completed.value(clean_key, false)) {
          completed["sequence-graph-k" + k] = true;
          completed.erase(clean_key);
        } else {
          rebuild_first_graph = true;
        }
      }
      rebuild = std::max(rebuild, rebuild_first_graph ? Rebuild::FirstGraph : Rebuild::Flanking);
    }
    scaffold_only = opt.continue_mode && exists(opt.out_dir + "/done") && exists(final_path()) &&
        (rebuild == Rebuild::Scaffold || (rebuild == Rebuild::None && opt.scaffold && !exists(scaffold_path())));
    if (!scaffold_only && (!opt.continue_mode || rebuild != Rebuild::None || !finished()))
      check_samtools();
    if (!opt.continue_mode) remove_file(checkpoints());
    mkdirs(opt.temp_dir); mkdirs(contig_dir()); mkdirs(opt.out_dir + "/tmp");
    logfile.open(opt.out_dir + "/" + (opt.out_prefix.empty() ? "log" : opt.out_prefix + ".log"), std::ios::app);
    if (!logfile) throw Error("Cannot open assembly log");
    // Persist invalidation before changing options so interrupted resumes cannot reuse an old tail.
    if (!opt.continue_mode || rebuild != Rebuild::None) remove_file(opt.out_dir + "/done");
    if (rebuild != Rebuild::None) invalidate_checkpoints(rebuild);
    saved["workflow_driver"] = "native-cpp-v1"; saved["input_signatures"] = fingerprint;
    atomic_json(opt.out_dir + "/options.json", saved);
    log("Klong " PACKAGE_VERSION " native C++ workflow; no Python runtime");
    log("Threads: " + number(opt.num_cpu_threads) + "; memory bytes: " + number(host_mem));
    if (!changes.empty()) log("Updated continuation settings: " + Json(changes).dump());
    if (rebuild != Rebuild::None) log("Invalidated native checkpoints affected by the new settings");
    if (removing_legacy_mercy) log("Rebuilding graphs affected by legacy mercy k-mers");
    if (!opt.hw_accel) log("Generic CPU path requested; native kernels use their existing runtime dispatch");
  }
  std::string input_path(const std::string &path, const std::string &type, size_t index) const {
    return ends_with(path, ".gz") || ends_with(path, ".bz2") || path.find_first_of(" \t") != std::string::npos ?
        input_workspace + "/inpipe." + type + "." + number(index) : path;
  }
  static bool fastq_input(const std::string &path) {
    if (ends_with(path, ".bz2")) {
      BZFILE *file = BZ2_bzopen(path.c_str(), "rb");
      if (!file) throw Error("Cannot open read input " + path);
      char first;
      const auto bytes = BZ2_bzread(file, &first, 1);
      BZ2_bzclose(file);
      return bytes == 1 && first == '@';
    }
    gzFile file = gzopen(path.c_str(), "rb");
    if (!file) throw Error("Cannot open read input " + path);
    const auto first = gzgetc(file);
    gzclose(file);
    return first == '@';
  }
  std::string lighter_checkpoint() const {
    if (opt.lighter_alpha)
      return "lighter-v1.1.3-k" + number(opt.lighter_k) + "-alpha-" + Json(opt.lighter_alpha).dump() +
          "-g" + (opt.lighter_auto_genome ? "auto" : number(opt.lighter_genome_bases));
    if (opt.lighter_k == 17 && opt.lighter_genome_bases == 5000000) return "lighter-v1.1.3-k17-auto-5m";
    return "lighter-v1.1.3-k" + number(opt.lighter_k) + "-auto-" + number(opt.lighter_genome_bases);
  }
  void correct_reads() {
    reads = {opt.pe1, opt.pe2, opt.pe12, opt.se};
    if (!opt.lighter) return;
    struct Job {
      std::vector<std::string *> inputs;
      Args outputs;
    };
    std::vector<Job> jobs;
    Args expected;
    const auto directory = opt.temp_dir + "/lighter";
    auto add = [&](std::vector<std::string *> inputs) {
      if (!std::all_of(inputs.begin(), inputs.end(), [](const std::string *path) { return fastq_input(*path); })) return;
      Job job{std::move(inputs), {}};
      for (size_t j = 0; j < job.inputs.size(); ++j) {
        const auto suffix = ends_with(*job.inputs[j], ".gz") ? ".cor.fq.gz" : ".cor.fq";
        job.outputs.push_back(directory + "/library." + number(jobs.size()) + ".read." + number(j) + suffix);
        expected.push_back(job.outputs.back());
      }
      jobs.push_back(std::move(job));
    };
    for (size_t i = 0; i < reads.pe1.size(); ++i) add({&reads.pe1[i], &reads.pe2[i]});
    for (auto &file : reads.pe12) add({&file});
    for (auto &file : reads.se) add({&file});
    if (jobs.empty()) return;

    checkpoint(lighter_checkpoint(), expected, [&]() {
      mkdirs(directory);
      const auto work = temporary_directory(directory + "/work-");
      const int budget = std::max(2, opt.num_cpu_threads);
      const size_t parallelism = std::min(jobs.size(), static_cast<size_t>(budget / 2));
      log("Lighter: " + number(jobs.size()) + " FASTQ libraries, " + number(parallelism) + " concurrent jobs");
      if (opt.lighter_alpha)
        log("Lighter: fixed alpha " + number(opt.lighter_alpha) +
            (opt.lighter_auto_genome ? "; size filters at " + number(7.0 / opt.lighter_alpha) + "x" :
                                      "; skip coverage scan"));
      try {
        run_parallel(executable, jobs.size(), parallelism, [&](size_t i, size_t slot) {
          const int threads = budget / parallelism + (slot < budget % parallelism);
          const auto workdir = work + "/" + number(i);
          // Upstream uses fixed buffers for output paths.
          if (workdir.size() > 880) throw Error("Temporary path is too long for Lighter: " + workdir);
          mkdirs(workdir);
          Args args{"--core", "lighter", opt.lighter_alpha ? "-k" : "-K", number(opt.lighter_k),
                    opt.lighter_auto_genome ? "auto" : number(opt.lighter_genome_bases)};
          if (opt.lighter_alpha) args.push_back(Json(opt.lighter_alpha).dump());
          args.insert(args.end(), {"-t", number(threads), "-od", workdir});
          for (size_t j = 0; j < jobs[i].inputs.size(); ++j) {
            const auto &source = *jobs[i].inputs[j];
            const auto alias = workdir + "/read." + number(j) + (ends_with(source, ".gz") ? ".fq.gz" : ".fq");
            if (ends_with(source, ".bz2")) decompress(source, alias);
            else if (symlink(source.c_str(), alias.c_str())) throw Error("Cannot create Lighter input alias for " + source);
            args.insert(args.end(), {"-r", alias});
          }
          log("Correct FASTQ library " + number(i) + " with Lighter (" + number(threads) + " threads)");
          log("command " + executable + " " + Json(args).dump(), false);
          return LoggedCommand{std::move(args), directory + "/library." + number(i) + ".lighter.log"};
        });
        for (size_t i = 0; i < jobs.size(); ++i) {
          for (size_t j = 0; j < jobs[i].outputs.size(); ++j) {
            const auto &output = jobs[i].outputs[j];
            const auto source = work + "/" + number(i) + "/read." + number(j) +
                (ends_with(output, ".gz") ? ".cor.fq.gz" : ".cor.fq");
            if (!size(source) || (ends_with(source, ".gz") && !gzip_has_content(source)))
              throw Error("Lighter produced no reads: " + source);
            replace(source, output);
          }
        }
        remove_tree(work);
      } catch (...) { remove_tree(work); throw; }
    });
    for (const auto &job : jobs)
      for (size_t j = 0; j < job.inputs.size(); ++j) *job.inputs[j] = job.outputs[j];
  }
  void library() {
    const auto &pe1 = reads.pe1, &pe2 = reads.pe2, &pe12 = reads.pe12, &se = reads.se;
    const bool with_flash = opt.merge_pairs && (!pe1.empty() || !pe12.empty());
    checkpoint(with_flash ? kPairedFlashLibraryCheckpoint : "read-library",
               {lib() + ".bin", lib() + ".lib_info"}, [&]() {
      input_workspace = temporary_directory("/tmp/klong-input-");
      std::ostringstream descriptor;
      auto add = [&](const std::string &path, const std::string &type, size_t index) {
        std::string converted = input_path(path, type, index);
        if (converted != path) {
          if (!ends_with(path, ".gz") && !ends_with(path, ".bz2")) {
            if (symlink(path.c_str(), converted.c_str())) throw Error("Cannot create read input alias");
            return converted;
          }
          remove_file(converted);
          if (mkfifo(converted.c_str(), 0600)) throw Error("Cannot create input FIFO " + converted);
          fifos.push_back(converted);
          logfile.flush();
          pid_t pid = fork();
          if (pid < 0) throw Error("Cannot fork input decompressor");
          if (pid == 0) {
            signal(SIGTERM, SIG_DFL); signal(SIGINT, SIG_DFL);
            execl(executable.c_str(), executable.c_str(), "--native-decompress", path.c_str(), converted.c_str(), nullptr);
            _exit(127);
          }
          producers.push_back(pid);
        }
        return converted;
      };
      try {
        if (with_flash) {
          const auto inputs = read_json(opt.out_dir + "/tmp/flash/assembly_inputs.json").get<Args>();
          if (inputs.empty() && se.empty()) throw Error("FLASH produced no reads for the assembly library");
          const auto has_reads = [&](const std::string &path) {
            return std::find(inputs.begin(), inputs.end(), path) != inputs.end();
          };
          for (size_t i = 0; i < pe1.size() + pe12.size(); ++i) {
            const auto prefix = flash_library_prefix(i);
            const auto merged = prefix + ".merged.fa.gz";
            if (has_reads(merged))
              descriptor << merged << "\nse " << add(merged, "flash-merged", i) << '\n';
            const auto mate1 = prefix + ".unmerged.1.fa.gz";
            const auto mate2 = prefix + ".unmerged.2.fa.gz";
            const bool has_mates = has_reads(mate1);
            if (has_mates != has_reads(mate2))
              throw Error("Missing unmerged FLASH mate file for " + prefix);
            if (has_mates)
              descriptor << mate1 << ',' << mate2 << "\npe " << add(mate1, "flash-mate1", i)
                         << ' ' << add(mate2, "flash-mate2", i) << '\n';
          }
        } else {
          for (size_t i = 0; i < pe12.size(); ++i)
            descriptor << pe12[i] << "\ninterleaved " << add(pe12[i], "pe12", i) << '\n';
          for (size_t i = 0; i < pe1.size(); ++i)
            descriptor << pe1[i] << ',' << pe2[i] << "\npe " << add(pe1[i], "pe1", i) << ' '
                       << add(pe2[i], "pe2", i) << '\n';
        }
        for (size_t i = 0; i < se.size(); ++i)
          descriptor << se[i] << "\nse " << add(se[i], "se", i) << '\n';
        atomic_text(lib(), descriptor.str());
        core({"buildlib", lib(), lib(), number(opt.num_cpu_threads)}, "Convert reads to binary library", true);
        for (pid_t &pid : producers) {
          int status; pid_t result;
          do { result = waitpid(pid, &status, 0); } while (result < 0 && errno == EINTR);
          pid = -1;
          if (result < 0 || !WIFEXITED(status) || WEXITSTATUS(status)) throw Error("Input decompression failed");
        }
        producers.clear();
        for (const auto &fifo : fifos) remove_file(fifo);
        fifos.clear();
        remove_tree(input_workspace); input_workspace.clear();
      } catch (...) { stop_producers(); throw; }
    });
    if (opt.auto_k && opt.legacy_k_list && opt.k_list.size() > 1) {
      std::ifstream info(lib() + ".lib_info"); std::string line; int row = 0, maximum = 0;
      while (std::getline(info, line)) {
        if (row >= 2 && row % 2 == 0) { std::istringstream values(line); int64_t begin, end; int length;
          if (values >> begin >> end >> length) maximum = std::max(maximum, length); }
        ++row;
      }
      std::vector<int> adjusted;
      for (int k : opt.k_list) if (k < maximum + 20) adjusted.push_back(k);
      if (!adjusted.empty()) {
        opt.k_list = adjusted; opt.k_min = adjusted.front(); opt.k_max = adjusted.back();
        opt.flanking_k_list = adjusted; opt.initial_k_list.clear();
        for (int k : adjusted) if (k <= 60) opt.initial_k_list.push_back(k);
      }
    }
  }
  const std::string &runtime_path() {
    if (runtime_directory.empty()) {
      const char *temporary = std::getenv("TMPDIR");
      runtime_directory = temporary_directory(std::string(temporary ? temporary : "/tmp") + "/klong-native-");
    }
    return runtime_directory;
  }
  std::string compressor() {
    if (!pigz.empty() || !bundled_pigz_size) return pigz;
    try {
      runtime_path();
      pigz = runtime_directory + "/pigz";
      std::ofstream output(pigz, std::ios::binary);
      output.write(reinterpret_cast<const char *>(bundled_pigz), bundled_pigz_size); output.close();
      if (!output || chmod(pigz.c_str(), 0700)) throw Error("Cannot unpack native pigz");
    } catch (const std::exception &error) { log(std::string("Optional pigz unavailable: ") + error.what()); pigz.clear(); }
    return pigz;
  }
  void merge_reads() {
    const auto &pe1 = reads.pe1, &pe2 = reads.pe2, &pe12 = reads.pe12;
    if (!opt.merge_pairs || (pe1.empty() && pe12.empty())) {
      if (!opt.continue_mode) {
        remove_file(opt.out_dir + "/tmp/flash/merged.json");
        remove_file(opt.out_dir + "/tmp/flash/assembly_inputs.json");
      }
      return;
    }
    std::string directory = opt.out_dir + "/tmp/flash"; mkdirs(directory);
    std::string manifest = directory + "/merged.json";
    std::string assembly_manifest = directory + "/assembly_inputs.json";
    const size_t libraries = pe1.size() + pe12.size();
    const auto unmerged_output = [&](size_t i, int mate) {
      return flash_library_prefix(i) + ".unmerged." + number(mate) + ".fa.gz";
    };
    const auto library_inputs = [&](size_t i) {
      return i >= pe1.size() ? Args{pe12[i - pe1.size()]} : Args{pe1[i], pe2[i]};
    };
    const auto flash_args = [&](size_t i, int threads, const std::string &work, const Args &inputs, bool direct_fasta) {
      Args args{"flash", "-t", number(threads), "-m", number(opt.flash_min_overlap),
                "-M", number(opt.flash_max_overlap), "-x", number(opt.flash_max_mismatch_density),
                "-p", number(opt.flash_phred_offset), "-d", work, "-o", "library." + number(i)};
      if (inputs.size() == 1) args.push_back("--interleaved-input");
      if (direct_fasta) args.insert(args.end(), {"--fasta-output", "-z"});
      args.insert(args.end(), inputs.begin(), inputs.end());
      return args;
    };
    Args outputs;
    for (size_t i = 0; i < libraries; ++i) outputs.push_back(flash_library_prefix(i) + ".merged.fa.gz");
    Args expected = outputs; expected.push_back(manifest); expected.push_back(assembly_manifest);
    for (size_t i = 0; i < libraries; ++i)
      for (int mate = 1; mate <= 2; ++mate)
        expected.push_back(unmerged_output(i, mate));
    checkpoint("flash-assembly-inputs-v2", expected, [&]() {
      remove_file(manifest);
      remove_file(assembly_manifest);
      Args assembly_inputs;
      const auto has_bzip2 = [](const Args &files) {
        return std::any_of(files.begin(), files.end(), [](const std::string &file) { return ends_with(file, ".bz2"); });
      };
      const size_t jobs = std::min(libraries, static_cast<size_t>(std::max(1, opt.num_cpu_threads / opt.flash_min_workers)));
      const bool serial_bzip2 = jobs > 1 && (has_bzip2(pe1) || has_bzip2(pe2) || has_bzip2(pe12));
      if (serial_bzip2) log("FLASH: using serial library processing for bzip2 input");
      if (jobs > 1 && !serial_bzip2) {
        const auto work = temporary_directory(directory + "/parallel-");
        try {
          log("FLASH: " + number(libraries) + " paired libraries, " + number(jobs) + " concurrent jobs");
          run_parallel(executable, libraries, jobs, [&](size_t i, size_t slot) {
            // Replacements inherit the slot's worker budget, even if jobs finish out of order.
            const int threads = opt.num_cpu_threads / jobs + (slot < opt.num_cpu_threads % jobs);
            const auto job_log = directory + "/library." + number(i) + ".flash.log";
            Args args = flash_args(i, threads, work, library_inputs(i), true);
            args.insert(args.begin(), "--core");
            log("Merge paired-end library " + number(i) + " with FLASH (" + number(threads) + " threads)");
            log("command " + executable + " " + Json(args).dump(), false);
            return LoggedCommand{std::move(args), job_log};
          });
          for (size_t i = 0; i < libraries; ++i) {
            const auto prefix = work + "/library." + number(i);
            auto publish = [&](const std::string &suffix, const std::string &target) {
              const auto source = prefix + suffix;
              if (gzip_has_content(source)) assembly_inputs.push_back(target);
              replace(source, target);
            };
            publish(".extendedFrags.fasta.gz", outputs[i]);
            log("Merged FASTA: " + outputs[i]);
            for (int mate = 1; mate <= 2; ++mate)
              publish(".notCombined_" + number(mate) + ".fasta.gz", unmerged_output(i, mate));
          }
          remove_tree(work);
        } catch (...) { remove_tree(work); throw; }
      } else for (size_t i = 0; i < libraries; ++i) {
        std::string work = temporary_directory(opt.temp_dir + "/flash-");
        try {
          Args inputs = library_inputs(i);
          for (size_t j = 0; j < inputs.size(); ++j) if (ends_with(inputs[j], ".bz2")) {
            std::string unpacked = work + "/input." + number(j) + ".fastq";
            decompress(inputs[j], unpacked); inputs[j] = unpacked;
          }
          std::string prefix = "library." + number(i);
          core(flash_args(i, opt.num_cpu_threads, work, inputs, false),
               "Merge paired-end library " + number(i) + " with FLASH", true);
          auto begin = std::chrono::steady_clock::now();
          auto export_reads = [&](const std::string &source, const std::string &target) {
            try {
              convert_fastq(source, target + ".tmp", opt.num_cpu_threads > 1 ? compressor() : "",
                            opt.num_cpu_threads, [&](const std::string &message) { log(message); });
              replace(target + ".tmp", target);
            } catch (...) { remove_file(target + ".tmp"); throw; }
            // Empty gzip files are valid exports, but not binary-library inputs.
            if (size(source)) assembly_inputs.push_back(target);
          };
          export_reads(work + "/" + prefix + ".extendedFrags.fastq", outputs[i]);
          log("Merged FASTA: " + outputs[i] + " (conversion " + number(std::chrono::duration<double>(
              std::chrono::steady_clock::now() - begin).count()) + " seconds)");
          for (int mate = 1; mate <= 2; ++mate)
            export_reads(work + "/" + prefix + ".notCombined_" + number(mate) + ".fastq",
                         unmerged_output(i, mate));
          remove_tree(work);
        } catch (...) { remove_file(outputs[i] + ".tmp"); remove_tree(work); throw; }
      }
      atomic_json(manifest, outputs);
      atomic_json(assembly_manifest, assembly_inputs);
    });
  }
  void count_edges(int k, const std::string &output, const std::string &message) {
    core({"count", "-k", number(k), "-m", number(opt.min_count), "--host_mem", number(host_mem),
          "--mem_flag", number(opt.mem_flag), "--output_prefix", output,
          "--num_cpu_threads", number(opt.num_cpu_threads), "--read_lib_file", lib()}, message);
  }
  std::string weighted_reads(const std::string &prefix) const {
    return prefix + ".read-unitigs.fa";
  }
  Args weighted_read_files(const std::string &prefix) const {
    const auto fasta = weighted_reads(prefix);
    return {fasta, fasta + ".info", fasta + ".weights"};
  }
  bool has_weighted_reads(const std::string &prefix) const {
    if (opt.count_backend != "ggcat") return false;
    const auto files = weighted_read_files(prefix);
    return std::all_of(files.begin(), files.end(), [](const std::string &path) {
      return exists(path) && !directory(path);
    });
  }
  void add_weighted_reads(Args &args, const std::string &prefix) const {
    const auto fasta = weighted_reads(prefix);
    args.insert(args.end(), {"--contig", fasta, "--contig-weights", fasta + ".weights"});
  }
  Args count_inputs() const {
    Args result;
    if (opt.merge_pairs && (!reads.pe1.empty() || !reads.pe12.empty())) {
      result = read_json(opt.out_dir + "/tmp/flash/assembly_inputs.json").get<Args>();
    } else {
      result = reads.pe1;
      result.insert(result.end(), reads.pe2.begin(), reads.pe2.end());
      result.insert(result.end(), reads.pe12.begin(), reads.pe12.end());
    }
    result.insert(result.end(), reads.se.begin(), reads.se.end());
    return result;
  }
  const std::string &ggcat_helper() {
#ifdef KLONG_LEGACY_COUNTER_DEFAULT
    throw Error("This build omits GGCAT. Use --count-backend legacy or rebuild with BUNDLED_GGCAT=ON.");
#else
    if (ggcat.empty()) {
      if (runtime_directory.empty()) runtime_directory = temporary_directory(opt.temp_dir + "/klong-native-");
      const auto path = runtime_directory + "/klong-ggcat";
      const auto bytes = reinterpret_cast<uintptr_t>(klong_ggcat_end) -
                         reinterpret_cast<uintptr_t>(klong_ggcat_begin);
      std::ofstream output(path, std::ios::binary);
      output.write(reinterpret_cast<const char *>(klong_ggcat_begin), bytes);
      output.close();
      if (!output || chmod(path.c_str(), 0700)) throw Error("Cannot unpack the GGCAT helper");
      ggcat = path;
    }
    return ggcat;
#endif
  }
  bool count_with_ggcat(int k, const std::string &prefix, bool pack_edges) {
    const auto &helper = ggcat_helper();
    const auto work = temporary_directory(parent(prefix) + "/ggcat-");
    try {
      const auto fasta = work + "/unitigs.fa";
      const auto file_budget = std::min(2.0, host_mem / double(uint64_t{1} << 30));
      Args args{"build", "--edge-weights", "-k", number(k + 1), "-s", number(opt.min_count),
                "-j", number(opt.num_cpu_threads), "-m", number(file_budget),
                "-o", fasta, "-t", work + "/scratch"};
      for (const auto &input : count_inputs()) {
        // GGCAT uses suffixes to detect FASTX and compression.
        const bool bzip2 = ends_with(input, ".bz2");
        const auto alias = work + "/input." + number(args.size()) +
                           (fastq_input(input) ? ".fq" : ".fa") + (ends_with(input, ".gz") ? ".gz" : "");
        if (bzip2) decompress(input, alias);
        else if (symlink(input.c_str(), alias.c_str())) throw Error("Cannot create GGCAT input alias for " + input);
        args.push_back(alias);
      }
      log("Count and compact read edges with GGCAT for k = " + number(k));
      log("command " + helper + " " + Json(args).dump(), false);
      run(helper, args, [&](const std::string &line) { log(line, opt.verbose); },
          work + "/stdout.log", {}, true);
      for (const char *suffix : {"", ".info", ".weights"})
        if (!exists(fasta + suffix)) throw Error("GGCAT did not write " + fasta + suffix);
      if (pack_edges) {
        const auto packed = work + "/packed";
        core({"pack-unitig-edges", number(k), fasta, packed},
             "Pack GGCAT edges for multi-k initial assembly at k = " + number(k));
        clear_edges(prefix);
        replace(packed + ".edges.0", prefix + ".edges.0");
        replace(packed + ".edges.info", prefix + ".edges.info");
      }
      for (const char *suffix : {"", ".info", ".weights"})
        replace(fasta + suffix, weighted_reads(prefix) + suffix);
      remove_tree(work);
      return true;
    } catch (const SubcommandError &error) {
      remove_tree(work);
      if (error.status != 75) throw;
      log("GGCAT made no progress for k = " + number(k) + "; retrying with the legacy counter");
      return false;
    } catch (...) {
      remove_tree(work);
      throw;
    }
  }
  void count(int k, bool first) {
    std::string output = first ? graph(k) : read_count(k);
    const auto stage = "count-k" + number(k);
    const auto message = "Extract read-counted (k+1)-mers for k = " + number(k);
    if (opt.count_backend == "legacy") {
      checkpoint(stage, {output + ".edges.info"}, [&]() {
        remove_file(output + ".count-source");
        for (const auto &path : weighted_read_files(output)) remove_file(path);
        clear_edges(output);
        count_edges(k, output, message);
      });
      return;
    }
    const bool pack_edges = opt.initial_k_list.size() > 1;
    const auto receipt = output + ".count-source";
    Args outputs{receipt};
    if (exists(receipt)) {
      std::ifstream source(receipt);
      std::string backend;
      source >> backend;
      if (backend == "ggcat") {
        const auto files = weighted_read_files(output);
        outputs.insert(outputs.end(), files.begin(), files.end());
      }
      if (pack_edges || backend == "legacy")
        outputs.insert(outputs.end(), {output + ".edges.0", output + ".edges.info"});
      if (backend != "ggcat" && backend != "legacy") completed.erase(phase() + stage);
    }
    // A rerun may legitimately change from weighted files to packed fallback files.
    if (!std::all_of(outputs.begin(), outputs.end(), [](const std::string &path) { return exists(path); }))
      completed.erase(phase() + stage);
    checkpoint(stage, {receipt}, [&]() {
      remove_file(receipt);
      for (const auto &path : weighted_read_files(output)) remove_file(path);
      clear_edges(output);
      if (count_with_ggcat(k, output, pack_edges)) {
        atomic_text(receipt, "ggcat\n");
      } else {
        count_edges(k, output, message);
        atomic_text(receipt, "legacy\n");
      }
    });
  }
  void start_flanking() {
    assembly_phase = Phase::Flanking;
    mkdirs(contig_dir());
  }
  void graph_edges(int k, const std::string &input, const std::string &output,
                   const std::string &name, int from = 0) {
    checkpoint(name, {output + ".sdbg_info"}, [&]() {
      Args args{"seq2sdbg"}; auto common = graph_options(k, output, from);
      args.insert(args.end(), common.begin(), common.end());
      if (!from && has_weighted_reads(input)) add_weighted_reads(args, input);
      else args.insert(args.end(), {"--input_prefix", input});
      if (from) args.insert(args.end(), {"--contig", contig(from) + ".contigs.fa"});
      core(args, "Build graph for k = " + number(k) + " from " + input +
                     (from ? " and k = " + number(from) + " contigs" : ""));
    });
  }
  void clear_edges(const std::string &prefix) {
    if (!directory(parent(prefix))) return;
    std::string start = base(prefix) + ".edges.";
    for (const auto &name : entries(parent(prefix))) if (name.compare(0, start.size(), start) == 0)
      remove_file(parent(prefix) + "/" + name);
  }
  void reduce(int from, int to) {
    std::string input = from == initial_k() ? graph(from) : read_count(from);
    std::string longer = read_count(to), output = initial_assembly_path(from, "reduced_edges");
    checkpoint("reduce-counted-v4-k" + number(from) + "-k" + number(to), {output + ".edges.info"}, [&]() {
      if (!exists(input + ".edges.info") || !exists(longer + ".edges.info")) throw Error("Missing reduction input edges");
      clear_edges(output);
      Args args{"prefixbf", "--mode", "reduce", "--short_prefix", input, "--long_prefix", longer,
            "--output_prefix", output, "--short_k", number(from), "--long_k", number(to),
            "--num_cpu_threads", number(opt.num_cpu_threads), "--human_readable", "0",
            "--reduce_dedup", "--sort_memory_mb", number(opt.merge_sort_memory),
            "--max_bloom_gb", "60", "--reserve_gb", "1", "--host_mem", number(host_mem)};
      core(args, "Reduce edges for k = " + number(from) + " using k = " + number(to), true);
    });
  }
  void assemble(int k, const std::string &input, const std::string &anchor_output = "",
                const std::string &anchor_source = "", size_t anchor_end_length = 0,
                bool anchor_stitched_only = false) {
    int final_k = opt.flanking_k_list.back();
    const bool in_initial_assembly = assembly_phase == Phase::InitialAssembly && !opt.initial_k_list.empty();
    const bool in_final_phase = !in_initial_assembly && assembly_phase != Phase::Extension;
    const bool final_round = in_final_phase && k == final_k;
    std::string prefix = anchor_output.empty() ? contig(k) : anchor_output;
    Args outputs{prefix + ".contigs.fa", prefix + ".contigs.fa.info",
                 prefix + ".bubble_seq.fa", prefix + ".bubble_seq.fa.info",
                 prefix + ".final.contigs.fa", prefix + ".final.contigs.fa.info"};
    if (opt.prune_level >= 1) outputs.insert(outputs.end(), {prefix + ".addi.fa", prefix + ".addi.fa.info"});
    const std::string graph_report = (opt.anchor_graph_report || opt.anchor_graph_thread) && !anchor_source.empty() ?
        contig(k) + ".anchor-graph-paths.tsv" : "";
    const std::string threaded = opt.anchor_graph_thread && !anchor_source.empty() ?
        contig(k) + ".anchor-threaded.fa" : "";
    if (!graph_report.empty()) outputs.push_back(graph_report);
    if (!threaded.empty()) outputs.push_back(threaded);
    const std::string stage = std::string(!anchor_output.empty() ? "assemble-anchor-unitigs-k" :
                                          in_initial_assembly ? "assemble-reverse-reduction-k" : "assemble-k") + number(k);
    double tip = opt.max_tip_len;
    const double tip_limit = opt.assembly_min_contig_len * 1.5;
    if (tip == -1 && k * 3 - 1 > tip_limit) tip = std::max(1.0, tip_limit + 1 - k);
    Args args{"assemble", "-s", input, "-o", prefix,
              "--min_standalone", number(standalone_minimum(opt)), "--prune_level", number(opt.prune_level),
              "--merge_len", number(opt.merge_len), "--merge_similar", number(opt.merge_similar),
              "--cleaning_rounds", number(opt.cleaning_rounds),
              "--disconnect_ratio", number(opt.disconnect_ratio), "--low_local_ratio", number(opt.low_local_ratio),
              "--min_depth", number(opt.prune_depth), "--bubble_level", number(opt.bubble_level),
              "--max_tip_len", number(tip)};
    args.push_back(final_round ? "--is_final_round" : "--careful_bubble");
    if (opt.no_local && in_final_phase && !opt.flanking_end_anchors && !opt.flanking_stitched_anchors)
      args.push_back("--output_standalone");
    if (!graph_report.empty()) {
      args.insert(args.end(), {"--anchor_source", anchor_source,
                               "--anchor_end_length", number(anchor_end_length),
                               "--anchor_path_report", graph_report});
    }
    if (!threaded.empty()) args.insert(args.end(), {"--anchor_threaded_contigs", threaded});
    if (anchor_stitched_only && !threaded.empty()) args.push_back("--anchor_stitched_only");
    const std::string receipt = prefix + ".assembly-complete.json";
    auto assembly_signatures = [&]() {
      Json files = Json::array();
      for (const auto &path : outputs) files.push_back(signature(path));
      return Json{{"stage", phase() + stage}, {"arguments", args},
                  {"graph", signature(input + ".sdbg_info")}, {"outputs", files}};
    };
    checkpoint(stage, outputs, [&]() {
      mkdirs(contig_dir());
      remove_file(receipt);
      remove_file(prefix + ".addi.fa");
      remove_file(prefix + ".addi.fa.info");
      Args command = args;
      command.insert(command.end(), {"-t", number(opt.num_cpu_threads)});
      core(command, "Assemble contigs from SdBG for k = " + number(k));
      atomic_json(receipt, assembly_signatures());
    }, [&]() {
      if (!exists(receipt)) return false;
      try { return read_json(receipt) == assembly_signatures(); }
      catch (const std::exception &) { return false; }
    });
  }
  void graph_sequences(int k, int from) {
    std::string output = graph(k);
    const auto key = "sequence-graph-k" + number(k);
    checkpoint(from ? graph_checkpoint(key, Phase::Flanking, k) : key, {output + ".sdbg_info"}, [&]() {
      Args args{"seq2sdbg"}; auto common = graph_options(k, output, from);
      args.insert(args.end(), common.begin(), common.end());
      uint64_t bases = 0;
      const bool high_k = from && local_assembly_round(Phase::Flanking, k);
      const bool consensus_only = opt.flanking_consensus_only && from && !high_k;
      if (!from && has_weighted_reads(output)) {
        add_weighted_reads(args, output);
      } else if (!consensus_only && exists(output + ".edges.0")) {
        args.insert(args.end(), {"--input_prefix", output});
        for (int shard = 0; exists(output + ".edges." + number(shard)); ++shard)
          bases += size(output + ".edges." + number(shard));
      }
      if (from) {
        std::string prefix = contig(from);
        for (const auto &input : std::vector<std::pair<std::string, std::string>>{
             {"--addi_contig", ".addi.fa"}, {"--local_contig", ".local.fa"}}) {
          if (input.first == "--local_contig" && !use_local_input(Phase::Flanking, k)) continue;
          if (exists(prefix + input.second)) { args.insert(args.end(), {input.first, prefix + input.second}); bases += size(prefix + input.second); }
        }
        if (exists(prefix + ".contigs.fa")) {
          args.insert(args.end(), {"--contig", prefix + ".contigs.fa", "--bubble", prefix + ".bubble_seq.fa"});
          if (consensus_only || high_k) {
            bases += size(prefix + ".contigs.fa");
            if (exists(prefix + ".bubble_seq.fa")) bases += size(prefix + ".bubble_seq.fa");
          }
        }
      }
      if (from && !bases) throw EarlyTerminate{from};
      core(args, "Build graph for k = " + number(k));
    });
  }
  void extract_ends(const std::string &label, const std::string &source, const std::string &output) {
    mkdirs(parent(output));
    enum Side : uint8_t { Whole, Start, End };
    struct Record {
      size_t header, sequence;
      uint64_t prefix;
      uint16_t length;
      Side side;
    };
    std::string fasta;
    std::vector<Record> records;
    auto add = [&](const std::string &header, const char *sequence, size_t length, Side side) {
      const auto begin = fasta.size();
      fasta.append(header).push_back('\n');
      const auto offset = fasta.size();
      fasta.append(sequence, length).push_back('\n');
      // The first eight bytes usually decide the sequence comparison.
      uint64_t prefix = 0;
      for (size_t i = 0; i < std::min(length, sizeof(prefix)); ++i)
        prefix |= uint64_t(static_cast<unsigned char>(sequence[i])) << (56 - 8 * i);
      records.push_back({begin, offset, prefix, static_cast<uint16_t>(length), side});
    };
    uint64_t whole = 0, divided = 0;
    read_fasta(source, [&](const std::string &header, const std::string &sequence) {
      const size_t begin = header.find_first_not_of(" \t", 1);
      const auto name_end = header.find_first_of(" \t", begin);
      const auto name_length = (name_end == std::string::npos ? header.size() : name_end) - begin;
      if (sequence.size() < 580) {
        const auto end = begin + name_length;
        const auto side = name_length >= 6 && header.compare(end - 6, 6, "|start") == 0 ? Start :
                          name_length >= 4 && header.compare(end - 4, 4, "|end") == 0 ? End : Whole;
        add(header, sequence.data(), sequence.size(), side);
        ++whole;
      } else {
        const auto name = header.substr(begin, name_length);
        const auto length = std::to_string(sequence.size());
        add('>' + name + "|start source_length=" + length + " region=1-290", sequence.data(), 290, Start);
        add('>' + name + "|end source_length=" + length + " region=" +
            std::to_string(sequence.size() - 289) + '-' + length, sequence.data() + sequence.size() - 290, 290, End);
        ++divided;
      }
    });
    std::sort(records.begin(), records.end(), [&](const Record &a, const Record &b) {
      if (a.prefix != b.prefix) return a.prefix < b.prefix;
      const int cmp = fasta.compare(a.sequence, a.length, fasta, b.sequence, b.length);
      if (cmp != 0) return cmp < 0;
      if (a.side != b.side) return a.side < b.side;
      return fasta.compare(a.header, a.sequence - a.header, fasta, b.header, b.sequence - b.header) < 0;
    });
    auto record_size = [](const Record &record) { return record.sequence - record.header + record.length + 1; };
    bool same = exists(output) && size(output) == fasta.size();
    if (same) {
      std::ifstream previous(output, std::ios::binary);
      char buffer[4096];
      for (const auto &record : records) {
        size_t remaining = record_size(record), offset = record.header;
        while (remaining) {
          const auto chunk = std::min(remaining, sizeof(buffer));
          if (!previous.read(buffer, chunk) || std::memcmp(buffer, fasta.data() + offset, chunk) != 0) {
            same = false;
            break;
          }
          remaining -= chunk;
          offset += chunk;
        }
        if (!same) break;
      }
    }
    if (!same) {
      const auto temporary = output + ".tmp";
      try {
        std::ofstream sorted(temporary, std::ios::binary);
        for (const auto &record : records) sorted.write(fasta.data() + record.header, record_size(record));
        sorted.close();
        if (!sorted) throw Error("Cannot write " + temporary);
        replace(temporary, output);
      } catch (...) { remove_file(temporary); throw; }
    }
    log("Contig ends from " + label + ": " + number(whole) + " whole, " + number(divided) + " split");
  }
  Args recruitment_options(const std::string &mode, const std::string &reference,
                           const std::string &output) const {
    Args args{mode, "-c", reference, "-l", lib(), "-t", number(opt.num_cpu_threads),
              "-o", output, "--max_reads_per_end", number(opt.recruit_max_reads_per_end)};
    if (opt.recruit_keep_all) args.push_back("--recruit_keep_all");
    return args;
  }
  std::string walk_contigs(int from, int to, const std::string &input, const std::string &output,
                           bool pooled = false, bool initial = false) {
    const auto manifest = opt.out_dir + "/tmp/flash/assembly_inputs.json";
    if (!opt.merge_pairs || !exists(manifest) || read_json(manifest).empty()) return input;
    const auto directory = parent(ends(to)) + (initial ? "/initial-local-walk" : "/local-walk");
    const auto reference = directory + "/ends.fa";
    const auto walks = directory + "/walks.tsv";
    const auto stage = std::string(kLocalWalkVersion) + (initial ? "-initial-k" : "-k") +
                       number(from) + "-to-k" + number(to);
    checkpoint(stage, {output, output + ".info", walks}, [&]() {
      mkdirs(directory);
      mkdirs(parent(output));
      write_walk_reference(input, reference, kFlankingAnchorEndLength);
      try {
        if (size(reference)) {
          Args args{"local"};
          const auto params = recruitment_options("--recruit_walk", reference, walks + ".tmp");
          args.insert(args.end(), params.begin(), params.end());
          const auto target = pooled ? "pooled contig ends" : "k = " + number(from) + " contig ends";
          core(args, "Recruit packed reads to " + target + " for local k-mer walks before k = " +
                     number(to), true);
        } else {
          atomic_text(walks + ".tmp", "");
        }
        apply_end_walks(input, walks + ".tmp", output, kFlankingAnchorEndLength);
        replace(walks + ".tmp", walks);
      } catch (...) {
        remove_file(walks + ".tmp");
        remove_file(output + ".tmp");
        throw;
      }
    });
    return output;
  }
  void consensus_local(int k, int to, const std::string &source, const std::string &reference,
                       const std::string &output, const std::string &stage = "",
                       ConsensusMapper mapper_kind = ConsensusMapper::Minimap2, bool pooled = false) {
    checkpoint(stage + "consensus-local-read-support-primary-580-all-flash-v10-k" + number(k) + "-k" + number(to),
               {output, output + ".info"}, [&]() {
      const auto label = pooled ? std::string("pooled assemblies") : "k = " + number(k);
      const auto target_ends = pooled ? std::string("pooled contig ends") : label + " contig ends";
      log(pooled ? "Consensus local contigs from pooled assemblies for k = " + number(to) :
                   "Consensus local contigs for k = " + number(k) + " -> " + number(to));
      std::string manifest = opt.out_dir + "/tmp/flash/assembly_inputs.json";
      if (!opt.merge_pairs || !exists(manifest)) {
        atomic_text(output, ""); atomic_text(output + ".info", "0 0\n");
        log("No FLASH assembly read libraries; write empty consensus local contigs"); return;
      }
      Args queries = read_json(manifest).get<Args>();
      extract_ends(label, source, reference);
      if (queries.empty() || !size(reference)) { atomic_text(output, ""); atomic_text(output + ".info", "0 0\n"); return; }
      std::string mapping = parent(reference) + "/flank_mapping"; mkdirs(mapping);
      const bool endmap = mapper_kind == ConsensusMapper::Endmap;
      const bool recruit = mapper_kind == ConsensusMapper::LocalConsensus;
      Args params{"-x", "sr", "-a", "-Y", "--secondary=no", "--frag=no", "--sam-outward-only",
                  "-t", number(opt.num_cpu_threads), "-I", "55G"};
      if (endmap) params = {"-t", number(opt.num_cpu_threads)};
      if (recruit) params = recruitment_options("--recruit_sam", reference, mapping + "/recruit");
      Json configuration{{"version", MM_VERSION}, {"parameters", params}, {"reference", signature(reference)},
                         {"reference_order", "sequence-end-header-v1"}};
      if (endmap) configuration["version"] = kEndmapVersion;
      if (recruit) {
        configuration["version"] = "local-recruitment-v1";
        configuration["packed_reads"] = signature(lib() + ".bin");
      }
      configuration["queries"] = Json::array();
      for (const auto &query : queries) configuration["queries"].push_back(signature(query));
      const bool use_bam = !recruit && (endmap ? opt.endmap_consensus_input == "bam" : opt.samtools_consensus);
      const bool stream = recruit || (endmap && !use_bam);
      const auto raw = mapping + (use_bam ? "/reads.bam" : "/reads.sam");
      const auto compression_threads = number(std::min(7, opt.num_cpu_threads - 1));
      const auto map_message = "Map assembly reads to " + target_ends + " (" +
          number(queries.size()) + " read libraries, one index)";
      Args mapper{recruit ? "local" : endmap ? "endmap" : "minimap2"};
      mapper.insert(mapper.end(), params.begin(), params.end());
      auto alignment = raw;
      if (!stream) {
        const auto mapping_manifest = mapping + (use_bam ? "/mapping-bam.json" : "/mapping.json");
        const Args alignments{raw};
        if (use_bam) configuration["format"] = "filtered-bam-compact-header-v1";
        bool cached = false;
        if (opt.continue_mode && exists(mapping_manifest)) {
          Json previous = read_json(mapping_manifest);
          cached = previous.value("configuration", Json()) == configuration && previous.value("outputs", Json()) == Json(alignments);
          if (!exists(raw) || !size(raw)) cached = false;
          if (cached && use_bam && previous.value("bam", Json()) != signature(raw)) cached = false;
        }
        if (!cached) {
          remove_file(mapping_manifest);
          Args args = mapper;
          const auto sam = use_bam ? mapping + "/reads.sam.tmp" : raw + ".tmp";
          const auto targets = mapping + "/mapped-targets.tmp";
          if (use_bam) args.insert(args.end(), {endmap ? "--targets" : "--sam-outward-targets", targets});
          args.insert(args.end(), {"-o", sam, reference});
          args.insert(args.end(), queries.begin(), queries.end());
          try {
            core(args, map_message, true);
            if (use_bam) {
              samtools({"view", "-b", "-1", "-@", compression_threads, "-t", targets, "-o", raw + ".tmp", sam},
                       "Compress filtered alignments to BAM");
              remove_file(sam); remove_file(targets);
            }
            replace(raw + ".tmp", raw);
          } catch (...) {
            remove_file(sam); remove_file(raw + ".tmp");
            if (use_bam) remove_file(targets);
            throw;
          }
          Json manifest{{"configuration", configuration}, {"outputs", alignments}};
          if (use_bam) manifest["bam"] = signature(raw);
          atomic_json(mapping_manifest, manifest);
        } else log("Reuse contig-end mappings for k = " + number(k));
        if (use_bam && !endmap) {
          alignment = mapping + "/reads.sorted.bam";
          const auto sort_manifest = mapping + "/sort-bam.json";
          const auto source = signature(raw);
          bool sorted = cached && exists(sort_manifest) && exists(alignment) && size(alignment);
          if (sorted) {
            const auto previous = read_json(sort_manifest);
            sorted = previous.value("source", Json()) == source && previous.value("bam", Json()) == signature(alignment);
          }
          if (!sorted) {
            remove_file(sort_manifest);
            const auto scratch = mapping + "/bam-sort.tmp";
            remove_tree(scratch);
            mkdirs(scratch);
            try {
              samtools({"sort", "-@", number(std::min(16, opt.num_cpu_threads)), "-m", "256M", "-l", "1",
                        "-T", scratch + "/chunk", "-O", "bam", "-o", alignment + ".tmp", raw},
                       "Sort filtered BAM by reference and position");
              replace(alignment + ".tmp", alignment);
              remove_tree(scratch);
            } catch (...) { remove_tree(scratch); remove_file(alignment + ".tmp"); throw; }
            atomic_json(sort_manifest, {{"source", source}, {"bam", signature(alignment)}});
          } else log("Reuse sorted BAM for k = " + number(k));
        }
      }
      std::string extended = reference.substr(0, reference.size() - 3) + ".extended.fa";
      std::string stats = mapping + "/consensus.tsv";
      Args args{"endconsensus", "--independent-reads", "-t", number(opt.num_cpu_threads),
                reference, extended + ".tmp", stats + ".tmp", alignment};
      std::vector<Args> input_commands;
      if (stream) {
        log(recruit ? "Recruit packed reads to " + target_ends : map_message);
        Args command{executable, "--core"};
        command.insert(command.end(), mapper.begin(), mapper.end());
        if (!recruit) {
          command.push_back(reference);
          command.insert(command.end(), queries.begin(), queries.end());
        }
        input_commands.push_back(std::move(command));
      } else if (use_bam) {
        Args decode{"view", "-@", compression_threads};
        if (endmap) decode.push_back("-h");
        decode.push_back(alignment);
        input_commands.push_back(samtools_command(decode));
      }
      if (endmap) {
        input_commands.push_back({executable, "--core", "refsort", "-t",
                                  number(std::min(16, opt.num_cpu_threads)), "--tmp-dir", mapping});
      }
      if (!input_commands.empty()) {
        args.insert(args.begin() + 1, "--reference-sorted");
        args.back() = "-";
      }
      try {
        core(args, pooled ? "Build outward consensus from pooled contig ends for k = " + number(to) :
                           "Build outward contig-end consensus at k = " + number(k), true, "", input_commands);
        replace(extended + ".tmp", extended); replace(extended + ".tmp.info", extended + ".info"); replace(stats + ".tmp", stats);
      } catch (...) { remove_file(extended + ".tmp"); remove_file(extended + ".tmp.info"); remove_file(stats + ".tmp"); throw; }
      Json consensus{{"algorithm", "outward-plurality-read-support-primary-580-all-flash-v10"},
                     {"reference", signature(reference)}};
      if (stream) {
        consensus["input_mode"] = recruit ? "reference-grouped-local-recruitment" : "reference-grouped-stream";
        consensus["mapping"] = configuration;
      } else {
        consensus["alignments"] = Json::array({signature(alignment)});
        if (use_bam) consensus["input_mode"] = endmap ? "reference-grouped-bam" : "reference-sorted-bam";
      }
      atomic_json(mapping + "/consensus.json", consensus);
      copy(extended, output + ".tmp"); copy(extended + ".info", output + ".info.tmp");
      replace(output + ".tmp", output); replace(output + ".info.tmp", output + ".info");
    });
  }
  enum class LocalAssemblyMode { Flanking, Extension, Scaffold };
  void assemble_local(int from, int to, const std::string &source, const std::string &output,
                      LocalAssemblyMode mode = LocalAssemblyMode::Flanking) {
    const bool extension = mode == LocalAssemblyMode::Extension;
    const bool scaffolding = mode == LocalAssemblyMode::Scaffold;
    const std::string stage = scaffolding ? "final-contigs-scaffold-local-" :
                              extension ? "extend-contig-ends-" : "read-local-assembly-";
    checkpoint(stage + "k" + number(from) + "-to-k" + number(to), {output, output + ".info"}, [&]() {
      const auto tmp = output + ".tmp";
      remove_file(tmp);
      remove_file(tmp + ".info");
      try {
        Args args{"local", "-c", source, "-l", lib(), "-t", number(opt.num_cpu_threads),
                  "-o", tmp, "--kmax", number(to)};
        if (extension)
          args.insert(args.end(), {"--extend_ends", "--kmin", number(to), "--min_contig_len", "75"});
        core(args, std::string(scaffolding ? "Local assembly for scaffolding k = " :
                               extension ? "Local assembly for extension k = " : "Local assembly for flanking k = ") +
             number(to) + " from k = " + number(from));
        replace(tmp, output);
        replace(tmp + ".info", output + ".info");
      } catch (...) { remove_file(tmp); remove_file(tmp + ".info"); throw; }
    });
  }
  void prepare_local(Phase target_phase, int from, int to, const std::string &source,
                     const std::string &reference, const std::string &output, const std::string &stage = "") {
    if (use_local_assembly(target_phase, to)) assemble_local(from, to, source, output);
    else consensus_local(from, to, source, reference, output, stage);
  }
  void extend_contig_ends(int from, int to, const std::string &input, const std::string &output) {
    const auto reference = ends(to);
    checkpoint("local-extension-ends-k" + number(to), {reference, reference + ".info"}, [&]() {
      mkdirs(parent(reference));
      write_local_extension_ends(input, reference, kFlankingAnchorEndLength);
    });
    assemble_local(from, to, reference, output, LocalAssemblyMode::Extension);
  }
  std::string cut_out_consensus(int from, int to, const std::string &source,
                                const std::string &stage, ConsensusMapper mapper, bool pooled = false) {
    const auto directory = parent(ends(to)) + "/" + stage + "-consensus";
    mkdirs(directory);
    const auto output = directory + "/extensions.fa";
    const auto reference = directory + "/" + (pooled ? "pooled" : "k" + number(from)) + ".contig_ends.fa";
    consensus_local(from, to, source, reference, output, stage + "-", mapper, pooled);
    return output;
  }
  void seed(int source_k, const std::string &source) {
    int k = opt.flanking_k_list.front(); std::string output = graph(k);
    const bool with_iterative_edges = use_iterative_edges(Phase::Flanking, source_k, k, true);
    if (use_local_input(Phase::Flanking, k))
      prepare_local(Phase::Flanking, source_k, k, source + ".contigs.fa", seed_ends(k), source + ".local.fa", "seed-");
    if (with_iterative_edges) iterate(source_k, k, source + ".contigs.fa", source + ".bubble_seq.fa");
    checkpoint(graph_checkpoint("seed-from-k" + number(source_k), Phase::Flanking, k), {output + ".sdbg_info"}, [&]() {
      Args args{"seq2sdbg"}; auto common = graph_options(k, output, source_k);
      args.insert(args.end(), common.begin(), common.end());
      if (with_iterative_edges) args.insert(args.end(), {"--input_prefix", output});
      args.insert(args.end(), {"--contig", source + ".contigs.fa", "--bubble", source + ".bubble_seq.fa"});
      for (const auto &input : std::vector<std::pair<std::string, std::string>>{
           {"--addi_contig", ".addi.fa"}, {"--local_contig", ".local.fa"}}) {
        if (input.first == "--local_contig" && !use_local_input(Phase::Flanking, k)) continue;
        if (exists(source + input.second)) args.insert(args.end(), {input.first, source + input.second});
      }
      core(args, "Seed flanking k = " + number(k) + " from k = " + number(source_k) + " contigs");
    });
  }
  void iterate(int from, int to, const std::string &input = "", const std::string &bubbles = "",
               const std::string &stage = "iterate-k") {
    std::string output = graph(to);
    checkpoint(stage + number(from) + "-k" + number(to),
               {output + ".edges.info"}, [&]() {
      const auto bubble_input = bubbles.empty() ?
          (input.empty() ? contig(from) + ".bubble_seq.fa" : output + ".iterate-empty.bubble.fa") : bubbles;
      if (!input.empty() && bubbles.empty()) atomic_text(bubble_input, "");
      core({"iterate", "-c", input.empty() ? contig(from) + ".contigs.fa" : input,
            "-b", bubble_input,
            "-t", number(opt.num_cpu_threads), "-k", number(from), "-s", number(to - from),
            "-o", output, "-r", lib() + ".bin"},
           "Extract iterative edges from k = " + number(from) + " to " + number(to));
    });
  }
  void run_scaffolder(const Args &inputs, const std::string &local, const std::string &output,
                      bool graph_input) {
    Args command{"--native-scaffold", lib(), output, number(opt.min_contig_len),
                 number(opt.num_cpu_threads), Json(opt.scaffold_k_list).dump()};
    if (opt.scaffold_depth == "mhm2") command.push_back("--mhm2-depth");
    if (graph_input) command.push_back("--graph-input");
    if (opt.scaffold_bridge_local) {
      log("Use local assembly for scaffold bridges from " + local);
      command.insert(command.end(), {"--local-bridges", local});
    }
    command.insert(command.end(), inputs.begin(), inputs.end());
    log("command " + executable + " " + Json(command).dump(), false);
    run(executable, command, [&](const std::string &line) { log(line); });
  }
  void join_consensus(int from, const std::string &source, const std::string &extensions,
                      const std::string &output, const std::string &stage, bool scaffold) {
    checkpoint(stage, {output, output + ".info"}, [&]() {
      try {
        const auto stats = apply_end_consensus(source, extensions, output, kFlankingAnchorEndLength);
        log(std::string(scaffold ? "Join scaffold consensus to k = " : "Join initial consensus to k = ") +
            number(from) + (scaffold ? " scaffolds: " : " contigs: ") + number(stats.extended) +
            " contigs extended by " + number(stats.bases_added) + " bp");
      } catch (...) {
        remove_file(output + ".tmp");
        throw;
      }
    });
  }
  std::string scaffold_consensus(int from, int to, const std::string &source,
                                 const std::string &transition) {
    auto parents = source + ".contigs.fa";
    const auto local = source + ".local.fa";
    if (opt.scaffold_bridge_local || opt.scaffold_extend_local)
      assemble_local(from, to, parents, local);
    if (opt.scaffold_extend_local) {
      const auto extended = source + ".pre-scaffold.contigs.fa";
      checkpoint("scaffold-input-extend-" + transition, {extended, extended + ".info"}, [&]() {
        run(executable, {"--native-extend-local", parents, local, extended},
            [&](const std::string &line) { log(line); });
      });
      parents = extended;
    }
    const auto scaffolds = source + ".scaffolds.fa";
    checkpoint("scaffold-input-build-" + transition, {scaffolds, scaffolds + ".info"}, [&]() {
      log("Scaffold k = " + number(from) + " before the k = " + number(to) + " graph");
      run_scaffolder({parents}, local, scaffolds, true);
    });
    const auto extensions = cut_out_consensus(from, to, scaffolds, "scaffold", extension_mapper());
    const auto joined = source + ".scaffold.consensus.contigs.fa";
    join_consensus(from, scaffolds, extensions, joined, "scaffold-input-join-" + transition, true);
    return joined;
  }
  enum class CutOutStage { Ends, Pool, Whole };
  void cut_out_transition(int from, int to, const std::string &source, bool seeding,
                          Args &earlier_assemblies, CutOutStage stage) {
    const bool follow_pool = stage == CutOutStage::Whole;
    const bool scaffold_input = follow_pool && assembly_phase == Phase::Flanking &&
                                to == opt.scaffold_before_k;
    const bool pooled_consensus = stage == CutOutStage::Pool && seeding &&
        first_flanking_round(assembly_phase, to) && use_pooled_flanking_consensus();
    const bool with_local = use_local_input(assembly_phase, to);
    const bool local_ends = assembly_phase == Phase::Extension && opt.local_extension &&
                            opt.extension_sdbg && !opt.no_local;
    const auto mapper = extension_mapper();
    const bool walk = mapper == ConsensusMapper::LocalWalk;
    const bool follow_pool_extension = follow_pool && from < 100 && use_streaming_flanking_consensus();
    const std::string output = graph(to), original = source + ".contigs.fa";
    const std::string transition = "k" + number(from) + "-to-k" + number(to);
    std::string backbone, local_input, consensus_input;
    if (stage == CutOutStage::Pool) {
      const auto combined = contig(to) + ".last-assembly";
      backbone = combined + ".contigs.fa";
      checkpoint("cut-out-combine-" + transition, {backbone, backbone + ".info"}, [&]() {
        const auto total = combine_flanking_assemblies(earlier_assemblies, original, backbone);
        log("Pool " + number(total) + " full contigs from " + number(earlier_assemblies.size() + 1) +
            " assemblies for flanking k = " + number(to));
      });
      if (with_local) {
        local_input = combined + ".local.fa";
        prepare_local(assembly_phase, from, to, backbone, ends(to), local_input, "cut-out-pool-");
      }
      if (pooled_consensus && !walk)
        consensus_input = cut_out_consensus(from, to, backbone, "pooled-flanking", mapper, true);
    } else if (scaffold_input) {
      // Local sequences support bridges only. The joined FASTA already
      // contains the outward consensus, so do not feed either input twice.
      backbone = scaffold_consensus(from, to, source, transition);
    } else if (follow_pool) {
      backbone = original;
      if (with_local) {
        local_input = source + ".local.fa";
        prepare_local(assembly_phase, from, to, backbone, ends(to), local_input, "cut-out-last-");
      }
    } else {
      auto cut_out_source = original;
      if (local_ends) {
        local_input = source + ".local.fa";
        if (seeding && joins_initial_consensus()) {
          const auto extensions = cut_out_consensus(from, to, original, "extension", mapper);
          cut_out_source = source + ".consensus.extend.contigs.fa";
          join_consensus(from, original, extensions, cut_out_source, "join-initial-consensus-" + transition, false);
          assemble_local(from, to, cut_out_source, local_input, LocalAssemblyMode::Extension);
        } else {
          extend_contig_ends(from, to, original, local_input);
          if (opt.extension_consensus && !walk)
            consensus_input = cut_out_consensus(from, to, original, "extension", mapper);
        }
      } else if (with_local) {
        local_input = source + ".local.fa";
        const auto k = "k" + number(from);
        const auto reference = seeding && assembly_phase == Phase::Extension ?
            opt.out_dir + "/tmp/" + k + "/" + k + ".contig_ends.fa" : seeding ? seed_ends(to) : ends(from);
        prepare_local(assembly_phase, from, to, original, reference, local_input, "cut-out-backbone-");
      }
      backbone = source + ".end-contigs.fa";
      const auto archive = source + ".cut-out.contigs.fa";
      checkpoint("cut-out-backbone-" + transition, {backbone, backbone + ".info", archive, archive + ".info"}, [&]() {
        auto saved = write_flanking_cut_out(cut_out_source, backbone, archive, kFlankingAnchorEndLength);
        log("Save " + number(saved) + " full cut-out contigs before " +
            (assembly_phase == Phase::Extension ? "extension" : "flanking") + " k = " + number(to));
      });
      earlier_assemblies.push_back(original);
    }

    if (follow_pool_extension && !walk && !scaffold_input)
      consensus_input = cut_out_consensus(from, to, original, "flanking", mapper);
    const bool with_iterative_edges = use_iterative_edges(assembly_phase, from, to, seeding);
    if (with_iterative_edges)
      iterate(from, to, backbone, "", scaffold_input ? "scaffold-input-iterate-k" :
                                      follow_pool ? "iterate-cut-out-last-k" : "iterate-cut-out-k");
    auto key = (local_ends ? (!consensus_input.empty() ? "cut-out-local-and-consensus-extension-graph-" :
                                                       "cut-out-local-extension-graph-") :
                            follow_pool ? "cut-out-last-graph-" : "cut-out-graph-") + transition;
    if (follow_pool && !consensus_input.empty()) key += "-with-endmap-consensus";
    key = scaffold_input ? "scaffold-input-graph-" + transition :
                           graph_checkpoint(key, assembly_phase, to, pooled_consensus);
    checkpoint(key, {output + ".sdbg_info"}, [&]() {
      Args args{"seq2sdbg"};
      auto common = graph_options(to, output, from);
      args.insert(args.end(), common.begin(), common.end());
      if (with_iterative_edges) args.insert(args.end(), {"--input_prefix", output});
      args.insert(args.end(), {"--contig", backbone});
      if (!local_input.empty()) args.insert(args.end(), {"--local_contig", local_input});
      if (!consensus_input.empty()) args.insert(args.end(), {"--addi_contig", consensus_input});
      core(args, "Build cut-out " + std::string(assembly_phase == Phase::Extension ? "extension" : "flanking") +
                 " graph for k = " + number(to));
    });
    assemble(to, output);
  }
  void flanking_cut_out(int from, int to, const std::string &source, bool seeding, Args &earlier_assemblies) {
    const auto &ks = opt.flanking_k_list;
    const int pool_k = ks.size() > 1 ? ks[ks.size() - 2] : ks.back();
    const auto stage = to == pool_k ? CutOutStage::Pool : to == ks.back() ? CutOutStage::Whole : CutOutStage::Ends;
    cut_out_transition(from, to, source, seeding, earlier_assemblies, stage);
  }

  void assemble_contig_graph(int from, int to, const std::string &input,
                             const std::string &local_input, bool seeding = false) {
    const auto output = graph(to);
    const bool with_iterative_edges = use_iterative_edges(assembly_phase, from, to, seeding);
    if (with_iterative_edges) iterate(from, to, input, "", "iterate-updated-contigs-k");
    const auto stage = "contig-graph-k" + number(from) + "-to-k" + number(to);
    checkpoint(stage, {output + ".sdbg_info"}, [&]() {
      Args args{"seq2sdbg"};
      auto common = graph_options(to, output, from);
      args.insert(args.end(), common.begin(), common.end());
      if (with_iterative_edges) args.insert(args.end(), {"--input_prefix", output});
      args.insert(args.end(), {"--contig", input});
      if (!local_input.empty()) args.insert(args.end(), {"--local_contig", local_input});
      core(args, "Build " + std::string(assembly_phase == Phase::Extension ? "extension" : "flanking") +
                 " SdBG from contigs for k = " + number(to));
    });
    assemble(to, output);
  }

  int run_walk_workflow(int current, bool initial_seed) {
    Args earlier;
    auto source = contig(current);
    auto working = source + ".contigs.fa";
    const auto &extension = opt.extension_k_list;
    assembly_phase = Phase::Extension;
    if (initial_seed) {
      working = walk_contigs(current, extension.front(), working, source + ".kwalk.extend.contigs.fa", false, true);
    }

    for (size_t i = 0; i < extension.size(); ++i) {
      const int next = extension[i];
      const bool seeding = initial_seed && i == 0;
      if (!seeding && next <= current) continue;
      const auto local = source + ".local.fa";
      assemble_local(current, next, working, local, LocalAssemblyMode::Extension);
      earlier.push_back(working);
      const auto cut = source + ".end-contigs.fa";
      const auto archive = source + ".cut-out.contigs.fa";
      checkpoint("cut-out-walk-contigs-for-k" + number(next), {cut, cut + ".info", archive, archive + ".info"}, [&]() {
        const auto saved = write_flanking_cut_out(working, cut, archive, kFlankingAnchorEndLength);
        log("Cut out contig ends for k = " + number(next) + " (" + number(saved) + " full contigs saved)");
      });
      working = walk_contigs(current, next, cut, contig(next) + ".kwalk.extend.contigs.fa");
      assemble_contig_graph(current, next, working, local, seeding);
      current = next;
      source = contig(current);
      working = source + ".contigs.fa";
    }
    assemble_local(current, current, working, source + ".local.fa", LocalAssemblyMode::Extension);

    start_flanking();
    const auto &flanking = opt.flanking_k_list;
    const int first = flanking.front();
    const auto pool = contig(first) + ".last-assembly.contigs.fa";
    log("Start pooled flanking at k = " + number(first) + " from extension k = " + number(current));
    checkpoint("pool-main-contigs-for-k" + number(first), {pool, pool + ".info"}, [&]() {
      const auto count = combine_flanking_assemblies(earlier, working, pool);
      log("Pool " + number(count) + " full contigs from " + number(earlier.size() + 1) +
          " assemblies for flanking k = " + number(first));
    });
    working = pool;
    if (use_pooled_flanking_consensus()) {
      working = walk_contigs(current, first, pool, contig(first) + ".pooled.kwalk.extend.contigs.fa", true);
    }
    assemble_contig_graph(current, first, working, "", true);
    current = first;
    for (size_t i = 1; i < flanking.size(); ++i) {
      const int next = flanking[i];
      source = contig(current);
      working = source + ".contigs.fa";
      const auto local = source + ".local.fa";
      assemble_local(current, next, working, local);
      if (current < 100 && use_streaming_flanking_consensus())
        working = walk_contigs(current, next, working, contig(next) + ".kwalk.extend.contigs.fa");
      assemble_contig_graph(current, next, working, local);
      current = next;
    }
    source = contig(current);
    assemble_local(current, current, source + ".contigs.fa", source + ".local.fa");
    return current;
  }

  int run_extension_and_flanking(int current, bool initial_seed) {
    if (extension_mapper() == ConsensusMapper::LocalWalk && can_stream_flanking_consensus())
      return run_walk_workflow(current, initial_seed);
    Args earlier_assemblies;
    auto source = contig(current);
    auto extension_input = source + ".contigs.fa";
    const bool local_only = opt.local_extension && !opt.extension_sdbg && !opt.no_local;
    assembly_phase = Phase::Extension;
    for (int next : opt.extension_k_list) {
      const bool seeding = initial_seed && next == opt.extension_k_list.front();
      if (!seeding && next <= current) continue;
      if (seeding)
        log("Start cut-out extension at k = " + number(next) + " from initial assembly k = " + number(current));
      if (local_only) {
        earlier_assemblies.push_back(source + ".contigs.fa");
        const auto output = contig(next) + ".contigs.fa";
        mkdirs(contig_dir());
        extend_contig_ends(current, next, extension_input, output);
        if (size(output)) extension_input = output;
        else log("No outward extensions at k = " + number(next) + ". Reuse the previous ends for the next round");
      } else {
        cut_out_transition(current, next, source, seeding, earlier_assemblies, CutOutStage::Ends);
      }
      current = next;
      source = contig(current);
    }

    start_flanking();
    const int first = opt.flanking_k_list.front();
    log("Start pooled flanking at k = " + number(first) + " from extension k = " + number(current));
    cut_out_transition(current, first, source, true, earlier_assemblies, CutOutStage::Pool);
    current = first;
    for (int next : opt.flanking_k_list) if (next > current) {
      cut_out_transition(current, next, contig(current), false, earlier_assemblies, CutOutStage::Whole);
      current = next;
    }
    return current;
  }
  enum class AnchorStage { InitialAssembly, FlankingSeed, FlankingIteration };
  void anchor_transition(int from, int to, const std::string &source, AnchorStage stage) {
    const bool in_initial_assembly = stage == AnchorStage::InitialAssembly;
    const size_t end_length = in_initial_assembly ? initial_anchor_length(opt) : kFlankingAnchorEndLength;
    const bool use_threaded = !in_initial_assembly && opt.anchor_graph_thread;
    const bool best_hit = !in_initial_assembly && !use_threaded;
    const std::string output = in_initial_assembly ? initial_assembly_path(to, "assembly_graph") : graph(to);
    const std::string reduced_edges = in_initial_assembly ? initial_assembly_path(to, "reduced_edges") : "";
    const std::string original = source + ".contigs.fa";
    const std::string anchors = output + ".anchors.fa", no_bubbles = output + ".anchors.bubble.fa";
    const std::string outward = output + ".outward.fa", raw = output + ".anchor-unitigs";
    const bool seeding = stage == AnchorStage::FlankingSeed;
    const bool with_consensus = !in_initial_assembly && use_consensus(Phase::Flanking, to);
    const bool with_local_assembly = !in_initial_assembly && use_local_assembly(Phase::Flanking, to);
    const bool with_iterative_edges = !in_initial_assembly && use_iterative_edges(Phase::Flanking, from, to, seeding);
    if (with_consensus || with_local_assembly)
      prepare_local(Phase::Flanking, from, to, original, seeding ? seed_ends(to) : ends(from), source + ".local.fa",
                    seeding ? "anchor-seed-" : "");
    Args inputs{anchors, anchors + ".info"};
    if (with_iterative_edges) inputs.push_back(no_bubbles);
    if (with_consensus) inputs.insert(inputs.end(), {outward, outward + ".info"});
    const std::string anchor_stage = in_initial_assembly ? "end-anchors-k" : "end-anchors-290-k";
    checkpoint(anchor_stage + number(from) + "-to-k" + number(to), inputs, [&]() {
      write_end_anchors(original, anchors, end_length);
      if (with_iterative_edges) atomic_text(no_bubbles, "");
      if (with_consensus) write_outward_consensus(source + ".local.fa", outward, end_length);
      log("Prepare " + number(end_length) + " bp end anchors for " +
          (in_initial_assembly ? "initial assembly" : "flanking") + " k = " + number(to));
    });
    if (with_iterative_edges) iterate(from, to, anchors, no_bubbles, "iterate-anchors-k");
    checkpoint(graph_checkpoint("anchor-graph-k" + number(to), in_initial_assembly ? Phase::InitialAssembly : Phase::Flanking, to),
               {output + ".sdbg_info"}, [&]() {
      Args args{"seq2sdbg"}; auto common = graph_options(to, output, from);
      args.insert(args.end(), common.begin(), common.end());
      args.insert(args.end(), {"--contig", anchors});
      if (in_initial_assembly) args.insert(args.end(), {"--input_prefix", reduced_edges});
      else if (with_iterative_edges) args.insert(args.end(), {"--input_prefix", output});
      if (with_consensus) args.insert(args.end(), {"--local_contig", outward});
      else if (with_local_assembly) args.insert(args.end(), {"--local_contig", source + ".local.fa"});
      core(args, "Build end-anchor SdBG for k = " + number(to));
    });
    assemble(to, output, raw, original, end_length, use_threaded);
    std::string target = contig(to);
    const std::string raw_unitigs = raw + ".contigs.fa";
    const std::string candidates = use_threaded ? target + ".anchor-threaded.fa" : raw_unitigs;
    const int min_identity = best_hit ? opt.anchor_min_identity : 0;
    const std::string report = min_identity ? target + ".anchor-alignments.tsv" :
        opt.anchor_max_mismatches >= 0 ? target + ".anchor-matches.tsv" : "";
    Args restored{target + ".contigs.fa", target + ".contigs.fa.info"};
    if (!report.empty()) restored.push_back(report);
    if (in_initial_assembly) restored.insert(restored.end(), {target + ".bubble_seq.fa", target + ".bubble_seq.fa.info"});
    const std::string restore_stage = (use_threaded ?
        "restore-mixed-flanking-anchors-v2" : best_hit ? "restore-best-hit-flanking-anchors" :
        opt.anchor_max_mismatches > 0 ? "restore-short-seed-anchors" : "restore-reduction-anchors-only") +
        (min_identity ? "-identity-" + number(min_identity) :
         opt.anchor_max_mismatches > 0 ? "-" + number(opt.anchor_max_mismatches) : "") + "-k";
    checkpoint(restore_stage + number(to), restored, [&]() {
      if (use_threaded) log("Match stitched anchors to threaded contigs and whole anchors to raw unitigs for k = " + number(to));
      if (min_identity) log("Align anchors to raw SdBG unitigs at " + number(min_identity) + "% minimum identity for k = " + number(to));
      else if (best_hit) log("Restore original contigs at best hits in raw SdBG unitigs for k = " + number(to));
      auto stats = restore_end_anchors(original, candidates,
                                       target + ".contigs.fa", end_length, to, opt.num_cpu_threads,
                                       opt.anchor_max_mismatches, report,
                                       use_threaded ? raw_unitigs : "", best_hit, min_identity);
      if (in_initial_assembly) {
        // Ordinary flanking can use the restored contigs, but not synthetic graph alternatives.
        atomic_text(target + ".bubble_seq.fa", "");
        atomic_text(target + ".bubble_seq.fa.info", "0 0\n");
        remove_file(target + ".addi.fa");
        remove_file(target + ".addi.fa.info");
      }
      log("End-anchor restore at k = " + number(to) + ": " + number(stats.contigs) +
          " source contigs, " + number(stats.contigs - stats.joined) + " output contigs, " +
          number(stats.extended) + " with added sequence, " +
          number(stats.bases_added) + " bases added");
    });
  }
  Args final_sources(int k) const {
    Args sources;
    const auto &ks = assembly_phase == Phase::Extension ? opt.extension_k_list :
                     assembly_phase == Phase::Flanking || opt.initial_k_list.empty() ?
                     opt.flanking_k_list : opt.initial_k_list;
    for (const auto &name : entries(contig_dir())) {
      for (int assembled_k : ks) {
        if (assembled_k <= k && name == "k" + number(assembled_k) + ".final.contigs.fa")
          sources.push_back(contig_dir() + name);
      }
    }
    sources.push_back(contig(k) + ".contigs.fa");
    return sources;
  }
  void merge_final(int k) {
    auto sources = final_sources(k);
    checkpoint("final-contigs-k" + number(k), {final_path()}, [&]() {
      std::ofstream output(final_path() + ".tmp");
      std::vector<size_t> lengths;
      auto append = [&](const std::string &path) {
        read_fasta(path, [&](const std::string &header, const std::string &sequence) {
          if (sequence.size() >= static_cast<size_t>(opt.min_contig_len)) {
            output << header << '\n' << sequence << '\n'; lengths.push_back(sequence.size());
          }
        });
      };
      for (const auto &path : sources) append(path);
      output.close(); if (!output) throw Error("Cannot write final contigs");
      replace(final_path() + ".tmp", final_path());
      uint64_t total = 0, cumulative = 0, n50 = 0;
      for (auto length : lengths) total += length;
      std::sort(lengths.rbegin(), lengths.rend());
      for (auto length : lengths) { cumulative += length; if (cumulative >= (total + 1) / 2) { n50 = length; break; } }
      log(number(lengths.size()) + " contigs, total " + number(total) + " bp, N50 " + number(n50) + " bp");
    });
    scaffold_final(k, sources);
  }
  void scaffold_final(int k, const Args &sources) {
    if (opt.scaffold) {
      auto inputs = sources;
      std::string local;
      if (opt.scaffold_extend_local || opt.scaffold_bridge_local) {
        const auto prefix = contig(k);
        const auto input = sources.back();
        const auto stage = phase() + "read-local-assembly-k" + number(k) + "-to-k" + number(k);
        local = prefix + ".local.fa";
        // Only a local assembly made against this exact parent set can
        // supply the ordinal IDs used by the local extension routine.
        if (!visited.value(stage, false) || !exists(local)) {
          local = prefix + ".scaffold.local.fa";
          assemble_local(k, k, input, local, LocalAssemblyMode::Scaffold);
        }
      }
      if (opt.scaffold_extend_local) {
        const auto input = sources.back();
        const auto extended = contig(k) + ".extended.contigs.fa";
        checkpoint("final-contigs-scaffold-extend-v1-k" + number(k), {extended, extended + ".info"}, [&]() {
          log("Append overlapping local contig ends to " + input + " for scaffolding");
          run(executable, {"--native-extend-local", input, local, extended},
              [&](const std::string &line) { log(line); });
        });
        inputs.back() = extended;
      }
      checkpoint("final-contigs-scaffold-v1-k" + number(k), {scaffold_path()}, [&]() {
        log("Scaffold contigs using packed reads at k = " + Json(opt.scaffold_k_list).dump() +
            ", depth filter " + opt.scaffold_depth);
        run_scaffolder(inputs, local, scaffold_path(), false);
      });
    } else if (opt.continue_mode || opt.force_overwrite) {
      remove_file(scaffold_path());
    }
  }
  // A completed run can have had all its packed reads and graphs cleaned.
  // Restore just the library and reuse the actual last phase, including
  // assemblies that stopped before the end of their requested schedule.
  bool resume_scaffolding() {
    if (!scaffold_only) return false;
    int k = 0;
    Phase last = Phase::InitialAssembly;
    const std::string marker = "final-contigs-k";
    for (auto it = completed.cbegin(); it != completed.cend(); ++it) {
      size_t pos = it.key().find(marker);
      if (pos == std::string::npos || it.value() != true) continue;
      k = integer(it.key().substr(pos + marker.size()));
      if (it.key().find("flanking/") == 0) last = Phase::Flanking;
      else if (it.key().find("extension/") == 0) last = Phase::Extension;
      break;
    }
    if (!k) return false;
    assembly_phase = last;
    const auto sources = final_sources(k);
    assembly_phase = Phase::InitialAssembly;
    if (opt.scaffold && !exists(sources.back())) return false;
    visited = completed;
    if (opt.scaffold) {
      log("Reuse completed contig assembly for scaffolding");
      correct_reads();
      merge_reads();
      library();
    }
    assembly_phase = last;
    scaffold_final(k, sources);
    return true;
  }
  void cleanup_directory(const std::string &path) {
    if (!directory(path)) return;
    for (const auto &name : entries(path)) {
      std::string entry = path + "/" + name;
      if (name == "flash" && opt.merge_pairs) continue;
      if (name == "flanking" || name == "extension") {
        cleanup_directory(entry); if (entries(entry).empty()) remove_tree(entry); continue;
      }
      bool k_directory = name.size() > 1 && name[0] == 'k' &&
          name.find_first_not_of("0123456789", 1) == std::string::npos && directory(entry);
      if (k_directory) {
        for (const auto &child : entries(entry)) {
          bool retain = ends_with(child, ".contig_ends.fa") || ends_with(child, ".contig_ends.fa.info") ||
              ends_with(child, ".contig_ends.extended.fa") ||
              ends_with(child, ".contig_ends.extended.fa.info") ||
              (opt.merge_pairs && (child == "flank_mapping" || child == "seed"));
          if (!retain) remove_tree(entry + "/" + child);
        }
        if (entries(entry).empty()) remove_tree(entry);
      } else remove_tree(entry);
    }
  }
 public:
  Driver(Options options, std::string path) : opt(std::move(options)), executable(std::move(path)) {}
  ~Driver() {
    try { stop_producers(); if (!runtime_directory.empty()) remove_tree(runtime_directory); } catch (...) {}
  }
  int execute(int argc, char **argv) {
    setup(argc, argv);
    if (opt.continue_mode && finished()) {
      log("Assembly already completed: " + final_path()); return 0;
    }
    if (!resume_scaffolding()) assemble_workflow();
    if (!opt.keep_tmp_files) {
      if (absolute(opt.temp_dir) == absolute(opt.out_dir + "/tmp")) cleanup_directory(opt.temp_dir);
      else remove_tree(opt.temp_dir);
    }
    atomic_text(opt.out_dir + "/done", "");
    log("ALL DONE. Time elapsed: " + number(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()) + " seconds");
    if (opt.test_mode && !opt.keep_tmp_files) remove_tree(opt.out_dir);
    return 0;
  }
 private:
  void assemble_workflow() {
    correct_reads(); merge_reads(); library();
    if (opt.legacy_k_list) log("Shared k list (legacy): " + Json(opt.k_list).dump());
    if (opt.initial_k_list.size() == 1) log("Initial assembly k: " + number(opt.initial_k_list.front()));
    else log("Initial assembly k list: " + Json(opt.initial_k_list).dump());
    if (!opt.extension_k_list.empty()) log("Extension k list: " + Json(opt.extension_k_list).dump());
    log("Flanking k list: " + Json(opt.flanking_k_list).dump());
    const int first_flanking_k = opt.flanking_k_list.front();
    if (opt.local_extension && !opt.no_local)
      log("Use read-local assembly for contig-end extension and between flanking graphs");
    else if (use_consensus(Phase::Flanking, first_flanking_k) &&
        (!opt.initial_k_list.empty() || !opt.extension_k_list.empty()))
      log("Enable Minimap2 consensus for first flanking k = " + number(first_flanking_k));
    else if (!local_assembly_round(Phase::Flanking, first_flanking_k))
      log("Skip alignment and consensus for flanking k = " + number(first_flanking_k));
    if (opt.extension_consensus && !opt.no_local && !opt.extension_k_list.empty()) {
      if (opt.extension_consensus_mapper == "endmap")
        log("Add Endmap consensus using " + opt.endmap_consensus_input + " input to refsort");
      else if (extension_mapper() == ConsensusMapper::LocalWalk)
        log("Add local k-mer walks to extension graph backbones");
      else if (extension_mapper() == ConsensusMapper::LocalConsensus)
        log("Add consensus from locally recruited reads to extension graphs");
      else
        log("Add Minimap2 consensus to extension graphs");
    }
    const auto streamed_extension = extension_mapper() == ConsensusMapper::LocalWalk ? "local k-mer walks" :
        extension_mapper() == ConsensusMapper::LocalConsensus ? "local recruitment consensus" : "Endmap consensus";
    if (use_pooled_flanking_consensus())
      log(std::string("Add ") + streamed_extension + " before the first pooled flanking graph");
    if (use_streaming_flanking_consensus())
      log(std::string("Add ") + streamed_extension + " after " +
          (extension_mapper() == ConsensusMapper::LocalWalk ? "local assembly at " : "flanking assemblies at ") +
          "flanking k values below 100");
    if (opt.flanking_consensus_only) {
      if (opt.local_extension)
        log("Skip iterative read edges through flanking k = 100");
      else
        log("Consensus-only mode for extension and flanking through k = 100: no iterative read-derived edges");
    }
    try {
      const auto &initial = opt.initial_k_list;
      const bool separate_extension = !opt.extension_k_list.empty();
      if (!initial.empty()) log("Start initial assembly");
      if (separate_extension && initial.empty()) assembly_phase = Phase::Extension;
      int first = initial_k();
      bool first_built = opt.kmin_1pass && initial.empty();
      if (first_built) {
        std::string output = graph(first);
        checkpoint("first-one-pass", {output + ".sdbg_info"}, [&]() {
          Args args{"read2sdbg", "-k", number(first), "-m", number(opt.min_count),
                    "--host_mem", number(host_mem), "--mem_flag", number(opt.mem_flag),
                    "--output_prefix", output, "--num_cpu_threads", number(opt.num_cpu_threads), "--read_lib_file", lib()};
          core(args, "Build first graph in one pass");
        });
      } else count(first, true);
      for (size_t i = 1; i < initial.size(); ++i) {
        int from = initial[i - 1], to = initial[i];
        count(to, false);
        reduce(from, to);
      }
      int current;
      if (!initial.empty()) {
        current = initial.back();
        if (initial.size() == 1) { graph_sequences(current, 0); assemble(current, graph(current)); }
        else {
          std::string output = initial_assembly_path(current, "assembly_graph");
          graph_edges(current, read_count(current), output, "reverse-reduction-start-graph-k" + number(current));
          assemble(current, output);
          for (size_t i = initial.size() - 1; i > 0; --i) {
            int target = initial[i - 1];
            if (opt.initial_end_anchors) {
              anchor_transition(current, target, contig(current), AnchorStage::InitialAssembly);
            } else {
              std::string target_graph = initial_assembly_path(target, "assembly_graph");
              graph_edges(target, initial_assembly_path(target, "reduced_edges"), target_graph,
                          "reverse-reduction-graph-k" + number(current) + "-to-k" + number(target), current);
              assemble(target, target_graph);
            }
            current = target;
          }
        }
      } else {
        current = first;
        if (!first_built) graph_sequences(current, 0);
        assemble(current, graph(current));
      }
      if (separate_extension) {
        current = run_extension_and_flanking(current, !initial.empty());
      } else {
        Args earlier_flanking_assemblies;
        if (!initial.empty()) {
          const auto source = contig(current);
          const int source_k = current;
          start_flanking();
          current = opt.flanking_k_list.front();
          log("Restarting flanking assembly at k = " + number(current) + " from k = " + number(source_k));
          if (opt.flanking_end_anchors) flanking_cut_out(source_k, current, source, true, earlier_flanking_assemblies);
          else if (opt.flanking_stitched_anchors) anchor_transition(source_k, current, source, AnchorStage::FlankingSeed);
          else { seed(source_k, source); assemble(current, graph(current)); }
        }
        for (int next : opt.flanking_k_list) if (next > current) {
          if (opt.flanking_end_anchors) {
            flanking_cut_out(current, next, contig(current), false, earlier_flanking_assemblies);
          } else {
            const auto source = contig(current);
            if (opt.flanking_stitched_anchors)
              anchor_transition(current, next, source, AnchorStage::FlankingIteration);
            else {
              if (use_local_input(Phase::Flanking, next))
                prepare_local(Phase::Flanking, current, next, source + ".contigs.fa", ends(current), source + ".local.fa");
              if (use_iterative_edges(Phase::Flanking, current, next)) iterate(current, next);
              graph_sequences(next, current); assemble(next, graph(next));
            }
          }
          current = next;
        }
      }
      merge_final(current);
    } catch (const EarlyTerminate &early) { merge_final(early.k); }
  }
};
}  // namespace

int workflow_main(int argc, char **argv) {
  try {
    install_signals();
    std::string self = executable_path(argv[0]);
    Options options = parse(argc, argv);
    if (options.test_mode && options.out_dir.empty()) {
      const char *temp = std::getenv("TMPDIR");
      options.out_dir = temporary_directory(std::string(temp ? temp : "/tmp") + "/klong-test-");
      options.force_overwrite = true;
    }
    Driver driver(std::move(options), self);
    return driver.execute(argc, argv);
  } catch (const std::exception &error) { std::cerr << "klong: " << error.what() << '\n'; return 1; }
}
}  // namespace native
