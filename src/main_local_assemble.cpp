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

#include <omp.h>
#include <iostream>
#include <string>
#include <stdexcept>

#include "localasm/local_assemble.h"
#include "utils/options_description.h"
#include "utils/utils.h"

namespace {

LocalAsmOption ParseLocalAsmOptions(int argc, char *argv[]) {
  LocalAsmOption opt;
  OptionsDescription desc;

  desc.AddOption("contig_file", "c", opt.contig_file, "contig file");
  desc.AddOption("lib_file_prefix", "l", opt.lib_file_prefix,
                 "lib file prefix");
  desc.AddOption("kmin", "", opt.kmin, "");
  desc.AddOption("kmax", "", opt.kmax, "");
  desc.AddOption("step", "", opt.step, "");
  desc.AddOption("seed_kmer", "", opt.seed_kmer,
                 "kmer size for seeding alignments");
  desc.AddOption("min_contig_len", "", opt.min_contig_len, "");
  desc.AddOption("min_mapping_len", "", opt.min_mapping_len, "");
  desc.AddOption("sparsity", "", opt.sparsity, "sparsity of hash mapper");
  desc.AddOption("similarity", "", opt.similarity,
                 "alignment similarity threshold");
  desc.AddOption("extend_ends", "", opt.extend_ends,
                 "output only outward extensions of the contig ends");
  desc.AddOption("recruit_sam", "", opt.recruit_sam,
                 "write recruited outward alignments in reference order to stdout; -o sets the spill prefix");
  desc.AddOption("recruit_walk", "", opt.recruit_walk,
                 "walk recruited read graphs and write reference, left extension, right extension as TSV");
  desc.AddOption("recruit_keep_all", "", opt.recruit_keep_all,
                 "retain all eligible placements before applying any per-end limit");
  desc.AddOption("max_reads_per_end", "", opt.max_reads_per_end,
                 "cap recruited reads per end; 0 disables the per-end cap");
  desc.AddOption("num_threads", "t", opt.num_threads, "");
  desc.AddOption("output_file", "o", opt.output_file, "");

  try {
    desc.Parse(argc, argv);
    if (opt.contig_file == "") {
      throw std::logic_error("no contig file!");
    }
    if (opt.lib_file_prefix == "") {
      throw std::logic_error("no read file!");
    }
    if (opt.output_file == "") {
      throw std::logic_error("no output file!");
    }
    if (opt.recruit_sam && opt.recruit_walk) {
      throw std::logic_error("Choose one of --recruit_sam or --recruit_walk");
    }
    if (opt.recruit_keep_all && !opt.recruit_sam && !opt.recruit_walk) {
      throw std::logic_error("--recruit_keep_all requires --recruit_sam or --recruit_walk");
    }
    if (opt.num_threads == 0) {
      opt.num_threads = omp_get_max_threads();
    }
  } catch (std::exception &e) {
    std::cerr << e.what() << std::endl;
    std::cerr << "Usage: " << argv[0]
              << " -c contigs.fa -r reads.fq -o out.local_contig.fa"
              << std::endl;
    std::cerr << "options:" << std::endl;
    std::cerr << desc << std::endl;
    exit(1);
  }
  return opt;
}
}  // namespace

int main_local(int argc, char **argv) {
  AutoMaxRssRecorder recorder;
  auto opt = ParseLocalAsmOptions(argc, argv);
  omp_set_num_threads(opt.num_threads);
  try {
    RunLocalAssembly(opt);
  } catch (const std::exception &error) {
    xerr("Local assembly failed: {s}\n", error.what());
    return 1;
  }
  return 0;
}
