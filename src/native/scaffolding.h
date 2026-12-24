#pragma once

#include <string>
#include <vector>

namespace native {
void extend_scaffold_contigs(const std::string &source, const std::string &local,
                             const std::string &output);
void scaffold(const std::string &library, const std::string &output,
              int min_length, int threads, const std::vector<int> &ks,
              const std::vector<std::string> &inputs, bool alignment_depth,
              const std::string &local_path, bool graph_input);
}  // namespace native
