#include "platform.h"
#include "end_anchors.h"
#include "scaffolding.h"
#include <cstring>
#include <iostream>

int klong_core_main(int argc, char **argv);
namespace native { int workflow_main(int argc, char **argv); }

#ifdef KLONG_BUNDLED_SAMTOOLS
extern "C" int klong_samtools_main(int argc, char **argv);
#endif

int main(int argc, char **argv) {
#ifdef KLONG_BUNDLED_SAMTOOLS
  if (argc > 1 && std::strcmp(argv[1], "samtools") == 0)
    return klong_samtools_main(argc - 1, argv + 1);
#endif
  if (argc > 1 && std::strcmp(argv[1], "--core") == 0)
    return klong_core_main(argc - 1, argv + 1);
  if (argc > 1 && std::strcmp(argv[1], "--native-extend-local") == 0) {
    if (argc != 5) return 2;
    try {
      native::extend_scaffold_contigs(argv[2], argv[3], argv[4]);
      return 0;
    } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
  }
  if (argc > 1 && std::strcmp(argv[1], "--native-scaffold") == 0) {
    if (argc < 8) return 2;
    try {
      bool depth = std::strcmp(argv[7], "--mhm2-depth") == 0;
      int first = depth ? 8 : 7;
      const bool graph_input = first < argc && std::strcmp(argv[first], "--graph-input") == 0;
      if (graph_input) ++first;
      std::string local;
      if (first < argc && std::strcmp(argv[first], "--local-bridges") == 0) {
        if (first + 2 >= argc) return 2;
        local = argv[first + 1];
        first += 2;
      }
      if (first >= argc) return 2;
      native::scaffold(argv[2], argv[3], std::stoi(argv[4]), std::stoi(argv[5]),
                       native::Json::parse(argv[6]).get<std::vector<int>>(),
                       std::vector<std::string>(argv + first, argv + argc), depth, local, graph_input);
      return 0;
    } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
  }
  if (argc > 1 && std::strcmp(argv[1], "--native-decompress") == 0) {
    if (argc != 4) return 2;
    try { native::decompress(argv[2], argv[3]); return 0; }
    catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
  }
  if (argc > 1 && std::strcmp(argv[1], "--native-restore-anchors") == 0) {
    if (argc < 7 || argc > 13 || (argc >= 12 && std::strcmp(argv[11], "best") != 0)) return 2;
    try {
      native::restore_end_anchors(argv[2], argv[3], argv[4], std::stoul(argv[5]), std::stoul(argv[6]),
                                  argc >= 8 ? std::stoi(argv[7]) : 1,
                                  argc >= 9 ? std::stoi(argv[8]) : -1, argc >= 10 ? argv[9] : "",
                                  argc >= 11 ? argv[10] : "", argc >= 12, argc == 13 ? std::stoi(argv[12]) : 0);
      return 0;
    } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
  }
  if (argc > 1 && std::strcmp(argv[1], "--native-info") == 0) {
#ifdef KLONG_BUNDLED_SAMTOOLS
    constexpr bool bundled_samtools = true;
#else
    constexpr bool bundled_samtools = false;
#endif
    std::cout << native::Json({{"workflow", "native-cpp"}, {"python_required", false},
                              {"core_linked", true}, {"bundled_pigz", native::bundled_pigz_size > 0},
                              {"bundled_samtools", bundled_samtools}}).dump() << '\n';
    return 0;
  }
  if (argc > 1 && argv[1][0] != '-') return klong_core_main(argc, argv);
  return native::workflow_main(argc, argv);
}
