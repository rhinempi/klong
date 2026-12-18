#include "native/platform.h"

#include <iostream>

int main(int argc, char **argv) {
  if (argc != 5) {
    std::cerr << "Usage: native_fastq_converter input output pigz-path threads\n";
    return 2;
  }
  try {
    native::install_signals();
    native::convert_fastq(argv[1], argv[2], argv[3], std::stoi(argv[4]),
                          [](const std::string &line) { std::cerr << line << '\n'; });
    return 0;
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
