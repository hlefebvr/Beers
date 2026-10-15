#include <iostream>
#include "util/HighsNodeLpTrace.h"

int main(int argc, char** argv) {
  const bool allow_change = argc == 3 &&
      std::string(argv[1]) == "--allow-cutoff-row-price-change";
  if (argc != 2 && !allow_change) {
    std::cerr << "Usage: highs-node-lp-replay [--allow-cutoff-row-price-change] TRACE_FILE\n";
    return 2;
  }
  HighsNodeLpReplayResult result;
  return replayNodeLpTrace(argv[allow_change ? 2 : 1], result, std::cout,
                           allow_change) ? 0 : 1;
}
