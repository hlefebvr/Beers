#include <iostream>
#include "util/HighsNodeLpTrace.h"

int main(int argc, char** argv) {
  bool allow_row_change = false;
  bool allow_reuse_change = false;
  bool allow_rowmax_change = false;
  int i = 1;
  for (; i < argc - 1; ++i) {
    const std::string argument(argv[i]);
    if (argument == "--allow-cutoff-row-price-change") allow_row_change = true;
    else if (argument == "--allow-cutoff-price-reuse-change") allow_reuse_change = true;
    else if (argument == "--allow-infeas-rowmax-change") allow_rowmax_change = true;
    else break;
  }
  if (i != argc - 1 || std::string(argv[i]).compare(0, 2, "--") == 0) {
    std::cerr << "Usage: highs-node-lp-replay [--allow-cutoff-row-price-change] [--allow-cutoff-price-reuse-change] [--allow-infeas-rowmax-change] TRACE_FILE\n";
    return 2;
  }
  HighsNodeLpReplayResult result;
  return replayNodeLpTrace(argv[i], result, std::cout, allow_row_change,
                           allow_reuse_change, allow_rowmax_change) ? 0 : 1;
}
