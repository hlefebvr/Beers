#include <iostream>
#include "util/HighsNodeLpTrace.h"

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "Usage: highs-node-lp-replay TRACE_FILE\n";
    return 2;
  }
  HighsNodeLpReplayResult result;
  return replayNodeLpTrace(argv[1], result, std::cout) ? 0 : 1;
}
