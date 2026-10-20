#include <iostream>
#include "util/HighsNodeLpTrace.h"

int main(int argc, char** argv) {
  bool no_limit = false;
  bool usage_error = false;
  const char* trace = nullptr;
  for (int i = 1; i < argc; ++i) {
    const std::string value = argv[i];
    if (value == "--no-time-limit") no_limit = true;
    else if (!trace && !value.empty() && value[0] != '-') trace = argv[i];
    else usage_error = true;
  }
  if (usage_error || !trace) {
    std::cerr << "Usage: highs-node-lp-replay [--no-time-limit] TRACE_FILE\n";
    return 2;
  }
  HighsNodeLpReplayResult result;
  return replayNodeLpTrace(trace, result, std::cout, no_limit) ? 0 : 1;
}
