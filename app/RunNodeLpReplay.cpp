#include <iostream>
#include "util/HighsNodeLpTrace.h"

int main(int argc, char** argv) {
  bool no_limit = false, persistence = false, dual_row = false;
  bool ar_position = false;
  bool usage_error = false;
  const char* trace = nullptr;
  for (int i = 1; i < argc; ++i) {
    const std::string value = argv[i];
    if (value == "--allow-persistence-change") persistence = true;
    else if (value == "--allow-dual-row-price-change") dual_row = true;
    else if (value == "--allow-ar-position-change") ar_position = true;
    else if (value == "--no-time-limit") no_limit = true;
    else if (!trace && !value.empty() && value[0] != '-') trace = argv[i];
    else usage_error = true;
  }
  if (usage_error || !trace) {
    std::cerr << "Usage: highs-node-lp-replay"
                 " [--allow-persistence-change] [--allow-dual-row-price-change]"
                 " [--allow-ar-position-change] [--no-time-limit] TRACE_FILE\n";
    return 2;
  }
  HighsNodeLpReplayResult result;
  return replayNodeLpTrace(trace, result, std::cout, no_limit, persistence,
                           dual_row, ar_position) ? 0 : 1;
}
