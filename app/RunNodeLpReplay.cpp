#include <iostream>
#include <string>
#include "util/HighsNodeLpTrace.h"

int main(int argc, char** argv) {
  bool allow_change = false;
  bool ignore_time_limit = false;
  const char* trace = nullptr;
  bool usage_error = false;
  for (int arg = 1; arg < argc; ++arg) {
    const std::string value = argv[arg];
    if (value == "--allow-cutoff-row-price-change") {
      allow_change = true;
    } else if (value == "--no-time-limit") {
      ignore_time_limit = true;
    } else if (!trace && !value.empty() && value[0] != '-') {
      trace = argv[arg];
    } else {
      usage_error = true;
    }
  }
  if (usage_error || !trace) {
    std::cerr << "Usage: highs-node-lp-replay [--allow-cutoff-row-price-change]"
                 " [--no-time-limit] TRACE_FILE\n";
    return 2;
  }
  HighsNodeLpReplayResult result;
  return replayNodeLpTrace(trace, result, std::cout, allow_change,
                           ignore_time_limit) ? 0 : 1;
}
