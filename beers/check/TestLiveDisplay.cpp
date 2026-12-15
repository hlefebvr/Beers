// The library's live display hook (beers/util/log_layout.hpp) with stdout on
// a terminal: the tree view's end-of-solve output and the start/stop
// protocol of an installed display.
//
// stdout is a pseudo-terminal for the library calls, so styling and the
// live rows are on (log_styled reads isatty(1) once); the verdicts print
// after stdout is restored.
//
//   no display   a solve without a display gets what a piped log gets: the
//                table, no BEERS_BNB_PLOT chart, every line of its natural
//                width.
//   display      with a display installed the chart is composed, fitted to
//                the terminal size the display's stop() reports (60
//                columns, narrower than the table's natural width).
//   stop racing  a stop on another thread while start() runs waits for it
//                and stops the display that started, once.
//   start throws a start() that throws leaves nothing started: a later stop
//                returns and a later start works.
#include <atomic>
#include <stdexcept>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <pty.h>
#include <string>
#include <thread>
#include <unistd.h>

#include "beers/util/log_layout.hpp"
#include "TestUtil.hpp"

namespace {

namespace lg = beers::util;
using beers_test::check;

// Terminal columns of a line: code points outside escape sequences.
int visibleWidth(const std::string& s) {
  int n = 0;
  for (size_t k = 0; k < s.size(); ++k) {
    if (s[k] == '\033') {
      while (k < s.size() && !(s[k] >= '@' && s[k] <= '~' && s[k] != '['))
        ++k;
      continue;
    }
    n += ((unsigned char)s[k] & 0xC0) != 0x80;
  }
  return n;
}

int widest(const std::string& text) {
  int w = 0;
  size_t a = 0;
  while (a < text.size()) {
    size_t b = text.find('\n', a);
    if (b == std::string::npos) b = text.size();
    w = std::max(w, visibleWidth(text.substr(a, b - a)));
    a = b + 1;
  }
  return w;
}

// A tree view of a few points: the root, two incumbents, the last state.
// Ten-digit figures make the table wider than the display's 60 columns.
std::string treeView() {
  lg::log_plot_begin();
  lg::log_plot_point(-3000000.123, -1000000.123, true, 66.0, 1, 'A', "PADM",
                     2);
  lg::log_plot_point(-2800000.123, -1500000.123, true, 46.0, 50000000, 'T',
                     "tree", 3000000);
  lg::log_plot_point(-2500000.123, -1890000.123, true, 24.0, 400000000, 'H',
                     "heuristic", 8000000);
  lg::log_plot_point(-2400000.123, -1890000.123, true, 21.0, 900000000, 0,
                     "", 6000000);
  return lg::log_footer_stop();
}

constexpr int kDisplayCols = 60;

const char* const kAxis = "\u2514";   // the chart's axis corner

struct Display final : lg::LiveDisplay {
  std::atomic<int> starts{0}, stops{0};
  std::atomic<bool> in_start{false}, stopped_inside_start{false};
  std::atomic<bool> hold{false};
  bool start() override {
    in_start = true;
    ++starts;
    while (hold) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    in_start = false;
    return true;
  }
  void stop(int& rows, int& cols) override {
    if (in_start) stopped_inside_start = true;
    ++stops;
    rows = 40;
    cols = kDisplayCols;
  }
};

struct ThrowingDisplay final : lg::LiveDisplay {
  bool start() override { throw std::runtime_error("start failed"); }
  void stop(int&, int&) override { stopped = true; }
  bool stopped = false;
};

// log_footer_stop on its own thread, waited for at most `seconds`: false
// when it has not returned (the thread is left behind; the test fails).
bool stopReturns(double seconds) {
  auto done = std::make_shared<std::atomic<bool>>(false);
  std::thread([done] {
    (void)lg::log_footer_stop();
    *done = true;
  }).detach();
  const auto until = std::chrono::steady_clock::now() +
                     std::chrono::duration<double>(seconds);
  while (!*done && std::chrono::steady_clock::now() < until)
    std::this_thread::sleep_for(std::chrono::milliseconds(5));
  return *done;
}

}  // namespace

int main() {
  setenv("BEERS_BNB_PLOT", "1", 1);
  setenv("TERM", "xterm-256color", 1);
  unsetenv("NO_COLOR");
  unsetenv("BEERS_VERBOSE");
  std::fflush(stdout);
  int master = -1, slave = -1;
  if (openpty(&master, &slave, nullptr, nullptr, nullptr) != 0) {
    std::fprintf(stderr, "FAIL: openpty\n");
    return 1;
  }
  const int saved = dup(1);
  dup2(slave, 1);

  const bool live = lg::live_rows_enabled();

  // No display installed.
  (void)lg::log_title("Branch-and-bound");
  const std::string bare = treeView();

  // A display installed.
  Display display;
  lg::set_live_display(&display);
  (void)lg::log_title("Branch-and-bound");
  const std::string fitted = treeView();
  const int starts1 = display.starts, stops1 = display.stops;

  // A stop on another thread while start() runs.
  display.hold = true;
  std::thread title([] { (void)lg::log_title("Root"); });
  while (!display.in_start)
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  std::thread stopper([] { (void)lg::log_footer_stop(); });
  std::this_thread::sleep_for(std::chrono::milliseconds(200));
  const int stops_while_held = display.stops;   // the stopper is waiting
  display.hold = false;
  title.join();
  stopper.join();
  const int starts2 = display.starts, stops2 = display.stops;

  // A start() that throws.
  ThrowingDisplay thrower;
  lg::set_live_display(&thrower);
  bool threw = false;
  try {
    (void)lg::log_title("Root");
  } catch (const std::runtime_error&) {
    threw = true;
  }
  const bool stop_returned = stopReturns(10.0);
  if (!stop_returned) {
    dup2(saved, 1);
    std::fprintf(stderr, "FAIL: a stop after a throwing start() hangs\n");
    std::_Exit(1);
  }
  lg::set_live_display(&display);
  (void)lg::log_title("Root");
  (void)lg::log_footer_stop();
  const int starts3 = display.starts, stops3 = display.stops;
  lg::set_live_display(nullptr);

  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  close(slave);
  close(master);

  check(live, "stdout on a pseudo-terminal: live rows enabled");
  check(!bare.empty(), "no display: the tree view's table is composed");
  check(bare.find(kAxis) == std::string::npos,
        "no display: no chart (as in a piped log)");
  check(widest(bare) > kDisplayCols - 1 && widest(bare) < 200,
        "no display: table lines of their natural width, not cut (widest " +
            std::to_string(widest(bare)) + ")");
  check(starts1 == 1 && stops1 == 1,
        "display: started at the title and stopped once");
  check(fitted.find(kAxis) != std::string::npos,
        "display: the chart is composed");
  check(widest(fitted) <= kDisplayCols - 1,
        "display: every line fits the reported 60 columns (widest " +
            std::to_string(widest(fitted)) + ")");
  check(stops_while_held == stops1,
        "stop during start: no stop while start() runs");
  check(starts2 == 2 && stops2 == 2 && !display.stopped_inside_start,
        "stop during start: waits for start, stops the display once");
  check(threw && !thrower.stopped,
        "start throws: the exception reaches the caller, nothing to stop");
  check(stop_returned, "start throws: a later stop returns");
  check(starts3 == 3 && stops3 == 3,
        "start throws: a later start and stop work");
  return beers_test::failures == 0 ? 0 : 1;
}
