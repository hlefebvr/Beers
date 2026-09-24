// -----------------------------------------------------------------------------
/// @file
/// @brief  The process-global state behind log_layout.hpp: the log clock and
///         the open phase.  Defined once, in the library, so the
///         highs-bilevel executable and libhighs share it (see log_now()).
// -----------------------------------------------------------------------------
#include "bilevel/data/log_layout.hpp"

#include <atomic>
#include <condition_variable>
#include <mutex>
#include <thread>

#include "bilevel/data/env_flag.hpp"

namespace highs::bilevel::util
{
  double log_now()
  {
    using clock = std::chrono::steady_clock;
    static const clock::time_point start = clock::now();
    return std::chrono::duration<double>(clock::now() - start).count();
  }

  double& log_phase_mark()
  {
    static double mark = 0.0;
    return mark;
  }

  bool& log_phase_open()
  {
    static bool open = false;
    return open;
  }

  double& log_phase_carry()
  {
    static double carry = 0.0;
    return carry;
  }
  bool live_rows_enabled()
  {
    static const bool on = log_styled() && !hbs_verbose();
    return on;
  }

  struct LiveRow::State
  {
    std::string prefix;
    std::function<std::string()> status;
    std::thread thread;
    std::mutex m;
    std::condition_variable cv;
    bool done = false;
    bool drawn = false;
  };

  // One live row at a time: the terminal has one line to redraw.  A row
  // started while another is live (the probe that an injected heuristic
  // point triggers, inside the heuristics row) stays silent.
  static std::atomic<bool>& live_row_active()
  {
    static std::atomic<bool> active{false};
    return active;
  }

  LiveRow::LiveRow(const std::string& label,
                   std::function<std::string()> status)
  {
    if (!live_rows_enabled()) return;
    bool expected = false;
    if (!live_row_active().compare_exchange_strong(expected, true)) return;
    st_.reset(new State);
    std::ostringstream oss;
    oss << std::string(kLogIndent, ' ') << std::left << std::setw(kLogLabel)
        << label;
    st_->prefix = oss.str();
    st_->status = std::move(status);
    State* st = st_.get();
    st->thread = std::thread([st] {
      static const char* const kFrames[] = {
        "\u280b", "\u2819", "\u2839", "\u2838", "\u283c",
        "\u2834", "\u2826", "\u2827", "\u2807", "\u280f"};
      const double t0 = log_now();
      std::unique_lock<std::mutex> lk(st->m);
      if (st->cv.wait_for(lk, std::chrono::milliseconds(500),
                          [st] { return st->done; }))
        return;
      for (int i = 0; !st->done; ++i)
        {
          char secs[32];
          std::snprintf(secs, sizeof(secs), "%.0fs", log_now() - t0);
          const std::string text = st->status ? st->status() : std::string();
          std::fprintf(stdout, "\r%s%s %s%s%s\033[K", st->prefix.c_str(),
                       kFrames[i % 10], text.c_str(), text.empty() ? "" : "  ",
                       log_dim(secs).c_str());
          std::fflush(stdout);
          st->drawn = true;
          st->cv.wait_for(lk, std::chrono::milliseconds(100),
                          [st] { return st->done; });
        }
    });
  }

  void LiveRow::stop()
  {
    if (!st_ || !st_->thread.joinable()) return;
    {
      std::lock_guard<std::mutex> lk(st_->m);
      st_->done = true;
    }
    st_->cv.notify_all();
    st_->thread.join();
    if (st_->drawn)
      {
        std::fputs("\r\033[K", stdout);
        std::fflush(stdout);
      }
    live_row_active().store(false);
  }

  LiveRow::~LiveRow() { stop(); }

}  // namespace highs::bilevel::util
