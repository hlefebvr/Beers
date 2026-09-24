// -----------------------------------------------------------------------------
/// @file
/// @brief  The process-global state behind log_layout.hpp: the log clock, the
///         open phase and the terminal footer.  Defined once, in the library,
///         so the highs-bilevel executable and libhighs share it (see
///         log_now()).
// -----------------------------------------------------------------------------
#include "bilevel/data/log_layout.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <csignal>
#include <cstring>
#include <mutex>
#include <thread>

#if !defined(_WIN32)
#include <sys/ioctl.h>
#include <unistd.h>
#endif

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

  namespace
  {
    void term_size(int& rows, int& cols)
    {
      rows = 24;
      cols = 80;
#if !defined(_WIN32)
      struct winsize ws;
      if (::ioctl(1, TIOCGWINSZ, &ws) == 0 && ws.ws_col > 0 && ws.ws_row > 0)
        {
          rows = ws.ws_row;
          cols = ws.ws_col;
        }
#endif
    }

    // Terminal columns a string takes: code points outside escape sequences.
    // Every glyph the footer uses is one column wide.
    int visible_width(const std::string& s)
    {
      int n = 0;
      for (size_t k = 0; k < s.size(); ++k)
        {
          if (s[k] == '\033')
            {
              while (k < s.size() && !(s[k] >= '@' && s[k] <= '~' && s[k] != '['))
                ++k;
              continue;
            }
          n += ((unsigned char)s[k] & 0xC0) != 0x80;
        }
      return n;
    }

    // Plain text cut to `keep` columns, with an ellipsis when it was cut.
    std::string cut_to(const std::string& s, int keep)
    {
      if (keep <= 0) return std::string();
      if (visible_width(s) <= keep) return s;
      std::string out;
      int n = 0;
      for (size_t k = 0; k < s.size(); ++k)
        {
          const unsigned char ch = (unsigned char)s[k];
          if ((ch & 0xC0) != 0x80 && n++ == keep - 1) break;
          out += s[k];
        }
      return out + "…";
    }

    std::string secs_text(double t)
    {
      char b[32];
      std::snprintf(b, sizeof(b), "%.0fs", t);
      return b;
    }

    // ------------------------------------------------------------------
    // The footer: the terminal's last row, pinned by a scroll region
    // (DECSTBM 1..rows-1) so that every other line of output -- blocks,
    // close lines, the tree table -- scrolls above it exactly as without
    // it.  One thread redraws it every 100 ms, each redraw a single write
    // that saves the cursor, draws the row and restores the cursor, so it
    // never lands inside another writer's line.
    // ------------------------------------------------------------------
    struct Footer
    {
      std::mutex m;
      std::condition_variable cv;
      std::thread thread;
      bool running = false;
      bool stop = false;
      int rows = 0, cols = 0;           // size the region was set for
      std::string stage;
      double stage_t0 = 0.0;
      double time_limit = 0.0;          // <= 0 or huge: not shown
      std::string detail;               // set_detail: e.g. the B&B snapshot
      std::string live_label;           // LiveRow: its row label ...
      std::function<std::string()> live_status;  // ... and status
    };

    Footer& footer()
    {
      static Footer* f = new Footer;    // never destroyed: used from atexit
      return *f;
    }

    // The escape sequence that gives the terminal back: region reset, footer
    // row cleared, cursor where it was.  Kept as a fixed buffer so the
    // signal handler can write() it.
    char g_restore[64];
    volatile std::sig_atomic_t g_restore_len = 0;

    void write_all(const std::string& s)
    {
      std::fputs(s.c_str(), stdout);
      std::fflush(stdout);
    }

    void set_region_locked(Footer& f)
    {
      int rows, cols;
      term_size(rows, cols);
      std::string s;
      if (f.rows == 0)
        // Make room first: a cursor on the last row would be under the
        // footer.  The newline scrolls if it has to; the cursor then goes
        // back up to the line it was on.
        s += "\n\033[1A";
      else if (rows != f.rows)
        s += "\0337\033[" + std::to_string(f.rows) + ";1H\033[2K\0338";
      f.rows = rows;
      f.cols = cols;
      s += "\0337\033[1;" + std::to_string(rows - 1) + "r\0338";
      write_all(s);
      const std::string r = "\0337\033[r\033[" + std::to_string(rows) +
                            ";1H\033[2K\0338";
      g_restore_len = 0;
      std::memcpy(g_restore, r.data(), std::min(r.size(), sizeof(g_restore)));
      g_restore_len = (std::sig_atomic_t)std::min(r.size(), sizeof(g_restore));
    }

    void restore_terminal()
    {
      if (g_restore_len > 0)
        {
          std::fwrite(g_restore, 1, (size_t)g_restore_len, stdout);
          std::fflush(stdout);
          g_restore_len = 0;
        }
    }

    extern "C" void footer_on_signal(int sig)
    {
#if !defined(_WIN32)
      if (g_restore_len > 0)
        {
          ssize_t w = ::write(1, g_restore, (size_t)g_restore_len);
          (void)w;
          g_restore_len = 0;
        }
#endif
      std::signal(sig, SIG_DFL);
      std::raise(sig);
    }

    // " ━━━━━━━━━━━━  stage 23s · total 31s / 300s  Root › Heuristics · PADM
    // running": all left-aligned -- the sweep (the only animation: a short
    // highlight moving back and forth along a dim track), the clocks, then
    // the stage and what it is doing, which is cut first when the terminal
    // is narrow.
    std::string compose_locked(Footer& f, int frame)
    {
      // Both clocks tick on the same whole second of the run clock: each
      // rounded on its own changed at different moments (the stage's zero
      // falls between seconds), which read as the two drifting.
      const double now = std::floor(log_now());
      const double stage = std::max(0.0, now - std::floor(f.stage_t0));
      std::string times = "stage " + secs_text(stage) +
                          " \u00b7 total " + secs_text(now);
      if (f.time_limit > 0 && f.time_limit < 1e8)
        times += " / " + secs_text(f.time_limit);

      std::string what;
      if (f.live_status || !f.live_label.empty())
        {
          const std::string st = f.live_status ? f.live_status() : "";
          what = f.live_label + (st.empty() ? "" : " \u00b7 " + st);
        }
      else
        what = f.detail;

      constexpr int kTrack = 12, kSweep = 3;
      const int span = kTrack - kSweep, ph = frame % (2 * span);
      const int pos = ph < span ? ph : 2 * span - ph;
      std::string bar;
      for (int c = 0; c < kTrack; ++c)
        bar += (c >= pos && c < pos + kSweep) ? log_brand("\u2501")
                                              : log_dim("\u2501");

      const int avail = f.cols - 1;   // never the last column: no autowrap
      std::string line = " " + bar + "  " + log_dim(times) + "  ";
      int room = avail - visible_width(line);
      const std::string stage_s = cut_to(f.stage, room);
      line += log_bold(stage_s);
      room -= visible_width(stage_s);
      if (!what.empty() && room > 5)
        line += " \u203a " + cut_to(what, room - 3);
      return line;
    }

    void footer_loop()
    {
      Footer& f = footer();
      std::unique_lock<std::mutex> lk(f.m);
      for (int frame = 0; !f.stop; ++frame)
        {
          int rows, cols;
          term_size(rows, cols);
          if (rows != f.rows || cols != f.cols) set_region_locked(f);
          write_all("\0337\033[" + std::to_string(f.rows) + ";1H\033[2K" +
                    compose_locked(f, frame) + "\0338");
          f.cv.wait_for(lk, std::chrono::milliseconds(100),
                        [&f] { return f.stop; });
        }
    }

    void footer_start_locked(Footer& f)
    {
      int rows, cols;
      term_size(rows, cols);
      if (rows < 4) return;   // no room for a pinned row
      set_region_locked(f);
      std::atexit([] { log_footer_stop(); });
#if !defined(_WIN32)
      for (int sig : {SIGINT, SIGTERM, SIGHUP, SIGQUIT})
        {
          struct sigaction old;
          if (::sigaction(sig, nullptr, &old) == 0 && old.sa_handler == SIG_DFL)
            std::signal(sig, footer_on_signal);
        }
#endif
      f.running = true;
      f.thread = std::thread(footer_loop);
    }
  }  // namespace

  bool live_rows_enabled()
  {
    static const bool on = log_styled() && !hbs_verbose();
    return on;
  }

  bool log_footer_active()
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    return f.running;
  }

  void log_footer_stage(const std::string& stage)
  {
    if (!live_rows_enabled()) return;
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    if (f.stop) return;   // stopped for good (the report is printing)
    f.stage = stage;
    f.stage_t0 = log_now();
    f.detail.clear();
    if (!f.running) footer_start_locked(f);
  }

  void log_footer_detail(const std::string& text)
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    f.detail = text;
  }

  void log_footer_time_limit(double secs)
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    f.time_limit = secs;
  }

  void log_footer_stop()
  {
    Footer& f = footer();
    {
      std::lock_guard<std::mutex> lk(f.m);
      if (f.stop) return;
      f.stop = true;
    }
    f.cv.notify_all();
    if (f.thread.joinable()) f.thread.join();
    std::lock_guard<std::mutex> lk(f.m);
    restore_terminal();
    f.running = false;
  }

  // One live row at a time: the footer has one "what is running" slot.  A
  // row started while another is live (the probe that an injected heuristic
  // point triggers, inside the heuristics row) stays silent.
  static std::atomic<bool>& live_row_active()
  {
    static std::atomic<bool> active{false};
    return active;
  }

  struct LiveRow::State
  {
    bool owner = false;
  };

  LiveRow::LiveRow(const std::string& label,
                   std::function<std::string()> status)
  {
    if (!live_rows_enabled()) return;
    bool expected = false;
    if (!live_row_active().compare_exchange_strong(expected, true)) return;
    st_.reset(new State);
    st_->owner = true;
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    f.live_label = label;
    f.live_status = std::move(status);
  }

  void LiveRow::stop()
  {
    if (!st_ || !st_->owner) return;
    st_->owner = false;
    {
      Footer& f = footer();
      std::lock_guard<std::mutex> lk(f.m);
      f.live_label.clear();
      f.live_status = nullptr;
    }
    live_row_active().store(false);
  }

  LiveRow::~LiveRow() { stop(); }

}  // namespace highs::bilevel::util
