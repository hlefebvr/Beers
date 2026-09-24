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
#include <vector>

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

    // A styled string cut to `keep` visible columns (escapes kept whole, a
    // reset appended so a cut inside a styled run cannot leak its style).
    std::string cut_to_styled(const std::string& s, int keep)
    {
      if (visible_width(s) <= keep) return s;
      std::string out;
      int n = 0;
      for (size_t k = 0; k < s.size(); ++k)
        {
          if (s[k] == '\033')
            {
              size_t e = k;
              while (e < s.size() && !(s[e] >= '@' && s[e] <= '~' && s[e] != '['))
                ++e;
              out.append(s, k, e - k + 1);
              k = e;
              continue;
            }
          const unsigned char ch = (unsigned char)s[k];
          if ((ch & 0xC0) != 0x80 && n++ == keep) break;
          out += s[k];
        }
      return out + "\033[0m";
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
      int reserved = 0;                 // pinned rows: footer (+ chart)
      // The HBS_BNB_PLOT chart: pinned above the footer once the tree
      // starts, fed by log_plot_point().
      bool plot = false;
      struct Point
      {
        double t, dual, primal;
        bool has_primal;
        double gap;
        long long nodes;
      };
      std::vector<Point> points;
    };

    Footer& footer()
    {
      static Footer* f = new Footer;    // never destroyed: used from atexit
      return *f;
    }

    // The escape sequence that gives the terminal back: region reset, footer
    // row cleared, cursor where it was.  Kept as a fixed buffer so the
    // signal handler can write() it.
    char g_restore[1024];
    volatile std::sig_atomic_t g_restore_len = 0;

    void write_all(const std::string& s)
    {
      std::fputs(s.c_str(), stdout);
      std::fflush(stdout);
    }

    // Rows the chart takes (Root + Live lines, curve, axis, time labels), for
    // a terminal of `rows` rows: a third of the screen, 6..14 curve rows.
    int plot_rows(int rows)
    {
      const int h = std::max(6, std::min(14, rows / 3));
      return h + 4;   // Root + Live lines, curve, axis, time labels
    }

    // (Re)pins the bottom rows: the footer, plus the chart when it is on.
    // Growing the pinned area first prints that many newlines inside the
    // current region (scrolling it if the cursor is at its bottom) and
    // moves back up, so no line of output ends up under the pinned rows.
    void set_region_locked(Footer& f)
    {
      int rows, cols;
      term_size(rows, cols);
      const int want = 1 + (f.plot ? plot_rows(rows) : 0);
      std::string s;
      if (f.rows != 0)
        for (int r = std::max(1, f.rows - f.reserved + 1); r <= f.rows; ++r)
          s += "\0337\033[" + std::to_string(r) + ";1H\033[2K\0338";
      const int grow = f.rows == 0 ? want
                       : rows == f.rows ? std::max(0, want - f.reserved)
                                        : 0;
      if (grow > 0)
        s += std::string(grow, '\n') + "\033[" + std::to_string(grow) + "A";
      f.rows = rows;
      f.cols = cols;
      f.reserved = want;
      s += "\0337\033[1;" + std::to_string(rows - want) + "r\0338";
      write_all(s);
      std::string r = "\0337\033[r";
      for (int k = rows - want + 1; k <= rows; ++k)
        r += "\033[" + std::to_string(k) + ";1H\033[2K";
      r += "\0338";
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

    std::string num_text(double v)
    {
      char b[32];
      std::snprintf(b, sizeof(b), "%.6g", v);
      return b;
    }
    std::string num_text10(double v)
    {
      char b[32];
      std::snprintf(b, sizeof(b), "%.10g", v);
      return b;
    }

    // 12360 -> "12,360"
    std::string grouped(long long v)
    {
      std::string d = std::to_string(v < 0 ? -v : v), out;
      for (size_t k = 0; k < d.size(); ++k)
        {
          if (k && (d.size() - k) % 3 == 0) out += ',';
          out += d[k];
        }
      return (v < 0 ? "-" : "") + out;
    }

    // The tree view: two dashboard lines of the figures that matter -- Root
    // (the state the tree started from, frozen) and Live (updating; Final
    // once the tree is done) -- and under them incumbent and bound against
    // time as step lines with the gap between them shaded, on an
    // objective-value axis:
    //
    //   Root   time  3s   gap 11.95%   ━ incumbent 4862.611051   ━ bound 4281.509316   nodes 0
    //   Live   time 48s   gap  0.01%   ━ incumbent 4862.611051   ━ bound 4862.136564   nodes 12,360
    //       4862.61 ┤━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    //               │░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░━━━━━━━━━━━━━━━━━
    //       4572.06 ┤░░░░░░░░░░░░░░░░━━━━━━━━━━━━━━━━┃
    //       4281.51 ┤━━━━━━━━━━━━━━━━┃
    //               └────────────────────────────────────────────────
    //                0s                                            48s
    //
    // One character cell per (time, value) bucket.  `styled` adds colour.
    std::vector<std::string> compose_plot(const Footer& f, int rows, int cols,
                                          bool styled, bool final_view)
    {
      const int H = plot_rows(rows) - 4;
      const int kLab = 11;                    // axis labels, right-aligned
      const int W = std::max(10, cols - 1 - kLab - 2);
      std::vector<std::string> out;
      const auto& P = f.points;
      auto dim = [&](const std::string& x) { return styled ? log_dim(x) : x; };
      auto brand = [&](const std::string& x) {
        return styled ? log_brand(x) : x;
      };
      auto bold = [&](const std::string& x) { return styled ? log_bold(x) : x; };
      auto pct = [](double g) {
        char b[32];
        std::snprintf(b, sizeof(b), g >= 9999. ? "large" : "%.2f%%", g);
        return std::string(b);
      };
      if (P.empty())
        {
          for (int k = 0; k < H + 4; ++k) out.push_back("");
          return out;
        }
      const auto& last = P.back();

      // The dashboard lines: the tag bold, labels dim, figures bold, the
      // two line markers in the lines' own styles.  Fields are padded to
      // the wider of the two lines' figures, so Root and Live line up.
      auto fieldv = [&](const std::string& lab, const std::string& v, int w) {
        return dim(lab) + " " + bold(v) +
               std::string(std::max(0, w - int(v.size())), ' ');
      };
      auto figs = [&](const Footer::Point& p) {
        return std::vector<std::string>{
            secs_text(std::floor(p.t)), p.has_primal ? pct(p.gap) : "--",
            p.has_primal ? num_text10(p.primal) : "--", num_text10(p.dual),
            grouped(p.nodes)};
      };
      const std::vector<std::string> fr = figs(P.front()), fl = figs(last);
      std::vector<int> w(5);
      for (int k = 0; k < 5; ++k)
        w[k] = std::max(fr[k].size(), fl[k].size());
      auto dash = [&](const std::string& tag,
                      const std::vector<std::string>& v) {
        return "  " + bold(tag) + std::string(6 - tag.size(), ' ') +
               fieldv("time", v[0], w[0]) + "   " +
               fieldv("gap", v[1], w[1]) + "   " + brand("━") + " " +
               fieldv("incumbent", v[2], w[2]) + "   " + bold("━") + " " +
               fieldv("bound", v[3], w[3]) + "   " + fieldv("nodes", v[4], 0);
      };
      out.push_back(dash("Root", fr));
      out.push_back(dash(final_view ? "Final" : "Live", fl));

      const double t0 = P.front().t;
      const double t1 = std::max(P.back().t, t0 + 1.0);
      double lo = 1e300, hi = -1e300;
      for (const auto& p : P)
        {
          lo = std::min(lo, p.dual);
          hi = std::max(hi, p.dual);
          if (p.has_primal)
            {
              lo = std::min(lo, p.primal);
              hi = std::max(hi, p.primal);
            }
        }
      if (!(hi > lo)) hi = lo + 1.0;
      auto row_of = [&](double v) {
        const int r = (int)std::lround((hi - v) / (hi - lo) * (H - 1));
        return std::max(0, std::min(H - 1, r));
      };
      auto value_at = [&](int r) { return hi - (hi - lo) * r / (H - 1); };
      // Per column: the last point at or before the column's time (a step).
      std::vector<int> rp(W, -1), rd(W, -1);
      size_t k = 0;
      for (int c = 0; c < W; ++c)
        {
          const double tc = t0 + (t1 - t0) * (c + 1) / W;
          while (k + 1 < P.size() && P[k + 1].t <= tc) ++k;
          if (P[k].t > tc) continue;
          rd[c] = row_of(P[k].dual);
          if (P[k].has_primal) rp[c] = row_of(P[k].primal);
        }
      // cell[r][c]: 0 empty, 1 gap, 2/3 bound/incumbent level, 4/5 their
      // vertical step (the incumbent, drawn last, wins a shared cell)
      std::vector<std::vector<int>> cell(H, std::vector<int>(W, 0));
      for (int c = 0; c < W; ++c)
        {
          if (rd[c] < 0) continue;
          if (rp[c] >= 0)
            for (int r = std::min(rp[c], rd[c]) + 1;
                 r < std::max(rp[c], rd[c]); ++r)
              cell[r][c] = 1;
          auto line = [&](std::vector<int>& rr, int kind) {
            if (rr[c] < 0) return;
            const int prev = c > 0 && rr[c - 1] >= 0 ? rr[c - 1] : rr[c];
            for (int r = std::min(prev, rr[c]); r <= std::max(prev, rr[c]); ++r)
              cell[r][c] = r == rr[c] ? kind : kind + 2;
          };
          line(rd, 2);
          line(rp, 3);
        }
      // Objective values on the top, middle and bottom rows.
      for (int r = 0; r < H; ++r)
        {
          std::string v;
          if (r == 0 || r == H - 1 || r == (H - 1) / 2)
            v = num_text(value_at(r));
          std::string l = std::string(std::max(0, kLab - int(v.size())), ' ') +
                          v + " " + dim(v.empty() ? "│" : "┤");
          int run_kind = -1;
          std::string run;
          auto flush = [&]() {
            if (run.empty()) return;
            l += run_kind == 3 ? brand(run)
                 : run_kind == 2 ? bold(run)
                 : run_kind == 1 ? dim(run)
                                 : run;
            run.clear();
          };
          for (int c = 0; c < W; ++c)
            {
              const int kd = cell[r][c];
              const char* g = kd == 1               ? "░"
                              : kd == 2 || kd == 3  ? "━"
                              : kd == 4 || kd == 5  ? "┃"
                                                    : " ";
              const int style = kd == 4 ? 2 : kd == 5 ? 3 : kd;
              if (style != run_kind) { flush(); run_kind = style; }
              run += g;
            }
          flush();
          out.push_back(l);
        }
      std::string axis = std::string(kLab + 1, ' ') + dim("└");
      for (int c = 0; c < W; ++c) axis += dim("─");
      out.push_back(axis);
      const std::string ta = secs_text(0), tb = secs_text(t1 - t0);
      out.push_back(std::string(kLab + 2, ' ') + dim(ta) +
                    std::string(std::max(1, W - int(ta.size() + tb.size())), ' ') +
                    dim(tb));
      for (auto& l : out) l = cut_to_styled(l, cols - 1);
      return out;
    }

    void footer_loop()
    {
      Footer& f = footer();
      std::unique_lock<std::mutex> lk(f.m);
      for (int frame = 0; !f.stop; ++frame)
        {
          int rows, cols;
          term_size(rows, cols);
          if (rows != f.rows || cols != f.cols ||
              f.reserved != 1 + (f.plot ? plot_rows(rows) : 0))
            set_region_locked(f);
          std::string w = "\0337";
          if (f.plot)
            {
              const std::vector<std::string> pl =
                  compose_plot(f, f.rows, f.cols, true, false);
              int r = f.rows - f.reserved + 1;
              for (const std::string& l : pl)
                w += "\033[" + std::to_string(r++) + ";1H\033[2K" + l;
            }
          w += "\033[" + std::to_string(f.rows) + ";1H\033[2K" +
               compose_locked(f, frame) + "\0338";
          write_all(w);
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

  bool log_plot_mode()
  {
    static const bool on =
        live_rows_enabled() && hbs_env_on("HBS_BNB_PLOT", false);
    return on;
  }

  void log_plot_begin()
  {
    if (!log_plot_mode()) return;
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    if (!f.running || f.stop) return;
    f.plot = true;
    f.points.clear();
  }

  void log_plot_point(double dual, double primal, bool has_primal,
                      double gap_pct, long long nodes)
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    if (!f.plot) return;
    const double t = log_now();
    if (!f.points.empty() && t - f.points.back().t < 0.05 &&
        f.points.back().has_primal == has_primal)
      f.points.back() = {t, dual, primal, has_primal, gap_pct, nodes};
    else
      f.points.push_back({t, dual, primal, has_primal, gap_pct, nodes});
    // Bounded memory: past 4000 points keep every other one.
    if (f.points.size() > 4000)
      {
        std::vector<Footer::Point> half;
        for (size_t k = 0; k < f.points.size(); k += 2)
          half.push_back(f.points[k]);
        half.push_back(f.points.back());
        f.points.swap(half);
      }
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
    // The chart's last state stays in the scrollback, where the table's
    // rows would have been.
    if (f.plot && !f.points.empty())
      {
        std::string w;
        for (const std::string& l : compose_plot(f, f.rows, f.cols, true, true))
          w += l + "\n";
        write_all(w);
        f.plot = false;
      }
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
