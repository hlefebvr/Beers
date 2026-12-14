// -----------------------------------------------------------------------------
/// @file
/// @brief  The process-global state behind log_layout.hpp: the log clock, the
///         open phase and the terminal footer.  Defined once, in the library,
///         so the beers executable and libbeers share it (see
///         log_now()).
// -----------------------------------------------------------------------------
#include "beers/util/log_layout.hpp"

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

#include "beers/util/env_flag.hpp"
#include "beers/util/CondVarWait.h"

namespace beers::util
{
  namespace
  {
    // The value of the outermost VerboseScope: -1 while none is open.
    std::atomic<int>& verbose_state()
    {
      static std::atomic<int> state{-1};
      return state;
    }
  }  // namespace

  bool beers_verbose()
  {
    const int v = verbose_state().load(std::memory_order_acquire);
    if (v >= 0) return v != 0;
    return beers_env_on("BEERS_VERBOSE", false);
  }

  VerboseScope::VerboseScope(bool verbose, bool or_environment)
  {
    int none = -1;
    owner_ = verbose_state().compare_exchange_strong(
        none, verbose ? 1 : 0, std::memory_order_acq_rel);
    if (owner_ && !verbose && or_environment &&
        beers_env_on("BEERS_VERBOSE", false))
      verbose_state().store(1, std::memory_order_release);
  }

  VerboseScope::~VerboseScope()
  {
    if (owner_) verbose_state().store(-1, std::memory_order_release);
  }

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
      double live_t0 = 0.0;             // ... and when it started
      int reserved = 0;                 // pinned rows: footer (+ chart)
      // The BEERS_BNB_PLOT chart: pinned above the footer once the tree
      // starts, fed by log_plot_point().
      bool plot = false;                // the tree view's table is on
      bool chart = false;               // ... with the chart (BEERS_BNB_PLOT)
      struct Point
      {
        double t, dual, primal;
        bool has_primal;
        double gap;
        long long nodes;
        double follower;
        bool has_follower;
        char source;                    // incumbent's source letter, or 0
        long long open;                 // open nodes
      };
      // Every point that brought an incumbent, with its source's name: the
      // rows of the chart's table between the root row and the live row.
      struct Incumbent { Point p; std::string source; };
      std::vector<Incumbent> incumbents;
      double follower = 0.0;            // at the current incumbent
      bool has_follower = false;
      bool follower_line = false;       // plot it (not a leader mirror)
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

    // Incumbent rows the pinned table shows while the tree runs (the most
    // recent ones); the final table in the scrollback shows them all.
    constexpr int kIncRows = 5;
    // Curve rows for a terminal of `rows` rows: a third of it, 6..14.
    int curve_rows(int rows) { return std::max(6, std::min(14, rows / 3)); }
    // Incumbent rows in the live table: the tree's strict improvements,
    // not counting the root's own incumbent (its row is the root row).
    int live_inc_rows(const Footer& f)
    {
      if (f.points.empty()) return 0;
      size_t n = f.incumbents.size();
      if (n && f.points.front().source &&
          f.incumbents.front().p.t <= f.points.front().t + 1e-9)
        --n;
      return int(std::min<size_t>(n, kIncRows));
    }
    // Rows the chart takes: the table (header, root, incumbents, live), two
    // blank lines, the curve, its axis and time labels.  It grows by a row
    // per incumbent row -- the pinned area follows -- so the table always
    // sits two blank lines above the chart.
    int plot_rows(const Footer& f, int rows)
    {
      return 3 + live_inc_rows(f) +
             (f.chart ? 2 + curve_rows(rows) + 2 : 0);
    }
    // The table (and chart) is pinned only while it fits with at least three
    // rows of scrolling output left; otherwise only the footer is (the
    // table is still recorded, and printed final).
    bool table_pinned(const Footer& f, int rows)
    {
      return f.plot && 2 + plot_rows(f, rows) <= rows - 3;
    }
    int reserved_rows(const Footer& f, int rows)
    {
      return 2 + (table_pinned(f, rows) ? plot_rows(f, rows) : 0);
    }

    // (Re)pins the bottom rows: the footer, plus the chart when it is on.
    // Growing the pinned area first prints that many newlines inside the
    // current region (scrolling it if the cursor is at its bottom) and
    // moves back up, so no line of output ends up under the pinned rows.
    void set_region_locked(Footer& f)
    {
      int rows, cols;
      term_size(rows, cols);
      const int want = reserved_rows(f, rows);   // [table,] rule, footer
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

    // " ●  23s in Root · total 31s / 300s  › Heuristics · PADM running":
    // a pulsing dot, then all text grey (the footer is context, not
    // content): the time in the current stage, the total, and what the
    // stage is doing, which is cut first when the row is narrow.
    std::string compose_locked(Footer& f, int frame)
    {
      // Both clocks tick on the same whole second of the run clock: each
      // rounded on its own changed at different moments (the stage's zero
      // falls between seconds), which read as the two drifting.
      const double now = std::floor(log_now());
      const double stage = std::max(0.0, now - std::floor(f.stage_t0));
      std::string times = secs_text(stage) + " in " + f.stage +
                          " \u00b7 total " + secs_text(now);
      if (f.time_limit > 0 && f.time_limit < 1e8)
        times += " / " + secs_text(f.time_limit);

      // A live row shows once its work has run 0.5 s: frequent short ones
      // (a branching decision, a node heuristic) would otherwise flicker.
      std::string what;
      if ((f.live_status || !f.live_label.empty()) &&
          log_now() - f.live_t0 >= 0.5)
        {
          const std::string st = f.live_status ? f.live_status() : "";
          what = f.live_label + (st.empty() ? "" : " \u00b7 " + st);
        }
      else
        what = f.detail;

      // A pulsing dot in front is the only animation: the brand colour
      // swelling from a small dot to a full one and back, a step every
      // other frame (~0.8 s a beat).
      static const char* const kPulse[] = {"\u00b7", "\u2022", "\u25cf",
                                           "\u2022"};
      const int avail = f.cols - 1;   // never the last column: no autowrap
      std::string text = "  " + times;
      const int room = avail - 2 - visible_width(text);
      if (!what.empty() && room > 6)
        text += "  \u203a " + cut_to(what, room - 4);
      std::string line = " " + log_brand(kPulse[(frame / 2) % 4]) +
                         log_dim(cut_to(text, avail - 2));
      return line;
    }

    std::string num_text(double v)
    {
      if (v == 0.0) v = 0.0;   // no "-0"
      char b[32];
      std::snprintf(b, sizeof(b), "%.6g", v);
      return b;
    }
    std::string num_text10(double v)
    {
      if (v == 0.0) v = 0.0;   // no "-0"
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
      const int H = curve_rows(rows);
      const int kLab = 11;                    // axis labels, right-aligned
      // The follower's own axis on the right, when it has a line of its own.
      bool fline = f.follower_line;
      if (fline)
        {
          bool any = false;
          for (const auto& p : f.points) any = any || p.has_follower;
          fline = any;
        }
      const int kRLab = fline ? 13 : 0;       // " ├ " + label
      const int W = std::max(10, cols - 1 - kLab - 2 - kRLab);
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
          for (int k = 0; k < plot_rows(f, rows); ++k) out.push_back("");
          return out;
        }
      const auto& last = P.back();

      // The dashboard: a light header of column names (the line markers in
      // the lines' own styles), then one row for the root -- the state the
      // tree started from -- and one for now (the final state once done),
      // nodes first.  Figures in regular weight, right-aligned under their
      // names.
      // Pairs decided is what presolve and probing settled: it barely moves
      // in the tree, whose pruned subtrees decide pairs only conditionally.
      // No tree-weight column: on these deep trees (open nodes at depth
      // ~100+) the explored share reads 100% within minutes and the weight
      // left only tracks the shallowest open node, not the work remaining.
      struct Col { std::string name, marker; };
      const bool with_follower = last.has_follower;
      // src, Time, Nodes, Open, Incumbent, Bound, Follower, Gap
      // The source letter's column has no header (the letter explains
      // itself next to the chart's steps); the rest are Title Case.
      // The line markers tie columns to the chart's lines: without a chart
      // there are none.
      const bool marks = f.chart;
      std::vector<Col> dcols = {{"", ""},      {"Time", ""},
                                {"Nodes", ""}, {"Open", ""},
                                {"Incumbent", marks ? brand("━") : ""},
                                {"Bound", marks ? bold("━") : ""}};
      if (with_follower)
        dcols.push_back({"Follower", marks && fline ? dim("┄") : ""});
      dcols.push_back({"Gap", ""});
      auto figs = [&](const Footer::Point& p) {
        std::vector<std::string> v = {
            p.source ? std::string(1, p.source) : std::string(),
            secs_text(std::floor(p.t)), grouped(p.nodes), grouped(p.open),
            p.has_primal ? num_text10(p.primal) : "--", num_text10(p.dual)};
        if (with_follower)
          v.push_back(p.has_primal && p.has_follower ? num_text10(p.follower)
                                                     : "--");
        v.push_back(p.has_primal ? pct(p.gap) : "--");
        return v;
      };
      // The rows: the root (the state the tree started from, with its
      // incumbent's source letter), one per strict improvement found in the
      // tree -- the most
      // recent kIncRows while live, all of them in the final table -- and
      // the live row (the final state once done).  The live row's time is
      // the clock's, not the last point's: it keeps ticking between points.
      const double tnow =
          final_view ? last.t : std::max(last.t, log_now());
      const auto& I = f.incumbents;
      const bool root_has_inc = P.front().source && !I.empty() &&
                                I.front().p.t <= P.front().t + 1e-9;
      std::vector<std::vector<std::string>> table;
      std::vector<std::string> fr = figs(P.front());
      if (!root_has_inc) fr[0] = "";
      table.push_back(fr);
      const size_t first_inc = root_has_inc ? 1 : 0;
      size_t from = first_inc;
      if (!final_view && I.size() > first_inc + kIncRows)
        from = I.size() - kIncRows;
      for (size_t k = from; k < I.size(); ++k)
        {
          table.push_back(figs(I[k].p));
        }
      std::vector<std::string> fl = figs(last);
      fl[0] = "";
      fl[1] = secs_text(std::floor(tnow));
      // A single point (the root ended the solve) is the root row already.
      if (P.size() > 1 || !final_view) table.push_back(fl);
      std::string head = "  ";
      std::vector<std::string> lines(table.size(), "  ");
      for (size_t k = 0; k < dcols.size(); ++k)
        {
          const int mw = dcols[k].marker.empty() ? 0 : 2;   // "━ "
          int w = int(dcols[k].name.size()) + mw;
          for (const auto& row : table) w = std::max(w, int(row[k].size()));
          // One space after the source letter, three between the figures.
          const std::string sep = k + 1 == dcols.size() ? ""
                                  : k == 0             ? " "
                                                       : "   ";
          // Text columns (the source) left-aligned, figures right-aligned.
          const bool left = k == 0;
          head += left ? dim(dcols[k].name) +
                             std::string(w - int(dcols[k].name.size()), ' ')
                       : std::string(w - int(dcols[k].name.size()) - mw, ' ') +
                             (mw ? dcols[k].marker + " " : std::string()) +
                             dim(dcols[k].name);
          head += sep;
          for (size_t r = 0; r < table.size(); ++r)
            {
              const std::string& v = table[r][k];
              const std::string pad(w - int(v.size()), ' ');
              lines[r] += (left ? v + pad : pad + v) + sep;
            }
        }
      out.push_back(head);
      for (const auto& l : lines) out.push_back(l);
      if (!f.chart)
        {
          for (auto& l : out) l = cut_to_styled(l, cols - 1);
          return out;
        }
      out.push_back("");   // two blank lines between the table and the chart
      out.push_back("");

      const double t0 = P.front().t;
      // The time axis runs to now while live, so the chart moves with the
      // clock even between points (a step holds its level until the next).
      const double t1 = std::max(tnow, t0 + 1.0);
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
      // The follower on its own scale (right axis).
      double flo = 1e300, fhi = -1e300;
      if (fline)
        for (const auto& p : P)
          if (p.has_primal && p.has_follower)
            {
              flo = std::min(flo, p.follower);
              fhi = std::max(fhi, p.follower);
            }
      if (fline && !(fhi > flo))
        {
          const double m = std::max(1.0, std::fabs(flo)) * 1e-3;
          flo -= m;
          fhi += m;
        }
      auto frow_of = [&](double v) {
        const int r = (int)std::lround((fhi - v) / (fhi - flo) * (H - 1));
        return std::max(0, std::min(H - 1, r));
      };
      auto value_at = [&](int r) { return hi - (hi - lo) * r / (H - 1); };
      // Per column: the last point at or before the column's time (a step).
      std::vector<int> rp(W, -1), rd(W, -1), rf(W, -1);
      size_t k = 0;
      for (int c = 0; c < W; ++c)
        {
          const double tc = t0 + (t1 - t0) * (c + 1) / W;
          while (k + 1 < P.size() && P[k + 1].t <= tc) ++k;
          if (P[k].t > tc) continue;
          rd[c] = row_of(P[k].dual);
          if (P[k].has_primal) rp[c] = row_of(P[k].primal);
          if (fline && P[k].has_primal && P[k].has_follower)
            rf[c] = frow_of(P[k].follower);
        }
      // cell[r][c]: 0 empty, 1 gap, 2/3 bound/incumbent level, 4/5 their
      // vertical step (the incumbent, drawn last, wins a shared cell).
      // fcell: the follower's dotted level/step (6/7), shown only where
      // cell has nothing but gap shading -- any other mark wins over it.
      std::vector<std::vector<int>> cell(H, std::vector<int>(W, 0));
      std::vector<std::vector<int>> fcell(H, std::vector<int>(W, 0));
      for (int c = 0; c < W; ++c)
        {
          if (rf[c] < 0) continue;
          const int prev = c > 0 && rf[c - 1] >= 0 ? rf[c - 1] : rf[c];
          for (int r = std::min(prev, rf[c]); r <= std::max(prev, rf[c]); ++r)
            fcell[r][c] = r == rf[c] ? 6 : 7;
        }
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
      // Source letters: each incumbent's letter on its step, just above the
      // new level (on it when the level is the top row), over any other mark.
      std::vector<std::vector<char>> letter(H, std::vector<char>(W, 0));
      for (const auto& p : P)
        {
          if (!p.source || !p.has_primal) continue;
          int c = (int)std::floor((p.t - t0) / (t1 - t0) * W);
          c = std::max(0, std::min(W - 1, c));
          const int r = row_of(p.primal);
          letter[r > 0 ? r - 1 : r][c] = p.source;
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
                 : run_kind == 1 || run_kind == 6 ? dim(run)
                                                  : run;
            run.clear();
          };
          for (int c = 0; c < W; ++c)
            {
              if (letter[r][c])
                {
                  flush();
                  run_kind = -1;
                  l += brand(std::string(1, letter[r][c]));
                  continue;
                }
              int kd = cell[r][c];
              if ((kd == 0 || kd == 1) && fcell[r][c]) kd = fcell[r][c];
              const char* g = kd == 1               ? "░"
                              : kd == 2 || kd == 3  ? "━"
                              : kd == 4 || kd == 5  ? "┃"
                              : kd == 6             ? "┄"
                              : kd == 7             ? "┆"
                                                    : " ";
              const int style = kd == 4 ? 2 : kd == 5 ? 3 : kd == 7 ? 6 : kd;
              if (style != run_kind) { flush(); run_kind = style; }
              run += g;
            }
          flush();
          if (fline)
            {
              std::string v;
              if (r == 0) v = num_text(fhi);
              else if (r == H - 1) v = num_text(flo);
              else if (r == (H - 1) / 2) v = num_text((fhi + flo) / 2);
              l += " " + dim(v.empty() ? "│" : "├") + " " + dim(v);
            }
          out.push_back(l);
        }
      std::string axis = std::string(kLab + 1, ' ') + dim("└");
      for (int c = 0; c < W; ++c) axis += dim("─");
      if (fline) axis += " " + dim("┘");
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
              f.reserved != reserved_rows(f, rows))
            set_region_locked(f);
          // The pinned area, top down: the tree view's table (and chart), a
          // thin rule separating the footer from everything above it, the
          // footer.
          std::string w = "\0337";
          int r = f.rows - f.reserved + 1;
          if (table_pinned(f, f.rows))
            for (const std::string& l : compose_plot(f, f.rows, f.cols, true, false))
              w += "\033[" + std::to_string(r++) + ";1H\033[2K" + l;
          std::string rule;
          for (int c = 0; c < f.cols - 1; ++c) rule += "\u2500";
          w += "\033[" + std::to_string(r++) + ";1H\033[2K" + log_dim(rule);
          w += "\033[" + std::to_string(f.rows) + ";1H\033[2K" +
               compose_locked(f, frame) + "\0338";
          write_all(w);
          beers::util::condVarWaitFor(f.cv, lk, std::chrono::milliseconds(100),
                                [&f] { return f.stop; });
        }
    }

    void footer_start_locked(Footer& f)
    {
      int rows, cols;
      term_size(rows, cols);
      if (rows < 4) return;   // no room for a pinned row
      set_region_locked(f);
      static const bool at_exit = [] {
        std::atexit([] { (void)log_footer_stop(); });
        return true;
      }();
      (void)at_exit;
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
    return log_styled() && !beers_verbose();
  }

  void log_footer_stage(const std::string& stage)
  {
    if (!live_rows_enabled()) return;
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    if (f.stop) return;   // a stop is in progress (the report is next)
    f.stage = stage;
    f.stage_t0 = log_now();
    f.detail.clear();
    if (!f.running) footer_start_locked(f);
  }

  // The tree view replaces the tree table everywhere but under -V (which
  // keeps HiGHS's table as the diagnostic view): live and pinned on a
  // terminal, and as the final table in a piped log.
  bool log_tree_view()
  {
    return !beers_verbose();
  }

  bool log_tree_chart()
  {
    if (!live_rows_enabled()) return false;
    static const bool plot = beers_env_on("BEERS_BNB_PLOT", false);
    return plot;
  }

  void log_plot_begin()
  {
    if (!log_tree_view()) return;
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    // Recording does not need the footer: a piped log gets the final table.
    if (f.stop || f.plot) return;
    f.plot = true;
    f.chart = log_tree_chart();
    f.points.clear();
    f.incumbents.clear();
  }

  void log_plot_point(double dual, double primal, bool has_primal,
                      double gap_pct, long long nodes, char source,
                      const std::string& source_name, long long open_nodes)
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    if (!f.plot) return;
    const double t = log_now();
    // A point that brings an incumbent is never merged away: it carries
    // the source letter the chart marks its step with.
    const Footer::Point pt{t,          dual,           primal,
                           has_primal, gap_pct,        nodes,
                           f.follower, f.has_follower, source,
                           open_nodes};
    if (source) f.incumbents.push_back({pt, source_name});
    if (!f.points.empty() && t - f.points.back().t < 0.05 &&
        f.points.back().has_primal == has_primal && !source &&
        !f.points.back().source)
      f.points.back() = pt;
    else
      f.points.push_back(pt);
    // Bounded memory: past 4000 points keep every other one.
    if (f.points.size() > 4000)
      {
        std::vector<Footer::Point> half;
        for (size_t k = 0; k < f.points.size(); ++k)
          if (k % 2 == 0 || f.points[k].source) half.push_back(f.points[k]);
        half.push_back(f.points.back());
        f.points.swap(half);
      }
  }

  void log_follower_value(double v, bool plot_line)
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    f.follower = v;
    f.has_follower = true;
    f.follower_line = plot_line;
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

  std::string log_footer_stop()
  {
    Footer& f = footer();
    {
      std::lock_guard<std::mutex> lk(f.m);
      if (f.stop) return std::string();
      f.stop = true;
    }
    f.cv.notify_all();
    if (f.thread.joinable()) f.thread.join();
    std::lock_guard<std::mutex> lk(f.m);
    restore_terminal();
    // The final table (and chart), for the caller to log: it stays in the
    // scrollback -- or, piped, is the tree's whole record in the log.  No
    // terminal, no width to fit.
    std::string table;
    if (f.plot && !f.points.empty())
      {
        const int cols = f.cols > 0 ? f.cols : 100000;
        for (const std::string& l : compose_plot(f, f.rows, cols, true, true))
          table += l + "\n";
      }
    // Back to the state before the first title, so a later solve in the
    // same process (a test binary, another library caller) gets its own footer
    // and tree view.
    f.running = false;
    f.stop = false;
    f.plot = f.chart = false;
    f.points.clear();
    f.incumbents.clear();
    f.rows = f.cols = f.reserved = 0;
    f.stage.clear();
    f.detail.clear();
    f.has_follower = f.follower_line = false;
    return table;
  }

  bool log_tree_recording()
  {
    Footer& f = footer();
    std::lock_guard<std::mutex> lk(f.m);
    return f.plot;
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
    f.live_t0 = log_now();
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

}  // namespace beers::util
