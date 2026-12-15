// -----------------------------------------------------------------------------
/// @file
/// @brief  ONE geometry for the bilevel run log.
///
///         The log is a sequence of PHASE BLOCKS.  Each block opens with a
///         title at column 0, carrying the phase's wall time right-aligned,
///         and continues with label/value rows at a single indent:
///
///             KKT model                                          0.01s
///               Reformulation    202 rows, 401 cols, 698 nonzeros
///               Presolve         206 rows, 401 cols, 1482 nonzeros
///
///         Before this existed the log mixed four indents (0, 2, 3, 4) and
///         three label widths (16, 17, 18), and half the phase results were
///         bare sentences rather than rows.  Everything that prints a block
///         goes through these helpers so there is exactly one place to change
///         the shape -- including the MIP-side sites, which cannot share a
///         stream with the wrapper but can share the formatting.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_LOG_LAYOUT_HPP
#define BEERS_UTIL_LOG_LAYOUT_HPP 1

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#if !defined(_WIN32)
#include <unistd.h>
#endif

namespace beers { namespace util {
  // --------------------------------------------------------------------
  // Styling.  ONLY when stdout is a terminal.  Every benchmark log in this
  // project is a redirected file that scripts grep and diff
  // (run_benchmark.py pipes stdout, compare_runs.py parses the result), so
  // escape sequences in a pipe would change what those files mean and make
  // two runs differ by their terminal rather than their solver.  Piped
  // output is therefore byte-identical to the unstyled form.
  //
  // Honors NO_COLOR (https://no-color.org) and TERM=dumb.  Evaluated once:
  // the answer cannot change during a run, and isatty on every row would be
  // a syscall per line.
  // --------------------------------------------------------------------
  inline bool log_styled()
  {
    static const bool on = [] {
      const char* nc = std::getenv("NO_COLOR");
      if (nc && *nc) return false;
      const char* term = std::getenv("TERM");
      if (term && std::string(term) == "dumb") return false;
#if defined(_WIN32)
      return false;
#else
      return ::isatty(1) != 0;
#endif
    }();
    return on;
  }

  /// Phase titles: the log's top-level structure.
  inline std::string log_bold(const std::string& s)
  {
    return log_styled() ? "\033[1m" + s + "\033[0m" : s;
  }
  /// Secondary text -- units, column headers, the parenthetical timings.
  inline std::string log_dim(const std::string& s)
  {
    return log_styled() ? "\033[2m" + s + "\033[0m" : s;
  }
  /// The solver's own colour -- bold dark blue (xterm-256 25, #005faf): the
  /// banner line, the footer's sweep and the tree rows that bring an
  /// incumbent.
  inline std::string log_brand(const std::string& s)
  {
    return log_styled() ? "\033[1;38;5;25m" + s + "\033[0m" : s;
  }
  /// The one mark a reader looks for: the injected heuristic.
  inline std::string log_accent(const std::string& s)
  {
    return log_styled() ? "\033[1;32m" + s + "\033[0m" : s;
  }

  /// Total width a title line occupies: the wall time ends here.
  constexpr int kLogWidth = 64;
  /// Width of the label column in a row (value starts at kLogIndent + this).
  ///
  /// 19, not 17 or upstream's 18, so that BOTH levels clear their longest
  /// label with a separating space and put their values in the SAME column:
  /// "Max sub-MIP depth" is 17 at the row level, and "Completion (alt)" is 16
  /// at the sub-row level, whose width is kLogLabel - kLogIndent.  At 17 the
  /// first exactly filled the column, at 18 the second did, and in each case
  /// the offending row's value sat one column right of every other value.
  constexpr int kLogLabel = 19;
  /// Indent of a row inside a block.
  constexpr int kLogIndent = 2;

  /// Reason row of a solving report with status "Unbounded relaxation"
  /// (issue #156), printed by the MIP report.  The ray belongs to the
  /// relaxation (complementarity and integrality relaxed), so the report
  /// must not read as a verdict on the bilevel problem.
  constexpr const char* kUnboundedRelaxationReason =
      "bilevel problem not decided, the relaxation is unbounded";

  /// Reason row of a solving report with status "Unbounded": a model that
  /// solves as a plain LP (lower level resolved by presolve), whose ray
  /// proves the problem itself unbounded (the solver's plain-LP report).
  constexpr const char* kUnboundedReason = "the problem is unbounded";

  /// A phase title.  NO wall time: a title carrying one cannot be printed
  /// until the phase has finished, which is exactly when the reader wants to
  /// have seen it -- a slow parse or presolve would sit behind a silent
  /// terminal.  Titles print when the phase STARTS; the cost lands on the
  /// phase's last row (log_row("Time", ...)) or on the row it belongs to.
  void log_footer_stage(const std::string& stage);
  inline std::string log_title(const std::string& title)
  {
    log_footer_stage(title);   // the footer follows the blocks
    return log_bold(title) + "\n";
  }

  /// "  Reformulation    202 rows, 401 cols, 698 nonzeros"
  /// An empty value prints the bare label (no trailing padding).
  inline std::string log_row(const std::string& label,
                             const std::string& value = "")
  {
    std::ostringstream oss;
    oss << std::string(kLogIndent, ' ');
    if (value.empty())
      oss << label << "\n";
    else
      oss << std::left << std::setw(kLogLabel) << label << value << "\n";
    return oss.str();
  }

  /// Continuation of the row above: value column, no label.
  inline std::string log_row_cont(const std::string& value)
  {
    return std::string(kLogIndent + kLogLabel, ' ') + value + "\n";
  }

  /// A row one level deeper -- used where a block has two named parts with
  /// details under each (the bilevel presolve's upper and lower level).
  inline std::string log_subrow(const std::string& label,
                                const std::string& value = "")
  {
    std::ostringstream oss;
    oss << std::string(kLogIndent * 2, ' ');
    if (value.empty())
      oss << label << "\n";
    else
      oss << std::left << std::setw(kLogLabel - kLogIndent) << label << value
          << "\n";
    return oss.str();
  }

  /// Seconds as they appear in a value, e.g. "0.01s".
  inline std::string log_secs(double secs)
  {
    char t[32];
    std::snprintf(t, sizeof(t), "%.2fs", secs);
    return t;
  }

  // --------------------------------------------------------------------
  // Phase clock.  Each block closes with an unindented line carrying two
  // figures: what THIS phase cost, and the total elapsed so far --
  //
  //     Bilevel Presolve
  //       Upper level      no reductions
  //     0.00s / 0.01s
  //
  // A "Time" ROW could not serve for every block: the Single-level
  // Reformulation block's rows arrive from three places (the wrapper, the
  // MIP presolve, the SD aggregator), so no single site knows when the phase
  // is over.  The close line does, because it is printed by whoever opens
  // the NEXT block.
  //
  // Process-global and single-threaded by construction: these phases run
  // strictly one after another on the main thread, before the tree starts.
  // --------------------------------------------------------------------
  // Defined ONCE, in libbeers (log_layout.cpp), with the phase state below.
  // As header inlines, each binary kept its own copy of the statics: the
  // beers executable's clock started in main, the library's at its
  // own first call, so a block closed by the library printed a "total"
  // smaller than the one before it (0.97s, then 0.93s).
  double log_now();

  /// Anchors the process clock; call once, first thing in main, so "total
  /// elapsed" means elapsed since the program started rather than since the
  /// first phase happened to ask.
  inline void log_clock_start() { (void)log_now(); }

  double& log_phase_mark();
  bool& log_phase_open();
  // Wall time a measured close left uncharged; the next phase takes it.
  double& log_phase_carry();

  /// Opens a phase: call right after printing its title.
  inline void log_phase_begin()
  {
    // Back-dated by what the previous close left uncharged, so the phase
    // figures always add up to the total.
    log_phase_mark() = log_now() - log_phase_carry();
    log_phase_carry() = 0.0;
    log_phase_open() = true;
  }

  /// Closes a phase: "0.01s / 0.02s total" at column 0, dimmed, and re-marks
  /// so the next phase measures from here.  The word "total" is what tells a
  /// reader which figure is which; the slash alone reads as "of" only once
  /// you already know.
  /// Closes a phase with a MEASURED cost instead of the clock's: for a phase
  /// whose work is interleaved with the next one's (the bilevel presolve runs
  /// its dual-side rules inside build_model, so the block cannot be closed
  /// before the KKT model is built), wall-since-title would charge it the
  /// other phase's time.  Its total is where its own work ended (previous
  /// total + its figure), and the wall it did not claim is carried into the
  /// NEXT phase's figure (log_phase_begin), which is where that work is
  /// reported.  Charging it nowhere made "0.15s / 1.89s total" follow
  /// "0.96s total".
  inline std::string log_phase_close_measured(double phase_secs);

  /// Closing a phase that is not open is a NO-OP, deliberately: the last
  /// block is closed by whoever opens the next one, and on the short paths
  /// (presolve solves the model, the lower level resolves to a plain LP, the
  /// time limit hits in presolve) there is no next one.  Those paths close it
  /// themselves, and an unconditional call there must not double-print when
  /// the ordinary path already did it.
  inline std::string log_phase_close()
  {
    if (!log_phase_open()) return std::string();
    const double now = log_now();
    const double phase = now - log_phase_mark();
    log_phase_mark() = now;
    log_phase_carry() = 0.0;
    log_phase_open() = false;
    return log_dim(log_secs(phase) + " / " + log_secs(now) + " total") + "\n";
  }

  inline std::string log_phase_close_measured(double phase_secs)
  {
    // Same no-op-when-closed rule as log_phase_close, and the check comes
    // FIRST for the same reason: a closed phase must leave the mark alone, or
    // a later close computes its figure from a mark this call moved.  Today
    // every close is followed by a begin, which resets it -- but a helper
    // whose correctness depends on its callers' ordering is one refactor away
    // from a wrong number in the log.
    if (!log_phase_open()) return std::string();
    // The block ends where its own work ends: its total is the previous
    // total plus its figure, so every close line adds up.  The wall it did
    // not claim goes to the next block.
    const double now = log_now();
    const double start = log_phase_mark();
    const double end = std::min(now, start + phase_secs);
    log_phase_carry() = now - end;
    log_phase_mark() = end;
    log_phase_open() = false;
    return log_dim(log_secs(end - start) + " / " + log_secs(end) + " total")
           + "\n";
  }

  /// A trailing parenthetical, e.g. " (0.01s)" -- secondary to the fact the
  /// row states, so it is dimmed where styling is on.
  inline std::string log_paren(const std::string& text)
  {
    return log_dim(" (" + text + ")");
  }

  /// The progress state of a run, for a live display: the stage (the last
  /// block title) and its clock, what the stage is doing, the time limit,
  /// the live row and the tree view's table.  The library records it and
  /// draws nothing: a host program that wants a live view installs a
  /// LiveDisplay (the beers executable's terminal footer, beers/app), which
  /// reads the state through live_frame().  Interactive terminals only and
  /// never under -V (live_rows_enabled()); piped output -- every benchmark
  /// log -- never sees it.  The display starts with the first block title,
  /// follows every title (log_title) and the handover to the tree, and
  /// stops before the Solving report (log_footer_stop).
  bool live_rows_enabled();
  void log_footer_stage(const std::string& stage);

  /// A host program's live display.  The library calls start() at a block
  /// title while live_rows_enabled() and no display is live or starting, and
  /// stop() from log_footer_stop() on the display that started; each on the
  /// thread that calls those functions, never with the progress state
  /// locked, so the display may read it meanwhile (live_frame,
  /// live_reserved_rows).  The two never overlap: a stop marks the state
  /// stopping (no start begins), waits for a start() in progress to return,
  /// and then stops the display that start() reported live; a start that
  /// returned false or threw leaves none live (the exception reaches the
  /// caller of the title).
  class LiveDisplay
  {
  public:
    virtual ~LiveDisplay() = default;
    /// Starts drawing; false when it cannot (the next title asks again).
    /// One that throws must leave the terminal as it found it.
    virtual bool start() = 0;
    /// Draws no further frame and gives the terminal back before it
    /// returns.  `rows` x `cols`: the terminal size of its last frame (0 x 0
    /// when it drew none), which the tree view's final table is fitted to.
    virtual void stop(int& rows, int& cols) = 0;
  };
  /// Installs the display (nullptr: none, the default).  Call before the
  /// first block title; the display must outlive every solve and the
  /// process's exit handlers.
  void set_live_display(LiveDisplay* display);

  /// One frame of the live view, for a terminal of `rows` x `cols`, read in
  /// one piece under the progress state's lock.
  struct LiveFrame
  {
    /// Bottom rows the view takes: `pinned`, a rule and the footer line.
    int reserved_rows = 0;
    /// The tree view's table (and chart), top down; empty while it does not
    /// fit or does not record.
    std::vector<std::string> pinned;
    /// The status line, styled, at most `cols` - 1 columns wide.
    std::string footer;
  };
  /// The frame; `frame` counts the display's redraws (it paces the pulse).
  /// Runs the live row's status(), so the caller's thread is the one that
  /// status() runs on.
  LiveFrame live_frame(int rows, int cols, int frame);
  /// LiveFrame::reserved_rows alone, without composing the frame (and
  /// without running status()); callable from any thread, also from
  /// LiveDisplay::start().
  int live_reserved_rows(int rows);

  /// What the stage is doing, when no LiveRow says it (the tree's snapshot).
  void log_footer_detail(const std::string& text);
  void log_footer_time_limit(double secs);
  /// Stops the live display, if one started (LiveDisplay::stop gives the
  /// terminal back), and returns the tree view's final table (and chart),
  /// for the caller to log through its own channel; empty when nothing was
  /// recorded.  Resets the progress state for a later solve.
  std::string log_footer_stop();
  /// Whether the tree view is recording (log_plot_begin ran): only then
  /// does it replace the tree table.
  bool log_tree_recording();
  /// The tree view replaces HiGHS's tree table in every log but -V's (which
  /// keeps it as the diagnostic view): a table with a row for the root, one
  /// per strict improvement and one for the final state.  With a live
  /// display it is pinned above the footer and live while the tree runs; it
  /// is printed once, final, at the end of the Branch-and-bound block (the
  /// dashboard's log_stats.py reads it there in a piped log).
  /// BEERS_BNB_PLOT=1 adds a chart under it on a terminal with a display
  /// installed (log_tree_chart): incumbent and bound against time.
  /// log_plot_begin() when the tree starts (or the root ends the solve);
  /// log_plot_point() with the current bounds (original sense) as often as
  /// they are read.
  bool log_tree_view();
  bool log_tree_chart();
  void log_plot_begin();
  void log_plot_point(double dual, double primal, bool has_primal,
                      double gap_pct, long long nodes, char source,
                      const std::string& source_name, long long open_nodes);
  /// The follower's objective at the current incumbent (bilevel models):
  /// shown next to the incumbent on the tree view's dashboard lines and, when
  /// `plot_line` (it does not merely mirror the leader), as a dotted line on
  /// the chart's right-hand axis.
  void log_follower_value(double v, bool plot_line);

  /// A row whose work runs long: while it runs, the footer shows its label
  /// and status() ("Heuristics · PADM running, 2 done").  The row itself
  /// prints once, in its final form, when the work is done.  One at a time;
  /// one started while another is live stays silent.  status() runs on the
  /// display's thread (live_frame), so what it reads must be safe to read
  /// concurrently.
  class LiveRow
  {
  public:
    LiveRow(const std::string& label, std::function<std::string()> status);
    ~LiveRow();
    LiveRow(const LiveRow&) = delete;
    LiveRow& operator=(const LiveRow&) = delete;
    void stop();

  private:
    struct State;
    std::unique_ptr<State> st_;
  };

}}  // namespace beers::util

#endif  // BEERS_UTIL_LOG_LAYOUT_HPP
