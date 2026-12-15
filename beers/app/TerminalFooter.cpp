// -----------------------------------------------------------------------------
/// @file
/// @brief  The beers executable's live terminal footer (see TerminalFooter.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------
#include "TerminalFooter.h"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>

#if !defined(_WIN32)
#include <sys/ioctl.h>
#include <unistd.h>
#endif

#include <beers/util/CondVarWait.h>
#include <beers/util/log_layout.hpp>

namespace beers::app
{
  namespace
  {
    namespace lg = beers::util;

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

    // ------------------------------------------------------------------
    // The footer: the terminal's last row, pinned by a scroll region
    // (DECSTBM 1..rows-1) so that every other line of output -- blocks,
    // close lines, the tree table -- scrolls above it exactly as without
    // it.  One thread redraws it every 100 ms, each redraw a single write
    // that saves the cursor, draws the row and restores the cursor, so it
    // never lands inside another writer's line.
    // ------------------------------------------------------------------
    class TerminalFooter final : public lg::LiveDisplay
    {
    public:
      bool start() override
      {
        int rows, cols;
        term_size(rows, cols);
        if (rows < 4) return false;   // no room for a pinned row
        std::lock_guard<std::mutex> lk(m_);
        try
          {
            set_region_locked(rows, cols, lg::live_reserved_rows(rows));
            static const bool at_exit = [] {
              std::atexit([] { (void)lg::log_footer_stop(); });
              return true;
            }();
            (void)at_exit;
#if !defined(_WIN32)
            for (int sig : {SIGINT, SIGTERM, SIGHUP, SIGQUIT})
              {
                struct sigaction old;
                if (::sigaction(sig, nullptr, &old) == 0 &&
                    old.sa_handler == SIG_DFL)
                  std::signal(sig, footer_on_signal);
              }
#endif
            stop_ = false;
            thread_ = std::thread([this] { loop(); });
          }
        catch (...)
          {
            // Nothing draws: the terminal goes back as at a stop.
            restore_terminal();
            rows_ = cols_ = reserved_ = 0;
            throw;
          }
        return true;
      }

      void stop(int& rows, int& cols) override
      {
        // The thread object leaves m_ before the join: the loop holds m_
        // between frames.
        std::thread thread;
        {
          std::lock_guard<std::mutex> lk(m_);
          stop_ = true;
          thread = std::move(thread_);
        }
        cv_.notify_all();
        if (thread.joinable()) thread.join();
        std::lock_guard<std::mutex> lk(m_);
        restore_terminal();
        rows = rows_;
        cols = cols_;
        rows_ = cols_ = reserved_ = 0;
      }

    private:
      // (Re)pins the bottom rows: the footer, plus the chart when it is on.
      // Growing the pinned area first prints that many newlines inside the
      // current region (scrolling it if the cursor is at its bottom) and
      // moves back up, so no line of output ends up under the pinned rows.
      void set_region_locked(int rows, int cols, int want)
      {
        std::string s;
        if (rows_ != 0)
          for (int r = std::max(1, rows_ - reserved_ + 1); r <= rows_; ++r)
            s += "\0337\033[" + std::to_string(r) + ";1H\033[2K\0338";
        const int grow = rows_ == 0 ? want
                         : rows == rows_ ? std::max(0, want - reserved_)
                                         : 0;
        if (grow > 0)
          s += std::string(grow, '\n') + "\033[" + std::to_string(grow) + "A";
        rows_ = rows;
        cols_ = cols;
        reserved_ = want;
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

      void loop()
      {
        std::unique_lock<std::mutex> lk(m_);
        for (int frame = 0; !stop_; ++frame)
          {
            int rows, cols;
            term_size(rows, cols);
            const lg::LiveFrame view = lg::live_frame(rows, cols, frame);
            if (rows != rows_ || cols != cols_ ||
                reserved_ != view.reserved_rows)
              set_region_locked(rows, cols, view.reserved_rows);
            // The pinned area, top down: the tree view's table (and chart),
            // a thin rule separating the footer from everything above it,
            // the footer.
            std::string w = "\0337";
            int r = rows_ - reserved_ + 1;
            for (const std::string& l : view.pinned)
              w += "\033[" + std::to_string(r++) + ";1H\033[2K" + l;
            std::string rule;
            for (int c = 0; c < cols_ - 1; ++c) rule += "\u2500";
            w += "\033[" + std::to_string(r++) + ";1H\033[2K" + lg::log_dim(rule);
            w += "\033[" + std::to_string(rows_) + ";1H\033[2K" + view.footer +
                 "\0338";
            write_all(w);
            beers::util::condVarWaitFor(cv_, lk, std::chrono::milliseconds(100),
                                        [this] { return stop_; });
          }
      }

      std::mutex m_;
      std::condition_variable cv_;
      std::thread thread_;
      bool stop_ = false;
      int rows_ = 0, cols_ = 0;   // size the region was set for
      int reserved_ = 0;          // pinned rows: footer (+ chart)
    };
  }  // namespace

  void install_terminal_footer()
  {
    // Never destroyed: the exit handler and the signal handlers use it.
    static TerminalFooter* footer = new TerminalFooter;
    lg::set_live_display(footer);
  }
}  // namespace beers::app
