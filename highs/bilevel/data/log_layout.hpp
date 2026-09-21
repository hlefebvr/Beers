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

#ifndef BILEVEL_DATA_LOG_LAYOUT_HPP
#define BILEVEL_DATA_LOG_LAYOUT_HPP 1

#include <cstdio>
#include <iomanip>
#include <sstream>
#include <string>

namespace highs::bilevel::util
{
  /// Total width a title line occupies: the wall time ends here.
  constexpr int kLogWidth = 64;
  /// Width of the label column in a row (value starts at kLogIndent + this).
  constexpr int kLogLabel = 17;
  /// Indent of a row inside a block.
  constexpr int kLogIndent = 2;

  /// "KKT model                                                  0.01s"
  /// secs < 0 prints the title alone (a phase whose cost is reported on its
  /// own rows, e.g. the search, where HiGHS owns the timing).
  inline std::string log_title(const std::string& title, double secs = -1.0)
  {
    std::ostringstream oss;
    if (secs < 0.0) return title + "\n";
    char t[32];
    std::snprintf(t, sizeof(t), "%.2fs", secs);
    const int pad = kLogWidth - (int)title.size() - (int)std::string(t).size();
    oss << title << std::string(pad > 1 ? pad : 1, ' ') << t << "\n";
    return oss.str();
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

  /// Seconds as they appear inside a value, e.g. "(0.01s)".
  inline std::string log_secs(double secs)
  {
    char t[32];
    std::snprintf(t, sizeof(t), "%.2fs", secs);
    return t;
  }

}  // namespace highs::bilevel::util

#endif  // BILEVEL_DATA_LOG_LAYOUT_HPP
