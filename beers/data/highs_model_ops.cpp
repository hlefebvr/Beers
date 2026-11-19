// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the two non-trivial MPS roundtrip helpers
///         declared in highs_model_ops.h (hgs_read -- the gunzip/temp-file
///         fallback for .mps.gz -- and its hgs_shell_quote helper).  Every
///         other hgs_* operation is a small inline util and stays in the
///         header (vanilla util-header style).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/data/highs_model_ops.h>

namespace highs::bilevel
{
  namespace util
  {
std::string
hgs_shell_quote(const std::string& s)
    {
      std::string q;
      q.reserve(s.size() + 2);
      q += '\'';
      for (char c : s)
        {
          if (c == '\'') q += "'\\''";
          else q += c;
        }
      q += '\'';
      return q;
    }

void
hgs_read(Highs& m, std::string filename)
    {
      if (filename.size() >= 3 && filename.substr(filename.size() - 3) == ".gz")
        {
          // HiGHS reads .mps.gz natively when built with zlib; only fall
          // back to an external gunzip when that fails.
          if (m.readModel(filename) == HighsStatus::kOk) return;
          char tmp_base[] = "/tmp/highs_mps_XXXXXX";
          int fd = mkstemp(tmp_base);
          if (fd == -1)
            throw highs::bilevel::util::DefaultException("HGS_MODEL_OPS::read", "mkstemp failed");
          ::close(fd);
          std::string tmp_file = std::string(tmp_base) + ".mps";
          std::string cmd = "gunzip -c " + hgs_shell_quote(filename) + " > " +
                            hgs_shell_quote(tmp_file);
          int rc = std::system(cmd.c_str());
          if (rc != 0)
            {
              std::remove(tmp_base);
              throw highs::bilevel::util::DefaultException(
                "HGS_MODEL_OPS::read", "gunzip failed for " + filename);
            }
          HighsStatus status = m.readModel(tmp_file);
          std::remove(tmp_base);
          std::remove(tmp_file.c_str());
          hgs_check(status, "read");
        }
      else
        {
          hgs_check(m.readModel(filename), "read");
        }
    }

  } // namespace util
} // namespace highs::bilevel
