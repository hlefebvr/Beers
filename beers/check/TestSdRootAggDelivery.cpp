// -----------------------------------------------------------------------------
/// @file
/// @brief  Delivery contract for the root SD aggregation's PERMANENT rows:
///         whatever HighsSdRootAggregate CLAIMS to have appended must
///         actually be in the model that gets solved.
///
///         THE BUG THIS PINS.  addSdRootAggregateModelRows has a
///         DEGENERATE-LINEAR branch for a template with no links: lin_sd is
///         then the plain linear row base(v) >= -base_const, appended on its
///         own.  That branch used to
///           * set sd_root_agg_rows_done BEFORE the append,
///           * ignore addRow's return value,
///           * call postSolveStack.appendCutsToModel(1) unconditionally, and
///           * log "appended 1 PERMANENT row"
///         regardless of whether addRow had accepted the row.  It was fed an
///         UNMAPPED template -- remapSdTemplate was gated on the template
///         having links, so a template with a base form and zero links kept
///         ORIGINAL KKT column indices and those were handed to the
///         PRESOLVED model.  On synth_nolink the stale indices run past the
///         presolved column count, addRow rejects the row, and the solver
///         proceeds convinced it delivered a row it never added.
///
///         The same stale indices are the more dangerous half: had presolve
///         removed fewer columns, they would still be IN RANGE, addRow
///         validates range only, and the base coefficients would have been
///         attached to unrelated presolved columns -- a permanent invalid
///         model row, i.e. a silently wrong optimum or a false Infeasible.
///
///         WHY synth_nolink PRODUCES A ZERO-LINK TEMPLATE.
///         setup_sd_aggregate_root_template emits one link per lower-level
///         row that contains at least one leader variable.  synth_nolink's
///         only lower-level row (RF1: Y1 + Y2 >= 1) mentions no leader
///         variable, so the template is installed with a full base form and
///         zero links -- on plain `bilevel`, with no other branch needed.
///
///         WHAT IS ASSERTED, AND WHY IT IS SELF-CALIBRATING.
///         The instance is solved twice: once with
///         bilevel_sd_root_block=off (the append suppressed; gives the row
///         count of the bare presolved model) and once at the default (the
///         append attempted).  The knob gates only the append, which runs
///         after presolve, so the presolved model is identical across the
///         two runs and
///             rows(default) == rows(suppressed) + rows_claimed
///         is exactly the delivery contract: a claimed row must be a real
///         row.  Deriving the baseline from a second run rather than
///         hard-coding a presolved size keeps the test alive across presolve
///         changes -- the numbers move together and the invariant does not.
///
///         Both runs must also return the instance's known optimum, so a
///         row that IS delivered but on the wrong columns is caught too.
///
///         MEASURED AGAINST THE UNPATCHED BUILD: claims 1 appended row,
///         reports 2 rows in both runs -> 2 != 2 + 1, this test FAILS.
///         Patched: 3 vs 2 rows -> passes.  (The objective alone does NOT
///         separate the two builds on this instance: the missing row is
///         redundant here, both return -1.  The row-count invariant is the
///         load-bearing assertion.)
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace
{
  int failures = 0;

  void check(bool ok, const std::string& what)
  {
    if (!ok)
      {
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
        ++failures;
      }
    else
      {
        std::printf("ok:   %s\n", what.c_str());
      }
  }

  bool near(double a, double b, double tol = 1e-6)
  {
    return std::fabs(a - b) <= tol;
  }

  std::string
  run_capture(const std::string& cmd)
  {
    std::string out;
    FILE* p = popen(cmd.c_str(), "r");
    if (!p) return out;
    char buf[4096];
    while (fgets(buf, sizeof(buf), p)) out += buf;
    pclose(p);
    return out;
  }

  // Row count of the model actually handed to the B&B, from the
  //     Solving MIP model with:
  //        <N> rows
  // banner.  Anchoring on the banner (not on a bare "<N> rows" match) keeps
  // this clear of the presolve reduction lines, which use the same word.
  bool
  parse_solved_rows(const std::string& text, long& rows)
  {
    const auto banner = text.find("Solving MIP model with:");
    if (banner == std::string::npos) return false;
    const auto pos = text.find(" rows", banner);
    if (pos == std::string::npos) return false;
    // Walk back over the digits preceding " rows".
    auto b = pos;
    while (b > banner && std::isdigit((unsigned char)text[b - 1])) --b;
    if (b == pos) return false;
    rows = std::strtol(text.substr(b, pos - b).c_str(), nullptr, 10);
    return true;
  }

  // How many PERMANENT rows the aggregator SAYS it appended.  Both delivery
  // sites share the "] appended <N> PERMANENT row" wording (the degenerate
  // branch and the block/corner branch), so one parser covers both; absent
  // line == nothing claimed.
  long
  parse_rows_claimed(const std::string& text)
  {
    const std::string key = "] appended ";
    long total = 0;
    for (auto pos = text.find(key); pos != std::string::npos;
         pos = text.find(key, pos + 1))
      {
        const auto n = pos + key.size();
        if (text.find("PERMANENT row", n) == std::string::npos) continue;
        total += std::strtol(text.c_str() + n, nullptr, 10);
      }
    return total;
  }

  bool
  parse_primal_bound(const std::string& text, double& value)
  {
    const std::string key = "Primal bound";
    const auto pos = text.find(key);
    if (pos == std::string::npos) return false;
    value = std::strtod(text.c_str() + pos + key.size(), nullptr);
    return true;
  }
}  // namespace

int
main(int argc, char** argv)
{
  if (argc < 3)
    {
      std::fprintf(stderr,
                   "usage: %s <instance-base> <beers> "
                   "[reference-optimum]\n",
                   argv[0]);
      return 2;
    }
  const std::string instance = argv[1];
  const std::string binary = argv[2];
  const double reference = argc > 3 ? std::strtod(argv[3], nullptr) : -1.0;

  // No -R: the root-aggregated SD block is unconditional on this tree (the
  // flag decayed to a no-op and was then dropped from the option string
  // entirely, so passing it is now an ERROR, not a compatibility nicety).
  //
  // -V is REQUIRED, not decoration: the "[sd-root-agg] appended N PERMANENT
  // row(s)" line this test counts is a diagnostic, and the default log carries
  // only the phase summary ("Extended formulation solved in ...").  The
  // contract under test is internal bookkeeping, so the test asks for the
  // diagnostic channel explicitly rather than the default view keeping a line
  // alive for it.
  //
  // The follower-policy root cuts are off: with them the instance is solved
  // before the MIP sees a root, and the delivery path under test never runs.
  const std::string common =
    " -o bilevel_follower_policy_cuts=off -i " + instance +
    " -r lp-lp -t 30 -j 1 -V 2>&1";

  const std::string out_off =
    run_capture(binary + " -o bilevel_sd_root_block=off" + common);
  const std::string out_on = run_capture(binary + common);

  long rows_off = 0, rows_on = 0;
  check(parse_solved_rows(out_off, rows_off),
        "solved-model row count parsed (append suppressed)");
  check(parse_solved_rows(out_on, rows_on),
        "solved-model row count parsed (append enabled)");

  const long claimed_off = parse_rows_claimed(out_off);
  const long claimed_on = parse_rows_claimed(out_on);

  check(claimed_off == 0,
        "bilevel_sd_root_block=off claims no appended row (got " +
          std::to_string(claimed_off) + ")");

  // The point of the whole test: this instance MUST reach the delivery
  // path, otherwise the two runs agree trivially and nothing is being
  // tested.  A template that stopped being installed (or a branch that
  // stopped firing) has to fail loudly, not silently pass.
  check(claimed_on >= 1,
        "the zero-link delivery path fired and claimed a row (got " +
          std::to_string(claimed_on) + ")");

  // THE DELIVERY CONTRACT.  Claimed rows must be real rows.
  check(rows_on == rows_off + claimed_on,
        "claimed rows are really in the solved model: rows " +
          std::to_string(rows_on) + " == " + std::to_string(rows_off) + " + " +
          std::to_string(claimed_on));

  // ... and the delivered row must not have changed the answer: a row landed
  // on the wrong columns is a valid-looking row with a wrong meaning, which
  // the count check above cannot see.
  double obj_off = 0.0, obj_on = 0.0;
  check(parse_primal_bound(out_off, obj_off) && near(obj_off, reference),
        "optimum with the append suppressed == " + std::to_string(reference));
  check(parse_primal_bound(out_on, obj_on) && near(obj_on, reference),
        "optimum with the append enabled == " + std::to_string(reference));

  if (failures)
    {
      std::fprintf(stderr, "\n%d check(s) failed\n", failures);
      // Dump the enabled-append run: the row count and the append claim are
      // both in it, which is everything needed to read the failure.
      std::fprintf(stderr, "---- solver output (append enabled) ----\n%s\n",
                   out_on.c_str());
    }
  return failures ? 1 : 0;
}
