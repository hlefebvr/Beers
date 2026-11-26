/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpRequestDump.cpp
 * @brief The BEERS_LP_DUMP hook and the dump file format (LpRequestDump.h).
 *
 * The hook reads two backend-specific facts through the concrete classes
 * (the backend's option deviations and solve entry, the engine routes'
 * counters), both through side-effect-free const
 * accessors; everything else goes through the neutral interface.
 */
#include "beers/lp_iface/LpRequestDump.h"

#include <sys/stat.h>

#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#if defined(__GLIBC__) || defined(__APPLE__)
#include <execinfo.h>
#define BEERS_HAVE_BACKTRACE 1
#endif

#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpSolverInterface.h"

static_assert(sizeof(double) == 8, "IEEE double required");

// Named, not anonymous: the library is built as a unity build.
namespace lp_iface_request_dump {

// ---- Selection -----------------------------------------------------------------

// One selection item: occurrences [first, last] of a class, or every
// `every`-th one (every > 0), or all (last < 0, every == 0).
struct Selection {
  int cls = 0;  // LpRequestClass, or kAny
  int64_t first = 1, last = -1, every = 0;
  bool finite() const { return every == 0 && last >= 0; }
  bool matches(int64_t occurrence) const {
    if (every > 0) return occurrence % every == 0;
    if (last < 0) return true;
    return occurrence >= first && occurrence <= last;
  }
};
constexpr int kAny = kLpRequestClassCount;  // the class-less counter

struct Config {
  bool set = false;
  bool valid = false;
  std::string value, error, dir;
  std::vector<Selection> selections;
  int stop = 0;  // 0 none, 1 before the last selected solve, 2 after it
};

static bool parseCount(const std::string& s, int64_t& out) {
  if (s.empty() || s.size() > 18) return false;
  int64_t v = 0;
  for (char c : s) {
    if (c < '0' || c > '9') return false;
    v = v * 10 + (c - '0');
  }
  if (v < 1) return false;
  out = v;
  return true;
}

static int classFromName(const std::string& name) {
  for (int c = 1; c < kLpRequestClassCount; ++c)
    if (name == lpRequestClassName(LpRequestClass(c))) return c;
  if (name == "any") return kAny;
  return -1;
}

static bool isDirectory(const std::string& path) {
  struct stat st;
  return stat(path.c_str(), &st) == 0 && (st.st_mode & S_IFMT) == S_IFDIR;
}

static Config parse(const char* raw) {
  Config c;
  if (raw == nullptr) return c;
  c.set = true;
  c.value = raw;
  const std::string where = "BEERS_LP_DUMP='" + c.value + "': ";
  std::vector<std::string> items;
  size_t start = 0;
  for (;;) {
    const size_t comma = c.value.find(',', start);
    items.push_back(c.value.substr(start, comma - start));
    if (comma == std::string::npos) break;
    start = comma + 1;
  }
  if (items.size() < 2 || items[0].empty()) {
    c.error = where +
              "expected <directory>,<class>:<occurrences>[,...] "
              "(beers/docs/lp_request_dump.md)";
    return c;
  }
  c.dir = items[0];
  if (!isDirectory(c.dir)) {
    c.error = where + "'" + c.dir + "' is not an existing directory";
    return c;
  }
  for (size_t k = 1; k < items.size(); ++k) {
    const std::string& item = items[k];
    const size_t colon = item.find(':');
    if (colon == std::string::npos) {
      c.error = where + "item '" + item + "' is not <class>:<occurrences>";
      return c;
    }
    const std::string name = item.substr(0, colon);
    const std::string sel = item.substr(colon + 1);
    if (name == "stop") {
      if (sel != "before" && sel != "after") {
        c.error = where + "stop takes 'before' or 'after', not '" + sel + "'";
        return c;
      }
      if (c.stop != 0) {
        c.error = where + "stop is given twice";
        return c;
      }
      c.stop = sel == "before" ? 1 : 2;
      continue;
    }
    Selection s;
    s.cls = classFromName(name);
    if (s.cls < 0) {
      c.error = where + "unknown class '" + name +
                "' (root, tree, probe, cleanup, face, other, any)";
      return c;
    }
    bool ok = true;
    if (sel == "all") {
      s.last = -1;
    } else if (!sel.empty() && sel[0] == '%') {
      ok = parseCount(sel.substr(1), s.every);
    } else {
      const size_t dash = sel.find('-');
      if (dash == std::string::npos) {
        ok = parseCount(sel, s.first);
        s.last = s.first;
      } else {
        ok = parseCount(sel.substr(0, dash), s.first) &&
             parseCount(sel.substr(dash + 1), s.last) && s.last >= s.first;
      }
    }
    if (!ok) {
      c.error = where + "bad occurrences '" + sel +
                "' in '" + item + "' (N, N-M with N <= M, %K, all; counts from 1)";
      return c;
    }
    c.selections.push_back(s);
  }
  if (c.selections.empty()) {
    c.error = where + "no class selected";
    return c;
  }
  if (c.stop != 0)
    for (const Selection& s : c.selections)
      if (!s.finite()) {
        c.error = where + "stop needs finite selections (N or N-M only)";
        return c;
      }
  c.valid = true;
  return c;
}

static const Config& config() {
  static const Config c = parse(std::getenv("BEERS_LP_DUMP"));
  return c;
}

// Process-wide counters: per class, the class-less one, the request serial.
std::atomic<int64_t> g_count[kLpRequestClassCount + 1];
std::atomic<int64_t> g_serial{0};
std::mutex g_stop_mutex;

thread_local LpRequestClass t_scope = LpRequestClass::kNone;

static bool activeNow() {
  const Config& c = config();
  if (c.set && !c.valid) {
    std::fprintf(stderr, "Error: %s\n", c.error.c_str());
    std::fflush(nullptr);
    std::_Exit(1);
  }
  return c.valid;
}

static LpRequestClass classOf(const LpSolveRequest& request) {
  if (t_scope != LpRequestClass::kNone) return t_scope;
  if (request.hints & kLpHintFaceLp) return LpRequestClass::kFace;
  if (request.hints & kLpHintBilevelCleanup) return LpRequestClass::kCleanup;
  if (request.hints & kLpHintComplProbe) return LpRequestClass::kProbe;
  if (request.hints & kLpHintBilevelPairTree) return LpRequestClass::kTree;
  return LpRequestClass::kOther;
}

static std::string pathFor(const LpRequestDumpTicket& t) {
  const char* name =
      t.by_any ? "any" : lpRequestClassName(t.cls);
  return config().dir + "/" + name + "-" +
         std::to_string(t.by_any ? t.serial : t.occurrence) + ".blpd";
}

// ---- Byte streams --------------------------------------------------------------

struct Out {
  std::string b;
  void raw(const void* p, size_t n) { b.append(static_cast<const char*>(p), n); }
  void u8(uint8_t v) { raw(&v, 1); }
  void u32(uint32_t v) { raw(&v, 4); }
  void i32(int32_t v) { raw(&v, 4); }
  void i64(int64_t v) { raw(&v, 8); }
  void f64(double v) { raw(&v, 8); }
  void str(const std::string& s) {
    u32(uint32_t(s.size()));
    raw(s.data(), s.size());
  }
};

struct In {
  In(const char* begin, const char* stop) : p(begin), end(stop) {}
  const char* p;
  const char* end;
  bool ok = true;
  void raw(void* q, size_t n) {
    if (!ok || size_t(end - p) < n) {
      ok = false;
      if (n) std::memset(q, 0, n);
      return;
    }
    if (n) std::memcpy(q, p, n);
    p += n;
  }
  uint8_t u8() { uint8_t v; raw(&v, 1); return v; }
  uint32_t u32() { uint32_t v; raw(&v, 4); return v; }
  int32_t i32() { int32_t v; raw(&v, 4); return v; }
  int64_t i64() { int64_t v; raw(&v, 8); return v; }
  double f64() { double v; raw(&v, 8); return v; }
  std::string str() {
    const uint32_t n = u32();
    if (!ok || size_t(end - p) < n) {
      ok = false;
      return std::string();
    }
    std::string s(p, n);
    p += n;
    return s;
  }
};

constexpr char kMagic[8] = {'B', 'E', 'E', 'R', 'S', 'L', 'P', 'D'};
enum Tag : uint8_t {
  kTagRequest = 1,
  kTagModel = 2,
  kTagBasis = 3,
  kTagNativeOptions = 4,
  kTagOutcome = 5,
  kTagEnd = 255
};

static bool writeAll(std::FILE* f, const void* p, size_t n) {
  return n == 0 || std::fwrite(p, 1, n, f) == n;
}

static bool writeBlock(std::FILE* f, uint8_t tag, const std::string& payload) {
  const uint64_t len = payload.size();
  return writeAll(f, &tag, 1) && writeAll(f, &len, 8) &&
         writeAll(f, payload.data(), payload.size());
}

static void encodeRequest(const LpRequestDumpFile& d, Out& o) {
  const LpSolveRequest& q = d.request;
  o.str(d.class_name);
  o.i64(d.occurrence);
  o.i64(d.serial);
  o.u8(uint8_t(d.backend));
  o.u8(uint8_t(q.start));
  o.u8(uint8_t(q.method));
  o.u8(uint8_t(d.resolved_method));
  o.u8(uint8_t(q.presolve));
  o.u8(uint8_t(q.crossover));
  o.f64(q.time_limit);
  o.f64(q.work_limit);
  o.f64(q.work_deadline);
  o.i64(q.iteration_limit);
  o.i64(q.ipm_iteration_limit);
  o.f64(q.objective_cutoff);
  o.u8(d.interrupt_set ? 1 : 0);
  o.u32(q.hints);
  o.f64(d.effort_at_start);
  o.f64(d.defaults.primal_feasibility_tolerance);
  o.f64(d.defaults.dual_feasibility_tolerance);
  o.i64(d.defaults.iteration_limit);
  o.f64(d.defaults.time_limit);
  o.f64(d.defaults.small_matrix_value);
  o.u32(d.capabilities);
  o.str(d.provenance);
}

static void decodeRequest(In& in, LpRequestDumpFile& d) {
  LpSolveRequest& q = d.request;
  d.class_name = in.str();
  d.occurrence = in.i64();
  d.serial = in.i64();
  d.backend = LpBackendKind(in.u8());
  q.start = LpStart(in.u8());
  q.method = LpMethod(in.u8());
  d.resolved_method = LpMethod(in.u8());
  q.presolve = LpToggle(in.u8());
  q.crossover = LpToggle(in.u8());
  q.time_limit = in.f64();
  q.work_limit = in.f64();
  q.work_deadline = in.f64();
  q.iteration_limit = in.i64();
  q.ipm_iteration_limit = in.i64();
  q.objective_cutoff = in.f64();
  d.interrupt_set = in.u8() != 0;
  q.interrupt = nullptr;
  q.hints = in.u32();
  d.effort_at_start = in.f64();
  d.defaults.primal_feasibility_tolerance = in.f64();
  d.defaults.dual_feasibility_tolerance = in.f64();
  d.defaults.iteration_limit = in.i64();
  d.defaults.time_limit = in.f64();
  d.defaults.small_matrix_value = in.f64();
  d.capabilities = in.u32();
  d.provenance = in.str();
}

static void encodeModel(const LpModel& m, Out& o) {
  const size_t n = size_t(m.num_col), r = size_t(m.num_row);
  const size_t nnz = m.a_index.size();
  o.b.reserve(o.b.size() + 8 * (5 * n + 2 * r) + 12 * nnz + 4 * (n + 1) + 64);
  o.i64(m.num_col);
  o.i64(m.num_row);
  o.u8(m.sense == LpSense::kMaximize ? 1 : 0);
  o.f64(m.offset);
  o.raw(m.col_cost.data(), 8 * n);
  o.raw(m.col_lower.data(), 8 * n);
  o.raw(m.col_upper.data(), 8 * n);
  o.raw(m.row_lower.data(), 8 * r);
  o.raw(m.row_upper.data(), 8 * r);
  o.i64(int64_t(nnz));
  o.raw(m.a_start.data(), 4 * (n + 1));
  o.raw(m.a_index.data(), 4 * nnz);
  o.raw(m.a_value.data(), 8 * nnz);
}

static bool decodeModel(In& in, LpModel& m) {
  const int64_t n = in.i64(), r = in.i64();
  if (!in.ok || n < 0 || r < 0 || n >= (int64_t(1) << 31) ||
      r >= (int64_t(1) << 31))
    return false;
  m.clear();
  m.num_col = LpIndex(n);
  m.num_row = LpIndex(r);
  m.sense = in.u8() ? LpSense::kMaximize : LpSense::kMinimize;
  m.offset = in.f64();
  auto dv = [&](std::vector<double>& v, int64_t k) {
    if (!in.ok || k < 0 || size_t(in.end - in.p) / 8 < size_t(k)) {
      in.ok = false;
      return;
    }
    v.resize(size_t(k));
    in.raw(v.data(), 8 * size_t(k));
  };
  dv(m.col_cost, n);
  dv(m.col_lower, n);
  dv(m.col_upper, n);
  dv(m.row_lower, r);
  dv(m.row_upper, r);
  const int64_t nnz = in.i64();
  if (!in.ok || nnz < 0 || size_t(in.end - in.p) / 12 < size_t(nnz)) return false;
  m.a_start.resize(size_t(n) + 1);
  in.raw(m.a_start.data(), 4 * (size_t(n) + 1));
  m.a_index.resize(size_t(nnz));
  in.raw(m.a_index.data(), 4 * size_t(nnz));
  m.a_value.resize(size_t(nnz));
  in.raw(m.a_value.data(), 8 * size_t(nnz));
  return in.ok && m.consistent();
}

static void encodeBasis(const LpBasis& b, Out& o) {
  o.u8(b.valid ? 1 : 0);
  o.u8(b.exact ? 1 : 0);
  o.i64(int64_t(b.col_status.size()));
  o.i64(int64_t(b.row_status.size()));
  o.raw(b.col_status.data(), b.col_status.size());
  o.raw(b.row_status.data(), b.row_status.size());
}

static bool decodeBasis(In& in, LpBasis& b) {
  b.clear();
  b.valid = in.u8() != 0;
  b.exact = in.u8() != 0;
  const int64_t nc = in.i64(), nr = in.i64();
  if (!in.ok || nc < 0 || nr < 0 || size_t(in.end - in.p) < size_t(nc + nr))
    return false;
  b.col_status.resize(size_t(nc));
  b.row_status.resize(size_t(nr));
  in.raw(b.col_status.data(), size_t(nc));
  in.raw(b.row_status.data(), size_t(nr));
  return in.ok;
}

static void encodeOptions(const LpRequestDumpFile& d, Out& o) {
  o.u8(d.native_entry);
  o.u32(uint32_t(d.native_options.size()));
  for (const LpRequestDumpOption& x : d.native_options) {
    o.str(x.name);
    o.u8(x.type);
    if (x.type == 2)
      o.f64(x.d);
    else if (x.type == 3)
      o.str(x.s);
    else
      o.i64(x.i);
  }
}

static void decodeOptions(In& in, LpRequestDumpFile& d) {
  d.has_native_options = true;
  d.native_entry = in.u8();
  const uint32_t k = in.u32();
  d.native_options.clear();
  for (uint32_t t = 0; t < k && in.ok; ++t) {
    LpRequestDumpOption x;
    x.name = in.str();
    x.type = in.u8();
    if (x.type == 2)
      x.d = in.f64();
    else if (x.type == 3)
      x.s = in.str();
    else
      x.i = in.i64();
    d.native_options.push_back(x);
  }
}

static void encodeOutcome(const LpRequestDumpOutcome& r, Out& o) {
  o.u8(uint8_t(r.status));
  o.u8(uint8_t(r.call_status));
  o.i32(r.native_status);
  o.f64(r.objective);
  o.u8(uint8_t(r.primal_status));
  o.u8(uint8_t(r.dual_status));
  o.u8(r.basis_valid ? 1 : 0);
  o.f64(r.max_primal_infeasibility);
  o.f64(r.max_dual_infeasibility);
  o.i64(r.simplex_iterations);
  o.i64(r.ipm_iterations);
  o.i64(r.crossover_iterations);
  o.f64(r.work);
  o.f64(r.seconds);
  o.u8(uint8_t(r.route));
  o.u32(r.engine_flags);
}

static void decodeOutcome(In& in, LpRequestDumpOutcome& r) {
  r.status = LpStatus(in.u8());
  r.call_status = LpReturn(in.u8());
  r.native_status = in.i32();
  r.objective = in.f64();
  r.primal_status = LpSolutionStatus(in.u8());
  r.dual_status = LpSolutionStatus(in.u8());
  r.basis_valid = in.u8() != 0;
  r.max_primal_infeasibility = in.f64();
  r.max_dual_infeasibility = in.f64();
  r.simplex_iterations = in.i64();
  r.ipm_iterations = in.i64();
  r.crossover_iterations = in.i64();
  r.work = in.f64();
  r.seconds = in.f64();
  r.route = LpSolveRoute(in.u8());
  r.engine_flags = in.u32();
}

// The model as `lp` holds it: its data views when it has them, else the
// per-column queries.
static void captureModel(const LpSolverInterface& lp, LpModel& m) {
  const LpIndex* start = nullptr;
  const LpIndex* index = nullptr;
  const double* value = nullptr;
  const double* cost = lp.colCostData();
  const double* cl = lp.colLowerData();
  const double* cu = lp.colUpperData();
  const double* rl = lp.rowLowerData();
  const double* ru = lp.rowUpperData();
  const LpIndex n = lp.numCols(), r = lp.numRows();
  if ((n > 0 && (!cost || !cl || !cu)) || (r > 0 && (!rl || !ru)) ||
      !lp.colwiseMatrixData(start, index, value) || !start) {
    lp.getModel(m);
    return;
  }
  m.clear();
  m.num_col = n;
  m.num_row = r;
  m.sense = lp.objectiveSense();
  m.offset = lp.objectiveOffset();
  m.col_cost.assign(cost, cost + n);
  m.col_lower.assign(cl, cl + n);
  m.col_upper.assign(cu, cu + n);
  m.row_lower.assign(rl, rl + r);
  m.row_upper.assign(ru, ru + r);
  m.a_start.assign(start, start + n + 1);
  const LpIndex nnz = start[n] - start[0];
  if (start[0] != 0) {
    for (LpIndex& s : m.a_start) s -= start[0];
  }
  m.a_index.assign(index + start[0], index + start[0] + nnz);
  m.a_value.assign(value + start[0], value + start[0] + nnz);
}

static void captureOptions(const HighsOptions& options, const bool optimize_lp,
                           LpRequestDumpFile& d) {
  d.has_native_options = true;
  d.native_entry = optimize_lp ? 1 : 0;
  for (const OptionRecord* rec : options.records) {
    LpRequestDumpOption x;
    x.name = rec->name;
    switch (rec->type) {
      case HighsOptionType::kBool: {
        const auto* b = static_cast<const OptionRecordBool*>(rec);
        if (*b->value == b->default_value) continue;
        x.type = 0;
        x.i = *b->value ? 1 : 0;
        break;
      }
      case HighsOptionType::kInt: {
        const auto* b = static_cast<const OptionRecordInt*>(rec);
        if (*b->value == b->default_value) continue;
        x.type = 1;
        x.i = int64_t(*b->value);
        break;
      }
      case HighsOptionType::kDouble: {
        const auto* b = static_cast<const OptionRecordDouble*>(rec);
        if (std::memcmp(b->value, &b->default_value, sizeof(double)) == 0)
          continue;
        x.type = 2;
        x.d = *b->value;
        break;
      }
      case HighsOptionType::kString: {
        const auto* b = static_cast<const OptionRecordString*>(rec);
        if (*b->value == b->default_value) continue;
        x.type = 3;
        x.s = *b->value;
        break;
      }
      default:
        continue;
    }
    d.native_options.push_back(x);
  }
}

static void stopProcess(const char* when) {
  std::fprintf(stderr,
               "BEERS_LP_DUMP: every selected request dumped; stopping the "
               "process %s the last solve\n",
               when);
  std::fflush(nullptr);
  std::_Exit(0);
}

// Every finite selection has passed its last occurrence.
static bool selectionDone() {
  for (const Selection& s : config().selections)
    if (g_count[s.cls].load(std::memory_order_relaxed) < s.last) return false;
  return true;
}

}  // namespace lp_iface_request_dump

using namespace lp_iface_request_dump;

const char* lpRequestClassName(LpRequestClass cls) {
  switch (cls) {
    case LpRequestClass::kNone: return "none";
    case LpRequestClass::kRoot: return "root";
    case LpRequestClass::kTree: return "tree";
    case LpRequestClass::kProbe: return "probe";
    case LpRequestClass::kCleanup: return "cleanup";
    case LpRequestClass::kFace: return "face";
    case LpRequestClass::kOther: return "other";
  }
  return "unknown";
}

LpRequestDumpScope::LpRequestDumpScope(LpRequestClass cls)
    : active_(lpRequestDumpActive()), saved_(LpRequestClass::kNone) {
  if (!active_) return;
  saved_ = t_scope;
  t_scope = cls;
}

LpRequestDumpScope::~LpRequestDumpScope() {
  if (active_) t_scope = saved_;
}

bool lpRequestDumpActive() {
  static const bool active = activeNow();
  return active;
}

std::string lpRequestDumpConfigError() {
  const Config& c = config();
  return c.set && !c.valid ? c.error : std::string();
}

// What the hook reads of the LP: an LP behind the interface, or a solver
// object that is the LP itself (the MIP's LP relaxation).
struct BeersDumpSource {
  const LpSolverInterface* lp = nullptr;
  const Highs* highs = nullptr;
  bool optimize_lp = false;
  const BeersLpRoutes* routes() const {
    if (highs) {
      const BeersSimplex* engine =
          dynamic_cast<const BeersSimplex*>(&highs->simplexSolver());
      return engine ? engine->routes() : nullptr;
    }
    const HighsLpBackend* backend = HighsLpBackend::from(lp);
    return backend ? backend->routes() : nullptr;
  }
};

static void dumpBefore(const BeersDumpSource& src, const LpSolveRequest& request,
                       LpRequestDumpTicket& ticket) {
  const LpRequestClass cls = classOf(request);
  const int64_t occurrence =
      g_count[int(cls)].fetch_add(1, std::memory_order_relaxed) + 1;
  const int64_t serial = g_count[kAny].fetch_add(1, std::memory_order_relaxed) + 1;
  bool by_class = false, by_any = false;
  for (const Selection& s : config().selections) {
    if (s.cls == int(cls) && s.matches(occurrence)) by_class = true;
    if (s.cls == kAny && s.matches(serial)) by_any = true;
  }
  if (!by_class && !by_any) return;
  ticket.selected = true;
  ticket.cls = cls;
  ticket.occurrence = occurrence;
  ticket.serial = serial;
  ticket.by_any = !by_class;

  LpRequestDumpFile d;
  d.version = kLpRequestDumpVersion;
  d.class_name = lpRequestClassName(cls);
  d.occurrence = occurrence;
  d.serial = serial;
  d.request = request;
  d.request.interrupt = nullptr;
  d.interrupt_set = request.interrupt != nullptr;
  if (src.highs) {
    // The solver object as the HiGHS adapter would describe it
    const Highs& h = *src.highs;
    d.backend = LpBackendKind::kDefault;
    d.resolved_method =
        HighsLpBackend::effectiveMethodOf(h.getOptions(), request.method);
    d.effort_at_start = h.cumulativeSyntheticTick();
    d.defaults = HighsLpBackend::solveDefaultsOf(h.getOptions());
    d.capabilities = HighsLpBackend::kCapabilities;
    HighsLpBackend::fromHighsLp(h.getLp(), d.model);
    // The basis as the object holds it, read without changing what the
    // object or its simplex solver keep: a basis the simplex solver holds
    // back is read in its own form (statuses and tag, nothing exported,
    // nothing remembered as handed out) or status by status; the object's
    // own basis carries no tag here (reading one may mark a retained state
    // as handed out).
    if (h.basisValid() &&
        !h.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &d.basis, false)) {
      const HighsInt num_col = h.getNumCol(), num_row = h.getNumRow();
      d.basis.clear();
      d.basis.valid = true;
      d.basis.exact = !h.basisAlien();  // a flag read, no export
      d.basis.col_status.resize(size_t(num_col));
      d.basis.row_status.resize(size_t(num_row));
      for (HighsInt j = 0; j < num_col; ++j)
        d.basis.col_status[size_t(j)] =
            static_cast<LpBasisStatus>(h.getBasisStatus(j));
      for (HighsInt i = 0; i < num_row; ++i)
        d.basis.row_status[size_t(i)] =
            static_cast<LpBasisStatus>(h.getBasisStatus(num_col + i));
    }
    captureOptions(h.getOptions(), src.optimize_lp, d);
  } else {
    const LpSolverInterface& lp = *src.lp;
    d.backend = lp.kind();
    d.resolved_method = lp.resolvedMethod(request.method);
    d.effort_at_start = lp.effort();
    d.defaults = lp.solveDefaults();
    d.capabilities = lp.capabilities();
    captureModel(lp, d.model);
    if (lp.basisValid()) lp.getBasis(d.basis);
    if (const HighsLpBackend* h = HighsLpBackend::from(&lp))
      captureOptions(h->nativeOptions(), h->entry() == HighsLpEntry::kOptimizeLp,
                     d);
  }
  d.provenance = std::string("BEERS_LP_DUMP=") + config().value +
                 " backend=" + lpBackendName(d.backend);
  const std::string path = pathFor(ticket);
  std::string error;
  if (!lpRequestDumpWrite(path, d, &error)) {
    std::fprintf(stderr, "BEERS_LP_DUMP: %s\n", error.c_str());
    ticket.selected = false;
    return;
  }
  std::fprintf(stderr,
               "BEERS_LP_DUMP: wrote %s class=%s occurrence=%lld serial=%lld "
               "cols=%d rows=%d nnz=%lld basis=%d\n",
               path.c_str(), d.class_name.c_str(), (long long)occurrence,
               (long long)serial, int(d.model.num_col), int(d.model.num_row),
               (long long)d.model.a_index.size(), d.basis.valid ? 1 : 0);
  if (const BeersLpRoutes* c = src.routes()) {
    ticket.composite = true;
    const BeersLpNodeStats& ns = c->nodeStats();
    ticket.node_accepted = ns.accepted;
    ticket.node_cold = ns.cold;
    ticket.node_loads = ns.loads;
    const BeersLpCleanupStats& cs = c->cleanupStats();
    ticket.lane_answered = cs.answered;
    ticket.lane_cold = cs.cold;
    ticket.lane_fresh = c->cleanupEngine() == nullptr ||
                        c->cleanupEngine()->counters().solves == 0;
  }
  if (config().stop == 1) {
    std::lock_guard<std::mutex> lock(g_stop_mutex);
    if (selectionDone()) stopProcess("before");
  }
}

static void dumpAfter(const BeersDumpSource& src, const LpSolveResult& result,
                      const LpRequestDumpTicket& ticket) {
  if (!ticket.selected) return;
  LpRequestDumpOutcome o;
  o.status = result.status;
  o.call_status = result.call_status;
  o.native_status = result.native_status;
  o.objective = result.objective;
  o.primal_status = result.primal_status;
  o.dual_status = result.dual_status;
  o.basis_valid = result.basis_valid;
  o.max_primal_infeasibility = result.max_primal_infeasibility;
  o.max_dual_infeasibility = result.max_dual_infeasibility;
  o.simplex_iterations = result.simplex_iterations;
  o.ipm_iterations = result.ipm_iterations;
  o.crossover_iterations = result.crossover_iterations;
  o.work = result.work;
  o.seconds = result.seconds;
  o.route = result.route;
  if (const BeersLpRoutes* c = src.routes()) {
    o.engine_flags |= kLpDumpComposite;
    const BeersLpNodeStats& ns = c->nodeStats();
    const BeersLpCleanupStats& cs = c->cleanupStats();
    if (ns.accepted > ticket.node_accepted) {
      o.engine_flags |= kLpDumpNodeAnswered;
      if (ns.cold > ticket.node_cold) o.engine_flags |= kLpDumpNodeCold;
    }
    if (ns.loads > ticket.node_loads) o.engine_flags |= kLpDumpNodeLoaded;
    if (cs.answered > ticket.lane_answered) {
      o.engine_flags |= kLpDumpLaneAnswered;
      if (cs.cold > ticket.lane_cold) o.engine_flags |= kLpDumpLaneCold;
    }
    if (ticket.lane_fresh) o.engine_flags |= kLpDumpLaneFresh;
  }
  const std::string path = pathFor(ticket);
  std::FILE* f = std::fopen(path.c_str(), "ab");
  bool ok = f != nullptr;
  if (ok) {
    Out out;
    encodeOutcome(o, out);
    ok = writeBlock(f, kTagOutcome, out.b) &&
         writeBlock(f, kTagEnd, std::string());
    ok = std::fclose(f) == 0 && ok;
  }
  if (!ok)
    std::fprintf(stderr, "BEERS_LP_DUMP: cannot append the outcome to %s\n",
                 path.c_str());
  if (config().stop == 2) {
    std::lock_guard<std::mutex> lock(g_stop_mutex);
    if (selectionDone()) stopProcess("after");
  }
}

void lpRequestDumpBefore(const LpSolverInterface& lp,
                         const LpSolveRequest& request,
                         LpRequestDumpTicket& ticket) {
  BeersDumpSource src;
  src.lp = &lp;
  dumpBefore(src, request, ticket);
}

void lpRequestDumpAfter(const LpSolverInterface& lp,
                        const LpSolveResult& result,
                        const LpRequestDumpTicket& ticket) {
  BeersDumpSource src;
  src.lp = &lp;
  dumpAfter(src, result, ticket);
}

void lpRequestDumpBefore(const Highs& lp, const LpSolveRequest& request,
                         LpRequestDumpTicket& ticket) {
  BeersDumpSource src;
  src.highs = &lp;
  src.optimize_lp = true;
  dumpBefore(src, request, ticket);
}

void lpRequestDumpAfter(const Highs& lp, const LpSolveResult& result,
                        const LpRequestDumpTicket& ticket) {
  BeersDumpSource src;
  src.highs = &lp;
  src.optimize_lp = true;
  dumpAfter(src, result, ticket);
}

// ---- BEERS_LP_SLOW_LOG ----------------------------------------------------------

namespace {
// BEERS_LP_SLOW_LOG=S[,bt]: S (-1: off), and whether ",bt" was given; parsed
// once per process.
struct SlowLogConfig {
  double seconds = -1.0;
  bool backtrace = false;
  SlowLogConfig() {
    if (const char* e = std::getenv("BEERS_LP_SLOW_LOG")) {
      seconds = std::atof(e);
      backtrace = std::strstr(e, ",bt") != nullptr;
    }
  }
};
const SlowLogConfig& slowLog() {
  static const SlowLogConfig config;
  return config;
}
}  // namespace

bool lpSlowLogActive() {
  static const bool active = slowLog().seconds >= 0;
  return active;
}

void lpSlowLogNote(const LpSolveRequest& q, const LpSolveResult& r,
                   const double seconds) {
  if (slowLog().seconds < 0 || seconds <= slowLog().seconds) return;
  std::fprintf(stderr,
               "LPSLOW s=%.3f hints=0x%x tlim=%.3f ilim=%lld status=%d it=%lld\n",
               seconds, unsigned(q.hints), q.time_limit,
               (long long)q.iteration_limit, int(r.status),
               (long long)r.simplex_iterations);
  std::fprintf(stderr, "LPSLOW+ method=%d ipm=%lld xo=%lld start=%d presolve=%d\n",
               int(q.method), (long long)r.ipm_iterations,
               (long long)r.crossover_iterations, int(q.start), int(q.presolve));
#if defined(BEERS_HAVE_BACKTRACE)
  if (slowLog().backtrace) {
    void* bt[24];
    const int nb = backtrace(bt, 24);
    backtrace_symbols_fd(bt, nb, 2);
  }
#endif
}

bool lpRequestDumpWrite(const std::string& path, const LpRequestDumpFile& d,
                        std::string* error) {
  std::FILE* f = std::fopen(path.c_str(), "wb");
  if (f == nullptr) {
    if (error) *error = "cannot open " + path + ": " + std::strerror(errno);
    return false;
  }
  bool ok = writeAll(f, kMagic, 8);
  const uint32_t version = kLpRequestDumpVersion, flags = 0;
  ok = ok && writeAll(f, &version, 4) && writeAll(f, &flags, 4);
  {
    Out o;
    encodeRequest(d, o);
    ok = ok && writeBlock(f, kTagRequest, o.b);
  }
  {
    Out o;
    encodeModel(d.model, o);
    ok = ok && writeBlock(f, kTagModel, o.b);
  }
  {
    Out o;
    encodeBasis(d.basis, o);
    ok = ok && writeBlock(f, kTagBasis, o.b);
  }
  if (d.has_native_options) {
    Out o;
    encodeOptions(d, o);
    ok = ok && writeBlock(f, kTagNativeOptions, o.b);
  }
  if (d.has_outcome) {
    Out o;
    encodeOutcome(d.outcome, o);
    ok = ok && writeBlock(f, kTagOutcome, o.b);
  }
  if (d.complete) ok = ok && writeBlock(f, kTagEnd, std::string());
  ok = std::fclose(f) == 0 && ok;
  if (!ok && error) *error = "write failed: " + path;
  return ok;
}

bool lpRequestDumpRead(const std::string& path, LpRequestDumpFile& d,
                       std::string* error) {
  d = LpRequestDumpFile();
  auto fail = [&](const std::string& m) {
    if (error) *error = path + ": " + m;
    return false;
  };
  std::FILE* f = std::fopen(path.c_str(), "rb");
  if (f == nullptr) return fail(std::string("cannot open: ") + std::strerror(errno));
  char magic[8];
  uint32_t version = 0, flags = 0;
  if (std::fread(magic, 1, 8, f) != 8 || std::memcmp(magic, kMagic, 8) != 0) {
    std::fclose(f);
    return fail("not an LP request dump (bad magic)");
  }
  if (std::fread(&version, 4, 1, f) != 1 || std::fread(&flags, 4, 1, f) != 1) {
    std::fclose(f);
    return fail("truncated header");
  }
  if (version == 0 || version > kLpRequestDumpVersion) {
    std::fclose(f);
    return fail("unsupported version " + std::to_string(version));
  }
  d.version = version;
  bool have_request = false, have_model = false;
  std::string payload;
  for (;;) {
    uint8_t tag;
    uint64_t len;
    if (std::fread(&tag, 1, 1, f) != 1) break;  // end of file
    if (std::fread(&len, 8, 1, f) != 1) {
      std::fclose(f);
      return fail("truncated block header");
    }
    if (tag == kTagEnd) {
      d.complete = true;
      break;
    }
    payload.resize(size_t(len));
    if (len && std::fread(&payload[0], 1, size_t(len), f) != size_t(len)) {
      std::fclose(f);
      return fail("truncated block " + std::to_string(int(tag)));
    }
    In in{payload.data(), payload.data() + payload.size()};
    switch (tag) {
      case kTagRequest:
        decodeRequest(in, d);
        have_request = in.ok;
        break;
      case kTagModel:
        have_model = decodeModel(in, d.model);
        if (!have_model) {
          std::fclose(f);
          return fail("bad model block");
        }
        break;
      case kTagBasis:
        if (!decodeBasis(in, d.basis)) {
          std::fclose(f);
          return fail("bad basis block");
        }
        break;
      case kTagNativeOptions:
        decodeOptions(in, d);
        break;
      case kTagOutcome:
        decodeOutcome(in, d.outcome);
        d.has_outcome = in.ok;
        break;
      default:
        break;  // a block of a later version: skipped
    }
    if (!in.ok) {
      std::fclose(f);
      return fail("bad block " + std::to_string(int(tag)));
    }
  }
  std::fclose(f);
  if (!have_request || !have_model) return fail("request or model block missing");
  if (d.basis.valid &&
      (d.basis.col_status.size() != size_t(d.model.num_col) ||
       d.basis.row_status.size() != size_t(d.model.num_row)))
    return fail("basis size does not match the model");
  return true;
}
