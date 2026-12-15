// -----------------------------------------------------------------------------
/// @file
/// @brief  The gated network structure detector (gated_network::detect) on
///         small hand-built bilevel models.
///
///         Each model is written as an MPS file and an aux file, loaded by
///         InstanceLoader and turned into the HPR by ModelBuilder::hpr, the
///         path every caller of the detector takes.  The accepted cases
///         check the detected structure field by field; each refused case
///         is the base model with one change that violates exactly the
///         condition the case is named after.
///
///         Base model (follower objective in MAX convention):
///           leader    y1 in [0, 1]
///           follower  a1 in [0, 1] weight 1, a2 in [0, 1] weight 2,
///                     g in [0, 1] weight 0
///           cap       a1 + y1 <= 1
///           edge      a2 - a1 - g <= 0
///           budget    g <= 1
///
///         Three refusals of the detector have no case of their own.  A
///         model without follower rows has no edge row either, and the
///         edge-row condition refuses it the same way.  Two cannot be
///         reached from a loaded instance: a column that is both a node and
///         a gate (a node carries a positive follower weight, a gate none),
///         and an edge row whose head and tail are one column (the loader
///         keeps one entry per row and column).
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

#include <beers/core/gated_network_structure.h>
#include <beers/data/instance_data.h>
#include <beers/data/instance_loader.h>
#include <beers/data/model_builder.h>
#include <beers/data/model_ops.h>

#include "Highs.h"
#include "catch.hpp"

namespace {

using Consensus = beers::core::gated_network::Consensus;
constexpr double kInf = std::numeric_limits<double>::infinity();

struct Col {
  std::string name;
  bool leader;
  double lb, ub;
  double weight;  // follower objective, MAX convention (followers only)
};

struct Row {
  std::string name;
  bool leader;
  char sense;  // 'L', 'G' or 'E'
  double rhs;
  std::vector<std::pair<std::string, double>> coefs;
};

// A bilevel model.  A follower row's local index is its position among the
// follower rows of `rows`.
struct Model {
  std::vector<Col> cols;
  std::vector<Row> rows;

  Model& leader(const std::string& n, double lb = 0.0, double ub = 1.0) {
    cols.push_back({n, true, lb, ub, 0.0});
    return *this;
  }
  Model& follower(const std::string& n, double weight, double lb = 0.0,
                  double ub = 1.0) {
    cols.push_back({n, false, lb, ub, weight});
    return *this;
  }
  Model& row(const std::string& n, char sense, double rhs,
             std::vector<std::pair<std::string, double>> coefs) {
    rows.push_back({n, false, sense, rhs, std::move(coefs)});
    return *this;
  }
  Model& leader_row(const std::string& n, char sense, double rhs,
                    std::vector<std::pair<std::string, double>> coefs) {
    rows.push_back({n, true, sense, rhs, std::move(coefs)});
    return *this;
  }
  Col& col_named(const std::string& n) {
    for (Col& c : cols)
      if (c.name == n) return c;
    FAIL("no column " << n);
    return cols.front();
  }
  Row& row_named(const std::string& n) {
    for (Row& r : rows)
      if (r.name == n) return r;
    FAIL("no row " << n);
    return rows.front();
  }
  Model& erase_row(const std::string& n) {
    for (auto it = rows.begin(); it != rows.end(); ++it)
      if (it->name == n) {
        rows.erase(it);
        return *this;
      }
    FAIL("no row " << n);
    return *this;
  }
  // The model index of column `n`: the loader puts the leader columns
  // first, each block in the order of `cols`.
  int col(const std::string& n) const {
    int k = 0;
    for (const bool leader_block : {true, false})
      for (const Col& c : cols) {
        if (c.leader != leader_block) continue;
        if (c.name == n) return k;
        ++k;
      }
    return -1;
  }
  int follower_row(const std::string& n) const {
    int k = 0;
    for (const Row& r : rows) {
      if (r.leader) continue;
      if (r.name == n) return k;
      ++k;
    }
    return -1;
  }
};

Model base() {
  Model m;
  m.leader("Y1")
      .follower("A1", 1.0)
      .follower("A2", 2.0)
      .follower("G", 0.0)
      .row("CAP1", 'L', 1.0, {{"A1", 1.0}, {"Y1", 1.0}})
      .row("EDGE", 'L', 0.0, {{"A2", 1.0}, {"A1", -1.0}, {"G", -1.0}})
      .row("BUD", 'L', 1.0, {{"G", 1.0}});
  return m;
}

std::string mps_text(const Model& m) {
  std::ostringstream s;
  s.precision(17);
  s << "NAME GNTEST\nROWS\n N OBJ\n";
  for (const Row& r : m.rows) s << " " << r.sense << " " << r.name << "\n";
  s << "COLUMNS\n";
  for (const Col& c : m.cols) {
    // Every column carries an objective entry, so that a column without
    // a row entry is still declared.
    s << "    " << c.name << " OBJ " << (c.leader ? 1.0 : 0.0) << "\n";
    for (const Row& r : m.rows)
      for (const auto& e : r.coefs)
        if (e.first == c.name)
          s << "    " << c.name << " " << r.name << " " << e.second << "\n";
  }
  s << "RHS\n";
  for (const Row& r : m.rows) s << "    RHS " << r.name << " " << r.rhs << "\n";
  s << "BOUNDS\n";
  for (const Col& c : m.cols) {
    if (c.lb == -kInf)
      s << " MI BND " << c.name << "\n";
    else
      s << " LO BND " << c.name << " " << c.lb << "\n";
    if (c.ub != kInf) s << " UP BND " << c.name << " " << c.ub << "\n";
  }
  s << "ENDATA\n";
  return s.str();
}

std::string aux_text(const Model& m) {
  std::ostringstream s;
  s.precision(17);
  int nf = 0, nr = 0;
  for (const Col& c : m.cols) nf += c.leader ? 0 : 1;
  for (const Row& r : m.rows) nr += r.leader ? 0 : 1;
  s << "@NUMVARS\n" << nf << "\n@NUMCONSTRS\n" << nr << "\n@MAXIMIZE\n";
  s << "@VARSBEGIN\n";
  for (const Col& c : m.cols)
    if (!c.leader) s << c.name << " " << c.weight << "\n";
  s << "@VARSEND\n@CONSTRSBEGIN\n";
  for (const Row& r : m.rows)
    if (!r.leader) s << r.name << "\n";
  s << "@CONSTRSEND\n";
  return s.str();
}

// Loads the model through InstanceLoader, builds its HPR and runs the
// detector on it.
Consensus detect(const Model& m) {
  namespace fs = std::filesystem;
  static int counter = 0;
  const fs::path dir =
      fs::temp_directory_path() /
      ("beers-gated-network-" + std::to_string(::getpid()) + "-" +
       std::to_string(counter++));
  fs::create_directories(dir);
  struct Cleanup {
    fs::path dir;
    ~Cleanup() {
      std::error_code ec;
      fs::remove_all(dir, ec);
    }
  } cleanup{dir};
  const std::string stem = (dir / "model").string();
  std::ofstream(stem + ".mps") << mps_text(m);
  std::ofstream(stem + ".aux") << aux_text(m);

  beers::util::InstanceLoader loader(stem + ".mps", stem + ".aux");
  const beers::util::InstanceData data = loader.get_instance_data();
  int num_follower_rows = 0;
  for (const Row& r : m.rows) num_follower_rows += r.leader ? 0 : 1;
  REQUIRE(data.ll_num_primal_constraints == num_follower_rows);
  REQUIRE(data.num_primal_vars == int(m.cols.size()));
  Highs hpr;
  beers::util::hgs_init(hpr);
  beers::util::hgs_param(hpr, beers::util::SolverIntParam::OUTPUT_FLAG, 0,
                         false);
  beers::util::ModelBuilder::hpr(hpr, data);
  return beers::core::gated_network::detect(hpr, data);
}

// The node id of model column `name` in S, -1 if it is no node.
int node(const Consensus& S, const Model& m, const std::string& name) {
  const int c = m.col(name);
  for (int v = 0; v < int(S.node_col.size()); ++v)
    if (S.node_col[v] == c) return v;
  return -1;
}

// The edge between the nodes of columns `a` and `b`, nullptr if none.
const Consensus::Edge* edge(const Consensus& S, const Model& m,
                            const std::string& a, const std::string& b) {
  const int u = node(S, m, a), v = node(S, m, b);
  for (const Consensus::Edge& e : S.edges)
    if ((e.u == u && e.v == v) || (e.u == v && e.v == u)) return &e;
  return nullptr;
}

// Is there an edge row with head column `head` and tail column `tail`?
bool arc(const Consensus& S, const Model& m, const std::string& tail,
         const std::string& head) {
  const Consensus::Edge* e = edge(S, m, tail, head);
  if (!e) return false;
  return e->u == node(S, m, head) ? e->into_u : e->into_v;
}

}  // namespace

// ---------------------------------------------------------------------------
// Accepted structures.
// ---------------------------------------------------------------------------

TEST_CASE("accepts-the-base-model", "[gated_network]") {
  const Model m = base();
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  REQUIRE(S.node_col.size() == 2);
  const int a1 = node(S, m, "A1"), a2 = node(S, m, "A2");
  REQUIRE(a1 >= 0);
  REQUIRE(a2 >= 0);
  CHECK(node(S, m, "G") == -1);
  CHECK(S.node_w[a1] == 1.0);
  CHECK(S.node_w[a2] == 2.0);
  CHECK(S.node_y[a1] == m.col("Y1"));
  CHECK(S.node_cap_row[a1] == m.follower_row("CAP1"));
  CHECK(S.node_y[a2] == -1);
  CHECK(S.node_cap_row[a2] == -1);
  REQUIRE(S.edges.size() == 1);
  CHECK(arc(S, m, "A1", "A2"));
  CHECK_FALSE(arc(S, m, "A2", "A1"));
  CHECK(S.budget == 1);
  CHECK(S.budget_row == m.follower_row("BUD"));
  CHECK(S.num_comps == 1);
  CHECK(S.comp[a1] == S.comp[a2]);
  REQUIRE(S.comp_is_tree.size() == 1);
  CHECK(S.comp_is_tree[0]);
  REQUIRE(S.adj.size() == 2);
  CHECK(S.adj[a1].size() == 1);
  CHECK(S.adj[a2].size() == 1);
}

TEST_CASE("accepts-a-gated-path-with-caps-on-every-node", "[gated_network]") {
  Model m = base();
  m.leader("Y2").leader("Y3").follower("A3", 3.5).follower("G2", 0.0);
  m.row("CAP2", 'L', 1.0, {{"A2", 1.0}, {"Y2", 1.0}})
      .row("CAP3", 'L', 1.0, {{"A3", 1.0}, {"Y3", 1.0}})
      .row("EDGE2", 'L', 0.0, {{"A3", 1.0}, {"A2", -1.0}, {"G2", -1.0}});
  m.row_named("BUD").coefs.push_back({"G2", 1.0});
  m.row_named("BUD").rhs = 2.0;
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  REQUIRE(S.node_col.size() == 3);
  for (const char* n : {"A1", "A2", "A3"}) {
    const int v = node(S, m, n);
    REQUIRE(v >= 0);
    CHECK(S.node_y[v] == m.col(std::string("Y") + (n + 1)));
    CHECK(S.node_cap_row[v] == m.follower_row(std::string("CAP") + (n + 1)));
  }
  CHECK(S.node_w[node(S, m, "A3")] == 3.5);
  REQUIRE(S.edges.size() == 2);
  CHECK(arc(S, m, "A1", "A2"));
  CHECK(arc(S, m, "A2", "A3"));
  CHECK(S.budget == 2);
  CHECK(S.num_comps == 1);
  CHECK(S.comp_is_tree[0]);
}

TEST_CASE("accepts-a-cycle-as-a-component-that-is-no-tree",
          "[gated_network]") {
  Model m;
  m.leader("Y1")
      .follower("A1", 1.0)
      .follower("A2", 1.0)
      .follower("A3", 1.0)
      .follower("G1", 0.0)
      .follower("G2", 0.0)
      .follower("G3", 0.0)
      .row("CAP1", 'L', 1.0, {{"A1", 1.0}, {"Y1", 1.0}})
      .row("E12", 'L', 0.0, {{"A2", 1.0}, {"A1", -1.0}, {"G1", -1.0}})
      .row("E23", 'L', 0.0, {{"A3", 1.0}, {"A2", -1.0}, {"G2", -1.0}})
      .row("E31", 'L', 0.0, {{"A1", 1.0}, {"A3", -1.0}, {"G3", -1.0}})
      .row("BUD", 'L', 2.0, {{"G1", 1.0}, {"G2", 1.0}, {"G3", 1.0}});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.node_col.size() == 3);
  CHECK(S.edges.size() == 3);
  CHECK(S.num_comps == 1);
  REQUIRE(S.comp_is_tree.size() == 1);
  CHECK_FALSE(S.comp_is_tree[0]);
  CHECK(S.budget == 2);
}

TEST_CASE("accepts-an-edge-with-a-row-in-each-direction", "[gated_network]") {
  Model m = base();
  m.follower("G2", 0.0);
  m.row("BACK", 'L', 0.0, {{"A1", 1.0}, {"A2", -1.0}, {"G2", -1.0}});
  m.row_named("BUD").coefs.push_back({"G2", 1.0});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  REQUIRE(S.edges.size() == 1);
  CHECK(S.edges[0].into_u);
  CHECK(S.edges[0].into_v);
  CHECK(S.num_comps == 1);
  CHECK(S.comp_is_tree[0]);
}

TEST_CASE("adopts-an-isolated-capped-influence-column", "[gated_network]") {
  Model m = base();
  m.leader("Y9").follower("A9", 4.0);
  m.row("CAP9", 'L', 1.0, {{"A9", 1.0}, {"Y9", 1.0}});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  REQUIRE(S.node_col.size() == 3);
  const int a9 = node(S, m, "A9");
  REQUIRE(a9 >= 0);
  CHECK(S.node_w[a9] == 4.0);
  CHECK(S.node_y[a9] == m.col("Y9"));
  CHECK(S.node_cap_row[a9] == m.follower_row("CAP9"));
  CHECK(S.adj[a9].empty());
  CHECK(S.num_comps == 2);
  CHECK(S.comp[a9] != S.comp[node(S, m, "A1")]);
  CHECK(S.comp_is_tree[S.comp[a9]]);
}

TEST_CASE("does-not-adopt-an-isolated-column-outside-the-unit-box",
          "[gated_network]") {
  Model m = base();
  m.leader("Y9").follower("A9", 4.0, 0.0, 2.0);
  m.row("CAP9", 'L', 1.0, {{"A9", 1.0}, {"Y9", 1.0}});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.node_col.size() == 2);
  CHECK(node(S, m, "A9") == -1);
}

TEST_CASE("does-not-adopt-an-isolated-column-in-a-row-other-than-a-cap",
          "[gated_network]") {
  Model m = base();
  m.follower("A9", 4.0);
  m.row("OWN", 'L', 1.0, {{"A9", 2.0}});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.node_col.size() == 2);
  CHECK(node(S, m, "A9") == -1);
}

TEST_CASE("accepts-an-idle-column-in-the-budget-row", "[gated_network]") {
  Model m = base();
  m.follower("I", -1.0, 0.0, 5.0);
  m.row_named("BUD").coefs.push_back({"I", 1.0});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.budget_row == m.follower_row("BUD"));
  CHECK(node(S, m, "I") == -1);
}

TEST_CASE("ignores-a-follower-row-that-touches-no-node-or-gate",
          "[gated_network]") {
  Model m = base();
  m.follower("Z", 1.0, 0.0, kInf);
  m.row("OTHER", 'E', 3.0, {{"Z", 2.0}, {"Y1", 1.0}});
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.node_col.size() == 2);
}

TEST_CASE("budget-is-the-floor-of-the-budget-rhs", "[gated_network]") {
  Model m = base();
  m.row_named("BUD").rhs = 2.5;
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.budget == 2);
}

TEST_CASE("budget-is-capped-at-64", "[gated_network]") {
  Model m = base();
  m.row_named("BUD").rhs = 100.0;
  const Consensus S = detect(m);
  REQUIRE(S.ok);
  CHECK(S.budget == 64);
}

// ---------------------------------------------------------------------------
// Refusals: the base model with exactly one condition violated.
// ---------------------------------------------------------------------------

TEST_CASE("refuses-without-edge-row-when-edge-row-has-a-leader-entry",
          "[gated_network]") {
  Model m = base();
  m.row_named("EDGE").coefs.push_back({"Y1", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-edge-row-has-a-fourth-entry",
          "[gated_network]") {
  Model m = base();
  m.follower("A3", 1.0);
  m.row_named("EDGE").coefs.push_back({"A3", -1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-edge-row-is-an-equation",
          "[gated_network]") {
  Model m = base();
  m.row_named("EDGE").sense = 'E';
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-edge-row-has-nonzero-rhs",
          "[gated_network]") {
  Model m = base();
  m.row_named("EDGE").rhs = 0.5;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-head-coefficient-is-not-one",
          "[gated_network]") {
  Model m = base();
  m.row_named("EDGE").coefs[0].second = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-head-has-no-weight",
          "[gated_network]") {
  Model m = base();
  m.col_named("A2").weight = 0.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-tail-has-no-weight",
          "[gated_network]") {
  Model m = base();
  m.col_named("A1").weight = 0.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-edge-row-when-gate-has-a-weight",
          "[gated_network]") {
  Model m = base();
  m.col_named("G").weight = 1.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-node-with-lower-bound-above-zero", "[gated_network]") {
  Model m = base();
  m.col_named("A2").lb = 0.5;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-node-with-lower-bound-below-zero", "[gated_network]") {
  Model m = base();
  m.col_named("A2").lb = -1.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-node-with-upper-bound-other-than-one",
          "[gated_network]") {
  Model m = base();
  m.col_named("A2").ub = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-gate-with-lower-bound-above-zero", "[gated_network]") {
  Model m = base();
  m.col_named("G").lb = 0.5;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-gate-with-lower-bound-below-zero", "[gated_network]") {
  Model m = base();
  m.col_named("G").lb = -1.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-gate-with-upper-bound-below-one", "[gated_network]") {
  Model m = base();
  m.col_named("G").ub = 0.5;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("accepts-a-gate-with-upper-bound-above-one", "[gated_network]") {
  Model m = base();
  m.col_named("G").ub = 3.0;
  CHECK(detect(m).ok);
}

TEST_CASE("refuses-an-equation-touching-a-node", "[gated_network]") {
  Model m = base();
  m.row_named("CAP1").sense = 'E';
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-partner-with-upper-bound-above-one",
          "[gated_network]") {
  Model m = base();
  m.col_named("Y1").ub = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-partner-with-lower-bound-below-zero",
          "[gated_network]") {
  Model m = base();
  m.col_named("Y1").lb = -1.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-node-with-two-cap-rows", "[gated_network]") {
  Model m = base();
  m.leader("Y2");
  m.row("CAP1B", 'L', 1.0, {{"A1", 1.0}, {"Y2", 1.0}});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-row-with-rhs-other-than-one", "[gated_network]") {
  Model m = base();
  m.row_named("CAP1").rhs = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-row-with-node-coefficient-other-than-one",
          "[gated_network]") {
  Model m = base();
  m.row_named("CAP1").coefs[0].second = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-row-with-leader-coefficient-other-than-one",
          "[gated_network]") {
  Model m = base();
  m.row_named("CAP1").coefs[1].second = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-row-with-two-leader-columns", "[gated_network]") {
  Model m = base();
  m.leader("Y2");
  m.row_named("CAP1").coefs.push_back({"Y2", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-row-with-two-follower-columns", "[gated_network]") {
  Model m = base();
  m.row_named("CAP1").coefs.push_back({"A2", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-cap-shaped-row-on-a-gate", "[gated_network]") {
  Model m = base();
  m.row("GCAP", 'L', 1.0, {{"G", 1.0}, {"Y1", 1.0}});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-without-budget-row", "[gated_network]") {
  Model m = base();
  m.erase_row("BUD");
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-budget-row-with-rhs-below-one", "[gated_network]") {
  Model m = base();
  m.row_named("BUD").rhs = 0.5;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-budget-row-with-a-leader-entry", "[gated_network]") {
  Model m = base();
  m.row_named("BUD").coefs.push_back({"Y1", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-budget-row-with-coefficient-other-than-one",
          "[gated_network]") {
  Model m = base();
  m.row_named("BUD").coefs[0].second = 2.0;
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-budget-row-containing-a-node", "[gated_network]") {
  Model m = base();
  m.row_named("BUD").coefs.push_back({"A2", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-second-budget-row", "[gated_network]") {
  Model m = base();
  m.row("BUD2", 'L', 2.0, {{"G", 1.0}});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-an-idle-budget-column-with-lower-bound-above-zero",
          "[gated_network]") {
  Model m = base();
  m.follower("I", -1.0, 1.0, 5.0);
  m.row_named("BUD").coefs.push_back({"I", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-an-idle-budget-column-with-positive-weight",
          "[gated_network]") {
  Model m = base();
  m.follower("I", 1.0, 0.0, 5.0);
  m.row_named("BUD").coefs.push_back({"I", 1.0});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-an-idle-budget-column-in-a-second-follower-row",
          "[gated_network]") {
  Model m = base();
  m.follower("I", -1.0, 0.0, 5.0);
  m.row_named("BUD").coefs.push_back({"I", 1.0});
  m.row("IROW", 'L', 3.0, {{"I", 1.0}});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-a-gate-outside-the-budget-row", "[gated_network]") {
  Model m = base();
  m.follower("A3", 1.0).follower("G2", 0.0);
  m.row("EDGE2", 'L', 0.0, {{"A3", 1.0}, {"A2", -1.0}, {"G2", -1.0}});
  CHECK_FALSE(detect(m).ok);
}

TEST_CASE("refuses-two-edge-rows-in-the-same-direction", "[gated_network]") {
  Model m = base();
  m.follower("G2", 0.0);
  m.row("EDGE2", 'L', 0.0, {{"A2", 1.0}, {"A1", -1.0}, {"G2", -1.0}});
  m.row_named("BUD").coefs.push_back({"G2", 1.0});
  CHECK_FALSE(detect(m).ok);
}
