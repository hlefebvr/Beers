// Research-only helper: declared PRIVATE BUILD+SD profile, not facade equivalence.
// No production CMake entry, custom branching, rows, candidate submission, or
// heuristic engine. The shared native capture clones and immediately stops.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <Highs.h>
#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/core/vector_price_bound.h>
#include <bilevel/data/file_handling.hpp>
namespace hb = highs::bilevel;
namespace vp = hb::core::vector_price_bound;
namespace native = hb::core::resource_core_price_floor;
namespace {
void check(HighsStatus s,const char* site) {
  if(s==HighsStatus::kError) throw std::runtime_error(site);
}
void numbers(std::ostream& out,const std::vector<double>& values) {
  out << '[';
  for(size_t j=0;j<values.size();++j) {
    if(j) out << ',';
    if(!std::isfinite(values[j])) throw std::runtime_error("nonfinite exported point/data");
    out << values[j];
  }
  out << ']';
}
void strings(std::ostream& out,const std::vector<std::string>& values) {
  out << '['; for(size_t j=0;j<values.size();++j) { if(j) out << ','; out << std::quoted(values[j]); } out << ']';
}
void matrix(std::ostream& out,const std::vector<vp::Row>& rows,int n) {
  out << '[';
  for(size_t s=0;s<rows.size();++s) {
    if(s) out << ',';
    std::vector<double> dense(n,0.);
    for(const auto& e:rows[s]) {
      if(e.column<0 || e.column>=n || dense[e.column]!=0.) throw std::runtime_error("invalid sparse canonical item map");
      dense[e.column]=e.value;
    }
    numbers(out,dense);
  }
  out << ']';
}
}
int main(int argc,char** argv) {
  if(argc!=3) { std::cerr << "usage: capture_private_native_first INSTANCE_STEM OUTPUT.json\n"; return 2; }
  const auto start=std::chrono::steady_clock::now();
  const std::string stem=argv[1], name=stem.substr(stem.find_last_of('/')+1);
  auto seconds=[&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(); };
  std::ofstream file(argv[2]);
  if(!file) { std::cerr << "cannot open output\n"; return 2; }
  try {
    hb::core::KktReformulation problem(hb::util::FileHandling::get_mps_filename(stem),hb::util::FileHandling::get_aux_filename(stem));
    const auto raw=problem.instance_data(); // genuine original data BEFORE build/presolve
    vp::Data packing; std::string refusal;
    if(!vp::detect(raw,packing,refusal)) throw std::runtime_error("raw strict detector: "+refusal);
    const int nx=raw.ul_num_primal_vars, n=raw.ll_num_primal_vars;
    if(nx!=n || n!=packing.item_count || packing.leader_column.size()!=size_t(n)) throw std::runtime_error("raw gate dimensions");
    problem.build_model();
    problem.configure(1,false,"choose",false,0);
    const bool sd_exact=problem.sd_exact_mode();
    if(!sd_exact) { problem.prepare_sd_corners(); problem.setup_sd_aggregate_root_template(); }
    Highs target;
    check(target.passOptions(problem.kkt_model().getOptions()),"copy configured options");
    check(target.passModel(problem.kkt_model().getLp()),"copy original KKT model");
    const auto& lp=target.getLp();
    if(lp.col_names_.size()!=size_t(lp.num_col_) || lp.num_col_<nx+n) throw std::runtime_error("original KKT names unavailable");
    for(int j=0;j<nx+n;++j) if(lp.col_names_[j]!=raw.primal_vars.name(j)) throw std::runtime_error("original primal names moved");
    const int rows=target.getNumRow(), cols=target.getNumCol();
    const auto result=native::capture_native_first_lp(target,1.);
    if(target.getNumRow()!=rows || target.getNumCol()!=cols) throw std::runtime_error("capture mutated target dimensions");
    if(!result.valid || result.point.size()!=size_t(cols)) throw std::runtime_error("native first capture refused: "+result.reason+" status="+std::to_string(result.status));
    const auto& point=result.point;
    std::vector<std::string> leaders,followers,partners;
    std::vector<double> x(nx),y(n),availability(n);
    for(int j=0;j<nx;++j) { leaders.push_back(raw.primal_vars.name(j)); x[j]=point[j]; }
    double box=0.,gate=0.;
    for(int j=0;j<n;++j) {
      const int partner=packing.leader_column[j];
      if(partner<0 || partner>=nx) throw std::runtime_error("gate partner index");
      followers.push_back(raw.primal_vars.name(nx+j)); partners.push_back(raw.primal_vars.name(partner));
      availability[j]=1.-point[partner]; y[j]=point[nx+j];
      box=std::max({box,-availability[j],availability[j]-1.,-y[j],y[j]-1.});
      gate=std::max(gate,y[j]-availability[j]);
    }
    double objective=lp.offset_;
    for(int j=0;j<cols;++j) objective+=lp.col_cost_[j]*point[j];
    std::ostringstream out; out << std::setprecision(17);
    out << "{\"instance\":" << std::quoted(name)
        << ",\"stage\":\"private-native-kFirstRootLp-declared-build-SD\",\"exact_native_stage\":true"
        << ",\"profile\":\"DECLARED PRIVATE BUILD+SD PROFILE; NOT untouched facade equivalence\""
        << ",\"occurrence\":1,\"valid\":true,\"threads\":1,\"seed\":0,\"native_cap\":1"
        << ",\"sd_exact\":" << (sd_exact?"true":"false")
        << ",\"full_driver_prepare\":false,\"private_heuristics\":false"
        << ",\"native_status\":" << result.status << ",\"native_iterations\":" << result.iterations
        << ",\"native_requested_seconds\":" << result.requested_seconds << ",\"native_seconds\":" << result.seconds
        << ",\"running_seconds\":" << seconds() << ",\"captured_lp_objective\":" << objective
        << ",\"original_kkt_columns\":" << cols << ",\"original_kkt_rows\":" << rows
        << ",\"max_unit_box_violation\":" << box << ",\"max_gate_violation\":" << gate;
    out << ",\"leader_names\":"; strings(out,leaders); out << ",\"leader_point\":"; numbers(out,x);
    out << ",\"follower_names\":"; strings(out,followers); out << ",\"gate_partner_names\":"; strings(out,partners);
    out << ",\"availability\":"; numbers(out,availability); out << ",\"follower\":"; numbers(out,y);
    out << ",\"raw_profits\":"; numbers(out,packing.p);
    out << ",\"raw_resource_capacities\":"; numbers(out,packing.b);
    out << ",\"raw_resource_matrix\":"; matrix(out,packing.follower_rows,n);
    out << ",\"raw_leader_capacities\":"; numbers(out,packing.d);
    out << ",\"raw_leader_matrix\":"; matrix(out,packing.leader_rows,n);
    out << ",\"raw_resource_follower_rows\":[";
    for(size_t j=0;j<packing.follower_row.size();++j) { if(j) out << ','; out << packing.follower_row[j]; }
    out << "],\"raw_gate_partner_columns\":[";
    for(int j=0;j<n;++j) { if(j) out << ','; out << packing.leader_column[j]; }
    out << "],\"point\":{";
    for(int j=0;j<nx+n;++j) { if(j) out << ','; out << std::quoted(raw.primal_vars.name(j)) << ':' << point[j]; }
    out << "},\"original_kkt_col_names\":"; strings(out,lp.col_names_);
    out << ",\"original_kkt_point\":"; numbers(out,point); out << "}";
    file << out.str() << '\n';
    std::cout << "PRIVATE_NATIVE_CAPTURE valid=1 instance=" << name << " native_iterations=" << result.iterations << " native_seconds=" << result.seconds << '\n';
    return 0;
  } catch(const std::exception& error) {
    file << std::setprecision(17) << "{\"instance\":" << std::quoted(name) << ",\"valid\":false,\"reason\":" << std::quoted(error.what()) << ",\"seconds\":" << seconds() << "}\n";
    std::cerr << "PRIVATE_NATIVE_CAPTURE refused instance=" << name << " reason=" << error.what() << '\n'; return 3;
  }
}
