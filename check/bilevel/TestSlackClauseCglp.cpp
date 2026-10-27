#include <bilevel/core/slack_clause_cglp.h>
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>
#include "TestUtil.hpp"

namespace cglp = highs::bilevel::core::slack_clause_cglp;
namespace conic = highs::bilevel::core::conic_exchange_cuts;
namespace price = highs::bilevel::core::vector_price_bound;
using hbs_test::check;
namespace {
price::Data toy() {
  price::Data d; d.item_count=2; d.p={1.5,1.};
  d.follower_rows={{{0,3.},{1,1.}},{{0,1.},{1,3.}}}; d.b={4.,3.};
  d.leader_rows={{{0,1.},{1,1.}}}; d.d={1.};
  return d;
}
std::vector<std::vector<double>> known_multipliers() {
  // P rows: budget0, resources1/2, gates3/4, paired lower/upper
  // boxes5..12 for a0,a1,y0,y1. Each branch has index13.
  // Resource rows and resource0's opposite face are normalized by4.
  std::vector<std::vector<double>> mu(3,std::vector<double>(14,0.));
  mu[0][12]=1.; mu[0][13]=1.;       // cap0=0 plus y1<=1
  mu[1][6]=1.; mu[1][9]=1.; mu[1][13]=1.; // y1=0 plus a0<=1, -y0<=0
  mu[2][13]=4.; mu[2][2]=4.; mu[2][10]=1.; mu[2][11]=1.; mu[2][6]=1.;
  // Each branch gives a0-y0+y1<=1, hence -a0+y0-y1>=-1.
  return mu;
}
bool retains_follower_grid(const cglp::CutResult& cut,int& count) {
  if(!cut.valid || cut.gamma.size()!=4) return false;
  count=0;
  for(int i=0;i<=4;++i) for(int j=0;j<=4;++j) {
    const double a0=i/4.,a1=j/4.;
    if(a0+a1<1.) continue; // leader x0+x1<=1
    // Analytic optimum for every availability: item0 has strictly higher
    // profit/resource1 density, so y0=a0 then y1=min(a1,1-a0/3).
    // Resource0 is redundant: 3a0+y1<=1+8a0/3<=11/3<4.
    const double y0=a0,y1=std::min(a1,1.-a0/3.);
    if(y0+3*y1>3.+1e-12 || 3*y0+y1>4.+1e-12 || y1<0) return false;
    const double activity=cut.gamma[0]*a0+cut.gamma[1]*a1+cut.gamma[2]*y0+cut.gamma[3]*y1;
    if(activity<cut.delta-1e-9) return false;
    ++count;
  }
  return true;
}
}  // namespace

int main() {
  const auto d=toy();
  auto source=conic::certify_slack(d,0,{1},{1.},0);
  check(source.valid,"toy direction strictly improves profit and increases only resource0");
  const std::vector<double> a{1.,1.}, y{.375,.875};
  const double ordinary=(a[0]-y[0])+y[1]+(4.-3.*y[0]-y[1])/4.-2.;
  check(ordinary==0. && y[0]+3.*y[1]==3.,
        "positive control is primal feasible at plain slack equality and maximality");
  const auto mu=known_multipliers();
  const auto pure=cglp::certify(d,source,mu,a,y);
  check(pure.valid && pure.terms==3 && pure.expected_terms==3 && pure.lp_solves==0 && pure.violation>.4999999,
        "explicit nonnegative Farkas multipliers certify strict extra separation without an LP");
  check(pure.certificate.item_count==2 && pure.certificate.common.size()==13 &&
        pure.certificate.branches.size()==3 && pure.certificate.multipliers==mu &&
        pure.certificate.source.valid && pure.certificate.source.receiver==0 &&
        pure.certificate.source.resource==0 && pure.certificate.source.donors==std::vector<int>({1}),
        "valid pure certificate retains actual normalized domain, all multiplier rows and effective source");
  auto repaired_hint=source; repaired_hint.weights={1./3.};
  const auto repaired=cglp::certify(d,repaired_hint,mu,a,y);
  check(repaired.valid && repaired.certificate.source.weights.size()==1 &&
        repaired.certificate.source.weights[0]>repaired_hint.weights[0],
        "proof payload retains independently repaired weights instead of the original one-third hint");
  check(pure.gamma.size()==4 && std::abs(pure.gamma[0]+1.)<1e-12 &&
        std::abs(pure.gamma[1])<1e-12 && std::abs(pure.gamma[2]-1.)<1e-12 &&
        std::abs(pure.gamma[3]+1.)<1e-12 && std::abs(pure.delta+1.)<1e-12,
        "all-term MAX coefficients and MIN RHS recover -a0+y0-y1>=-1 with outward enclosure");
  int checked=0;
  check(retains_follower_grid(pure,checked) && checked==15,
        "independently known follower optima on all15 allowed leader-grid points satisfy certified row");
  auto signed_mu=mu;
  for(auto& term:signed_mu) term[0]=1.;
  const auto signed_cut=cglp::certify(d,source,signed_mu,a,y);
  check(signed_cut.valid && signed_cut.gamma.size()==4 &&
        std::abs(signed_cut.gamma[0])<1e-12 && std::abs(signed_cut.gamma[1]-1.)<1e-12 &&
        std::abs(signed_cut.delta)<1e-12 && retains_follower_grid(signed_cut,checked),
        "negative transformed leader RHS and resource-face RHS retain their Farkas signs");
  auto untrusted=source; untrusted.valid=false; untrusted.profit_gain_lower=-100.;
  check(cglp::certify(d,untrusted,mu,a,y).valid,
        "source public valid and cached profit fields are ignored in favor of recertification");
  untrusted.weights={10.}; untrusted.valid=true;
  const auto rescaled=cglp::certify(d,untrusted,mu,a,y);
  check(rescaled.valid && rescaled.certificate.source.weights.size()==1 &&
        rescaled.certificate.source.weights[0]<1.,
        "oversized source hint is legitimately repaired downward before strict profit certification");
  auto no_gain=d; no_gain.p[0]=.25;
  // Retained resource1 needs donor weight >=1/3, whose profit cost
  // exceeds receiver profit1/4 even after legitimate hint rescaling.
  const auto impossible=conic::certify_slack(no_gain,0,{1},untrusted.weights,0);
  check(!impossible.valid && impossible.reason.find("strict profit gain")!=std::string::npos &&
        !cglp::certify(no_gain,untrusted,mu,a,y).valid,
        "fake valid source with no possible strict profit improvement is refused");
  auto wrong_terms=mu; wrong_terms.pop_back();
  check(!cglp::certify(d,source,wrong_terms,a,y).valid,
        "missing disjunction term cannot certify a common row");
  auto wrong_rows=mu; wrong_rows[0].pop_back();
  check(!cglp::certify(d,source,wrong_rows,a,y).valid,
        "multiplier vector must include the exact original rows and branch");
  auto negative=mu; negative[0][0]=-1e-20;
  check(!cglp::certify(d,source,negative,a,y).valid,
        "public mathematical certificate refuses even tiny negative multipliers");
  auto nonfinite=mu; nonfinite[0][0]=std::numeric_limits<double>::quiet_NaN();
  check(!cglp::certify(d,source,nonfinite,a,y).valid,
        "nonfinite multiplier cannot enter an outward certificate");
  auto bad=d; bad.b.pop_back();
  check(!cglp::certify(bad,source,mu,a,y).valid,"mismatched resource capacities refuse before arithmetic");
  bad=d; bad.follower_rows[0]={{1,1.},{0,3.}};
  check(!cglp::certify(bad,source,mu,a,y).valid,"unsorted resource coordinates are refused");
  bad=d; bad.leader_column={0,0};
  check(!cglp::certify(bad,source,mu,a,y).valid,"nonbijective leader partner map is refused");
  bad=d; bad.follower_row={0,0}; bad.cap_row={2,3};
  check(!cglp::certify(bad,source,mu,a,y).valid,"duplicate original follower row map is refused");
  std::fenv_t saved_environment;
  const bool environment_saved=std::fegetenv(&saved_environment)==0;
  bad=d; bad.leader_rows={{{0,std::numeric_limits<double>::denorm_min()},{1,1.}}}; bad.d={4.};
  const auto underflow=cglp::certify(bad,source,mu,a,y);
  check(!underflow.valid && underflow.reason.find("normalization")!=std::string::npos,
        "power-of-two normalization refuses a nonzero coefficient that would underflow away");
  const double huge=std::numeric_limits<double>::max()*.75;
  bad=d; bad.leader_rows={{{0,huge},{1,huge}}}; bad.d={1.};
  const auto overflow=cglp::certify(bad,source,mu,a,y);
  check(!overflow.valid && overflow.reason.find("normalization")!=std::string::npos,
        "overflowing normalization scale refuses before any LP or false certificate");
  const int saved_rounding=std::fegetround();
  const bool rounding_changed=std::fesetround(FE_UPWARD)==0;
  const auto wrong_rounding=cglp::certify(d,source,mu,a,y);
  const bool environment_restored=environment_saved ? std::fesetenv(&saved_environment)==0 :
      std::fesetround(saved_rounding)==0;
  check(environment_saved && rounding_changed && environment_restored && std::fegetround()==saved_rounding &&
        !wrong_rounding.valid && wrong_rounding.reason.find("round-to-nearest")!=std::string::npos,
        "non-nearest rounding is refused and the process rounding environment is restored");
  auto asymmetric=d; asymmetric.leader_rows={{{0,1.},{1,2.}}}; asymmetric.d={2.};
  const auto canonical=cglp::certify(asymmetric,source,signed_mu,a,y);
  bad=asymmetric; bad.leader_column={1,0}; bad.follower_row={1,3}; bad.cap_row={0,2};
  const auto mapped=cglp::certify(bad,source,signed_mu,a,y);
  check(canonical.valid && mapped.valid && mapped.gamma==canonical.gamma && mapped.delta==canonical.delta,
        "canonical follower-order budgets do not get permuted again by reversed raw leader partners");
  check(cglp::certify(d,source,mu,{.5,.5},{.9,.9}).valid,
        "boxed scoring guidance need not be feasible and never enters the global proof");
  const auto stopped=cglp::separate(d,source,a,y,0.);
  check(!stopped.valid && stopped.lp_solves==0 && stopped.simplex_iterations==0,
        "zero wall allowance starts no LP or multiplier work");
  cglp::Settings no_iterations; no_iterations.max_simplex_iterations=0;
  check(cglp::separate(d,source,a,y,1.,no_iterations).lp_solves==0,
        "zero direct iteration allowance starts no CGLP");
  cglp::Settings settings; settings.time_limit=1.;
  const auto separated=cglp::separate(d,source,a,y,1.,settings);
  check(separated.valid && separated.lp_solves==1 && separated.terms==3 &&
        separated.expected_terms==3 && separated.violation>1e-4,
        "actual serial CGLP separates the false point at ordinary slack equality");
  check(separated.valid && separated.certificate.item_count==2 &&
        separated.certificate.common.size()==13 && separated.certificate.branches.size()==3 &&
        separated.certificate.multipliers.size()==3 &&
        separated.certificate.multipliers[0].size()==14 && separated.certificate.source.valid,
        "actual LP separation retains the same complete bounded replay payload");
  check(retains_follower_grid(separated,checked) && checked==15,
        "actual repaired CGLP row retains independently known follower optima");
  return hbs_test::failures ? 1:0;
}
