// Read-only audit driver; link against the tested worktree libhighs.
#include <iostream>
#include <string>
#include <bilevel/data/instance_loader.h>
#include <bilevel/core/critical_price_bound.h>
int main() {
  std::string stem;
  while (std::getline(std::cin, stem)) {
    try {
      highs::bilevel::util::InstanceLoader loader(stem+".mps.gz", stem+".aux");
      const auto data = loader.get_instance_data();
      const auto s = highs::bilevel::core::critical_price_bound::detect(data);
      std::cout << "PRICEAUDIT\t" << stem << "\t" << s.valid << "\t"
                << data.ul_num_primal_constraints << "\t"
                << data.ll_num_primal_constraints << "\t" << s.reason << "\n";
    } catch (const std::exception& e) {
      std::cerr << stem << ": " << e.what() << "\n";
      return 1;
    }
  }
}
