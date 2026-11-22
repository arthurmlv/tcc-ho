#include <cstdio>

#include "args.hpp"
#include "awsfit/contract.hpp"
#include "report.hpp"

using namespace awsfit;

int main(int argc, char** argv) try {
    Args a(argc, argv);
    const std::string in = a.str("inputs", "data/anon_inputs");
    Problem pr = Problem::load(in);
    const std::vector<Commitment> contract = load_contract(a.str("contract", in + "/existing.csv"), pr);

    FitnessConfig cfg = edp_from_args(a, {});
    cfg.use_csp = cfg.use_isp = cfg.use_ri = false;
    CostFitness fit(pr, cfg, contract);
    const CostBreakdown b = fit.breakdown({});
    const int t1 = cfg.t1 < 0 ? pr.T : cfg.t1;
    print_breakdown("Contract with " + std::to_string(contract.size()) + " commitments, hours [" + std::to_string(cfg.t0) +
                        ", " + std::to_string(t1) + "):", b);
    std::printf("  EDP discount (%.1f%%)                   %14.2f\n", 100 * cfg.edp_discount, -cfg.edp_discount * b.total());
    std::printf("  EDP shortfall                         %14.2f\n", fit.edp_shortfall(b));
    std::printf("  Fitness F(x)                          %14.2f\n", fit.objective(b));
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
