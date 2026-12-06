#include <cmath>
#include <cstdio>
#include <algorithm>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "awsfit/fitness.hpp"
#include "tcc_ho/DifferentialEvolution.h"
#include "tcc_ho/GrasshopperOptimization.h"
#include "tcc_ho/HippopotamusOptimization.h"
#include "tcc_ho/ParticleSwarmOptimization.h"
#include "tcc_ho/TestFunctions.h"

using namespace awsfit;

namespace {

int g_failed = 0, g_checks = 0;

void check_near(const std::string& what, double got, double want, double tol) {
    ++g_checks;
    if (std::fabs(got - want) > tol) {
        ++g_failed;
        std::printf("  FAIL %-58s got %.6f want %.6f\n", what.c_str(), got, want);
    }
}

void check(const std::string& what, bool ok) {
    ++g_checks;
    if (!ok) {
        ++g_failed;
        std::printf("  FAIL %s\n", what.c_str());
    }
}

const double NaN = std::numeric_limits<double>::quiet_NaN();

Problem aws_sp_example() {
    Problem pr;
    pr.T = 1;
    auto pool = [](std::string family, double od) {
        Pool p;
        p.key = family + "|us-east-1";
        p.family = family;
        p.region = "us-east-1";
        p.unit = "unit";
        p.od_rate = od;
        return p;
    };
    pr.pools = {pool("r5", 1.00), pool("fargate-vcpu", 0.04), pool("fargate-gb", 0.004),
                pool("m5", 10.00), pool("lambda-gbs", 0.000015), pool("lambda-req", 0.20)};
    pr.demand = {4, 400, 1600, 1, 1.5e6, 1};
    pr.rates["CSP|1yr|Partial Upfront"] = {0.70, 0.03, 0.003, 8.20, 0.00001275, 0.20};
    pr.rates["ISP|1yr|Partial Upfront"] = {0.60, NaN, NaN, 7.80, NaN, NaN};
    pr.rates["RI|1yr|Partial Upfront"] = {0.55, NaN, NaN, NaN, NaN, NaN};
    return pr;
}

Commitment sp(Instrument inst, double per_hour, int pool = -1) {
    Commitment c;
    c.instrument = inst;
    c.payment = "Partial Upfront";
    c.amount = per_hour;
    c.pool = pool;
    return c;
}

void test_aws_savings_plans_examples() {
    std::printf("AWS Savings Plans examples (sp-applying.html)\n");
    const Problem pr = aws_sp_example();

    check_near("no commitment: On-Demand total", Simulator(pr, {}).run().on_demand, 59.10, 1e-9);

    CostBreakdown b = Simulator(pr, {sp(Instrument::CSP, 50.0)}).run();
    check_near("S1 On-Demand", b.on_demand, 0.0, 1e-9);
    check_near("S1 SP used", b.sp_used, 47.125, 1e-9);
    check_near("S1 total = commitment", b.total(), 50.0, 1e-9);

    b = Simulator(pr, {sp(Instrument::CSP, 2.0)}).run();
    check_near("S2 On-Demand total", b.on_demand, 56.2428571, 1e-6);

    b = Simulator(pr, {sp(Instrument::CSP, 19.60)}).run();
    check_near("S3 On-Demand total", b.on_demand, 32.70, 1e-9);
    check_near("S3 commitment fully used", b.sp_unused(), 0.0, 1e-9);

    Commitment ri;
    ri.instrument = Instrument::RI;
    ri.payment = "Partial Upfront";
    ri.pool = 0;
    ri.amount = 2;
    b = Simulator(pr, {sp(Instrument::CSP, 18.20), ri}).run();
    check_near("S4 On-Demand total", b.on_demand, 32.70, 1e-9);
    check_near("S4 RI fully used", b.ri_units_used, 2.0, 1e-12);

    b = Simulator(pr, {sp(Instrument::CSP, 16.80), sp(Instrument::ISP, 3.0, 0)}).run();
    check_near("S5 On-Demand total", b.on_demand, 32.70, 1e-9);
    check_near("S5 unused = $3 - 4 x $0.60", b.sp_unused(), 0.60, 1e-9);
}

void test_aws_ri_example() {
    std::printf("AWS Reserved Instances example (apply_ri.html, scenario 1)\n");
    Problem pr;
    pr.T = 1;
    Pool m4{"m4|us-east-1", "m4", "us-east-1", "NU", 0.025, 0, true};
    Pool c4{"c4|us-east-1", "c4", "us-east-1", "NU", 0.025, 0, true};
    pr.pools = {m4, c4};
    pr.demand = {2 * 8.0, 1 * 8.0};
    pr.rates["RI|1yr|All Upfront"] = {0.015, 0.015};
    Commitment ri_m4, ri_c4;
    ri_m4.instrument = ri_c4.instrument = Instrument::RI;
    ri_m4.payment = ri_c4.payment = "All Upfront";
    ri_m4.pool = 0;
    ri_m4.amount = 4 * 4.0;
    ri_c4.pool = 1;
    ri_c4.amount = 1 * 4.0;
    const CostBreakdown b = Simulator(pr, {ri_m4, ri_c4}).run();
    check_near("m4 fully covered, c4 half covered: On-Demand = 4 NU", b.on_demand, 4 * 0.025, 1e-12);
    check_near("RI fee charged on 20 NU", b.ri_fee, 20 * 0.015, 1e-12);
}

void test_simulator_invariants() {
    std::printf("Simulator invariants\n");
    Problem pr;
    pr.T = 4;
    pr.pools = {Pool{"a|r", "a", "r", "NU", 1.0, 0, true}, Pool{"b|r", "b", "r", "NU", 2.0, 0, true}};
    pr.demand = {10, 0,  0, 0,  10, 10,  5, 5};
    pr.rates["CSP|3yr|All Upfront"] = {0.5, 0.8};
    pr.rates["RI|1yr|All Upfront"] = {0.4, 0.9};

    Commitment csp;
    csp.instrument = Instrument::CSP;
    csp.term = "3yr";
    csp.amount = 4.0;
    const CostBreakdown b = Simulator(pr, {csp}).run();

    check_near("use-it-or-lose-it commitment", b.sp_commitment, 16.0, 1e-12);
    check_near("highest savings % first", b.on_demand, 2 + 0 + 20 + 5, 1e-12);
    check_near("unused commitment", b.sp_unused(), 4.0, 1e-12);

    check_near("net savings = On-Demand equivalent - total", b.savings(), 55.0 - 43.0, 1e-12);
    check_near("gross savings = discount on covered usage", b.gross_savings(), 16.0, 1e-12);
    check_near("net savings = gross - waste", b.gross_savings() - b.waste(), b.savings(), 1e-12);

    Commitment windowed = csp;
    windowed.start_hour = 2;
    windowed.end_hour = 2;
    check_near("inactive outside its window", Simulator(pr, {windowed}).run().sp_commitment, 4.0, 1e-12);
    check_near("window [t0,t1) restricts the replay", Simulator(pr, {csp}).run({}, 2, 3).sp_commitment, 4.0, 1e-12);

    Commitment ri;
    ri.instrument = Instrument::RI;
    ri.pool = 0;
    ri.amount = 3;
    const CostBreakdown r = Simulator(pr, {ri}).run();
    check_near("RI fee paid every hour", r.ri_fee, 4 * 3 * 0.4, 1e-12);
    check_near("RI utilization", r.ri_units_used, 3 + 0 + 3 + 3, 1e-12);
    check_near("RI waste = fee of the 3 units unused at t1", r.ri_fee_unused, 3 * 0.4, 1e-12);
}

void test_scale_invariance() {
    std::printf("Scale invariance (anonymization)\n");
    Problem pr;
    pr.T = 4;
    pr.pools = {Pool{"a|r", "a", "r", "NU", 1.0, 0, true}, Pool{"b|r", "b", "r", "NU", 2.0, 0, true}};
    pr.demand = {10, 0, 0, 0, 10, 10, 5, 5};
    pr.rates["CSP|3yr|All Upfront"] = {0.5, 0.8};
    pr.rates["RI|1yr|All Upfront"] = {0.4, 0.9};
    Commitment csp, ri;
    csp.instrument = Instrument::CSP;
    csp.term = "3yr";
    csp.amount = 4.0;
    ri.instrument = Instrument::RI;
    ri.pool = 1;
    ri.amount = 3;
    std::vector<Commitment> plans = {ri, csp};
    const CostBreakdown b = Simulator(pr, plans).run();

    const double k = 1.37;
    Problem scaled = pr;
    for (double& d : scaled.demand) d *= k;
    for (Commitment& c : plans) c.amount *= k;
    const CostBreakdown s = Simulator(scaled, plans).run();
    check("example has waste", b.waste() > 0);
    check_near("total cost scales by k", s.total(), k * b.total(), 1e-9);
    check_near("net savings scale by k", s.savings(), k * b.savings(), 1e-9);
    check_near("waste scales by k", s.waste(), k * b.waste(), 1e-9);
    check_near("savings % unchanged", s.savings() / s.od_equivalent, b.savings() / b.od_equivalent, 1e-12);
}

void test_fitness() {
    std::printf("Fitness function\n");
    Problem pr;
    pr.T = 2;
    pr.pools = {Pool{"a|r", "a", "r", "NU", 1.0, 100, true}};
    pr.demand = {10, 6};
    pr.rates["CSP|1yr|All Upfront"] = {0.6};
    pr.rates["ISP|1yr|All Upfront"] = {0.5};
    pr.rates["RI|1yr|All Upfront"] = {0.4};

    FitnessConfig cfg;
    cfg.terms = {"1yr"};
    CostFitness fit(pr, cfg);
    check("3 variables (CSP, ISP, RI)", fit.dim() == 3);
    check_near("x = 0 is all On-Demand", fit({0, 0, 0}), 16.0, 1e-12);
    check_near("CSP upper bound = peak hourly demand at CSP rate", fit.variables()[0].upper, 6.0, 1e-12);
    check_near("RI upper bound = peak hourly units", fit.variables()[2].upper, 10.0, 1e-12);

    check_near("RI 6 units", fit({0, 0, 0.6}), 8.8, 1e-12);
    check("decode returns the RI only", fit.decode({0, 0, 0.6}).size() == 1);

    FitnessConfig edp = cfg;
    edp.edp_discount = 0.10;
    CostFitness fe(pr, edp);
    check_near("EDP discount scales the cost", fe({0, 0, 0}), 16.0 * 0.9, 1e-12);
    edp.edp_commitment = 20.0;
    edp.marketplace_spend = 5.0;
    edp.marketplace_cap = 0.12;
    CostFitness fs(pr, edp);

    check_near("EDP shortfall with 12% Marketplace cap", fs({0, 0, 0}), 17.6, 1e-12);
}

void test_base_load_cap() {
    std::printf("Base-load cap and pool share\n");
    Problem pr;
    pr.T = 2;
    pr.pools = {Pool{"a|r", "a", "r", "NU", 1.0, 100, true}};
    pr.demand = {10, 6};
    pr.rates["CSP|1yr|All Upfront"] = {0.6};
    pr.rates["ISP|1yr|All Upfront"] = {0.5};
    pr.rates["RI|1yr|All Upfront"] = {0.4};

    FitnessConfig cfg;
    cfg.terms = {"1yr"};
    cfg.base_quantile = 0.0;
    CostFitness fit(pr, cfg);
    check_near("CSP capped at the base load value", fit.variables()[0].upper, 3.6, 1e-12);
    check_near("ISP capped at the base load", fit.variables()[1].upper, 3.0, 1e-12);
    check_near("RI capped at the base load", fit.variables()[2].upper, 6.0, 1e-12);
    const auto full = fit.decode({1, 0, 1});
    check_near("RI and CSP together stay within the base load", full.size() == 1 ? full[0].amount : -1, 6.0, 1e-12);

    cfg.pool_share = 0.5;
    CostFitness half(pr, cfg);
    const auto mixed = half.decode({1, 0, 1});
    check("pool share keeps CSP and RI", mixed.size() == 2);
    check_near("pool share halves the RI", mixed.size() == 2 ? mixed[1].amount : -1, 3.0, 1e-12);
    check_near("CSP fills the rest of the base load", mixed.size() == 2 ? mixed[0].amount : -1, 1.8, 1e-12);

    cfg.pool_share = 0.0;
    check("pool share 0 leaves only CSP", CostFitness(pr, cfg).dim() == 1);

    Problem falling;
    falling.T = 1460;
    falling.pools = pr.pools;
    falling.rates = pr.rates;
    falling.demand.assign(1460, 10.0);
    for (int t = 730; t < 1460; ++t) falling.demand[static_cast<size_t>(t)] = 5.0;
    FitnessConfig st;
    st.terms = {"1yr"};
    st.base_quantile = 0.0;
    st.stable_months = 2;
    check("falling pool gets no RI or ISP", CostFitness(falling, st).dim() == 1);
    falling.demand.assign(1460, 10.0);
    check("stable pool keeps RI and ISP", CostFitness(falling, st).dim() == 3);

    Problem two;
    two.T = 1460;
    two.pools = {Pool{"a|r", "a", "r", "NU", 1.0, 100, true}, Pool{"b|r", "b", "r", "NU", 1.0, 50, true}};
    two.rates["CSP|1yr|All Upfront"] = {0.6, 0.6};
    two.rates["ISP|1yr|All Upfront"] = {0.5, 0.5};
    two.rates["RI|1yr|All Upfront"] = {0.4, 0.4};
    two.demand.assign(2 * 1460, 10.0);
    for (int t = 730; t < 1460; ++t) two.demand[static_cast<size_t>(2 * t + 1)] = 5.0;
    st.pool_share_auto = true;
    CostFitness autoshare(two, st);
    check_near("automatic share = base load in stable pools", autoshare.pool_share(), 10.0 / 15.0, 1e-12);
    check("only the stable pool gets RI and ISP", autoshare.dim() == 3);
}

void test_ho() {
    std::printf("Hippopotamus Optimization (TCC-HO)\n");
    auto shifted_sphere = [](std::span<const double> x) {
        double s = 0;
        for (double v : x) s += (v - 0.3) * (v - 0.3);
        return s;
    };
    const std::vector<double> lb(10, 0.0), ub(10, 1.0);
    HippopotamusOptimization<double> ho(30, 200, lb, ub, shifted_sphere, 7, 0);
    ho.optimize();
    const auto curve = ho.getConvergenceCurve();
    std::printf("  shifted sphere (10-D, optimum 0): best %.3e after %ld evaluations\n", ho.getBestScore(),
                ho.getEvaluations());
    check("HO converges on a shifted sphere", ho.getBestScore() < 1e-4);
    check("curve is non-increasing", std::is_sorted(curve.rbegin(), curve.rend()));
    check("curve has one entry per iteration", curve.size() == 200);
    check("curve ends at the best score", curve.back() == ho.getBestScore());
    check("evaluation count = N + T x 3N", ho.getEvaluations() == 30 + 200L * 3 * 30);

    HippopotamusOptimization<double> again(30, 200, lb, ub, shifted_sphere, 7, 0);
    again.optimize();
    check("same seed gives the same result", again.getBestScore() == ho.getBestScore());

    const auto f9 = TestFunctions<double>::getFunctionInfo("F9");
    HippopotamusOptimization<double> rastrigin(30, 300, f9.lowerBound, f9.upperBound, f9.function, 1, 0);
    rastrigin.optimize();
    std::printf("  Rastrigin F9 (30-D, optimum 0): best %.3e\n", rastrigin.getBestScore());
    check("HO solves Rastrigin F9", rastrigin.getBestScore() < 1e-6);

    const auto f1 = TestFunctions<float>::getFunctionInfo("F1");
    HippopotamusOptimization<float> sphere_f(20, 200, f1.lowerBound, f1.upperBound, f1.function, 3, 0);
    sphere_f.optimize();
    check("HO<float> converges on the sphere F1", sphere_f.getBestScore() < 1e-6f);
}

template <class Algo>
void check_algorithm(const char* name, double sphere_tol, long evals_per_iter) {
    auto shifted_sphere = [](std::span<const double> x) {
        double s = 0;
        for (double v : x) s += (v - 0.3) * (v - 0.3);
        return s;
    };
    for (std::size_t dim : {std::size_t{10}, std::size_t{7}}) {
        const std::vector<double> lb(dim, 0.0), ub(dim, 1.0);
        Algo opt(30, 200, lb, ub, shifted_sphere, 11, 0);
        opt.optimize();
        const auto curve = opt.getConvergenceCurve();
        std::printf("  %-4s shifted sphere (%zu-D): best %.3e after %ld evaluations\n", name, dim, opt.getBestScore(),
                    opt.getEvaluations());
        const std::string tag = std::string(name) + " " + std::to_string(dim) + "-D: ";
        check(tag + "converges on a shifted sphere", opt.getBestScore() < sphere_tol);
        check(tag + "curve is non-increasing", std::is_sorted(curve.rbegin(), curve.rend()));
        check(tag + "evaluation count = N + T x per-iteration", opt.getEvaluations() == 30 + 200L * evals_per_iter);
        bool inside = true;
        for (double v : opt.getBestPosition()) inside = inside && v >= 0.0 && v <= 1.0;
        check(tag + "best position inside the bounds", inside);
        Algo again(30, 200, lb, ub, shifted_sphere, 11, 0);
        again.optimize();
        check(tag + "same seed gives the same result", again.getBestScore() == opt.getBestScore());
    }
    const std::vector<double> lb(4, 0.0), ub(4, 1.0);
    Algo opt(6, 5, lb, ub, shifted_sphere, 3, 0);
    std::vector<double> pos(6 * 4, 0.9), val(6, 4 * 0.36);
    for (int k = 0; k < 4; ++k) pos[2 * 4 + k] = 0.3;
    val[2] = 0.0;
    opt.load(pos, val);
    check(std::string(name) + ": load() adopts the population and its best", opt.getBestScore() == 0.0);
    for (int t = 1; t <= 5; ++t) opt.iterate(t);
    check(std::string(name) + ": best never gets worse after load()", opt.getBestScore() == 0.0);
}

void test_other_algorithms() {
    std::printf("DE, PSO and GOA\n");
    check_algorithm<DifferentialEvolution<double>>("DE", 1e-3, 30);
    check_algorithm<ParticleSwarmOptimization<double>>("PSO", 1e-6, 30);
    check_algorithm<GrasshopperOptimization<double>>("GOA", 1e-2, 30);
}

}

int main() {
    test_aws_savings_plans_examples();
    test_aws_ri_example();
    test_simulator_invariants();
    test_scale_invariance();
    test_fitness();
    test_base_load_cap();
    test_ho();
    test_other_algorithms();
    std::printf("\n%d/%d checks passed\n", g_checks - g_failed, g_checks);
    return g_failed == 0 ? 0 : 1;
}
