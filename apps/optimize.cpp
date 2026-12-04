#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>

#include "args.hpp"
#include "awsfit/contract.hpp"
#include "report.hpp"
#include "tcc_ho/DifferentialEvolution.h"
#include "tcc_ho/GeneticAlgorithm.h"
#include "tcc_ho/GrasshopperOptimization.h"
#include "tcc_ho/HippopotamusOptimization.h"
#include "tcc_ho/ParticleSwarmOptimization.h"

using namespace awsfit;

namespace {

double best_alone(const CostFitness& fit, size_t i, double& best_x) {
    std::vector<double> x(fit.dim(), 0.0);
    auto f = [&](double v) { x[i] = v; return fit(x); };
    const double g = (std::sqrt(5.0) - 1) / 2;
    double a = 0, b = 1, c = b - g * (b - a), d = a + g * (b - a), fc = f(c), fd = f(d);
    for (int it = 0; it < 40; ++it) {
        if (fc < fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c); }
        else         { a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d); }
    }
    best_x = (a + b) / 2;
    return f(best_x);
}

}

int main(int argc, char** argv) try {
    Args a(argc, argv);
    const std::string in = a.str("inputs", "data/anon_inputs");
    const std::string out = a.str("out", "results");
    const std::string mode = a.str("mode", "replace");
    Problem pr = Problem::load(in);
    const bool skip_baselines = a.has("skip-baselines");
    const std::vector<Commitment> existing = skip_baselines && a.str("mode", "replace") == "replace"
                                                 ? std::vector<Commitment>{}
                                                 : load_contract(in + "/existing.csv", pr);

    FitnessConfig cfg = edp_from_args(a, {});
    cfg.payment = a.str("payment", cfg.payment);
    cfg.use_csp = !a.has("no-csp");
    cfg.use_isp = !a.has("no-isp");
    cfg.use_ri = !a.has("no-ri");
    cfg.max_pools = a.integer("max-pools", 0);
    cfg.ri_granularity = a.num("ri-granularity", 0.0);
    if (a.has("terms")) {
        cfg.terms.clear();
        std::stringstream ss(a.str("terms", ""));
        for (std::string t; std::getline(ss, t, ',');) cfg.terms.push_back(t);
    }
    if (mode != "replace" && mode != "incremental") throw std::runtime_error("--mode must be replace or incremental");
    CostFitness fit(pr, cfg, mode == "incremental" ? existing : std::vector<Commitment>{});

    const int pop = a.integer("pop", 30), iterations = a.integer("iter", 300), log_every = a.integer("log-every", 50);
    const auto seed = static_cast<uint64_t>(a.integer("seed", 42));

    std::printf("Fitness: mode=%s, payment=%s, %zu decision variables, %d hours, %d pools\n\n", mode.c_str(),
                cfg.payment.c_str(), fit.dim(), pr.T, pr.P());

    const std::vector<double> zeros(fit.dim(), 0.0);
    const double f_zero = fit(zeros);
    CostFitness actual_fit(pr, [&] { FitnessConfig c = cfg; c.use_csp = c.use_isp = c.use_ri = false; return c; }(), existing);
    const double f_actual = skip_baselines ? std::nan("") : actual_fit({});
    double f_single = f_zero, x_single = 0;
    size_t i_single = 0;
    const auto s0 = std::chrono::steady_clock::now();
    for (size_t i = 0; i < (skip_baselines ? 0 : fit.dim()); ++i) {
        double xi;
        const double fi = best_alone(fit, i, xi);
        if (fi < f_single) { f_single = fi; x_single = xi; i_single = i; }
    }
    const double single_secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();

    const long evals_before = fit.evaluations();
    const auto h0 = std::chrono::steady_clock::now();
    const std::vector<double> lb(fit.dim(), 0.0), ub(fit.dim(), 1.0);
    const auto objective = [&](std::span<const double> x) { return fit.evaluate(x); };
    const std::string algo = a.str("algo", "ho");
    const long budget = static_cast<long>(a.num("evals", 0.0));
    std::vector<double> best_x;
    std::vector<double> curve;
    double best_f = 0;
    std::string label;
    auto run_single = [&](auto&& make) {
        auto probe = make(pop, 1);
        const int iters = budget > 0 ? std::max(1, static_cast<int>((budget - pop) / probe->evaluationsPerIteration()))
                                     : iterations;
        auto opt = make(pop, iters);
        opt->optimize();
        best_x.assign(opt->getBestPosition().begin(), opt->getBestPosition().end());
        curve.assign(opt->getConvergenceCurve().begin(), opt->getConvergenceCurve().end());
        best_f = opt->getBestScore();
        label = std::string(opt->name()) + " (" + std::to_string(pop) + " agents, " + std::to_string(iters) + " iterations)";
    };
    if (algo == "ho") {
        run_single([&](int n, int it) { return std::make_unique<HippopotamusOptimization<double>>(n, it, lb, ub, objective, seed, log_every); });
    } else if (algo == "ga") {
        run_single([&](int n, int it) { return std::make_unique<GeneticAlgorithm<double>>(n, it, lb, ub, objective, seed, log_every); });
    } else if (algo == "de") {
        run_single([&](int n, int it) { return std::make_unique<DifferentialEvolution<double>>(n, it, lb, ub, objective, seed, log_every); });
    } else if (algo == "pso") {
        run_single([&](int n, int it) { return std::make_unique<ParticleSwarmOptimization<double>>(n, it, lb, ub, objective, seed, log_every); });
    } else if (algo == "goa") {
        run_single([&](int n, int it) { return std::make_unique<GrasshopperOptimization<double>>(n, it, lb, ub, objective, seed, log_every); });
    } else {
        throw std::runtime_error("--algo must be ho, ga, de, pso or goa");
    }
    struct {
        std::vector<double> best_x;
        std::span<const double> curve;
        double best_f;
    } res{best_x, curve, best_f};
    const double ho_secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - h0).count();

    std::printf("\n%-52s %14s\n", "Fitness F(x) over the window", "cost $");
    std::printf("%-52s %14.2f\n", mode == "replace" ? "x = 0 (everything On-Demand)" : "x = 0 (only existing commitments)", f_zero);
    std::printf("%-52s %14.2f\n", "Real contract (existing.csv replayed)", f_actual);
    std::printf("%-52s %14.2f   (%s = %.4f, %.1fs)\n", "Best single instrument (golden section)", f_single,
                fit.variables()[i_single].name.c_str(), x_single, single_secs);
    std::printf("%-52s %14.2f   (%ld evals, %.1fs)\n", label.c_str(), res.best_f,
                fit.evaluations() - evals_before, ho_secs);
    std::printf("  vs real contract: %+.2f%%   vs x = 0: %+.2f%%\n\n", 100 * (res.best_f / f_actual - 1),
                100 * (res.best_f / f_zero - 1));

    print_breakdown("Best portfolio found:", fit.breakdown(res.best_x));
    std::vector<Commitment> best = fit.decode(res.best_x);
    std::sort(best.begin(), best.end(), [](const Commitment& x, const Commitment& y) {
        if (x.instrument != y.instrument) return static_cast<int>(x.instrument) > static_cast<int>(y.instrument);
        return x.amount > y.amount;
    });
    std::printf("\n  %-30s %14s\n", "commitment", "amount");
    for (const Commitment& c : best) {
        if (c.instrument == Instrument::RI ? c.amount < 1 : c.amount < 0.01) continue;
        std::printf("  %-30s %14.3f %s\n", c.id.c_str(), c.amount, c.instrument == Instrument::RI ? "units/h" : "$/h");
    }

    save_contract(out + "/portfolio.csv", best, pr);
    std::ofstream curve_file(out + "/convergence.csv");
    curve_file << "iteration,best_fitness\n";
    for (size_t t = 0; t < res.curve.size(); ++t) curve_file << t + 1 << ',' << res.curve[t] << '\n';
    std::printf("\nWrote %s/portfolio.csv (contract format, replay it with awsfit_simulate) and %s/convergence.csv\n",
                out.c_str(), out.c_str());
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
