#include <chrono>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>

#include "args.hpp"
#include "tcc_ho/DifferentialEvolution.h"
#include "tcc_ho/GeneticAlgorithm.h"
#include "tcc_ho/GrasshopperOptimization.h"
#include "tcc_ho/HippopotamusOptimization.h"
#include "tcc_ho/ParticleSwarmOptimization.h"
#include "tcc_ho/TestFunctions.h"

using Algo = Metaheuristic<double>;

int main(int argc, char** argv) try {
    Args a(argc, argv);
    const std::string algo = a.str("algo", "ho");
    const std::string func = a.str("func", "F1");
    const int pop = a.integer("pop", 30);
    const long evals = static_cast<long>(a.num("evals", 0));
    const int iters_arg = a.integer("iter", 500);
    const auto seed = static_cast<std::uint64_t>(a.integer("seed", 1));
    const auto info = TestFunctions<double>::getFunctionInfo(func);

    auto make = [&](int iters) -> std::unique_ptr<Algo> {
        const auto& lb = info.lowerBound;
        const auto& ub = info.upperBound;
        const auto& f = info.function;
        if (algo == "ho") return std::make_unique<HippopotamusOptimization<double>>(pop, iters, lb, ub, f, seed, 0);
        if (algo == "ga") return std::make_unique<GeneticAlgorithm<double>>(pop, iters, lb, ub, f, seed, 0);
        if (algo == "de") return std::make_unique<DifferentialEvolution<double>>(pop, iters, lb, ub, f, seed, 0);
        if (algo == "pso") return std::make_unique<ParticleSwarmOptimization<double>>(pop, iters, lb, ub, f, seed, 0);
        if (algo == "goa") return std::make_unique<GrasshopperOptimization<double>>(pop, iters, lb, ub, f, seed, 0);
        throw std::runtime_error("--algo must be ho, ga, de, pso or goa");
    };

    int iters = iters_arg;
    if (evals > 0) {
        const long per = make(1)->evaluationsPerIteration();
        iters = static_cast<int>(std::max(1L, (evals - pop) / per));
    }
    auto opt = make(iters);
    const auto t0 = std::chrono::steady_clock::now();
    opt->optimize();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s,%s,%llu,%.17g,%ld,%d,%.6f\n", algo.c_str(), func.c_str(), static_cast<unsigned long long>(seed),
                opt->getBestScore(), opt->getEvaluations(), iters, seconds);
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
