#include "tcc_ho/island_bridge.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include "awsfit/contract.hpp"
#include "awsfit/fitness.hpp"
#include "tcc_ho/DifferentialEvolution.h"
#include "tcc_ho/GrasshopperOptimization.h"
#include "tcc_ho/HippopotamusOptimization.h"
#include "tcc_ho/ParticleSwarmOptimization.h"
#include "tcc_ho/TestFunctions.h"

namespace {

thread_local std::string last_error;

using Algo = Metaheuristic<double>;

std::unique_ptr<Algo> make_algorithm(char code, int agents, int generations, const std::vector<double>& lb,
                                     const std::vector<double>& ub, Algo::Objective f, unsigned long long seed) {
    switch (code) {
        case 'H': return std::make_unique<HippopotamusOptimization<double>>(agents, generations, lb, ub, f, seed, 0);
        case 'D': return std::make_unique<DifferentialEvolution<double>>(agents, generations, lb, ub, f, seed, 0);
        case 'P': return std::make_unique<ParticleSwarmOptimization<double>>(agents, generations, lb, ub, f, seed, 0);
        case 'O': return std::make_unique<GrasshopperOptimization<double>>(agents, generations, lb, ub, f, seed, 0);
        default: return nullptr;
    }
}

}

struct tcc_problem {
    std::unique_ptr<awsfit::Problem> aws;
    std::unique_ptr<awsfit::CostFitness> fitness;
    Algo::Objective benchmark;
    std::vector<double> lb, ub;
    std::string name;

    double evaluate(std::span<const double> x) const { return fitness ? fitness->evaluate(x) : benchmark(x); }
};

struct tcc_island {
    tcc_problem* problem;
    int agents;
    int generations;
    std::unique_ptr<Algo> algorithm;
    char code;
    long retired = 0;
    double best = 0;
    std::vector<double> best_x;
    mutable std::vector<int> order;
    std::mt19937_64 rng;

    void track() {
        if (algorithm->getBestScore() < best) {
            best = algorithm->getBestScore();
            best_x.assign(algorithm->getBestPosition().begin(), algorithm->getBestPosition().end());
        }
    }
};

extern "C" {

const char* tcc_last_error(void) { return last_error.c_str(); }

tcc_problem* tcc_problem_aws(const char* inputs, int t0, int t1) { return tcc_problem_aws_existing(inputs, t0, t1, nullptr, nullptr); }

tcc_problem* tcc_problem_aws_existing(const char* inputs, int t0, int t1, const char* existing, const char* terms) {
    return tcc_problem_aws_options(inputs, t0, t1, existing, terms, nullptr);
}

tcc_problem* tcc_problem_aws_options(const char* inputs, int t0, int t1, const char* existing, const char* terms, const char* options) try {
    auto p = std::make_unique<tcc_problem>();
    p->aws = std::make_unique<awsfit::Problem>(awsfit::Problem::load(inputs));
    awsfit::FitnessConfig cfg;
    cfg.t0 = t0;
    cfg.t1 = t1;
    if (options && *options) {
        std::stringstream ss(options);
        for (std::string item; std::getline(ss, item, ';');) {
            const auto eq = item.find('=');
            if (eq == std::string::npos) throw std::invalid_argument("bad option " + item);
            const std::string key = item.substr(0, eq), value = item.substr(eq + 1);
            if (key == "base_q") cfg.base_quantile = std::stod(value);
            else if (key == "pool_share" && value == "auto") cfg.pool_share_auto = true;
            else if (key == "pool_share") cfg.pool_share = std::stod(value);
            else if (key == "stable_months") cfg.stable_months = std::stoi(value);
            else if (key == "stable_ratio") cfg.stable_ratio = std::stod(value);
            else if (key == "pool_terms") {
                std::stringstream ts(value);
                for (std::string term; std::getline(ts, term, ',');) cfg.pool_terms.push_back(term);
            } else throw std::invalid_argument("unknown option " + key);
        }
    }
    if (terms && *terms) {
        cfg.terms.clear();
        std::stringstream ss(terms);
        for (std::string term; std::getline(ss, term, ',');) cfg.terms.push_back(term);
    }
    std::vector<awsfit::Commitment> fixed;
    if (existing && *existing) fixed = awsfit::load_contract(existing, *p->aws);
    p->fitness = std::make_unique<awsfit::CostFitness>(*p->aws, cfg, std::move(fixed));
    p->lb.assign(p->fitness->dim(), 0.0);
    p->ub.assign(p->fitness->dim(), 1.0);
    p->name = "aws";
    return p.release();
} catch (const std::exception& e) {
    last_error = e.what();
    return nullptr;
}

tcc_problem* tcc_problem_benchmark(const char* name) try {
    auto info = TestFunctions<double>::getFunctionInfo(name);
    auto p = std::make_unique<tcc_problem>();
    p->benchmark = info.function;
    p->lb = info.lowerBound;
    p->ub = info.upperBound;
    p->name = name;
    return p.release();
} catch (const std::exception& e) {
    last_error = e.what();
    return nullptr;
}

void tcc_problem_free(tcc_problem* problem) { delete problem; }

int tcc_problem_dim(const tcc_problem* problem) { return static_cast<int>(problem->lb.size()); }

double tcc_problem_evaluate(tcc_problem* problem, const double* x) {
    return problem->evaluate({x, problem->lb.size()});
}

int tcc_problem_save(const tcc_problem* problem, const double* x, const char* out_dir) try {
    std::filesystem::create_directories(out_dir);
    const std::vector<double> v(x, x + problem->lb.size());
    const std::string dir(out_dir);
    if (problem->fitness) {
        awsfit::save_contract(dir + "/portfolio.csv", problem->fitness->decode(v), *problem->aws);
    } else {
        std::ofstream f(dir + "/best_position.csv");
        f << "j,x\n";
        for (std::size_t j = 0; j < v.size(); ++j) f << j << ',' << v[j] << '\n';
    }
    return 0;
} catch (const std::exception& e) {
    last_error = e.what();
    return -1;
}

tcc_island* tcc_island_create(tcc_problem* problem, char algorithm, int agents, int generations, unsigned long long seed) try {
    auto island = std::make_unique<tcc_island>();
    island->problem = problem;
    island->agents = agents;
    island->generations = generations;
    island->code = algorithm;
    island->rng.seed(seed ^ 0x9e3779b97f4a7c15ULL);
    island->algorithm = make_algorithm(algorithm, agents, generations, problem->lb, problem->ub,
                                       [problem](std::span<const double> x) { return problem->evaluate(x); }, seed);
    if (!island->algorithm) throw std::invalid_argument(std::string("unknown algorithm code ") + algorithm);
    island->algorithm->initialize();
    island->best = island->algorithm->getBestScore();
    island->best_x.assign(island->algorithm->getBestPosition().begin(), island->algorithm->getBestPosition().end());
    return island.release();
} catch (const std::exception& e) {
    last_error = e.what();
    return nullptr;
}

void tcc_island_free(tcc_island* island) { delete island; }

int tcc_island_switch(tcc_island* island, char algorithm, unsigned long long seed) try {
    if (algorithm == island->code) return 0;
    auto next = make_algorithm(algorithm, island->agents, island->generations, island->problem->lb, island->problem->ub,
                               [p = island->problem](std::span<const double> x) { return p->evaluate(x); }, seed);
    if (!next) throw std::invalid_argument(std::string("unknown algorithm code ") + algorithm);
    next->load(island->algorithm->positions(), island->algorithm->fitnessValues());
    island->retired += island->algorithm->getEvaluations();
    island->algorithm = std::move(next);
    island->code = algorithm;
    return 0;
} catch (const std::exception& e) {
    last_error = e.what();
    return -1;
}

void tcc_island_generation(tcc_island* island, int generation) {
    island->algorithm->iterate(generation);
    island->track();
}

char tcc_island_algorithm(const tcc_island* island) { return island->code; }
int tcc_island_size(const tcc_island* island) { return island->agents; }
int tcc_island_dim(const tcc_island* island) { return static_cast<int>(island->problem->lb.size()); }

double tcc_island_fitness(const tcc_island* island, int i) { return island->algorithm->fitnessValues()[i]; }

const double* tcc_island_position(const tcc_island* island, int i) { return island->algorithm->agent(i).data(); }

void tcc_island_replace(tcc_island* island, int i, const double* x, double fitness) {
    island->algorithm->replace(i, {x, island->problem->lb.size()}, fitness);
    island->track();
}

void tcc_island_reinitialize(tcc_island* island, int i) {
    const auto& lb = island->problem->lb;
    const auto& ub = island->problem->ub;
    std::vector<double> x(lb.size());
    std::uniform_real_distribution<double> u(0, 1);
    for (std::size_t j = 0; j < x.size(); ++j) x[j] = lb[j] + u(island->rng) * (ub[j] - lb[j]);
    const double f = island->problem->evaluate(x);
    ++island->retired;
    island->algorithm->replace(i, x, f);
    island->track();
}

int tcc_island_rank(const tcc_island* island, int k) {
    const auto F = island->algorithm->fitnessValues();
    island->order.resize(F.size());
    std::iota(island->order.begin(), island->order.end(), 0);
    std::ranges::stable_sort(island->order, [&](int a, int b) { return F[a] < F[b]; });
    return island->order[static_cast<std::size_t>(k)];
}

double tcc_island_population_best(const tcc_island* island) {
    const auto F = island->algorithm->fitnessValues();
    return *std::ranges::min_element(F);
}

double tcc_island_population_mean(const tcc_island* island) {
    const auto F = island->algorithm->fitnessValues();
    return std::accumulate(F.begin(), F.end(), 0.0) / static_cast<double>(F.size());
}

double tcc_island_mean_plus_variance(const tcc_island* island) {
    const auto F = island->algorithm->fitnessValues();
    const double mean = tcc_island_population_mean(island);
    double var = 0;
    for (double v : F) var += (v - mean) * (v - mean) / static_cast<double>(F.size());
    return mean + var;
}

double tcc_island_best(const tcc_island* island) { return island->best; }
const double* tcc_island_best_position(const tcc_island* island) { return island->best_x.data(); }

long tcc_island_evaluations(const tcc_island* island) {
    return island->retired + island->algorithm->getEvaluations();
}

}
