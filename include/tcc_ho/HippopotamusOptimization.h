#ifndef HIPPOPOTAMUS_OPTIMIZATION_H
#define HIPPOPOTAMUS_OPTIMIZATION_H

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <random>
#include <ranges>
#include <span>
#include <stdexcept>

template <std::floating_point TYPE>
class HippopotamusOptimization {
public:
    using Objective = std::function<TYPE(std::span<const TYPE>)>;

    HippopotamusOptimization(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                             std::span<const TYPE> upperBound, Objective fitnessFunc,
                             std::uint64_t seed = std::random_device{}(), int logEvery = 1);

    void optimize();

    TYPE getBestScore() const { return bestScore; }
    std::span<const TYPE> getBestPosition() const { return {bestPosition.get(), dim}; }
    std::span<const TYPE> getConvergenceCurve() const { return {convergence.get(), curveLength}; }
    long getEvaluations() const { return evaluations; }

    void displayResults() const;

private:
    static constexpr TYPE pi = std::numbers::pi_v<TYPE>;

    std::span<TYPE> row(int i) { return {population.get() + static_cast<std::size_t>(i) * dim, dim}; }
    std::span<TYPE> buffer(const std::unique_ptr<TYPE[]>& p) const { return {p.get(), dim}; }

    TYPE uniform() { return uniformDist(gen); }
    int integer(int a, int b) { return std::uniform_int_distribution<int>(a, b)(gen); }
    TYPE levy();
    TYPE evaluate(std::span<const TYPE> x) { ++evaluations; return fitnessFunction(x); }
    void boundaryCheck(std::span<TYPE> x) const;
    void randomPosition(std::span<TYPE> x);
    void tryReplace(int i, std::span<const TYPE> candidate);
    void updateBest();

    void initializePopulation();
    void phase1Exploration(int t);
    void phase2Defense();
    void phase3Exploitation(int t);

    int searchAgents;
    int maxIterations;
    std::size_t dim;
    int logEvery;
    Objective fitnessFunction;

    std::mt19937_64 gen;
    std::uniform_real_distribution<TYPE> uniformDist{0, 1};
    std::normal_distribution<TYPE> normalDist{0, 1};

    std::unique_ptr<TYPE[]> lowerBound, upperBound;
    std::unique_ptr<TYPE[]> population;
    std::unique_ptr<TYPE[]> fitness;
    std::unique_ptr<TYPE[]> bestPosition;
    std::unique_ptr<TYPE[]> convergence;
    std::unique_ptr<TYPE[]> candidate, candidate2, meanGroup, h1, h2, predator;
    std::unique_ptr<int[]> indices;
    TYPE bestScore = std::numeric_limits<TYPE>::max();
    std::size_t curveLength = 0;
    long evaluations = 0;
};

template <std::floating_point TYPE>
HippopotamusOptimization<TYPE>::HippopotamusOptimization(int searchAgents_, int maxIterations_,
                                                         std::span<const TYPE> lb, std::span<const TYPE> ub,
                                                         Objective fitnessFunc, std::uint64_t seed, int logEvery_)
    : searchAgents(searchAgents_), maxIterations(maxIterations_), dim(lb.size()), logEvery(logEvery_),
      fitnessFunction(std::move(fitnessFunc)), gen(seed) {
    if (dim == 0 || ub.size() != dim) throw std::invalid_argument("HO: bounds must be non-empty and the same size");
    if (searchAgents < 2) throw std::invalid_argument("HO: need at least 2 search agents");
    if (maxIterations < 1) throw std::invalid_argument("HO: need at least 1 iteration");

    auto make = [](std::size_t n) { return std::make_unique<TYPE[]>(n); };
    lowerBound = make(dim);
    upperBound = make(dim);
    std::ranges::copy(lb, lowerBound.get());
    std::ranges::copy(ub, upperBound.get());
    population = make(static_cast<std::size_t>(searchAgents) * dim);
    fitness = make(static_cast<std::size_t>(searchAgents));
    bestPosition = make(dim);
    convergence = make(static_cast<std::size_t>(maxIterations));
    candidate = make(dim);
    candidate2 = make(dim);
    meanGroup = make(dim);
    h1 = make(dim);
    h2 = make(dim);
    predator = make(dim);
    indices = std::make_unique<int[]>(static_cast<std::size_t>(searchAgents));
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::boundaryCheck(std::span<TYPE> x) const {
    for (auto j : std::views::iota(std::size_t{0}, dim))
        x[j] = std::isfinite(x[j]) ? std::clamp(x[j], lowerBound[j], upperBound[j]) : upperBound[j];
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::randomPosition(std::span<TYPE> x) {
    for (auto j : std::views::iota(std::size_t{0}, dim))
        x[j] = lowerBound[j] + uniform() * (upperBound[j] - lowerBound[j]);
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::tryReplace(int i, std::span<const TYPE> x) {
    const TYPE f = evaluate(x);
    if (f < fitness[i]) {
        std::ranges::copy(x, row(i).begin());
        fitness[i] = f;
    }
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::updateBest() {
    const std::span<const TYPE> F{fitness.get(), static_cast<std::size_t>(searchAgents)};
    const auto it = std::ranges::min_element(F);
    if (*it < bestScore) {
        bestScore = *it;
        std::ranges::copy(row(static_cast<int>(it - F.begin())), bestPosition.get());
    }
}

template <std::floating_point TYPE>
TYPE HippopotamusOptimization<TYPE>::levy() {
    constexpr TYPE beta = 1.5;
    static const TYPE sigma = std::pow(std::tgamma(1 + beta) * std::sin(pi * beta / 2) /
                                           (std::tgamma((1 + beta) / 2) * beta * std::pow(TYPE(2), (beta - 1) / 2)),
                                       1 / beta);
    const TYPE u = normalDist(gen) * sigma, v = normalDist(gen);
    const TYPE step = u / std::pow(std::max(std::abs(v), TYPE(1e-10)), 1 / beta);
    return TYPE(0.05) * std::clamp(step, TYPE(-1e6), TYPE(1e6));
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::initializePopulation() {
    for (int i : std::views::iota(0, searchAgents)) {
        randomPosition(row(i));
        fitness[i] = evaluate(row(i));
    }
    updateBest();
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::phase1Exploration(int t) {
    const auto D = buffer(bestPosition);
    const TYPE T = std::exp(-static_cast<TYPE>(t) / maxIterations);
    auto xm = buffer(candidate), xfb = buffer(candidate2), MG = buffer(meanGroup);
    const std::span<int> idx{indices.get(), static_cast<std::size_t>(searchAgents)};

    for (int i : std::views::iota(0, searchAgents / 2)) {
        const auto X = row(i);
        const int I1 = integer(1, 2), I2 = integer(1, 2), rho1 = integer(0, 1), rho2 = integer(0, 1);

        const TYPE y1 = uniform();
        for (auto j : std::views::iota(std::size_t{0}, dim)) xm[j] = X[j] + y1 * (D[j] - I1 * X[j]);

        auto fillH = [&](std::span<TYPE> h) {
            const int which = integer(0, 4);
            const TYPE r5 = uniform();
            for (TYPE& v : h) {
                switch (which) {
                    case 0: v = I2 * uniform() + (1 - rho1); break;
                    case 1: v = 2 * uniform() - 1; break;
                    case 2: v = uniform(); break;
                    case 3: v = I1 * uniform() + (1 - rho2); break;
                    default: v = r5; break;
                }
            }
        };
        fillH(buffer(h1));
        fillH(buffer(h2));

        std::ranges::copy(std::views::iota(0, searchAgents), idx.begin());
        std::ranges::shuffle(idx, gen);
        const int group = integer(1, searchAgents);
        std::ranges::fill(MG, TYPE(0));
        for (int g : idx | std::views::take(group)) {
            const auto Xg = row(g);
            for (auto j : std::views::iota(std::size_t{0}, dim)) MG[j] += Xg[j];
        }
        for (TYPE& v : MG) v /= group;

        const TYPE r6 = uniform();
        for (auto j : std::views::iota(std::size_t{0}, dim)) {
            if (T > TYPE(0.6))
                xfb[j] = X[j] + h1[j] * (D[j] - I2 * MG[j]);
            else if (r6 > TYPE(0.5))
                xfb[j] = X[j] + h2[j] * (MG[j] - D[j]);
            else
                xfb[j] = lowerBound[j] + uniform() * (upperBound[j] - lowerBound[j]);
        }
        boundaryCheck(xm);
        boundaryCheck(xfb);
        tryReplace(i, xm);
        tryReplace(i, xfb);
    }
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::phase2Defense() {
    auto P = buffer(predator), xr = buffer(candidate);
    for (int i : std::views::iota(searchAgents / 2, searchAgents)) {
        const auto X = row(i);
        randomPosition(P);
        const TYPE fPredator = evaluate(P);
        const TYPE b = 2 + 2 * uniform(), c = 1 + TYPE(0.5) * uniform(), d = 2 + uniform();
        const TYPE l = -2 * pi + 4 * pi * uniform();
        const TYPE coef = b / (c - d * std::cos(l));
        const bool predatorClose = fPredator < fitness[i];
        for (auto j : std::views::iota(std::size_t{0}, dim)) {
            const TYPE dist = std::abs(P[j] - X[j]);
            xr[j] = levy() * P[j] + coef / (predatorClose ? dist + TYPE(1e-9) : 2 * dist + uniform());
        }
        boundaryCheck(xr);
        tryReplace(i, xr);
    }
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::phase3Exploitation(int t) {
    auto xe = buffer(candidate);
    for (int i : std::views::iota(0, searchAgents)) {
        const auto X = row(i);
        const int scenario = integer(0, 2);
        const TYPE scalar = scenario == 2 ? normalDist(gen) : uniform();
        const TYPE r = uniform();
        for (auto j : std::views::iota(std::size_t{0}, dim)) {
            const TYPE lo = lowerBound[j] / t, hi = upperBound[j] / t;
            const TYPE s = scenario == 0 ? 2 * uniform() - 1 : scalar;
            xe[j] = X[j] + r * (lo + s * (hi - lo));
        }
        boundaryCheck(xe);
        tryReplace(i, xe);
    }
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::optimize() {
    bestScore = std::numeric_limits<TYPE>::max();
    curveLength = 0;
    evaluations = 0;
    initializePopulation();
    for (int t : std::views::iota(1, maxIterations + 1)) {
        phase1Exploration(t);
        phase2Defense();
        phase3Exploitation(t);
        updateBest();
        convergence[curveLength++] = bestScore;
        if (logEvery > 0 && (t % logEvery == 0 || t == maxIterations))
            std::printf("Iteration %d: Best Cost = %.10g (evals = %ld)\n", t, static_cast<double>(bestScore),
                        evaluations);
    }
}

template <std::floating_point TYPE>
void HippopotamusOptimization<TYPE>::displayResults() const {
    std::printf("\n=== Results ===\nBest Score: %.10g\nBest Position: [", static_cast<double>(bestScore));
    for (auto j : std::views::iota(std::size_t{0}, dim))
        std::printf(j + 1 < dim ? "%.6f, " : "%.6f", static_cast<double>(bestPosition[j]));
    std::printf("]\n");
}

#endif
