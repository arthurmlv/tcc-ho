#ifndef METAHEURISTIC_H
#define METAHEURISTIC_H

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
#include <string_view>

template <std::floating_point TYPE>
class Metaheuristic {
public:
    using Objective = std::function<TYPE(std::span<const TYPE>)>;

    Metaheuristic(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                  std::span<const TYPE> upperBound, Objective fitnessFunc, std::uint64_t seed, int logEvery)
        : searchAgents(searchAgents), maxIterations(maxIterations), dim(lowerBound.size()), logEvery(logEvery),
          fitnessFunction(std::move(fitnessFunc)), gen(seed) {
        if (dim == 0 || upperBound.size() != dim)
            throw std::invalid_argument("bounds must be non-empty and the same size");
        if (searchAgents < 2) throw std::invalid_argument("need at least 2 search agents");
        if (maxIterations < 1) throw std::invalid_argument("need at least 1 iteration");
        lowerBounds = make(dim);
        upperBounds = make(dim);
        std::ranges::copy(lowerBound, lowerBounds.get());
        std::ranges::copy(upperBound, upperBounds.get());
        population = make(static_cast<std::size_t>(searchAgents) * dim);
        fitness = make(static_cast<std::size_t>(searchAgents));
        bestPosition = make(dim);
        convergence = make(static_cast<std::size_t>(maxIterations));
    }

    virtual ~Metaheuristic() = default;
    Metaheuristic(const Metaheuristic&) = delete;
    Metaheuristic& operator=(const Metaheuristic&) = delete;

    virtual std::string_view name() const = 0;
    virtual long evaluationsPerIteration() const { return searchAgents; }

    void initialize() {
        for (int i : std::views::iota(0, searchAgents)) {
            randomPosition(row(i));
            fitness[i] = evaluate(row(i));
        }
        resetBest();
        onLoad();
    }

    void load(std::span<const TYPE> positions, std::span<const TYPE> values) {
        if (positions.size() != static_cast<std::size_t>(searchAgents) * dim ||
            values.size() != static_cast<std::size_t>(searchAgents))
            throw std::invalid_argument("population size mismatch");
        std::ranges::copy(positions, population.get());
        std::ranges::copy(values, fitness.get());
        resetBest();
        onLoad();
    }

    void replace(int i, std::span<const TYPE> position, TYPE value) {
        std::ranges::copy(position, row(i).begin());
        fitness[i] = value;
        if (value < bestScore) {
            bestScore = value;
            std::ranges::copy(position, bestPosition.get());
        }
        onReplace(i);
    }

    void iterate(int t) {
        step(t);
        updateBest();
        if (curveLength < static_cast<std::size_t>(maxIterations)) convergence[curveLength++] = bestScore;
        if (logEvery > 0 && (t % logEvery == 0 || t == maxIterations))
            std::printf("%.*s iteration %d: best = %.10g (evals = %ld)\n", static_cast<int>(name().size()),
                        name().data(), t, static_cast<double>(bestScore), evaluations);
    }

    void optimize() {
        curveLength = 0;
        evaluations = 0;
        initialize();
        for (int t : std::views::iota(1, maxIterations + 1)) iterate(t);
    }

    TYPE getBestScore() const { return bestScore; }
    std::span<const TYPE> getBestPosition() const { return {bestPosition.get(), dim}; }
    std::span<const TYPE> getConvergenceCurve() const { return {convergence.get(), curveLength}; }
    long getEvaluations() const { return evaluations; }
    int agents() const { return searchAgents; }
    int iterations() const { return maxIterations; }
    std::size_t dimension() const { return dim; }
    std::span<const TYPE> positions() const {
        return {population.get(), static_cast<std::size_t>(searchAgents) * dim};
    }
    std::span<const TYPE> fitnessValues() const { return {fitness.get(), static_cast<std::size_t>(searchAgents)}; }
    std::span<const TYPE> agent(int i) const { return {population.get() + static_cast<std::size_t>(i) * dim, dim}; }

    void displayResults() const {
        std::printf("\n=== Results ===\nBest Score: %.10g\nBest Position: [", static_cast<double>(bestScore));
        for (auto j : std::views::iota(std::size_t{0}, dim))
            std::printf(j + 1 < dim ? "%.6f, " : "%.6f", static_cast<double>(bestPosition[j]));
        std::printf("]\n");
    }

protected:
    static constexpr TYPE pi = std::numbers::pi_v<TYPE>;

    virtual void step(int t) = 0;
    virtual void onLoad() {}
    virtual void onReplace(int) {}

    static std::unique_ptr<TYPE[]> make(std::size_t n) { return std::make_unique<TYPE[]>(n); }
    std::span<TYPE> row(int i) { return {population.get() + static_cast<std::size_t>(i) * dim, dim}; }
    std::span<TYPE> buffer(const std::unique_ptr<TYPE[]>& p) const { return {p.get(), dim}; }

    TYPE uniform() { return uniformDist(gen); }
    TYPE normal() { return normalDist(gen); }
    int integer(int a, int b) { return std::uniform_int_distribution<int>(a, b)(gen); }

    TYPE evaluate(std::span<const TYPE> x) {
        ++evaluations;
        return fitnessFunction(x);
    }

    void boundaryCheck(std::span<TYPE> x) const {
        for (auto j : std::views::iota(std::size_t{0}, dim))
            x[j] = std::isfinite(x[j]) ? std::clamp(x[j], lowerBounds[j], upperBounds[j]) : upperBounds[j];
    }

    void randomPosition(std::span<TYPE> x) {
        for (auto j : std::views::iota(std::size_t{0}, dim))
            x[j] = lowerBounds[j] + uniform() * (upperBounds[j] - lowerBounds[j]);
    }

    void tryReplace(int i, std::span<const TYPE> candidate) {
        const TYPE f = evaluate(candidate);
        if (f < fitness[i]) {
            std::ranges::copy(candidate, row(i).begin());
            fitness[i] = f;
        }
    }

    int bestIndex() const {
        const std::span<const TYPE> F{fitness.get(), static_cast<std::size_t>(searchAgents)};
        return static_cast<int>(std::ranges::min_element(F) - F.begin());
    }

    void updateBest() {
        const int b = bestIndex();
        if (fitness[b] < bestScore) {
            bestScore = fitness[b];
            std::ranges::copy(row(b), bestPosition.get());
        }
    }

    void resetBest() {
        bestScore = std::numeric_limits<TYPE>::max();
        updateBest();
    }

    int searchAgents;
    int maxIterations;
    std::size_t dim;
    int logEvery;
    Objective fitnessFunction;

    std::mt19937_64 gen;
    std::uniform_real_distribution<TYPE> uniformDist{0, 1};
    std::normal_distribution<TYPE> normalDist{0, 1};

    std::unique_ptr<TYPE[]> lowerBounds, upperBounds;
    std::unique_ptr<TYPE[]> population;
    std::unique_ptr<TYPE[]> fitness;
    std::unique_ptr<TYPE[]> bestPosition;
    std::unique_ptr<TYPE[]> convergence;
    TYPE bestScore = std::numeric_limits<TYPE>::max();
    std::size_t curveLength = 0;
    long evaluations = 0;
};

#endif
