#ifndef GENETIC_ALGORITHM_H
#define GENETIC_ALGORITHM_H

#include "tcc_ho/Metaheuristic.h"

template <std::floating_point TYPE>
class GeneticAlgorithm : public Metaheuristic<TYPE> {
    using Base = Metaheuristic<TYPE>;

public:
    using typename Base::Objective;

    struct Parameters {
        TYPE crossoverProbability = TYPE(0.9);
        TYPE crossoverIndex = TYPE(20);
        TYPE mutationIndex = TYPE(20);
        TYPE mutationProbability = TYPE(-1);
        int tournamentSize = 2;
        int elites = 1;
    };

    GeneticAlgorithm(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                     std::span<const TYPE> upperBound, Objective fitnessFunc,
                     std::uint64_t seed = std::random_device{}(), int logEvery = 1, Parameters parameters = {})
        : Base(searchAgents, maxIterations, lowerBound, upperBound, std::move(fitnessFunc), seed, logEvery),
          params(parameters) {
        if (params.mutationProbability < 0) params.mutationProbability = TYPE(1) / static_cast<TYPE>(this->dim);
        params.elites = std::clamp(params.elites, 0, searchAgents - 1);
        offspring = Base::make(static_cast<std::size_t>(searchAgents) * this->dim);
        offspringFitness = Base::make(static_cast<std::size_t>(searchAgents));
        order = std::make_unique<int[]>(static_cast<std::size_t>(searchAgents));
    }

    std::string_view name() const override { return "GA"; }
    long evaluationsPerIteration() const override { return this->searchAgents - params.elites; }

protected:
    void step(int) override {
        const int N = this->searchAgents;
        const std::size_t dim = this->dim;
        auto child = [&](int k) { return std::span<TYPE>{offspring.get() + static_cast<std::size_t>(k) * dim, dim}; };

        const std::span<int> rank{order.get(), static_cast<std::size_t>(N)};
        std::ranges::copy(std::views::iota(0, N), rank.begin());
        std::ranges::partial_sort(rank, rank.begin() + params.elites,
                                  [&](int a, int b) { return this->fitness[a] < this->fitness[b]; });
        for (int e : std::views::iota(0, params.elites)) {
            std::ranges::copy(this->row(rank[e]), child(e).begin());
            offspringFitness[e] = this->fitness[rank[e]];
        }

        for (int k = params.elites; k < N; k += 2) {
            const auto p1 = this->row(tournament()), p2 = this->row(tournament());
            auto c1 = child(k);
            const bool pair = k + 1 < N;
            auto c2 = pair ? child(k + 1) : std::span<TYPE>{};
            std::ranges::copy(p1, c1.begin());
            if (pair) std::ranges::copy(p2, c2.begin());
            if (this->uniform() <= params.crossoverProbability) simulatedBinaryCrossover(p1, p2, c1, c2);
            for (auto c : {c1, c2}) {
                if (c.empty()) continue;
                polynomialMutation(c);
                this->boundaryCheck(c);
            }
            offspringFitness[k] = this->evaluate(c1);
            if (pair) offspringFitness[k + 1] = this->evaluate(c2);
        }

        std::ranges::copy(std::span<const TYPE>{offspring.get(), static_cast<std::size_t>(N) * dim}, this->population.get());
        std::ranges::copy(std::span<const TYPE>{offspringFitness.get(), static_cast<std::size_t>(N)}, this->fitness.get());
    }

private:
    int tournament() {
        int best = this->integer(0, this->searchAgents - 1);
        for (int k = 1; k < params.tournamentSize; ++k) {
            const int c = this->integer(0, this->searchAgents - 1);
            if (this->fitness[c] < this->fitness[best]) best = c;
        }
        return best;
    }

    void simulatedBinaryCrossover(std::span<const TYPE> p1, std::span<const TYPE> p2, std::span<TYPE> c1,
                                  std::span<TYPE> c2) {
        const TYPE eta = params.crossoverIndex;
        for (auto j : std::views::iota(std::size_t{0}, this->dim)) {
            if (this->uniform() > TYPE(0.5) || std::abs(p1[j] - p2[j]) < TYPE(1e-14)) continue;
            const TYPE u = this->uniform();
            const TYPE beta = u <= TYPE(0.5) ? std::pow(2 * u, 1 / (eta + 1)) : std::pow(1 / (2 * (1 - u)), 1 / (eta + 1));
            const TYPE mean = (p1[j] + p2[j]) / 2, half = (p2[j] - p1[j]) / 2;
            c1[j] = mean - beta * half;
            if (!c2.empty()) c2[j] = mean + beta * half;
        }
    }

    void polynomialMutation(std::span<TYPE> x) {
        const TYPE eta = params.mutationIndex;
        for (auto j : std::views::iota(std::size_t{0}, this->dim)) {
            if (this->uniform() > params.mutationProbability) continue;
            const TYPE u = this->uniform();
            const TYPE delta = u < TYPE(0.5) ? std::pow(2 * u, 1 / (eta + 1)) - 1 : 1 - std::pow(2 * (1 - u), 1 / (eta + 1));
            x[j] += delta * (this->upperBounds[j] - this->lowerBounds[j]);
        }
    }

    Parameters params;
    std::unique_ptr<TYPE[]> offspring, offspringFitness;
    std::unique_ptr<int[]> order;
};

#endif
