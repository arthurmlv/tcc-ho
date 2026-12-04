#ifndef DIFFERENTIAL_EVOLUTION_H
#define DIFFERENTIAL_EVOLUTION_H

#include "tcc_ho/Metaheuristic.h"

template <std::floating_point TYPE>
class DifferentialEvolution : public Metaheuristic<TYPE> {
    using Base = Metaheuristic<TYPE>;

public:
    using typename Base::Objective;

    struct Parameters {
        TYPE scale = TYPE(0.5);
        TYPE crossover = TYPE(0.9);
    };

    DifferentialEvolution(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                          std::span<const TYPE> upperBound, Objective fitnessFunc,
                          std::uint64_t seed = std::random_device{}(), int logEvery = 1, Parameters parameters = {})
        : Base(std::max(searchAgents, 4), maxIterations, lowerBound, upperBound, std::move(fitnessFunc), seed, logEvery),
          params(parameters) {
        next = Base::make(static_cast<std::size_t>(this->searchAgents) * this->dim);
        nextFitness = Base::make(static_cast<std::size_t>(this->searchAgents));
        trial = Base::make(this->dim);
    }

    std::string_view name() const override { return "DE"; }
    long evaluationsPerIteration() const override { return this->searchAgents; }

protected:
    void step(int) override {
        const int N = this->searchAgents;
        const std::size_t dim = this->dim;
        const std::span<TYPE> u{trial.get(), dim};
        for (int i : std::views::iota(0, N)) {
            int r1, r2, r3;
            do r1 = this->integer(0, N - 1); while (r1 == i);
            do r2 = this->integer(0, N - 1); while (r2 == i || r2 == r1);
            do r3 = this->integer(0, N - 1); while (r3 == i || r3 == r1 || r3 == r2);
            const auto a = this->row(r1), b = this->row(r2), c = this->row(r3), x = this->row(i);
            const auto forced = static_cast<std::size_t>(this->integer(0, static_cast<int>(dim) - 1));
            for (auto j : std::views::iota(std::size_t{0}, dim))
                u[j] = (j == forced || this->uniform() < params.crossover) ? a[j] + params.scale * (b[j] - c[j]) : x[j];
            this->boundaryCheck(u);
            const TYPE f = this->evaluate(u);
            const std::span<TYPE> target{next.get() + static_cast<std::size_t>(i) * dim, dim};
            if (f <= this->fitness[i]) {
                std::ranges::copy(u, target.begin());
                nextFitness[i] = f;
            } else {
                std::ranges::copy(x, target.begin());
                nextFitness[i] = this->fitness[i];
            }
        }
        std::ranges::copy(std::span<const TYPE>{next.get(), static_cast<std::size_t>(N) * dim}, this->population.get());
        std::ranges::copy(std::span<const TYPE>{nextFitness.get(), static_cast<std::size_t>(N)}, this->fitness.get());
    }

private:
    Parameters params;
    std::unique_ptr<TYPE[]> next, nextFitness, trial;
};

#endif
