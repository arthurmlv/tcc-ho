#ifndef PARTICLE_SWARM_OPTIMIZATION_H
#define PARTICLE_SWARM_OPTIMIZATION_H

#include "tcc_ho/Metaheuristic.h"

template <std::floating_point TYPE>
class ParticleSwarmOptimization : public Metaheuristic<TYPE> {
    using Base = Metaheuristic<TYPE>;

public:
    using typename Base::Objective;

    struct Parameters {
        TYPE constriction = TYPE(0.7298437881283576);
        TYPE cognitive = TYPE(2.05);
        TYPE social = TYPE(2.05);
        TYPE maxVelocityFraction = TYPE(1);
    };

    ParticleSwarmOptimization(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                              std::span<const TYPE> upperBound, Objective fitnessFunc,
                              std::uint64_t seed = std::random_device{}(), int logEvery = 1, Parameters parameters = {})
        : Base(searchAgents, maxIterations, lowerBound, upperBound, std::move(fitnessFunc), seed, logEvery),
          params(parameters) {
        const std::size_t n = static_cast<std::size_t>(searchAgents) * this->dim;
        current = Base::make(n);
        velocity = Base::make(n);
    }

    std::string_view name() const override { return "PSO"; }

protected:
    void onLoad() override {
        std::ranges::copy(this->positions(), current.get());
        std::ranges::fill(std::span<TYPE>{velocity.get(), static_cast<std::size_t>(this->searchAgents) * this->dim}, TYPE(0));
    }

    void onReplace(int i) override {
        std::ranges::copy(this->agent(i), x(i).begin());
        std::ranges::fill(v(i), TYPE(0));
    }

    void step(int) override {
        const auto g = this->buffer(this->bestPosition);
        const TYPE chi = params.constriction;
        for (int i : std::views::iota(0, this->searchAgents)) {
            auto X = x(i), V = v(i);
            const auto P = this->row(i);
            for (auto j : std::views::iota(std::size_t{0}, this->dim)) {
                const TYPE range = this->upperBounds[j] - this->lowerBounds[j];
                const TYPE vmax = params.maxVelocityFraction * range;
                const TYPE r1 = this->uniform(), r2 = this->uniform();
                V[j] = chi * (V[j] + params.cognitive * r1 * (P[j] - X[j]) + params.social * r2 * (g[j] - X[j]));
                V[j] = std::clamp(V[j], -vmax, vmax);
                X[j] += V[j];
                if (X[j] < this->lowerBounds[j] || X[j] > this->upperBounds[j] || !std::isfinite(X[j])) V[j] = 0;
            }
            this->boundaryCheck(X);
            const TYPE f = this->evaluate(X);
            if (f < this->fitness[i]) {
                std::ranges::copy(X, P.begin());
                this->fitness[i] = f;
            }
        }
    }

private:
    std::span<TYPE> x(int i) { return {current.get() + static_cast<std::size_t>(i) * this->dim, this->dim}; }
    std::span<TYPE> v(int i) { return {velocity.get() + static_cast<std::size_t>(i) * this->dim, this->dim}; }

    Parameters params;
    std::unique_ptr<TYPE[]> current, velocity;
};

#endif
