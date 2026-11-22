#ifndef GRASSHOPPER_OPTIMIZATION_H
#define GRASSHOPPER_OPTIMIZATION_H

#include "tcc_ho/Metaheuristic.h"

template <std::floating_point TYPE>
class GrasshopperOptimization : public Metaheuristic<TYPE> {
    using Base = Metaheuristic<TYPE>;

public:
    using typename Base::Objective;

    struct Parameters {
        TYPE cMax = TYPE(1);
        TYPE cMin = TYPE(0.00004);
        TYPE attraction = TYPE(0.5);
        TYPE lengthScale = TYPE(1.5);
        TYPE paddingLower = TYPE(-100);
        TYPE paddingUpper = TYPE(100);
    };

    GrasshopperOptimization(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                            std::span<const TYPE> upperBound, Objective fitnessFunc,
                            std::uint64_t seed = std::random_device{}(), int logEvery = 1, Parameters parameters = {})
        : Base(searchAgents, maxIterations, lowerBound, upperBound, std::move(fitnessFunc), seed, logEvery),
          params(parameters), padded(this->dim % 2 != 0), width(this->dim + (padded ? 1 : 0)) {
        const std::size_t n = static_cast<std::size_t>(searchAgents);
        extended = Base::make(n * width);
        next = Base::make(n * width);
        target = Base::make(width);
        social = Base::make(width);
        low = Base::make(width);
        high = Base::make(width);
        std::ranges::copy(std::span<const TYPE>{this->lowerBounds.get(), this->dim}, low.get());
        std::ranges::copy(std::span<const TYPE>{this->upperBounds.get(), this->dim}, high.get());
        if (padded) {
            low[width - 1] = params.paddingLower;
            high[width - 1] = params.paddingUpper;
        }
    }

    std::string_view name() const override { return "GOA"; }

protected:
    void onLoad() override {
        for (int i : std::views::iota(0, this->searchAgents)) {
            std::ranges::copy(this->agent(i), ext(i).begin());
            if (padded) ext(i)[width - 1] = low[width - 1] + this->uniform() * (high[width - 1] - low[width - 1]);
        }
        if (padded) target[width - 1] = ext(this->bestIndex())[width - 1];
        syncTarget();
    }

    void onReplace(int i) override {
        std::ranges::copy(this->agent(i), ext(i).begin());
    }

    void step(int t) override {
        const int N = this->searchAgents;
        const TYPE c = params.cMax - static_cast<TYPE>(t) * ((params.cMax - params.cMin) / this->maxIterations);
        syncTarget();
        for (int i : std::views::iota(0, N)) {
            const auto Xi = ext(i);
            const std::span<TYPE> S{social.get(), width};
            std::ranges::fill(S, TYPE(0));
            for (std::size_t k = 0; k < width; k += 2) {
                for (int j : std::views::iota(0, N)) {
                    if (j == i) continue;
                    const auto Xj = ext(j);
                    const TYPE d0 = Xj[k] - Xi[k], d1 = Xj[k + 1] - Xi[k + 1];
                    const TYPE dist = std::sqrt(d0 * d0 + d1 * d1);
                    const TYPE eps = std::numeric_limits<TYPE>::epsilon();
                    const TYPE mapped = 2 + std::fmod(dist, TYPE(2));
                    const TYPE s = interaction(mapped);
                    S[k] += (high[k] - low[k]) * c / 2 * s * (d0 / (dist + eps));
                    S[k + 1] += (high[k + 1] - low[k + 1]) * c / 2 * s * (d1 / (dist + eps));
                }
            }
            const auto Xn = nxt(i);
            for (auto k : std::views::iota(std::size_t{0}, width)) Xn[k] = c * S[k] + target[k];
        }
        for (int i : std::views::iota(0, N)) {
            auto Xe = ext(i);
            const auto Xn = nxt(i);
            for (auto k : std::views::iota(std::size_t{0}, width))
                Xe[k] = std::isfinite(Xn[k]) ? std::clamp(Xn[k], low[k], high[k]) : high[k];
            auto X = this->row(i);
            std::ranges::copy(Xe | std::views::take(this->dim), X.begin());
            this->fitness[i] = this->evaluate(X);
            if (this->fitness[i] < this->bestScore) {
                this->bestScore = this->fitness[i];
                std::ranges::copy(X, this->bestPosition.get());
                std::ranges::copy(Xe, target.get());
            }
        }
    }

private:
    TYPE interaction(TYPE r) const {
        return params.attraction * std::exp(-r / params.lengthScale) - std::exp(-r);
    }

    void syncTarget() {
        std::ranges::copy(std::span<const TYPE>{this->bestPosition.get(), this->dim}, target.get());
    }

    std::span<TYPE> ext(int i) { return {extended.get() + static_cast<std::size_t>(i) * width, width}; }
    std::span<TYPE> nxt(int i) { return {next.get() + static_cast<std::size_t>(i) * width, width}; }

    Parameters params;
    bool padded;
    std::size_t width;
    std::unique_ptr<TYPE[]> extended, next, target, social, low, high;
};

#endif
