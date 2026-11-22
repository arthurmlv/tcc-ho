#ifndef HIPPOPOTAMUS_OPTIMIZATION_H
#define HIPPOPOTAMUS_OPTIMIZATION_H

#include "tcc_ho/Metaheuristic.h"

template <std::floating_point TYPE>
class HippopotamusOptimization : public Metaheuristic<TYPE> {
    using Base = Metaheuristic<TYPE>;

public:
    using typename Base::Objective;

    HippopotamusOptimization(int searchAgents, int maxIterations, std::span<const TYPE> lowerBound,
                             std::span<const TYPE> upperBound, Objective fitnessFunc,
                             std::uint64_t seed = std::random_device{}(), int logEvery = 1)
        : Base(searchAgents, maxIterations, lowerBound, upperBound, std::move(fitnessFunc), seed, logEvery) {
        candidate = Base::make(this->dim);
        candidate2 = Base::make(this->dim);
        meanGroup = Base::make(this->dim);
        h1 = Base::make(this->dim);
        h2 = Base::make(this->dim);
        predator = Base::make(this->dim);
        indices = std::make_unique<int[]>(static_cast<std::size_t>(searchAgents));
    }

    std::string_view name() const override { return "HO"; }
    long evaluationsPerIteration() const override { return 3L * this->searchAgents; }

protected:
    void step(int t) override {
        phase1Exploration(t);
        phase2Defense();
        phase3Exploitation(t);
    }

private:
    using Base::pi;

    TYPE levy() {
        constexpr TYPE beta = 1.5;
        static const TYPE sigma = std::pow(std::tgamma(1 + beta) * std::sin(pi * beta / 2) /
                                               (std::tgamma((1 + beta) / 2) * beta * std::pow(TYPE(2), (beta - 1) / 2)),
                                           1 / beta);
        const TYPE u = this->normal() * sigma, v = this->normal();
        const TYPE s = u / std::pow(std::max(std::abs(v), TYPE(1e-10)), 1 / beta);
        return TYPE(0.05) * std::clamp(s, TYPE(-1e6), TYPE(1e6));
    }

    void phase1Exploration(int t) {
        const std::size_t dim = this->dim;
        const int N = this->searchAgents;
        const auto D = this->buffer(this->bestPosition);
        const TYPE T = std::exp(-static_cast<TYPE>(t) / this->maxIterations);
        auto xm = this->buffer(candidate), xfb = this->buffer(candidate2), MG = this->buffer(meanGroup);
        const std::span<int> idx{indices.get(), static_cast<std::size_t>(N)};

        for (int i : std::views::iota(0, N / 2)) {
            const auto X = this->row(i);
            const int I1 = this->integer(1, 2), I2 = this->integer(1, 2);
            const int rho1 = this->integer(0, 1), rho2 = this->integer(0, 1);

            const TYPE y1 = this->uniform();
            for (auto j : std::views::iota(std::size_t{0}, dim)) xm[j] = X[j] + y1 * (D[j] - I1 * X[j]);

            auto fillH = [&](std::span<TYPE> h) {
                const int which = this->integer(0, 4);
                const TYPE r5 = this->uniform();
                for (TYPE& v : h) {
                    switch (which) {
                        case 0: v = I2 * this->uniform() + (1 - rho1); break;
                        case 1: v = 2 * this->uniform() - 1; break;
                        case 2: v = this->uniform(); break;
                        case 3: v = I1 * this->uniform() + (1 - rho2); break;
                        default: v = r5; break;
                    }
                }
            };
            fillH(this->buffer(h1));
            fillH(this->buffer(h2));

            std::ranges::copy(std::views::iota(0, N), idx.begin());
            std::ranges::shuffle(idx, this->gen);
            const int group = this->integer(1, N);
            std::ranges::fill(MG, TYPE(0));
            for (int g : idx | std::views::take(group)) {
                const auto Xg = this->row(g);
                for (auto j : std::views::iota(std::size_t{0}, dim)) MG[j] += Xg[j];
            }
            for (TYPE& v : MG) v /= group;

            const TYPE r6 = this->uniform();
            for (auto j : std::views::iota(std::size_t{0}, dim)) {
                if (T > TYPE(0.6))
                    xfb[j] = X[j] + h1[j] * (D[j] - I2 * MG[j]);
                else if (r6 > TYPE(0.5))
                    xfb[j] = X[j] + h2[j] * (MG[j] - D[j]);
                else
                    xfb[j] = this->lowerBounds[j] + this->uniform() * (this->upperBounds[j] - this->lowerBounds[j]);
            }
            this->boundaryCheck(xm);
            this->boundaryCheck(xfb);
            this->tryReplace(i, xm);
            this->tryReplace(i, xfb);
        }
    }

    void phase2Defense() {
        const std::size_t dim = this->dim;
        auto P = this->buffer(predator), xr = this->buffer(candidate);
        for (int i : std::views::iota(this->searchAgents / 2, this->searchAgents)) {
            const auto X = this->row(i);
            this->randomPosition(P);
            const TYPE fPredator = this->evaluate(P);
            const TYPE b = 2 + 2 * this->uniform(), c = 1 + TYPE(0.5) * this->uniform(), d = 2 + this->uniform();
            const TYPE l = -2 * pi + 4 * pi * this->uniform();
            const TYPE coef = b / (c - d * std::cos(l));
            const bool predatorClose = fPredator < this->fitness[i];
            for (auto j : std::views::iota(std::size_t{0}, dim)) {
                const TYPE dist = std::abs(P[j] - X[j]);
                xr[j] = levy() * P[j] + coef / (predatorClose ? dist + TYPE(1e-9) : 2 * dist + this->uniform());
            }
            this->boundaryCheck(xr);
            this->tryReplace(i, xr);
        }
    }

    void phase3Exploitation(int t) {
        const std::size_t dim = this->dim;
        auto xe = this->buffer(candidate);
        for (int i : std::views::iota(0, this->searchAgents)) {
            const auto X = this->row(i);
            const int scenario = this->integer(0, 2);
            const TYPE scalar = scenario == 2 ? this->normal() : this->uniform();
            const TYPE r = this->uniform();
            for (auto j : std::views::iota(std::size_t{0}, dim)) {
                const TYPE lo = this->lowerBounds[j] / t, hi = this->upperBounds[j] / t;
                const TYPE s = scenario == 0 ? 2 * this->uniform() - 1 : scalar;
                xe[j] = X[j] + r * (lo + s * (hi - lo));
            }
            this->boundaryCheck(xe);
            this->tryReplace(i, xe);
        }
    }

    std::unique_ptr<TYPE[]> candidate, candidate2, meanGroup, h1, h2, predator;
    std::unique_ptr<int[]> indices;
};

#endif
