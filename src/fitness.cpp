#include "awsfit/fitness.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace awsfit {

CostFitness::CostFitness(const Problem& problem, FitnessConfig config, std::vector<Commitment> fixed)
    : problem_(problem), cfg_(std::move(config)), fixed_(std::move(fixed)) {
    const int t0 = cfg_.t0;
    const int t1 = (cfg_.t1 < 0 || cfg_.t1 > problem_.T) ? problem_.T : cfg_.t1;
    if (t0 < 0 || t0 >= t1) throw std::runtime_error("empty simulation window");
    const int P = problem_.P();

    std::vector<int> pools(P);
    std::iota(pools.begin(), pools.end(), 0);
    std::stable_sort(pools.begin(), pools.end(),
                     [&](int a, int b) { return problem_.pools[a].month_od_eq > problem_.pools[b].month_od_eq; });
    if (cfg_.max_pools > 0 && cfg_.max_pools < P) pools.resize(cfg_.max_pools);

    auto peak = [&](auto hourly_value) {
        double m = 0;
        for (int t = t0; t < t1; ++t) m = std::max(m, hourly_value(t));
        return m;
    };
    for (const std::string& term : cfg_.terms) {
        if (cfg_.use_csp) {
            const double u = peak([&](int t) {
                double s = 0;
                for (int p = 0; p < P; ++p) {
                    const double r = problem_.rate(Instrument::CSP, term, cfg_.payment, p);
                    if (std::isfinite(r)) s += problem_.d(t, p) * r;
                }
                return s;
            });
            if (u > 0) vars_.push_back({"CSP " + term, Instrument::CSP, term, -1, u});
        }
        for (int p : pools) {
            const std::string& key = problem_.pools[p].key;
            const double r_isp = problem_.rate(Instrument::ISP, term, cfg_.payment, p);
            if (cfg_.use_isp && std::isfinite(r_isp)) {
                const double u = peak([&](int t) { return problem_.d(t, p) * r_isp; });
                if (u > 0) vars_.push_back({"ISP " + term + " " + key, Instrument::ISP, term, p, u});
            }
            const double r_ri = problem_.rate(Instrument::RI, term, cfg_.payment, p);
            if (cfg_.use_ri && problem_.pools[p].ri_flexible && std::isfinite(r_ri)) {
                const double u = peak([&](int t) { return problem_.d(t, p); });
                if (u > 0) vars_.push_back({"RI " + term + " " + key, Instrument::RI, term, p, u});
            }
        }
    }

    std::vector<Commitment> plans = fixed_;
    for (const Variable& v : vars_) {
        Commitment c;
        c.id = v.name;
        c.instrument = v.instrument;
        c.term = v.term;
        c.payment = cfg_.payment;
        c.pool = v.pool;
        plans.push_back(c);
    }
    sim_ = std::make_unique<Simulator>(problem_, std::move(plans));
}

std::vector<double> CostFitness::amounts(std::span<const double> x) const {
    if (x.size() != vars_.size()) throw std::runtime_error("fitness: wrong dimension");
    std::vector<double> a;
    a.reserve(fixed_.size() + vars_.size());
    for (const Commitment& c : fixed_) a.push_back(c.amount);
    for (size_t i = 0; i < vars_.size(); ++i) {
        double v = std::clamp(x[i], 0.0, 1.0) * vars_[i].upper;
        if (vars_[i].instrument == Instrument::RI && cfg_.ri_granularity > 0)
            v = std::round(v / cfg_.ri_granularity) * cfg_.ri_granularity;
        a.push_back(v);
    }
    return a;
}

CostBreakdown CostFitness::simulate(std::span<const double> x) const { return sim_->run(amounts(x), cfg_.t0, cfg_.t1); }

CostBreakdown CostFitness::breakdown(const std::vector<double>& x) const { return simulate(x); }

double CostFitness::edp_shortfall(const CostBreakdown& b) const {
    if (cfg_.edp_commitment <= 0) return 0.0;
    const double counted = (1.0 - cfg_.edp_discount) * (b.total() + cfg_.other_spend) +
                           std::min(cfg_.marketplace_spend, cfg_.marketplace_cap * cfg_.edp_commitment);
    return std::max(0.0, cfg_.edp_commitment - counted);
}

double CostFitness::objective(const CostBreakdown& b) const {
    return (1.0 - cfg_.edp_discount) * b.total() + edp_shortfall(b);
}

double CostFitness::evaluate(std::span<const double> x) const {
    ++evals_;
    return objective(simulate(x));
}

std::vector<Commitment> CostFitness::decode(const std::vector<double>& x) const {
    const std::vector<double> a = amounts(x);
    std::vector<Commitment> out;
    for (size_t i = 0; i < vars_.size(); ++i) {
        Commitment c = sim_->plans()[fixed_.size() + i];
        c.amount = a[fixed_.size() + i];
        if (c.amount > 0) out.push_back(c);
    }
    return out;
}

}
