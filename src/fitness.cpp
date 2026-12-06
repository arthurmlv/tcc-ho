#include "awsfit/fitness.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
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
    const bool capped = cfg_.base_quantile < 1.0;
    auto base = [&](auto hourly_value) {
        std::vector<double> v;
        v.reserve(static_cast<size_t>(t1 - t0));
        for (int t = t0; t < t1; ++t) v.push_back(hourly_value(t));
        const auto k = static_cast<size_t>(std::clamp(cfg_.base_quantile, 0.0, 1.0) * static_cast<double>(v.size() - 1));
        std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(k), v.end());
        return v[k];
    };
    std::vector<double> held(P, 0.0);
    double held_csp = 0;
    if (capped) {
        for (const Commitment& c : fixed_) {
            if (c.instrument == Instrument::CSP) held_csp += c.amount;
            else if (c.instrument == Instrument::RI && c.pool >= 0) held[c.pool] += c.amount;
            else if (c.pool >= 0) {
                const double r = problem_.rate(Instrument::ISP, c.term, c.payment, c.pool);
                if (std::isfinite(r) && r > 0) held[c.pool] += c.amount / r;
            }
        }
    }
    std::vector<double> levels(P, 0.0);
    if (capped)
        for (int p = 0; p < P; ++p) levels[p] = base([&](int t) { return problem_.d(t, p); });
    auto cap = [&](double u, double level) { return capped ? std::min(u, std::max(0.0, level)) : u; };
    constexpr int month_hours = 730;
    auto stable = [&](int p) {
        if (cfg_.stable_months <= 0) return true;
        if (t1 - cfg_.stable_months * month_hours < 0) return false;
        double lo = std::numeric_limits<double>::infinity(), hi = 0;
        for (int k = 1; k <= cfg_.stable_months; ++k) {
            double s = 0;
            for (int t = t1 - k * month_hours; t < t1 - (k - 1) * month_hours; ++t) s += problem_.d(t, p);
            lo = std::min(lo, s);
            hi = std::max(hi, s);
        }
        return hi > 0 && lo >= cfg_.stable_ratio * hi;
    };
    auto pool_term = [&](const std::string& term) {
        return cfg_.pool_terms.empty() || std::find(cfg_.pool_terms.begin(), cfg_.pool_terms.end(), term) != cfg_.pool_terms.end();
    };
    std::vector<char> eligible(P, 0);
    for (int p = 0; p < P; ++p) eligible[p] = (cfg_.pool_share_auto || cfg_.pool_share > 0) && stable(p);
    for (const std::string& term : cfg_.terms) {
        if (cfg_.use_csp) {
            auto csp_value = [&](int t) {
                double s = 0;
                for (int p = 0; p < P; ++p) {
                    const double r = problem_.rate(Instrument::CSP, term, cfg_.payment, p);
                    if (std::isfinite(r)) s += problem_.d(t, p) * r;
                }
                return s;
            };
            const double u = peak(csp_value);
            if (u > 0) {
                double level = 0;
                if (capped) {
                    double held_value = held_csp;
                    for (int p = 0; p < P; ++p) {
                        const double r = problem_.rate(Instrument::CSP, term, cfg_.payment, p);
                        if (std::isfinite(r)) held_value += held[p] * r;
                    }
                    level = base(csp_value) - held_value;
                }
                vars_.push_back({"CSP " + term, Instrument::CSP, term, -1, cap(u, level)});
            }
        }
        if (!pool_term(term)) continue;
        for (int p : pools) {
            if (!eligible[p]) continue;
            const std::string& key = problem_.pools[p].key;
            const double level = levels[p] - held[p];
            const double r_isp = problem_.rate(Instrument::ISP, term, cfg_.payment, p);
            if (cfg_.use_isp && std::isfinite(r_isp)) {
                const double u = peak([&](int t) { return problem_.d(t, p) * r_isp; });
                if (u > 0) vars_.push_back({"ISP " + term + " " + key, Instrument::ISP, term, p, cap(u, level * r_isp)});
            }
            const double r_ri = problem_.rate(Instrument::RI, term, cfg_.payment, p);
            if (cfg_.use_ri && problem_.pools[p].ri_flexible && std::isfinite(r_ri)) {
                const double u = peak([&](int t) { return problem_.d(t, p); });
                if (u > 0) vars_.push_back({"RI " + term + " " + key, Instrument::RI, term, p, cap(u, level)});
            }
        }
    }

    if (capped && !cfg_.terms.empty()) {
        capped_ = true;
        const std::string& ref = cfg_.terms.front();
        auto csp_rate = [&](const std::string& term, int p) {
            const double r = problem_.rate(Instrument::CSP, term, cfg_.payment, p);
            return std::isfinite(r) ? r : 0.0;
        };
        auto base_value = [&](const std::string& term) {
            double s = 0;
            for (int p = 0; p < P; ++p) s += levels[p] * csp_rate(term, p);
            return s;
        };
        const double ref_value = base_value(ref);
        auto to_ref = [&](const std::string& term) {
            const double v = base_value(term);
            return v > 0 ? ref_value / v : 0.0;
        };
        pool_cap_.assign(P, 0.0);
        csp_unit_value_.assign(P, 0.0);
        double held_value = 0;
        for (int p = 0; p < P; ++p) {
            pool_cap_[p] = std::max(0.0, levels[p] - held[p]);
            csp_unit_value_[p] = csp_rate(ref, p);
            held_value += held[p] * csp_unit_value_[p];
        }
        for (const Commitment& c : fixed_)
            if (c.instrument == Instrument::CSP) held_value += c.amount * to_ref(c.term);
        csp_cap_ = std::max(0.0, ref_value - held_value);
        pool_share_ = std::clamp(cfg_.pool_share, 0.0, 1.0);
        if (cfg_.pool_share_auto) {
            double stable_value = 0;
            for (int p = 0; p < P; ++p)
                if (eligible[p]) stable_value += levels[p] * csp_unit_value_[p];
            pool_share_ = ref_value > 0 ? stable_value / ref_value : 0.0;
        }
        unit_factor_.assign(vars_.size(), 0.0);
        csp_value_factor_.assign(vars_.size(), 0.0);
        for (size_t i = 0; i < vars_.size(); ++i) {
            const Variable& v = vars_[i];
            if (v.instrument == Instrument::CSP) csp_value_factor_[i] = to_ref(v.term);
            else if (v.instrument == Instrument::RI) unit_factor_[i] = 1.0;
            else {
                const double r = problem_.rate(Instrument::ISP, v.term, cfg_.payment, v.pool);
                unit_factor_[i] = (std::isfinite(r) && r > 0) ? 1.0 / r : 0.0;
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
    if (capped_) cap_totals(a);
    return a;
}

void CostFitness::cap_totals(std::vector<double>& a) const {
    const size_t off = fixed_.size();
    const size_t P = pool_cap_.size();
    std::vector<double> units(P, 0.0);
    for (size_t i = 0; i < vars_.size(); ++i)
        if (vars_[i].pool >= 0) units[static_cast<size_t>(vars_[i].pool)] += a[off + i] * unit_factor_[i];
    std::vector<double> scale(P, 1.0);
    double pool_value = 0;
    for (size_t p = 0; p < P; ++p) {
        if (units[p] > pool_cap_[p]) scale[p] = units[p] > 0 ? pool_cap_[p] / units[p] : 0.0;
        pool_value += units[p] * scale[p] * csp_unit_value_[p];
    }
    const double pool_limit = pool_share_ * csp_cap_;
    double pool_scale = 1.0;
    if (pool_value > pool_limit) {
        pool_scale = pool_value > 0 ? pool_limit / pool_value : 0.0;
        pool_value = pool_limit;
    }
    double csp_value = 0;
    for (size_t i = 0; i < vars_.size(); ++i) {
        if (vars_[i].pool >= 0) a[off + i] *= scale[static_cast<size_t>(vars_[i].pool)] * pool_scale;
        else csp_value += a[off + i] * csp_value_factor_[i];
    }
    const double allowed = std::max(0.0, csp_cap_ - pool_value);
    if (csp_value > allowed) {
        const double s = csp_value > 0 ? allowed / csp_value : 0.0;
        for (size_t i = 0; i < vars_.size(); ++i)
            if (vars_[i].pool < 0) a[off + i] *= s;
    }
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
