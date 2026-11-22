#include "awsfit/simulator.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace awsfit {

namespace {

constexpr double kEps = 1e-12;

std::string describe(const Commitment& c, const Problem& pr) {
    return to_string(c.instrument) + " " + c.term + " " + c.payment + " " + (c.pool >= 0 ? pr.pools[c.pool].key : "*");
}

}

Simulator::Simulator(const Problem& problem, std::vector<Commitment> plans)
    : problem_(problem), plans_(std::move(plans)), ri_rate_(plans_.size(), 0.0) {
    std::vector<Pair> isp, csp;
    for (int k = 0; k < static_cast<int>(plans_.size()); ++k) {
        const Commitment& c = plans_[k];
        if (c.instrument != Instrument::CSP && (c.pool < 0 || c.pool >= problem_.P()))
            throw std::runtime_error("commitment needs a pool: " + describe(c, problem_));
        if (c.instrument == Instrument::RI) {
            const double r = problem_.rate(Instrument::RI, c.term, c.payment, c.pool);
            if (!std::isfinite(r)) throw std::runtime_error("RI not offered: " + describe(c, problem_));
            ri_rate_[k] = r;
            ri_plans_.push_back(k);
            continue;
        }
        sp_plans_.push_back(k);
        for (int p = 0; p < problem_.P(); ++p) {
            if (c.instrument == Instrument::ISP) {
                const Pool& home = problem_.pools[c.pool];
                if (problem_.pools[p].family != home.family || problem_.pools[p].region != home.region) continue;
            }
            const double r = problem_.rate(c.instrument, c.term, c.payment, p);
            if (std::isfinite(r) && r > 0) (c.instrument == Instrument::ISP ? isp : csp).push_back({k, p, r});
        }
    }

    auto savings = [this](const Pair& p) { return std::round((1.0 - p.rate / problem_.pools[p.pool].od_rate) * 1e9); };
    auto order = [&](const Pair& a, const Pair& b) {
        const double sa = savings(a), sb = savings(b);
        if (sa != sb) return sa > sb;
        return a.rate < b.rate;
    };
    std::stable_sort(isp.begin(), isp.end(), order);
    std::stable_sort(csp.begin(), csp.end(), order);
    sp_pairs_ = std::move(isp);
    sp_pairs_.insert(sp_pairs_.end(), csp.begin(), csp.end());
}

CostBreakdown Simulator::run(const std::vector<double>& amounts, int t0, int t1, std::vector<HourResult>* hourly) const {
    if (!amounts.empty() && amounts.size() != plans_.size()) throw std::runtime_error("amounts size mismatch");
    if (t1 < 0 || t1 > problem_.T) t1 = problem_.T;
    const int P = problem_.P();
    auto amount = [&](int k) { return amounts.empty() ? plans_[k].amount : amounts[k]; };
    auto active = [&](int k, int t) { return t >= plans_[k].start_hour && t <= plans_[k].end_hour; };

    std::vector<double> resid(P), remaining(plans_.size(), 0.0);
    if (hourly) hourly->assign(std::max(0, t1 - t0), HourResult{});
    CostBreakdown out;
    for (int t = t0; t < t1; ++t) {
        HourResult h;
        const double* d = problem_.row(t);
        for (int p = 0; p < P; ++p) {
            resid[p] = d[p];
            out.od_equivalent += d[p] * problem_.pools[p].od_rate;
        }

        for (int k : ri_plans_) {
            const double a = amount(k);
            if (a <= 0 || !active(k, t)) continue;
            const int p = plans_[k].pool;
            const double covered = std::min(resid[p], a);
            resid[p] -= covered;
            out.ri_units_used += covered;
            out.ri_units_reserved += a;
            out.ri_fee_unused += (a - covered) * ri_rate_[k];
            h.ri_fee += a * ri_rate_[k];
        }

        for (int k : sp_plans_) {
            remaining[k] = active(k, t) ? std::max(0.0, amount(k)) : 0.0;
            h.sp_commitment += remaining[k];
        }
        for (const Pair& pr : sp_pairs_) {
            double& rem = remaining[pr.plan];
            if (rem <= kEps || resid[pr.pool] <= kEps) continue;
            const double units = std::min(resid[pr.pool], rem / pr.rate);
            resid[pr.pool] -= units;
            rem -= units * pr.rate;
            h.sp_used += units * pr.rate;
        }

        for (int p = 0; p < P; ++p) h.on_demand += resid[p] * problem_.pools[p].od_rate;

        out.on_demand += h.on_demand;
        out.ri_fee += h.ri_fee;
        out.sp_commitment += h.sp_commitment;
        out.sp_used += h.sp_used;
        if (hourly) (*hourly)[t - t0] = h;
    }
    return out;
}

}
