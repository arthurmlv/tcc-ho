#pragma once

#include <atomic>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "awsfit/simulator.hpp"

namespace awsfit {

struct FitnessConfig {

    std::vector<std::string> terms = {"1yr", "3yr"};
    std::string payment = "All Upfront";
    bool use_csp = true;
    bool use_isp = true;
    bool use_ri = true;
    int max_pools = 0;
    double ri_granularity = 0.0;
    double base_quantile = 1.0;
    double pool_share = 1.0;
    bool pool_share_auto = false;
    std::vector<std::string> pool_terms;
    int stable_months = 0;
    double stable_ratio = 0.9;

    int t0 = 0;
    int t1 = -1;

    double edp_discount = 0.0;
    double edp_commitment = 0.0;
    double other_spend = 0.0;
    double marketplace_spend = 0.0;
    double marketplace_cap = 0.12;
};

struct Variable {
    std::string name;
    Instrument instrument;
    std::string term;
    int pool;
    double upper;
};

class CostFitness {
public:

    CostFitness(const Problem& problem, FitnessConfig config, std::vector<Commitment> fixed = {});

    size_t dim() const { return vars_.size(); }
    const std::vector<Variable>& variables() const { return vars_; }
    const FitnessConfig& config() const { return cfg_; }

    double operator()(const std::vector<double>& x) const { return evaluate(x); }
    double evaluate(std::span<const double> x) const;

    CostBreakdown breakdown(const std::vector<double>& x) const;
    double objective(const CostBreakdown& b) const;
    double edp_shortfall(const CostBreakdown& b) const;
    std::vector<Commitment> decode(const std::vector<double>& x) const;
    long evaluations() const { return evals_.load(); }

private:
    std::vector<double> amounts(std::span<const double> x) const;
    CostBreakdown simulate(std::span<const double> x) const;

    const Problem& problem_;
    FitnessConfig cfg_;
    std::vector<Variable> vars_;
    std::vector<Commitment> fixed_;
    std::unique_ptr<Simulator> sim_;
    mutable std::atomic<long> evals_{0};

    void cap_totals(std::vector<double>& a) const;
    bool capped_ = false;
    std::vector<double> pool_cap_;
    std::vector<double> unit_factor_;
    std::vector<double> csp_value_factor_;
    std::vector<double> csp_unit_value_;
    double csp_cap_ = 0;
    double pool_share_ = 1.0;

public:
    double pool_share() const { return pool_share_; }
};

}
