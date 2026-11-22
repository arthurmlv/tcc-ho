#pragma once

#include <limits>
#include <string>
#include <vector>

#include "awsfit/problem.hpp"

namespace awsfit {

struct Commitment {
    std::string id;
    Instrument instrument = Instrument::CSP;
    std::string term = "1yr";
    std::string payment = "All Upfront";
    int pool = -1;
    double amount = 0;
    int start_hour = 0;
    int end_hour = std::numeric_limits<int>::max();
};

struct CostBreakdown {
    double on_demand = 0;
    double ri_fee = 0;
    double sp_commitment = 0;
    double sp_used = 0;
    double ri_fee_unused = 0;
    double ri_units_used = 0;
    double ri_units_reserved = 0;
    double od_equivalent = 0;

    double total() const { return on_demand + ri_fee + sp_commitment; }
    double sp_unused() const { return sp_commitment - sp_used; }

    double waste() const { return ri_fee_unused + sp_unused(); }

    double savings() const { return od_equivalent - total(); }

    double gross_savings() const { return savings() + waste(); }
};

struct HourResult {
    double on_demand = 0, ri_fee = 0, sp_commitment = 0, sp_used = 0;
};

class Simulator {
public:

    Simulator(const Problem& problem, std::vector<Commitment> plans);

    const std::vector<Commitment>& plans() const { return plans_; }

    CostBreakdown run(const std::vector<double>& amounts = {}, int t0 = 0, int t1 = -1,
                      std::vector<HourResult>* hourly = nullptr) const;

private:
    struct Pair {
        int plan;
        int pool;
        double rate;
    };
    const Problem& problem_;
    std::vector<Commitment> plans_;
    std::vector<double> ri_rate_;
    std::vector<int> ri_plans_;
    std::vector<int> sp_plans_;
    std::vector<Pair> sp_pairs_;
};

}
