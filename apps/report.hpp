#pragma once

#include <cstdio>
#include <string>

#include "args.hpp"
#include "awsfit/fitness.hpp"

inline void print_breakdown(const std::string& title, const awsfit::CostBreakdown& b) {
    std::printf("%s\n", title.c_str());
    std::printf("  On-Demand equivalent (no commitments) %14.2f\n", b.od_equivalent);
    std::printf("  On-Demand (uncovered usage)           %14.2f\n", b.on_demand);
    std::printf("  RI fees (amortized)                   %14.2f   utilization %6.2f%%\n", b.ri_fee,
                b.ri_units_reserved > 0 ? 100.0 * b.ri_units_used / b.ri_units_reserved : 0.0);
    std::printf("  SP commitment                         %14.2f   utilization %6.2f%%  (unused %.2f)\n", b.sp_commitment,
                b.sp_commitment > 0 ? 100.0 * b.sp_used / b.sp_commitment : 0.0, b.sp_unused());
    std::printf("  Total (list price, before EDP)        %14.2f   savings %6.2f%%\n", b.total(),
                b.od_equivalent > 0 ? 100.0 * b.savings() / b.od_equivalent : 0.0);
    const double committed = b.ri_fee + b.sp_commitment;
    std::printf("  Gross savings on covered usage        %14.2f\n", b.gross_savings());
    std::printf("  Waste (unused RI + SP commitment)     %14.2f   %6.2f%% of the commitment spend\n", b.waste(),
                committed > 0 ? 100.0 * b.waste() / committed : 0.0);
    std::printf("  Net savings = gross - waste           %14.2f\n", b.savings());
}

inline awsfit::FitnessConfig edp_from_args(const Args& a, awsfit::FitnessConfig cfg) {
    cfg.edp_discount = a.num("edp-discount", cfg.edp_discount);
    cfg.edp_commitment = a.num("edp-commitment", cfg.edp_commitment);
    cfg.other_spend = a.num("other-spend", cfg.other_spend);
    cfg.marketplace_spend = a.num("marketplace-spend", cfg.marketplace_spend);
    cfg.marketplace_cap = a.num("marketplace-cap", cfg.marketplace_cap);
    cfg.t0 = a.integer("t0", cfg.t0);
    cfg.t1 = a.integer("t1", cfg.t1);
    return cfg;
}
