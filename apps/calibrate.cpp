#include <cmath>
#include <cstdio>
#include <fstream>

#include "args.hpp"
#include "awsfit/contract.hpp"
#include "awsfit/csv.hpp"
#include "report.hpp"

using namespace awsfit;

int main(int argc, char** argv) try {
    Args a(argc, argv);
    const std::string in = a.str("inputs", "data/anon_inputs");
    const std::string out = a.str("out", "results");
    Problem pr = Problem::load(in);
    std::vector<Commitment> contract = load_contract(in + "/existing.csv", pr);
    Simulator sim(pr, contract);
    std::vector<HourResult> hourly;
    const CostBreakdown b = sim.run({}, 0, -1, &hourly);

    CsvTable act(in + "/actual_hourly.csv");
    double od_eq = 0, od = 0, ri = 0, sp = 0, mae = 0, max_err = 0, sum_sq = 0;
    std::ofstream csv(out + "/calibration_hourly.csv");
    csv << "hour,timestamp,od_sim,od_billed,sp_used_sim,sp_used_billed,sp_unused_sim\n";
    for (int t = 0; t < pr.T; ++t) {
        od_eq += act.num(t, "od_eq");
        od += act.num(t, "od_cost");
        ri += act.num(t, "ri_cost");
        sp += act.num(t, "sp_cost");
        const double err = hourly[t].on_demand - act.num(t, "od_cost");
        mae += std::fabs(err) / pr.T;
        sum_sq += err * err;
        max_err = std::max(max_err, std::fabs(err));
        csv << t << ',' << act.at(t, "timestamp") << ',' << hourly[t].on_demand << ',' << act.num(t, "od_cost") << ','
            << hourly[t].sp_used << ',' << act.num(t, "sp_cost") << ',' << hourly[t].sp_commitment - hourly[t].sp_used << '\n';
    }

    std::printf("Calibration: %zu commitments replayed over %d hours, %d pools\n\n", contract.size(), pr.T, pr.P());
    std::printf("%-34s %14s %14s %9s\n", "", "simulated", "billed", "diff");
    auto line = [](const char* name, double s, double r) {
        std::printf("%-34s %14.2f %14.2f %8.2f%%\n", name, s, r, r != 0 ? 100.0 * (s - r) / r : 0.0);
    };
    line("On-Demand equivalent", b.od_equivalent, od_eq);
    line("On-Demand cost", b.on_demand, od);
    line("RI fees (amortized)", b.ri_fee, ri);
    line("SP commitment used", b.sp_used, sp);
    line("Billed (OD + RI + SP used)", b.on_demand + b.ri_fee + b.sp_used, od + ri + sp);
    std::printf("%-34s %14.2f %14s\n", "SP commitment unused", b.sp_unused(), "not in sheet");
    std::printf("\nHourly On-Demand cost error: MAE %.2f $/h, RMSE %.2f $/h, max %.2f $/h (mean billed OD %.2f $/h)\n",
                mae, std::sqrt(sum_sq / pr.T), max_err, od / pr.T);
    std::printf("Hourly detail written to %s/calibration_hourly.csv\n\n", out.c_str());
    print_breakdown("Simulated September cost of the real contract:", b);
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
