#include "awsfit/problem.hpp"

#include <limits>
#include <stdexcept>

#include "awsfit/csv.hpp"

namespace awsfit {

std::string to_string(Instrument instrument) {
    switch (instrument) {
        case Instrument::RI: return "RI";
        case Instrument::ISP: return "ISP";
        case Instrument::CSP: return "CSP";
    }
    return "?";
}

Instrument parse_instrument(const std::string& name) {
    if (name == "RI") return Instrument::RI;
    if (name == "ISP") return Instrument::ISP;
    if (name == "CSP") return Instrument::CSP;
    throw std::runtime_error("unknown instrument " + name);
}

std::string Problem::rate_key(Instrument instrument, const std::string& term, const std::string& payment) {
    return to_string(instrument) + "|" + term + "|" + payment;
}

double Problem::rate(Instrument instrument, const std::string& term, const std::string& payment, int pool) const {
    auto it = rates.find(rate_key(instrument, term, payment));
    if (it == rates.end() || pool < 0 || pool >= P()) return std::numeric_limits<double>::quiet_NaN();
    return it->second[pool];
}

int Problem::pool_index(const std::string& key) const {
    for (int p = 0; p < P(); ++p)
        if (pools[p].key == key) return p;
    return -1;
}

Problem Problem::load(const std::string& dir) {
    Problem pr;
    CsvTable pools(dir + "/pools.csv");
    for (size_t r = 0; r < pools.rows(); ++r) {
        if (static_cast<size_t>(pools.num(r, "pool_id")) != r) throw std::runtime_error("pools.csv must be sorted by pool_id");
        Pool p;
        p.key = pools.at(r, "key");
        p.family = pools.at(r, "family");
        p.region = pools.at(r, "region");
        p.unit = pools.at(r, "unit");
        p.od_rate = pools.num(r, "od_rate");
        p.month_od_eq = pools.num(r, "month_od_eq");
        p.ri_flexible = pools.num(r, "ri_flexible") != 0;
        pr.pools.push_back(p);
    }
    const int P = pr.P();

    CsvTable rates(dir + "/rates.csv");
    for (size_t r = 0; r < rates.rows(); ++r) {
        const std::string key = rate_key(parse_instrument(rates.at(r, "instrument")), rates.at(r, "term"), rates.at(r, "payment"));
        auto& v = pr.rates[key];
        if (v.empty()) v.assign(P, std::numeric_limits<double>::quiet_NaN());
        v.at(static_cast<size_t>(rates.num(r, "pool_id"))) = rates.num(r, "rate");
    }

    CsvTable demand(dir + "/demand.csv");
    if (static_cast<int>(demand.header().size()) != P + 1) throw std::runtime_error("demand.csv: expected hour + one column per pool");
    pr.T = static_cast<int>(demand.rows());
    pr.demand.resize(static_cast<size_t>(pr.T) * P);
    for (int t = 0; t < pr.T; ++t)
        for (int p = 0; p < P; ++p) pr.demand[static_cast<size_t>(t) * P + p] = CsvTable::to_double(demand.row(t)[p + 1]);
    return pr;
}

}
