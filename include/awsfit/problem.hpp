#pragma once

#include <map>
#include <string>
#include <vector>

namespace awsfit {

enum class Instrument { RI, ISP, CSP };

std::string to_string(Instrument instrument);
Instrument parse_instrument(const std::string& name);

struct Pool {
    std::string key;
    std::string family;
    std::string region;
    std::string unit;
    double od_rate = 0;
    double month_od_eq = 0;
    bool ri_flexible = true;
};

struct Problem {
    int T = 0;
    std::vector<Pool> pools;
    std::vector<double> demand;

    std::map<std::string, std::vector<double>> rates;

    int P() const { return static_cast<int>(pools.size()); }
    double d(int t, int p) const { return demand[static_cast<size_t>(t) * pools.size() + p]; }
    const double* row(int t) const { return demand.data() + static_cast<size_t>(t) * pools.size(); }

    static std::string rate_key(Instrument instrument, const std::string& term, const std::string& payment);

    double rate(Instrument instrument, const std::string& term, const std::string& payment, int pool) const;
    int pool_index(const std::string& key) const;

    static Problem load(const std::string& dir);
};

}
