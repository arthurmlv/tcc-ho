#include "awsfit/contract.hpp"

#include <fstream>
#include <limits>
#include <stdexcept>

#include "awsfit/csv.hpp"

namespace awsfit {

std::vector<Commitment> load_contract(const std::string& path, const Problem& problem) {
    CsvTable t(path);
    std::vector<Commitment> out;
    for (size_t r = 0; r < t.rows(); ++r) {
        Commitment c;
        c.id = t.has("id") ? t.at(r, "id") : "row" + std::to_string(r + 1);
        c.instrument = parse_instrument(t.at(r, "instrument"));
        c.term = t.at(r, "term");
        c.payment = t.at(r, "payment");
        const std::string& pool = t.at(r, "pool");
        if (c.instrument != Instrument::CSP) {
            c.pool = problem.pool_index(pool);
            if (c.pool < 0) throw std::runtime_error(path + ": unknown pool '" + pool + "'");
        }
        c.amount = t.num(r, "amount");
        if (t.has("start_hour") && !t.at(r, "start_hour").empty()) c.start_hour = static_cast<int>(t.num(r, "start_hour"));
        if (t.has("end_hour") && !t.at(r, "end_hour").empty()) c.end_hour = static_cast<int>(t.num(r, "end_hour"));
        out.push_back(c);
    }
    return out;
}

void save_contract(const std::string& path, const std::vector<Commitment>& commitments, const Problem& problem) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    o << "id,instrument,term,payment,pool,amount,start_hour,end_hour\n";
    for (const Commitment& c : commitments) {
        o << c.id << ',' << to_string(c.instrument) << ',' << c.term << ',' << c.payment << ','
          << (c.pool >= 0 ? problem.pools[c.pool].key : "*") << ',' << c.amount << ',' << c.start_hour << ',';
        if (c.end_hour != std::numeric_limits<int>::max()) o << c.end_hour;
        o << '\n';
    }
}

}
