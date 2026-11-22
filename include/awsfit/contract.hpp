#pragma once

#include <string>
#include <vector>

#include "awsfit/simulator.hpp"

namespace awsfit {

std::vector<Commitment> load_contract(const std::string& path, const Problem& problem);
void save_contract(const std::string& path, const std::vector<Commitment>& commitments, const Problem& problem);

}
