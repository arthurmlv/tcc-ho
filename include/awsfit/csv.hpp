#pragma once

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace awsfit {

inline std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> out;
    std::string field;
    bool quoted = false;
    for (size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (quoted) {
            if (c == '"' && i + 1 < line.size() && line[i + 1] == '"') {
                field += '"';
                ++i;
            } else if (c == '"') {
                quoted = false;
            } else {
                field += c;
            }
        } else if (c == '"') {
            quoted = true;
        } else if (c == ',') {
            out.push_back(field);
            field.clear();
        } else if (c != '\r') {
            field += c;
        }
    }
    out.push_back(field);
    return out;
}

class CsvTable {
public:
    explicit CsvTable(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("cannot open " + path);
        std::string line;
        if (!std::getline(in, line)) throw std::runtime_error("empty file " + path);
        header_ = split_csv_line(line);
        for (size_t i = 0; i < header_.size(); ++i) index_[header_[i]] = static_cast<int>(i);
        while (std::getline(in, line)) {
            if (line.empty() || line == "\r") continue;
            rows_.push_back(split_csv_line(line));
        }
        path_ = path;
    }

    size_t rows() const { return rows_.size(); }
    const std::vector<std::string>& header() const { return header_; }
    const std::vector<std::string>& row(size_t r) const { return rows_.at(r); }
    bool has(const std::string& col) const { return index_.count(col) > 0; }

    int col(const std::string& name) const {
        auto it = index_.find(name);
        if (it == index_.end()) throw std::runtime_error(path_ + ": missing column " + name);
        return it->second;
    }
    const std::string& at(size_t r, const std::string& name) const { return rows_.at(r).at(col(name)); }
    double num(size_t r, const std::string& name) const { return to_double(at(r, name)); }

    static double to_double(const std::string& s) {
        if (s.empty()) return 0.0;
        char* end = nullptr;
        const double v = std::strtod(s.c_str(), &end);
        if (end == s.c_str()) throw std::runtime_error("not a number: '" + s + "'");
        return v;
    }

private:
    std::string path_;
    std::vector<std::string> header_;
    std::unordered_map<std::string, int> index_;
    std::vector<std::vector<std::string>> rows_;
};

}
