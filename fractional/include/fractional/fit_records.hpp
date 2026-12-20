// Fits recorded by Phase F (its resultado.csv and entrada.yaml), read back without redoing any fit.
#pragma once

#include "fractional/fit.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace frac::fit {

inline std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::string cell;
    std::istringstream in(s);
    while (std::getline(in, cell, sep)) out.push_back(cell);
    if (!s.empty() && s.back() == sep) out.emplace_back();
    return out;
}

// "key=value" items separated by sep.
inline std::map<std::string, double> key_values(const std::string& s, char sep) {
    std::map<std::string, double> kv;
    for (const auto& item : split(s, sep)) {
        const auto eq = item.find('=');
        if (eq != std::string::npos) kv[item.substr(0, eq)] = std::stod(item.substr(eq + 1));
    }
    return kv;
}

inline Model model_from_name(const std::string& name, Quantity q, int bins) {
    Model m;
    m.quantity = q;
    m.bins = bins;
    if (name == "Fick") {
        m.kind = Kind::fick;
    } else if (name == "truncated") {
        m.kind = Kind::truncated;
    } else if (name == "fractional") {
        m.kind = Kind::fractional;
    } else if (name.rfind("N=", 0) == 0) {
        m.kind = Kind::rates;
        m.rates = std::stoi(name.substr(2));
    } else {
        throw std::invalid_argument("unknown model " + name);
    }
    return m;
}

// Parameters in the layout of fit.hpp (logarithms except gamma and nu) from the recorded natural values.
inline Vec params_from_text(const Model& m, const std::string& text) {
    const auto kv = key_values(text, ';');
    Vec p;
    const auto names = m.names();
    for (std::size_t i = 0; i < names.size(); ++i) {
        const double v = kv.at(names[i]);
        const bool linear = (m.kind == Kind::fractional && i == 2) || (m.kind == Kind::truncated && i == 1);
        p.push_back(linear ? v : std::log(v));
    }
    return p;
}

struct FitRecord {
    std::string caseId, generator, quantityName, modelName, t0Text, LText;
    Quantity quantity = Quantity::mobile;
    double t0 = 0.0, L = 0.0, E = 0.0;
    Model model;
    Vec p;           // fitted parameters (fit.hpp layout)
    Model genModel;  // generator, same quantity
    Vec genP;
};

struct PhaseFRecords {
    int laplaceNodes = 32, timePoints = 40, bins = 256;
    std::vector<FitRecord> fits;
};

// Reads the fits of the given cases (F1, F2: fractional generators; F3: N-rate generators, exact
// constants taken from entrada.yaml, not from the rounded label).
inline PhaseFRecords read_phase_f(const std::filesystem::path& dir, const std::vector<std::string>& cases) {
    PhaseFRecords R;
    const YAML::Node in = YAML::LoadFile((dir / "entrada.yaml").string())["input"];
    R.laplaceNodes = in["laplace_nodes"].as<int>();
    R.timePoints = in["time_points"].as<int>();
    R.bins = in["fit"]["truncated_bins"].as<int>();
    std::ifstream f(dir / "resultado.csv");
    if (!f) throw std::runtime_error("cannot open " + (dir / "resultado.csv").string());
    std::string line;
    std::getline(f, line);
    const auto header = split(line, ',');
    std::map<std::string, std::size_t> col;
    for (std::size_t k = 0; k < header.size(); ++k) col[header[k]] = k;
    while (std::getline(f, line)) {
        const auto c = split(line, ',');
        FitRecord r;
        r.caseId = c[col.at("case")];
        if (std::find(cases.begin(), cases.end(), r.caseId) == cases.end()) continue;
        r.modelName = c[col.at("model")];
        if (r.modelName.find('(') != std::string::npos) continue;  // planted rows
        r.generator = c[col.at("generator")];
        r.quantityName = c[col.at("quantity")];
        r.quantity = r.quantityName == "m" ? Quantity::mobile : Quantity::msd;
        r.t0Text = c[col.at("t0")];
        r.LText = c[col.at("L")];
        r.t0 = std::stod(r.t0Text);
        r.L = std::stod(r.LText);
        r.E = std::stod(c[col.at("E")]);
        r.model = model_from_name(r.modelName, r.quantity, R.bins);
        r.p = params_from_text(r.model, c[col.at("parameters")]);
        if (r.caseId == "F3") {
            const std::string id = r.generator.substr(0, r.generator.find(':'));
            const YAML::Node g = in["F3"]["generators"][id];
            const Vec a = g["a"].as<Vec>(), b = g["b"].as<Vec>();
            r.genModel = {Kind::rates, static_cast<int>(a.size()), r.quantity, R.bins};
            for (std::size_t i = 0; i < a.size(); ++i) {
                r.genP.push_back(std::log(a[i]));
                r.genP.push_back(std::log(b[i]));
            }
            if (r.quantity == Quantity::msd) r.genP.push_back(std::log(in["F3"]["D"].as<double>()));
        } else {  // "fractional gamma=.. ka=.. kb=.. D=.."
            const auto g = key_values(r.generator, ' ');
            r.genModel = {Kind::fractional, 0, r.quantity, R.bins};
            r.genP = {std::log(g.at("ka")), std::log(g.at("kb")), g.at("gamma")};
            if (r.quantity == Quantity::msd) r.genP.push_back(std::log(g.at("D")));
        }
        R.fits.push_back(r);
    }
    return R;
}

}  // namespace frac::fit
