// Output of one run: entrada.yaml (inputs), resultado.csv (one row per measurement) and
// registro.yaml (commit, compiler, run time, checks, passed/failed).
#pragma once

#include <yaml-cpp/yaml.h>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "frac_git_commit.hpp"  // FRAC_GIT_COMMIT, generated at build time
#ifndef FRAC_CXX_FLAGS
#define FRAC_CXX_FLAGS "unknown"
#endif

#if defined(__clang__)
#define FRAC_COMPILER_NAME "clang++ "  // __VERSION__ already reads "Clang x.y.z ..."
#elif defined(__GNUC__)
#define FRAC_COMPILER_NAME "g++ "
#else
#define FRAC_COMPILER_NAME ""
#endif

namespace frac {

inline constexpr double nan = std::numeric_limits<double>::quiet_NaN();

struct Row {
    std::string case_id{}, study{}, model{};
    double gamma = nan, p = nan, D = nan, ka = nan, kb = nan;
    long long N = -1, steps = -1;
    std::string quantity{};
    double value = nan, error = nan, order = nan;
};

struct Check {
    std::string name;
    double measured, expected, tolerance;
    bool passed;
};

// Observed order between two refinements: log(e_coarse/e_fine) / log(n_fine/n_coarse).
inline double observed_order(double eCoarse, double eFine, double nCoarse, double nFine) {
    return std::log(eCoarse / eFine) / std::log(nFine / nCoarse);
}

// A value given in the YAML either as a number or as {c, g}, meaning c + g * gamma.
inline double affine(const YAML::Node& node, double gamma) {
    if (node.IsScalar()) return node.as<double>();
    return node["c"].as<double>(0.0) + node["g"].as<double>(0.0) * gamma;
}

class Run {
public:
    Run(std::string program, const std::filesystem::path& config, std::filesystem::path out)
        : program_(std::move(program)), out_(std::move(out)), start_(std::chrono::steady_clock::now()) {
        config_ = YAML::LoadFile(config.string());
        std::filesystem::create_directories(out_);
        YAML::Emitter e;
        e << YAML::BeginMap << YAML::Key << "program" << YAML::Value << program_ << YAML::Key << "config_file"
          << YAML::Value << std::filesystem::absolute(config).string() << YAML::Key << "input" << YAML::Value
          << config_ << YAML::EndMap;
        std::ofstream(out_ / "entrada.yaml") << e.c_str() << '\n';
    }

    [[nodiscard]] const YAML::Node& config() const { return config_; }

    void add(const Row& row) { rows_.push_back(row); }

    // Replaces the standard columns of resultado.csv by a phase-specific table (cells already formatted).
    void table(std::vector<std::string> header, std::vector<std::vector<std::string>> rows) {
        tableHeader_ = std::move(header);
        tableRows_ = std::move(rows);
    }

    [[nodiscard]] const std::filesystem::path& out_dir() const { return out_; }

    // Extra key written to registro.yaml (e.g. version of an external program).
    void info(const std::string& key, const std::string& value) { info_.emplace_back(key, value); }

    // |measured - expected| <= tolerance.
    void check_order(const std::string& name, double measured, double expected, double tolerance) {
        checks_.push_back({name, measured, expected, tolerance, std::fabs(measured - expected) <= tolerance});
    }

    // measured < bound.
    void check_below(const std::string& name, double measured, double bound) {
        checks_.push_back({name, measured, 0.0, bound, measured < bound});
    }

    // measured >= bound.
    void check_at_least(const std::string& name, double measured, double bound) {
        checks_.push_back({name, measured, bound, 0.0, measured >= bound});
    }

    // Name of the table file (default resultado.csv).
    void csv_name(std::string name) { csvName_ = std::move(name); }

    // Seed of the random numbers, written in registro.yaml ("none" if the program draws none).
    void seed(std::string value) { seed_ = std::move(value); }

    // Writes resultado.csv and registro.yaml; returns the process exit code.
    int finish() {
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
        write_csv();
        bool passed = true;
        for (const auto& c : checks_) passed = passed && c.passed;

        std::ofstream f(out_ / "registro.yaml");
        f << std::setprecision(17);
        f << "program: " << program_ << "\ncommit: \"" << FRAC_GIT_COMMIT << "\"\ncompiler: \"" << FRAC_COMPILER_NAME << __VERSION__
          << "\"\ncompiler_flags: \"" << FRAC_CXX_FLAGS << "\"\nseed: " << seed_ << "\n";
        for (const auto& [key, value] : info_) f << key << ": \"" << value << "\"\n";
        f << "wall_time_s: " << seconds << "\nstatus: " << (passed ? "passed" : "failed") << "\nchecks:\n";
        for (const auto& c : checks_) {
            f << "  - {name: \"" << c.name << "\", measured: " << c.measured << ", expected: " << c.expected
              << ", tolerance: " << c.tolerance << ", passed: " << (c.passed ? "true" : "false") << "}\n";
        }

        std::size_t failed = 0;
        for (const auto& c : checks_) {
            if (!c.passed) {
                ++failed;
                std::cout << "FAILED " << c.name << ": measured " << c.measured << ", expected " << c.expected
                          << " +/- " << c.tolerance << '\n';
            }
        }
        std::cout << program_ << ": " << checks_.size() - failed << " of " << checks_.size()
                  << " checks passed, " << seconds << " s -> " << (passed ? "passed" : "failed") << '\n';
        return passed ? 0 : 1;
    }

private:
    static std::string cell(double x) {
        if (std::isnan(x)) return "";
        std::ostringstream s;
        s << std::setprecision(17) << x;
        return s.str();
    }
    static std::string cell(long long x) { return x < 0 ? "" : std::to_string(x); }

    void write_csv() const {
        std::ofstream f(out_ / csvName_);
        if (!tableHeader_.empty()) {
            const auto line = [&f](const std::vector<std::string>& cells) {
                for (std::size_t k = 0; k < cells.size(); ++k) f << (k ? "," : "") << cells[k];
                f << '\n';
            };
            line(tableHeader_);
            for (const auto& r : tableRows_) line(r);
            return;
        }
        f << "case,study,model,gamma,p,D,ka,kb,N,steps,quantity,value,error,order\n";
        for (const auto& r : rows_) {
            f << r.case_id << ',' << r.study << ',' << r.model << ',' << cell(r.gamma) << ',' << cell(r.p) << ','
              << cell(r.D) << ',' << cell(r.ka) << ',' << cell(r.kb) << ',' << cell(r.N) << ',' << cell(r.steps)
              << ',' << r.quantity << ',' << cell(r.value) << ',' << cell(r.error) << ',' << cell(r.order) << '\n';
        }
    }

    std::string program_;
    std::filesystem::path out_;
    std::chrono::steady_clock::time_point start_;
    YAML::Node config_;
    std::vector<Row> rows_;
    std::vector<Check> checks_;
    std::vector<std::pair<std::string, std::string>> info_;
    std::string seed_ = "none";
    std::string csvName_ = "resultado.csv";
    std::vector<std::string> tableHeader_;
    std::vector<std::vector<std::string>> tableRows_;
};

}  // namespace frac
