// Phase F4: prediction outside the window. Uses the fits of F1 and F2 recorded by Phase F (its
// resultado.csv and entrada.yaml); no fit is redone. For each fit, the relative error
// model/generator - 1 of Eq. (12) at t = 10 tf and t = 100 tf, tf = t0 10^L the end of the window.
// Check: E recomputed in the window from the recorded parameters equals the recorded E.
//
//   frac_phase_f4 <config.yaml> <output_dir>
#include "fractional/fit_records.hpp"
#include "fractional/record.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using frac::fit::Vec;

std::string fmt(double x, int digits = 17) {
    std::ostringstream s;
    s << std::setprecision(digits) << x;
    return s.str();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_f4 <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_f4", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const std::filesystem::path fdir =
            std::filesystem::path(argv[1]).parent_path() / cfg["phase_f_results"].as<std::string>();
        const auto decades = cfg["decades_after"].as<Vec>();
        const double tol = cfg["window_E_tolerance"].as<double>();
        run.info("phase_f_results", fdir.lexically_normal().string());
        const auto F = frac::fit::read_phase_f(fdir, cfg["cases"].as<std::vector<std::string>>());
        if (F.fits.empty()) throw std::runtime_error("no fit in " + (fdir / "resultado.csv").string());

        std::vector<std::vector<std::string>> table;
        double worst = 0.0;
        for (const auto& r : F.fits) {
            Vec times;
            for (int k = 0; k < F.timePoints; ++k) times.push_back(r.t0 * std::pow(10.0, r.L * k / (F.timePoints - 1)));
            const double tf = times.back();
            for (const double d : decades) times.push_back(tf * std::pow(10.0, d));
            const frac::fit::TalbotGrid grid(times, F.laplaceNodes);
            const Vec gv = frac::fit::values(r.genModel, r.genP, grid), mv = frac::fit::values(r.model, r.p, grid);
            double E = 0.0;
            for (int k = 0; k < F.timePoints; ++k) E = std::max(E, std::fabs(mv[k] / gv[k] - 1.0));
            worst = std::max(worst, std::fabs(E - r.E) / std::max(r.E, 1e-300));
            std::vector<std::string> row{r.caseId, r.generator, r.quantityName, r.t0Text, r.LText, r.modelName,
                                         fmt(r.E), fmt(E)};
            for (std::size_t j = 0; j < decades.size(); ++j) {
                const std::size_t k = static_cast<std::size_t>(F.timePoints) + j;
                row.push_back(fmt(mv[k] / gv[k] - 1.0));
            }
            table.push_back(row);
        }
        run.info("fits", std::to_string(F.fits.size()));
        run.check_below("E recomputed in the window vs recorded E (max relative difference, all fits)", worst, tol);

        std::vector<std::string> head{"case", "generator", "quantity", "t0", "L", "model", "E_window", "E_window_recomputed"};
        for (const double d : decades) head.push_back("error_" + fmt(d, 6) + "_decades_after");
        run.csv_name(cfg["output_file"].as<std::string>("previsao.csv"));
        run.table(head, table);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_f4: " << e.what() << '\n';
        return 2;
    }
}
