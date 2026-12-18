#include "Linear_Theory/rwz.hpp"
#include "IO/sim_params.hpp"

#include <gsl/gsl_errno.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

void write_eigenfunction(const std::string& directory, const std::string& label,
                         const linear_theory::QNMResult& mode) {
    const std::string path = directory + "/" + label + "_eigenfunction.csv";
    std::ofstream output(path);
    if (!output) {
        throw std::runtime_error("Cannot write " + path);
    }
    output << std::setprecision(17) << "r,u_real,u_imag,du_dr_real,du_dr_imag\n";
    for (std::size_t j = 0; j < mode.radius.size(); ++j) {
        output << mode.radius[j] << ',' << mode.eigenfunction[j].real() << ','
               << mode.eigenfunction[j].imag() << ',' << mode.radial_derivative[j].real()
               << ',' << mode.radial_derivative[j].imag() << '\n';
    }
    output.close();
    if (!output) {
        throw std::runtime_error("Failed while writing " + path);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: linear_qnm RUN_DIRECTORY\n"
                  << "Reads RUN_DIRECTORY/sim_params.txt and writes QNM CSV files there.\n";
        return 1;
    }
    gsl_set_error_handler_off();
    try {
        const std::string directory = argv[1];
        const Sim_params parameters(directory);
        const double mass = parameters.getParameter<double>("mass");
        const Schwarzschild background(mass);
        linear_theory::QNMOptions options;
        options.ell = parameters.getParameter<int>("ell");
        options.points = parameters.getParameter<int>("points");
        options.outer_radius = parameters.getParameter<double>("outer_radius");
        options.eigenfunction_tolerance = parameters.getParameter<double>("eigenfunction_tolerance");
        options.frequency.initial_terms = parameters.getParameter<int>("leaver_terms");
        options.frequency.max_terms = parameters.getParameter<int>("leaver_max_terms");
        options.frequency.seed = {parameters.getParameter<double>("omega_real"), parameters.getParameter<double>("omega_imag")};
        options.frequency.max_iterations = parameters.getParameter<int>("max_iterations");
        options.frequency.tolerance = parameters.getParameter<double>("tolerance");
        const std::string parity = parameters.getParameter<std::string>("parity");
        if (parity != "rw" && parity != "zerilli" && parity != "both") {
            throw std::invalid_argument("parity must be rw, zerilli, or both");
        }
        using Mode = std::pair<std::string, linear_theory::QNMResult>;
        std::vector<Mode> modes;
        const auto frequency = linear_theory::find_qnm_frequency(options.ell, mass, options.frequency);
        std::cout << std::setprecision(14) << "Leaver: M*omega = " << mass * frequency.omega
                  << ", continued-fraction terms = " << frequency.terms << '\n';
        if (parity == "rw" || parity == "both") {
            modes.emplace_back("rw", linear_theory::solve_eigenfunction(background, linear_theory::Parity::ReggeWheeler, options, frequency));
        }
        if (parity == "zerilli" || parity == "both") {
            modes.emplace_back("zerilli", linear_theory::solve_eigenfunction(background, linear_theory::Parity::ZerilliMoncrief, options, frequency));
        }
        const std::string path = directory + "/qnm_frequencies.csv";
        std::ofstream frequencies(path);
        if (!frequencies) {
            throw std::runtime_error("Cannot write " + path);
        }
        frequencies << std::setprecision(17)
                    << "parity,ell,mass,omega_real,omega_imag,Momega_real,Momega_imag,cf_residual,cf_depth_change,cf_terms,iterations,ode_residual,boundary_residual,series_agreement,series_tail\n";
        std::cout << std::setprecision(14) << background.name() << "; exp(-i omega tau)\n";
        for (const auto& entry : modes) {
            const auto& mode = entry.second;
            write_eigenfunction(directory, entry.first, mode);
            frequencies << entry.first << ',' << options.ell << ',' << mass << ','
                        << mode.omega.real() << ',' << mode.omega.imag() << ','
                        << mass * mode.omega.real() << ',' << mass * mode.omega.imag() << ','
                        << mode.frequency.continued_fraction_residual << ',' << mode.frequency.frequency_change << ','
                        << mode.frequency.terms << ',' << mode.frequency.iterations << ','
                        << mode.ode_residual << ',' << mode.boundary_residual << ','
                        << mode.series_agreement << ',' << mode.series_tail << '\n';
            std::cout << entry.first << ": M*omega = " << mass * mode.omega
                      << ", CF residual = " << mode.frequency.continued_fraction_residual
                      << ", ODE residual = " << mode.ode_residual
                      << ", series agreement = " << mode.series_agreement << '\n';
        }
        frequencies.close();
        if (!frequencies) {
            throw std::runtime_error("Failed while writing " + path);
        }
        std::cout << "Wrote frequency and eigenfunction CSV files to " << directory << '\n';
    } catch (const std::exception& error) {
        std::cerr << "linear_qnm: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
