/*
 * IMobility.cpp
 *
 * Created on: 20/12/2025
 *     Author: Lorenzo
*/

#include "IMobility.h"

#include "ConstantMobility.h"
#include "FreeEnergyMobility.h"
#include "GelMobility.h"
#include "LinearMobility.h"
#include "RegularisedMobility.h"

namespace ch {

template<int dims>
IMobility<dims> *build_mobility(toml::table &config, SimulationState<dims> &state) {
    const std::string error_source = "build_mobility";
    std::string mobility_type = config["mobility"]["type"].value_or("constant");
    double M = config["mobility"]["M"].value_or(1.0);

    // these mobilities are computed on the host from the host copy of rho, which is not kept up to date
    // during CUDA simulations (and the result is never copied to the device)
    if(state.use_CUDA && (mobility_type == "gel" || mobility_type == "linear" || mobility_type == "regularised")) {
        spdlog::critical("The '{}' mobility is not supported in CUDA simulations (error source: {})", mobility_type, error_source);
        exit(1);
    }

    if(mobility_type == "constant") {
        return new ConstantMobility<dims>(state, M);
    }
    else if(mobility_type == "free_energy") {
        return new FreeEnergyMobility<dims>(state, M);
    }
    else if(mobility_type == "gel") {
        double dt = config["dt"].value<double>().value();
        auto phi_critical_opt = config["mobility"]["phi_critical"].value<double>();
        auto c_0_opt = config["mobility"]["c_0"].value<double>();
        auto M_c_opt = config["mobility"]["M_c"].value<double>();
        auto epsilon_opt = config["landau"]["epsilon"].value<double>();
        if(phi_critical_opt == std::nullopt || c_0_opt == std::nullopt || M_c_opt == std::nullopt || epsilon_opt == std::nullopt) {
            spdlog::critical("For 'gel' mobility, 'phi_critical', 'c_0', 'M_c', and 'landau.epsilon' must be specified (error source: {})", error_source);
            exit(1);
        }
        double epsilon = epsilon_opt.value();
        double beta_delta_F = 10.0 / (1 - epsilon) - std::log(24000.0);
        double phi_critical = phi_critical_opt.value();
        double c_0 = c_0_opt.value();
        double M_c = M_c_opt.value();
        return new GelMobility<dims>(state, dt, phi_critical, c_0, M_c, beta_delta_F);
    }
    else if(mobility_type == "linear") {
        auto D_opt = config["mobility"]["D"].value<double>();
        if(D_opt == std::nullopt) {
            spdlog::critical("For 'linear' mobility, 'D' must be specified (error source: {})", error_source);
            exit(1);
        }
        if(config["free_energy"].value_or(std::string("")) == "landau") {
            spdlog::critical("The 'linear' mobility requires a density, but the field of the 'landau' free energy is an order parameter that can be negative (error source: {})", error_source);
            exit(1);
        }
        return new LinearMobility<dims>(state, D_opt.value());
    }
    else if(mobility_type == "regularised") {
        auto rho_opt = config["mobility"]["rho_min"].value<double>();
        if(rho_opt == std::nullopt) {
            spdlog::critical("For 'regularised' mobility, 'rho_min' must be specified (error source: {})", error_source);
            exit(1);
        }
        double rho_min = rho_opt.value();
        return new RegularisedMobility<dims>(state, M, rho_min);
    }

    throw std::runtime_error("Unknown mobility type: " + mobility_type);
}

template IMobility<1> *build_mobility(toml::table &, SimulationState<1> &);
template IMobility<2> *build_mobility(toml::table &, SimulationState<2> &);
template IMobility<3> *build_mobility(toml::table &, SimulationState<3> &);

} /* namespace ch */
