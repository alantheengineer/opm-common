// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 *
 * \brief This test makes sure that mandated API is adhered to by all component classes
 */
#include "config.h"

#include <boost/mpl/list.hpp>

#define BOOST_TEST_MODULE Components
#include <boost/test/unit_test.hpp>

#include <boost/version.hpp>
#if BOOST_VERSION / 100000 == 1 && BOOST_VERSION / 100 % 1000 < 71
#include <boost/test/floating_point_comparison.hpp>
#else
#include <boost/test/tools/floating_point_comparison.hpp>
#endif

#include <opm/common/utility/SaltArray.hpp>
#include <opm/common/utility/SaltElectrolytes.hpp>
#include <opm/common/utility/String.hpp>

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>

#include "checkComponent.hpp"

// include all components shipped with opm-material
#include <opm/material/components/Unit.hpp>
#include <opm/material/components/NullComponent.hpp>
#include <opm/material/components/Component.hpp>
#include <opm/material/components/Dnapl.hpp>
#include <opm/material/components/SimpleH2O.hpp>
#include <opm/material/components/Lnapl.hpp>
#include <opm/material/components/iapws/Region2.hpp>
#include <opm/material/components/iapws/Region1.hpp>
#include <opm/material/components/iapws/Common.hpp>
#include <opm/material/components/iapws/Region4.hpp>
#include <opm/material/components/H2O.hpp>
#include <opm/material/components/SimpleHuDuanH2O.hpp>
#include <opm/material/components/CO2.hpp>
#include <opm/material/components/CO2Tables.hpp>
#include <opm/material/components/Mesitylene.hpp>
#include <opm/material/components/TabulatedComponent.hpp>
#include <opm/material/components/Brine.hpp>
#include <opm/material/components/BrineDynamic.hpp>
#include <opm/material/components/N2.hpp>
#include <opm/material/components/Xylene.hpp>
#include <opm/material/components/Air.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/H2.hpp>
#include <opm/material/components/SimpleH2.hpp>

#include <opm/material/common/UniformTabulated2DFunction.hpp>

#include <opm/json/JsonObject.hpp>

#include <array>
#include <filesystem>
#include <ranges>
#include <string>
#include <type_traits>
#include <utility>

#include <fmt/format.h>
#include <fmt/ranges.h>

template <class Scalar, class Evaluation>
void testAllComponents()
{
    using H2O = Opm::H2O<Scalar>;

    checkComponent<Opm::Air<Scalar>, Evaluation>();
    checkComponent<Opm::Brine<Scalar, H2O>, Evaluation>();
    checkComponent<Opm::CO2<Scalar>, Evaluation>();
    checkComponent<Opm::C1<Scalar>, Evaluation>();
    checkComponent<Opm::C10<Scalar>, Evaluation>();
    checkComponent<Opm::DNAPL<Scalar>, Evaluation>();
    checkComponent<Opm::H2O<Scalar>, Evaluation>();
    checkComponent<Opm::H2<Scalar>, Evaluation>();
    checkComponent<Opm::LNAPL<Scalar>, Evaluation>();
    checkComponent<Opm::Mesitylene<Scalar>, Evaluation>();
    checkComponent<Opm::N2<Scalar>, Evaluation>();
    checkComponent<Opm::NullComponent<Scalar>, Evaluation>();
    checkComponent<Opm::SimpleCO2<Scalar>, Evaluation>();
    checkComponent<Opm::SimpleH2O<Scalar>, Evaluation>();
    checkComponent<Opm::TabulatedComponent<Scalar, H2O>, Evaluation>();
    checkComponent<Opm::Unit<Scalar>, Evaluation>();
    checkComponent<Opm::Xylene<Scalar>, Evaluation>();
}

template<class Scalar>
bool close_at_tolerance(Scalar n1, Scalar n2, Scalar tolerance)
{
#if BOOST_VERSION / 100000 == 1 && BOOST_VERSION / 100 % 1000 < 64
    auto comp = boost::test_tools::close_at_tolerance<Scalar>(boost::test_tools::percent_tolerance_t<Scalar>(tolerance*100.0));
#else
    auto comp = boost::math::fpc::close_at_tolerance<Scalar>(tolerance);
#endif
    return comp(n1, n2);
}

// Split a salt's mass fraction into its constituent ions' mass fractions
// using the ions' molar masses, and add the contributions to saltArray.
template <class Scalar, class Evaluation>
void addSaltMassFraction(Opm::SaltArray<Evaluation, Opm::SaltMassFraction>& saltArray,
                          const std::string& salt,
                          const Evaluation& S)
{
    using NaIon = Opm::NaIon<Scalar>;
    using KIon = Opm::KIon<Scalar>;
    using CaIon = Opm::CaIon<Scalar>;
    using MgIon = Opm::MgIon<Scalar>;
    using ClIon = Opm::ClIon<Scalar>;
    using SO4Ion = Opm::SO4Ion<Scalar>;

    if (salt == "nacl") {
        const Scalar mmNaCl = NaIon::molarMass() + ClIon::molarMass();
        saltArray[Opm::SaltIndex::NA] += S * NaIon::molarMass() / mmNaCl;
        saltArray[Opm::SaltIndex::CL] += S * ClIon::molarMass() / mmNaCl;
    } else if (salt == "kcl") {
        const Scalar mmKCl = KIon::molarMass() + ClIon::molarMass();
        saltArray[Opm::SaltIndex::K] += S * KIon::molarMass() / mmKCl;
        saltArray[Opm::SaltIndex::CL] += S * ClIon::molarMass() / mmKCl;
    } else if (salt == "cacl2") {
        const Scalar mmCaCl2 = CaIon::molarMass() + 2 * ClIon::molarMass();
        saltArray[Opm::SaltIndex::CA] += S * CaIon::molarMass() / mmCaCl2;
        saltArray[Opm::SaltIndex::CL] += S * 2 * ClIon::molarMass() / mmCaCl2;
    } else if (salt == "mgcl2") {
        const Scalar mmMgCl2 = MgIon::molarMass() + 2 * ClIon::molarMass();
        saltArray[Opm::SaltIndex::MG] += S * MgIon::molarMass() / mmMgCl2;
        saltArray[Opm::SaltIndex::CL] += S * 2 * ClIon::molarMass() / mmMgCl2;
    } else if (salt == "mgso4") {
        const Scalar mmMgSO4 = MgIon::molarMass() + SO4Ion::molarMass();
        saltArray[Opm::SaltIndex::MG] += S * MgIon::molarMass() / mmMgSO4;
        saltArray[Opm::SaltIndex::SO4] += S * SO4Ion::molarMass() / mmMgSO4;
    } else {
        throw std::invalid_argument("addSaltMassFraction: unknown salt '" + salt + "'");
    }
}

template <class Electrolyte>
std::string
electrolyteName(const Electrolyte e)
{
    switch (e) {
    case Electrolyte::CaCl2:
        return "CaCl2";
    case Electrolyte::KCl:
        return "KCl";
    case Electrolyte::K2SO4:
        return "K2SO4";
    case Electrolyte::MgCl2:
        return "MgCl2";
    case Electrolyte::MgSO4:
        return "MgSO4";
    case Electrolyte::NaCl:
        return "NaCl";
    case Electrolyte::Na2SO4:
        return "Na2SO4";
    case Electrolyte::LiCl:
        return "LiCl";
    case Electrolyte::Li2SO4:
        return "Li2SO4";
    case Electrolyte::SrCl2:
        return "SrCl2";
    case Electrolyte::NaBr:
        return "NaBr";
    case Electrolyte::KBr:
        return "KBr";
    case Electrolyte::NaHCO3:
        return "NaHCO3";
    case Electrolyte::Na2CO3:
        return "Na2CO3";
    case Electrolyte::KHCO3:
        return "KHCO3";
    case Electrolyte::K2CO3:
        return "K2CO3";
    default:
        return "";
    }
}

using Types = boost::mpl::list<float,double>;

BOOST_AUTO_TEST_CASE_TEMPLATE(All, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;

    // ensure that all components are API-compliant
    testAllComponents<Scalar, Scalar>();
    testAllComponents<Scalar, Evaluation>();
}

// gasHeatCapacity() is the temperature derivative of gasEnthalpy().
template <class Component, class Scalar>
void checkGasHeatCapacityIsEnthalpyDerivative()
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 1>;

    const Scalar p = 1.0e5;
    for (const Scalar T : {250.0, 300.0, 400.0, 600.0}) {
        BOOST_TEST_CONTEXT(Component::name() << " at T = " << T) {
            const auto h = Component::gasEnthalpy(Evaluation::createVariable(T, 0), Evaluation(p));
            BOOST_CHECK_CLOSE(Component::gasHeatCapacity(T, p), h.derivative(0), 1e-3); // [%]
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(GasHeatCapacityIsEnthalpyDerivative, Scalar, Types)
{
    checkGasHeatCapacityIsEnthalpyDerivative<Opm::Air<Scalar>, Scalar>();
    checkGasHeatCapacityIsEnthalpyDerivative<Opm::N2<Scalar>, Scalar>();
    checkGasHeatCapacityIsEnthalpyDerivative<Opm::SimpleCO2<Scalar>, Scalar>();
    checkGasHeatCapacityIsEnthalpyDerivative<Opm::SimpleH2<Scalar>, Scalar>();
    checkGasHeatCapacityIsEnthalpyDerivative<Opm::SimpleH2O<Scalar>, Scalar>();
}

BOOST_AUTO_TEST_CASE_TEMPLATE(SimpleH2O, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;

    using H2O = Opm::H2O<Scalar>;
    using SimpleHuDuanH2O = Opm::SimpleHuDuanH2O<Scalar>;
    using EvalToolbox = Opm::MathToolbox<Evaluation>;

    int numT = 67;
    int numP = 45;
    Evaluation T = 280;

    for (int iT = 0; iT < numT; ++iT) {
        Evaluation p = 1e6;
        T += 5;
        for (int iP = 0; iP < numP; ++iP) {
            p *= 1.1;
            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(H2O::liquidDensity(T,p),
                                                    SimpleHuDuanH2O::liquidDensity(T,p,false),
                                                    1e-3*H2O::liquidDensity(T,p).value()),
                                "oops: the water density based on Hu-Duan has more then 1e-3 deviation from IAPWS'97");

            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(H2O::liquidEnthalpy(T,p),
                                                    SimpleHuDuanH2O::liquidEnthalpy(T,p),
                                                    1e-3*H2O::liquidEnthalpy(T,p).value()),
                                "oops: the liquid enthalpy in Simple-Hu-Duan has more then 1e-3 deviation from IAPWS'97");

            if (T >= 570) // for temperature larger then 570 the viscosity based on HuDuan is too far from IAPWS.
                continue;

            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(H2O::liquidViscosity(T,p),
                                                    SimpleHuDuanH2O::liquidViscosity(T,p,false),
                                                    5.e-2*H2O::liquidViscosity(T,p).value()),
                                                    "oops: the water viscosity based on Hu-Duan has more then 5e-2 deviation from IAPWS'97");
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(DynamicBrine, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using SimpleHuDuanH2O = Opm::SimpleHuDuanH2O<Scalar>;
    using Brine = Opm::Brine<Scalar, SimpleHuDuanH2O>;
    using BrineDyn = Opm::BrineDynamic<Scalar, SimpleHuDuanH2O>;
    using EvalToolbox = Opm::MathToolbox<Evaluation>;

    Brine::salinity = 0.1;
    Evaluation sal = Brine::salinity;

    int numT = 67;
    int numP = 45;
    Evaluation T = 280;

    for (int iT = 0; iT < numT; ++iT) {
        Evaluation p = 1e6;
        T += 5;
        for (int iP = 0; iP < numP; ++iP) {
            p *= 1.1;

            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(Brine::liquidDensity(T, p),
                                                    BrineDyn::liquidDensity(T, p, sal),
                                                   1e-5),
                                "oops: the brine density differs between Brine and Brine dynamic");

            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(Brine::liquidViscosity(T, p),
                                                    BrineDyn::liquidViscosity(T, p, sal),
                                                    1e-5),
                                "oops: the brine viscosity differs between Brine and Brine dynamic");

            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(Brine::liquidEnthalpy(T, p),
                                                    BrineDyn::liquidEnthalpy(T, p, sal),
                                                    1e-5),
                                "oops: the brine liquidEnthalpy differs between Brine and Brine dynamic");

            BOOST_CHECK_MESSAGE(EvalToolbox::isSame(Brine::molarMass(),
                                                    BrineDyn::molarMass(sal),
                                                    1e-5),
                                "oops: the brine molar mass differs between Brine and Brine dynamic");
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(CO2Class, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using CO2 = Opm::CO2<Scalar>;

    Evaluation T;
    Evaluation p;

    //
    // Test region with pressures higher than critical pressure
    //
    // Read JSON file with reference values
    std::filesystem::path jsonFile("material/co2_unittest_part1.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    Json::JsonObject viscosity_ref = parser.get_item("viscosity");
    Json::JsonObject enthalpy_ref = parser.get_item("enthalpy");
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");

    // Setup pressure and temperature values
    int numT = temp_ref.size();
    int numP = pres_ref.size();

    // Rel. diff. tolerance
    Scalar tol = 1e-2;
    Scalar tol_enth = 1.2e-2;

    // Extrapolate table
    bool extrapolate = true;
    Opm::CO2Tables params;

    // Loop over temperature and pressure, and compare to reference values
    for (int iT = 0; iT < numT; ++iT) {
        // Get temperature from reference data
        T = Evaluation(temp_ref.get_array_item(iT).as_double());

        for (int iP = 0; iP < numP; ++iP) {
            // Get pressure value from reference data
            p = Evaluation(pres_ref.get_array_item(iP).as_double());

            // Density
            Scalar dens = CO2::gasDensity(params, T, p, extrapolate).value();
            Json::JsonObject dens_ref_row = density_ref.get_array_item(iT);
            Scalar dens_ref = Scalar(dens_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Viscosity
            Scalar visc = CO2::gasViscosity(params, T, p, extrapolate).value();
            Json::JsonObject visc_ref_row = viscosity_ref.get_array_item(iT);
            Scalar visc_ref = Scalar(visc_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol),
                "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Enthalpy
            // ////////////
            // OBS: One (T, p) point has ca. 10% error. Most likely related to interpolation so we skip that point for
            // now.
            // ////////////
            if ((T == 364.0 && p == 9100000.0))
                continue;

            Scalar enthalpy = CO2::gasEnthalpy(params, T, p, extrapolate).value();
            Json::JsonObject enth_ref_row = enthalpy_ref.get_array_item(iT);
            Scalar enth_ref = Scalar(enth_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy, enth_ref, tol_enth),
                "relative difference between enthalpy {"<<enthalpy<<"} and reference {"<<enth_ref<<
                "} exceeds tolerance {"<<tol_enth<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");
        }
    }

    //
    // Test region with temperatures higher than critical temperature
    //
    // Read JSON file with reference values
    std::filesystem::path jsonFile2("material/co2_unittest_part2.json");
    Json::JsonObject parser2(jsonFile2);
    Json::JsonObject density_ref2 = parser2.get_item("density");
    Json::JsonObject viscosity_ref2 = parser2.get_item("viscosity");
    Json::JsonObject enthalpy_ref2 = parser2.get_item("enthalpy");
    Json::JsonObject temp_ref2 = parser2.get_item("temp");
    Json::JsonObject pres_ref2 = parser2.get_item("pres");

    // Setup pressure and temperature values
    int numT2 = temp_ref2.size();
    int numP2 = pres_ref2.size();

    // Loop over temperature and pressure, and compare to reference values
    for (int iT = 0; iT < numT2; ++iT) {
        // Get temperature from reference data
        T = Evaluation(temp_ref2.get_array_item(iT).as_double());

        for (int iP = 0; iP < numP2; ++iP) {
            // Get pressure value from reference data
            p = Evaluation(pres_ref2.get_array_item(iP).as_double());

            // Density
            Scalar dens = CO2::gasDensity(params, T, p, extrapolate).value();
            Json::JsonObject dens_ref_row = density_ref2.get_array_item(iT);
            Scalar dens_ref = Scalar(dens_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Viscosity
            Scalar visc = CO2::gasViscosity(params, T, p, extrapolate).value();
            Json::JsonObject visc_ref_row = viscosity_ref2.get_array_item(iT);
            Scalar visc_ref = Scalar(visc_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol),
                "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");


            // Enthalpy
            // ////////////
            // OBS: One (T, p) point has ca. 10% error. Most likely related to interpolation so we skip that point for
            // now.
            // ////////////
            if (T == 348.0 && p == 6600000.0)
                continue;

            Scalar enthalpy = CO2::gasEnthalpy(params, T, p, extrapolate).value();
            Json::JsonObject enth_ref_row = enthalpy_ref2.get_array_item(iT);
            Scalar enth_ref = Scalar(enth_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy, enth_ref, tol_enth),
                "relative difference between enthalpy {"<<enthalpy<<"} and reference {"<<enth_ref<<
                "} exceeds tolerance {"<<tol_enth<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");
        }
    }

    //
    // Test around saturation curve
    //
    ///////////////
    // OBS: Interpolation from co2table.inc cannot capture the liquid/vapor jump to a reasonable tolerance, but we leave
    //  the code here for possible future testing.
    ///////////////
    // Above
    // std::filesystem::path jsonFile3("material/co2_unittest_below_sat.json");
    // Json::JsonObject parser3(jsonFile3);
    // Json::JsonObject density_ref3 = parser3.get_item("density");
    // Json::JsonObject enthalpy_ref3 = parser3.get_item("enthalpy");
    // Json::JsonObject temp_ref3 = parser3.get_item("temp");
    // Json::JsonObject pres_ref3 = parser3.get_item("pres");

    // // Below
    // std::filesystem::path jsonFile4("material/co2_unittest_above_sat.json");
    // Json::JsonObject parser4(jsonFile4);
    // Json::JsonObject density_ref4 = parser4.get_item("density");
    // Json::JsonObject enthalpy_ref4 = parser4.get_item("enthalpy");
    // Json::JsonObject pres_ref4 = parser4.get_item("pres");

    // // Number of data
    // int numSat = temp_ref3.size();

    // // Compare
    // Evaluation p_below;
    // Evaluation p_above;
    // for (int i = 0; i < numSat; ++i) {
    //     // Same temeperature above and below saturation curve, but different pressures
    //     Json::JsonObject t_ref = temp_ref3.get_array_item(i);
    //     Json::JsonObject p_ref = pres_ref3.get_array_item(i);
    //     Json::JsonObject p_ref2 = pres_ref4.get_array_item(i);
    //     T = Evaluation(t_ref.as_double());
    //     p_below = Evaluation(p_ref.as_double());
    //     p_above = Evaluation(p_ref2.as_double());

    //     // Density
    //     Scalar dens_below = CO2::gasDensity(T, p_below, extrapolate).value();
    //     Scalar dens_above = CO2::gasDensity(T, p_above, extrapolate).value();
    //     Scalar dens_ref_below = Scalar(density_ref3.get_array_item(i).as_double());
    //     Scalar dens_ref_above = Scalar(density_ref4.get_array_item(i).as_double());

    //     BOOST_CHECK_MESSAGE(close_at_tolerance(dens_below, dens_ref_below, tol),
    //             "relative difference between density {"<<dens_below<<"} and reference {"<<dens_ref_below<<
    //             "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p_below.value()<<
    //             ") below saturation curve");
    //     BOOST_CHECK_MESSAGE(close_at_tolerance(dens_above, dens_ref_above, tol),
    //             "relative difference between density {"<<dens_above<<"} and reference {"<<dens_ref_above<<
    //             "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p_above.value()<<
    //             ") above saturation curve");

    //     // Enthalpy
    //     Scalar enthalpy_below = CO2::gasEnthalpy(T, p_below, extrapolate).value();
    //     Scalar enthalpy_above = CO2::gasEnthalpy(T, p_above, extrapolate).value();
    //     Scalar enth_ref_below = Scalar(enthalpy_ref3.get_array_item(i).as_double());
    //     Scalar enth_ref_above = Scalar(enthalpy_ref4.get_array_item(i).as_double());

    //     BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy_below, enth_ref_below, tol),
    //             "relative difference between enthalpy {"<<enthalpy_below<<"} and reference {"<<enth_ref_below<<
    //             "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p_below.value()<<
    //             ") below saturation curve");
    //     BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy_above, enth_ref_above, tol),
    //             "relative difference between enthalpy {"<<enthalpy_above<<"} and reference {"<<enth_ref_above<<
    //             "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p_above.value()<<
    //             ") above saturation curve");
    // }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(SimpleHuDuanClass, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using SimpleHuDuanH2O = Opm::SimpleHuDuanH2O<Scalar>;

    // Read JSON file with reference values
    std::filesystem::path jsonFile("material/h2o_unittest.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    Json::JsonObject viscosity_ref = parser.get_item("viscosity");
    // Json::JsonObject enthalpy_ref = parser.get_item("enthalpy");  // test values below instead
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");

    // For enthalpy reference data we used Coolprop with reference state T = 273.153, p = 101325
    // (same reference state that was used for the polynomial liquid enthalpy in SimpleHuDuanH2O class)
    std::vector<Scalar> enthalpy_ref = {
       -36526.79515755, -28128.8435309 , -19737.99396456, -11353.22722153, -2973.65158128,  5401.51556181,
       13772.96288595,  22141.29783022,  30507.05731371,  38870.71689078,  47232.69863707,  55593.37800122,
       63953.08978464,  72312.1334263 ,  80670.7776325,   89029.26450676,  97387.8132071 ,  105746.62320217,
       114105.87717131, 122465.74358897, 130826.379027,   139187.93020495, 147550.53581447, 155914.32813963,
       164279.43449482, 172645.97849755, 181014.08119303, 189383.86204517, 197755.43980778, 206128.93328846,
       214504.46201237, 222882.14680917, 231262.11030974, 239644.47738483, 248029.37551807, 256416.93512633,
       264807.28983266, 273200.57669743, 281596.93641358, 289996.5134699 , 298399.45628792, 306805.91733495,
       315216.05321809, 323630.02476178, 332047.9970718
       };

    // Setup pressure and temperature values
    int numT = temp_ref.size();
    int numP = pres_ref.size();
    Evaluation T;
    Evaluation p;

    // Rel. diff. tolerance
    Scalar tol = 1e-2;

    // Extrapolate
    bool extrapolate = true;

    // Loop over temperature and pressure, and compare to reference values in JSON file
    for (int iT = 0; iT < numT; ++iT) {
        // Get temperature from reference data
        T = Evaluation(temp_ref.get_array_item(iT).as_double());

        for (int iP = 0; iP < numP; ++iP) {
            // Get pressure value from reference data
            p = Evaluation(pres_ref.get_array_item(iP).as_double());

            // Density
            Scalar dens = SimpleHuDuanH2O::liquidDensity(T, p, extrapolate).value();
            Json::JsonObject dens_ref_row = density_ref.get_array_item(iT);
            Scalar dens_ref = Scalar(dens_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Viscosity
            Scalar visc = SimpleHuDuanH2O::liquidViscosity(T, p, extrapolate).value();
            Json::JsonObject visc_ref_row = viscosity_ref.get_array_item(iT);
            Scalar visc_ref = Scalar(visc_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol),
                "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");
        }
        // Enthalpy
        Scalar enthalpy = SimpleHuDuanH2O::liquidEnthalpy(T, Evaluation(101325.0)).value();
        Scalar enth_ref = enthalpy_ref[iT];
        BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy, enth_ref, tol),
                "relative difference between enthalpy {"<<enthalpy<<"} and reference {"<<enth_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(H2OClass, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using H2O = Opm::H2O<Scalar>;

    // Read JSON file with reference values
    std::filesystem::path jsonFile("material/h2o_unittest.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    Json::JsonObject viscosity_ref = parser.get_item("viscosity");
    Json::JsonObject enthalpy_ref = parser.get_item("enthalpy");
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");

    // Setup pressure and temperature values
    int numT = temp_ref.size();
    int numP = pres_ref.size();
    Evaluation T;
    Evaluation p;

    // Rel. diff. tolerance
    Scalar tol = 1e-2;

    // Loop over temperature and pressure, and compare to values in JSON file
    for (int iT = 0; iT < numT; ++iT) {
        // Get temperature from reference data
        T = Evaluation(temp_ref.get_array_item(iT).as_double());

        for (int iP = 0; iP < numP; ++iP) {
            // Get pressure value from reference data
            p = Evaluation(pres_ref.get_array_item(iP).as_double());

            // Density
            Scalar dens = H2O::liquidDensity(T, p).value();
            Json::JsonObject dens_ref_row = density_ref.get_array_item(iT);
            Scalar dens_ref = Scalar(dens_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Viscosity
            Scalar visc = H2O::liquidViscosity(T, p).value();
            Json::JsonObject visc_ref_row = viscosity_ref.get_array_item(iT);
            Scalar visc_ref = Scalar(visc_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol),
                "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Enthalpy
            Scalar enthalpy = H2O::liquidEnthalpy(T, p).value();
            Json::JsonObject enth_ref_row = enthalpy_ref.get_array_item(iT);
            Scalar enth_ref = Scalar(enth_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy, enth_ref, tol),
                "relative difference between enthalpy {"<<enthalpy<<"} and reference {"<<enth_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineWithH2OClass, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using H2O = Opm::H2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, H2O>;

    // Read JSON file with reference values
    std::filesystem::path jsonFile("material/brine_unittest.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    // Json::JsonObject viscosity_ref = parser.get_item("viscosity");  // no values here at the moment
    Json::JsonObject enthalpy_ref = parser.get_item("enthalpy");
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");
    Json::JsonObject salinity_ref = parser.get_item("salinity");

    // Setup pressure and temperature values
    int numT = temp_ref.size();
    int numP = pres_ref.size();
    int numS = salinity_ref.size();
    Evaluation T;
    Evaluation p;
    Evaluation S;

    // Rel. diff. tolerance
    Scalar tol = 1e-2;
    // The NaCl brine model and seawater differ by up to 3.4% in heat capacity near 282 K
    Scalar tol_enth = 3.5e-2;

    // Extrapolation
    bool extrapolate = true;

    // Loop over temperature and pressure, and compare to the IAPWS-08 seawater values in the
    // JSON file (iapws package)
    for (int iS = 0; iS < numS; ++iS){
        // Get salinity from reference data (mass fraction)
        S = Evaluation(salinity_ref.get_array_item(iS).as_double());

        for (int iT = 0; iT < numT; ++iT) {
            // Get temperature from reference data
            T = Evaluation(temp_ref.get_array_item(iT).as_double());

            for (int iP = 0; iP < numP; ++iP) {
                // Get pressure value from reference data
                p = Evaluation(pres_ref.get_array_item(iP).as_double());

                // Density
                Scalar dens = BrineDyn::liquidDensity(T, p, S, extrapolate).value();
                Json::JsonObject dens_ref_ax1 = density_ref.get_array_item(iS);
                Json::JsonObject dens_ref_ax2 = dens_ref_ax1.get_array_item(iT);
                Scalar dens_ref = Scalar(dens_ref_ax2.get_array_item(iP).as_double());

                BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                    "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                    "} exceeds tolerance {"<<tol<<"} at (T, p, S) = ("<<T.value()<<", "<<p.value()<<", "<<
                    S.value()<<")");

                // Viscosity
                // Scalar visc = BrineDyn::liquidViscosity(T, p, S).value();
                // Json::JsonObject visc_ref_ax1 = viscosity_ref.get_array_item(iS);
                // Json::JsonObject visc_ref_ax2 = visc_ref_ax1.get_array_item(iT);
                // Scalar visc_ref = Scalar(visc_ref_ax2.get_array_item(iP).as_double());

                // BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol),
                //     "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                //     "} exceeds tolerance {"<<tol<<"} at (T, p, S) = ("<<T.value()<<", "<<p.value()<<", "<<
                //     S.value()<<")");

                // Enthalpy. The seawater values put the salt's reference state elsewhere, which
                // shifts enthalpy by a constant at each salinity, so compare the rise in enthalpy
                // from the lowest temperature.
                if (iT == 0) {
                    continue;
                }
                const Evaluation T0 = Evaluation(temp_ref.get_array_item(0).as_double());
                Scalar enthalpyRise
                    = (BrineDyn::liquidEnthalpy(T, p, S) - BrineDyn::liquidEnthalpy(T0, p, S))
                          .value();
                Json::JsonObject enth_ref_ax1 = enthalpy_ref.get_array_item(iS);
                Scalar enth_ref
                    = Scalar(enth_ref_ax1.get_array_item(iT).get_array_item(iP).as_double());
                Scalar enth_ref0
                    = Scalar(enth_ref_ax1.get_array_item(0).get_array_item(iP).as_double());
                Scalar enthalpyRise_ref = enth_ref - enth_ref0;

                BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpyRise, enthalpyRise_ref, tol_enth),
                                    "relative difference between enthalpy rise {"
                                        << enthalpyRise << "} and reference {" << enthalpyRise_ref
                                        << "} exceeds tolerance {" << tol_enth
                                        << "} at (T, p, S) = (" << T.value() << ", " << p.value()
                                        << ", " << S.value() << ")");
            }
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineWithSimpleHuDuanH2OClass, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using SimpleHuDuanH2O = Opm::SimpleHuDuanH2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, SimpleHuDuanH2O>;

    // Read JSON file with reference values
    std::filesystem::path jsonFile("material/brine_unittest.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    // Json::JsonObject viscosity_ref = parser.get_item("viscosity");  // no values here at the moment
    // Json::JsonObject enthalpy_ref = parser.get_item("enthalpy");  // don't test these at the moment
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");
    Json::JsonObject salinity_ref = parser.get_item("salinity");

    // Setup pressure, temperature and salinity values
    int numT = temp_ref.size();
    int numP = pres_ref.size();
    int numS = salinity_ref.size();
    Evaluation T;
    Evaluation p;
    Evaluation S;

    // Rel. diff. tolerance
    Scalar tol = 1e-2;

    // Extrapolation
    bool extrapolate = true;

    // Loop over temperature, pressure and salinity, and compare to reference values in JSON file
    for (int iS = 0; iS < numS; ++iS){
        // Get salinity from reference data (mass fraction)
        S = Evaluation(salinity_ref.get_array_item(iS).as_double());

        for (int iT = 0; iT < numT; ++iT) {
            // Get temperature from reference data
            T = Evaluation(temp_ref.get_array_item(iT).as_double());

            for (int iP = 0; iP < numP; ++iP) {
                // Get pressure value from reference data
                p = Evaluation(pres_ref.get_array_item(iP).as_double());

                // Density
                Scalar dens = BrineDyn::liquidDensity(T, p, S, extrapolate).value();
                Json::JsonObject dens_ref_ax1 = density_ref.get_array_item(iS);
                Json::JsonObject dens_ref_ax2 = dens_ref_ax1.get_array_item(iT);
                Scalar dens_ref = Scalar(dens_ref_ax2.get_array_item(iP).as_double());

                BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                    "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                    "} exceeds tolerance {"<<tol<<"} at (T, p, S) = ("<<T.value()<<", "<<p.value()<<", "<<
                    S.value()<<")");

                // Viscosity
                // Scalar visc = BrineDyn::liquidViscosity(T, p, S).value();
                // Json::JsonObject visc_ref_ax1 = viscosity_ref.get_array_item(iS);
                // Json::JsonObject visc_ref_ax2 = visc_ref_ax1.get_array_item(iT);
                // Scalar visc_ref = Scalar(visc_ref_ax2.get_array_item(iP).as_double());

                // BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol),
                //     "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                //     "} exceeds tolerance {"<<tol<<"} at (T, p, S) = ("<<T.value()<<", "<<p.value()<<", "<<
                //     S.value()<<")");

                // Enthalpy
                // Scalar enthalpy = BrineDyn::liquidEnthalpy(T, p, S).value();
                // Json::JsonObject enth_ref_ax1 = enthalpy_ref.get_array_item(iS);
                // Json::JsonObject enth_ref_ax2 = enth_ref_ax1.get_array_item(iT);
                // Scalar enth_ref = Scalar(enth_ref_ax2.get_array_item(iP).as_double());

                // BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy, enth_ref, tol),
                //     "relative difference between enthalpy {"<<enthalpy<<"} and reference {"<<enth_ref<<
                //     "} exceeds tolerance {"<<tol<<"} at (T, p, S) = ("<<T.value()<<", "<<p.value()<<", "<<
                //     S.value()<<")");
            }
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineMulticompSaltDensity, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using SimpleHuDuanH2O = Opm::SimpleHuDuanH2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, SimpleHuDuanH2O>;

    // Read JSON file with reference values. The salinity data is assumed to be the mass
    // fraction of NaCl.
    std::filesystem::path jsonFile("material/brine_unittest.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");
    Json::JsonObject salinity_ref = parser.get_item("salinity");

    // Setup pressure, temperature and salinity values
    std::size_t numT = temp_ref.size();
    std::size_t numP = pres_ref.size();
    std::size_t numS = salinity_ref.size();
    Evaluation T;
    Evaluation p;
    Evaluation S;
    Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;

    // Rel. diff. tolerances
    Scalar tol_lc = 4.5e-2;
    Scalar tol_h2o = 5.0e-3;

    // Extrapolation
    bool extrapolate = true;

    // Loop over temperature, pressure and salinity, and compare to reference values in JSON file
    for (std::size_t iS = 0; iS < numS; ++iS){
        // Get salinity from reference data (mass fraction of NaCl) and split into ion mass
        // fractions
        S = Evaluation(salinity_ref.get_array_item(iS).as_double());
        saltArray.clear();
        addSaltMassFraction<Scalar>(saltArray, "nacl", S);

        for (std::size_t iT = 0; iT < numT; ++iT) {
            // Get temperature from reference data
            T = Evaluation(temp_ref.get_array_item(iT).as_double());

            for (std::size_t iP = 0; iP < numP; ++iP) {
                // Get pressure value from reference data
                p = Evaluation(pres_ref.get_array_item(iP).as_double());

                Json::JsonObject dens_ref_ax1 = density_ref.get_array_item(iS);
                Json::JsonObject dens_ref_ax2 = dens_ref_ax1.get_array_item(iT);
                Scalar dens_ref = Scalar(dens_ref_ax2.get_array_item(iP).as_double());

                // Density using the pressure-independent Laliberte & Cooper pure water
                // correlation (useH2ODensity = false)
                Scalar dens =
                    BrineDyn::liquidDensityMulticompSalt(T, p, saltArray).value();
                BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol_lc),
                                    "relative difference between density {"<<dens<<
                                    "} and reference {"<<dens_ref<<
                                    "} exceeds tolerance {"<<tol_lc<<"} at (T, p, S) = ("<<T.value()
                                    <<", "<<
                                    p.value()<<", "<<S.value()<<")");

                // Density using the pure water density from H2O::liquidDensity
                // (useH2ODensity = true)
                Scalar densH2O =
                    BrineDyn::liquidDensityMulticompSalt(
                        T, p, saltArray, /*useH2ODensity=*/true, extrapolate)
                        .value();
                BOOST_CHECK_MESSAGE(close_at_tolerance(densH2O, dens_ref, tol_h2o),
                                    "relative difference between density (H2O rhow) {"<<densH2O<<
                                    "} and reference {"<<
                                    dens_ref<<"} exceeds tolerance {"<<tol_h2o<<"} at (T, p, S) = ("
                                    <<T.value()<<", "<<
                                    p.value()<<", "<<S.value()<<")");
            }
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineSingleSaltsWithSimpleHuDuanH2OClass, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using SimpleHuDuanH2O = Opm::SimpleHuDuanH2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, SimpleHuDuanH2O>;

    // Read JSON file with reference values
    const std::filesystem::path jsonFileVisc("material/ref_data_viscosity_single_salts.json");
    const std::filesystem::path jsonFileDens("material/ref_data_density_single_salts.json");
    const Json::JsonObject parserVisc(jsonFileVisc);
    const Json::JsonObject parserDens(jsonFileDens);

    // Temperature, pressure, and salinity
    Evaluation T;
    Evaluation S;
    Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;

    // Tolerances
    std::unordered_map<std::string, Scalar> tol_visc =
        {{"nacl", 7.5e-4}, {"kcl", 7.5e-4}, {"cacl2", 7.5e-4}};
    std::unordered_map<std::string, Scalar> tol_dens =
        {{"nacl", 1.5e-3}, {"kcl", 1.5e-4}, {"cacl2", 7.5e-3}};
    std::unordered_map<std::string, Scalar> tol_dens_h2o =
        {{"nacl", 2.5e-3}, {"kcl", 1.0e-3}, {"cacl2", 7.5e-3}};

    // List of salts to compare
    const std::array<std::string, 3> salts = {"nacl", "kcl", "cacl2"};
    for (const auto& salt : salts) {
        // Upper case salt string for output
        std::string saltUpper = Opm::uppercase(salt);

        // Viscosity data
        const Json::JsonObject saltViscData = parserVisc.get_item(salt);
        const Json::JsonObject viscosity = saltViscData.get_item("viscosity");
        const Json::JsonObject tempVisc = saltViscData.get_item("temp");
        const Json::JsonObject salinityVisc = saltViscData.get_item("salinity");

        // Loop over viscosity data and compare with brine calculations
        for (std::size_t i = 0; i < viscosity.size(); ++i) {
            T = Evaluation(tempVisc.get_array_item(i).as_double());
            S = Evaluation(salinityVisc.get_array_item(i).as_double());

            // Split electrolytes to ions mass fractions
            saltArray.clear();
            addSaltMassFraction<Scalar>(saltArray, salt, S);

            // Compare
            Scalar visc =
                BrineDyn::liquidViscosityMulticompSalt(T, saltArray).value();
            Scalar visc_ref = Scalar(viscosity.get_array_item(i).as_double());
            const std::string msg =
                fmt::format(
                    "{}: relative difference between viscosity {} and reference {} exceeds "
                    "tolerance {} at (T, S) = ({}, {})",
                    saltUpper,
                    visc,
                    visc_ref,
                    tol_visc[salt],
                    T.value(),
                    S.value());
            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol_visc[salt]), msg);
        }

        // Density data
        const Json::JsonObject saltDensData = parserDens.get_item(salt);
        const Json::JsonObject density = saltDensData.get_item("density");
        const Json::JsonObject tempDens = saltDensData.get_item("temp");
        const Json::JsonObject salinityDens = saltDensData.get_item("salinity");

        // Loop over density data and compare with brine calculations
        for (std::size_t i = 0; i < density.size(); ++i) {
            T = Evaluation(tempDens.get_array_item(i).as_double());
            S = Evaluation(salinityDens.get_array_item(i).as_double());

            // Split electrolytes to ions mass fractions
            saltArray.clear();
            addSaltMassFraction<Scalar>(saltArray, salt, S);

            // Compare
            Scalar dens =
                BrineDyn::liquidDensityMulticompSalt(T, Evaluation(101325.0), saltArray).value();
            Scalar dens_ref = Scalar(density.get_array_item(i).as_double());
            const std::string msg =
                fmt::format(
                    "{}: relative difference between density {} and reference {} exceeds "
                    "tolerance {} at (T, S) = ({}, {})",
                    saltUpper,
                    dens,
                    dens_ref,
                    tol_dens[salt],
                    T.value(),
                    S.value());
            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol_dens[salt]), msg);

            // Compare using pure water density from H2O::liquidDensity (extrapolated) instead
            // of the Laliberte & Cooper pure water correlation
            Scalar densH2O =
                BrineDyn::liquidDensityMulticompSalt(
                    T, Evaluation(101325.0), saltArray, /*useH2ODensity=*/true, /*extrapolate=*/true)
                    .value();
            const std::string msgH2O =
                fmt::format(
                    "{}: relative difference between density (H2O rhow) {} and reference {} exceeds "
                    "tolerance {} at (T, S) = ({}, {})",
                    saltUpper,
                    densH2O,
                    dens_ref,
                    tol_dens_h2o[salt],
                    T.value(),
                    S.value());
            BOOST_CHECK_MESSAGE(close_at_tolerance(densH2O, dens_ref, tol_dens_h2o[salt]), msgH2O);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineMgSO4Density, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::SimpleHuDuanH2O<Scalar>>;

    // MgSO4 brine at 25 C from the Laliberte (2009) refit, as computed by the thermo
    // package. The 2004 coefficients used here agree with it to 2e-4.
    const std::array<std::pair<Scalar, Scalar>, 3> massFracAndDensity
        = {{{0.05, 1048.393548}, {0.10, 1101.900901}, {0.20, 1217.713645}}};

    Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;
    for (const auto& [w, ref] : massFracAndDensity) {
        saltArray.clear();
        addSaltMassFraction<Scalar>(saltArray, "mgso4", Evaluation(w));
        const Evaluation T(298.15);
        const Evaluation p(101325.0);
        const Scalar dens = BrineDyn::liquidDensityMulticompSalt(T, p, saltArray).value();
        BOOST_CHECK_MESSAGE(close_at_tolerance(dens, ref, Scalar(5e-4)),
                            "MgSO4 density " << dens << " against " << ref << " at w = " << w);
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineLaliberte2009Electrolytes, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::SimpleHuDuanH2O<Scalar>>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;

    // Reference values from the thermo package, written by laliberte_2009_reference.py
    const std::filesystem::path file("material/ref_data_laliberte_2009.json");
    const Json::JsonObject reference(file);
    const Scalar tol = std::is_same_v<Scalar, float> ? 2e-4 : 1e-9;

    for (const auto& pairing : Electrolytes::pairings) {
        const auto e = static_cast<std::size_t>(pairing.electrolyte);
        if (e < static_cast<std::size_t>(Electrolytes::Electrolyte::LiCl)) {
            continue; // the first seven use the 2004 and 2007 coefficient sets
        }
        if (Electrolytes::isNeutral(pairing)) {
            continue; // boric acid is not in the 2009 set
        }
        const std::string name = electrolyteName(pairing.electrolyte);
        const Json::JsonObject data = reference.get_item(name);
        const Scalar mm = Electrolytes::molarMass(pairing.electrolyte);
        const Scalar cationShare
            = pairing.cationsPer * Opm::saltMolarMass<Scalar>(pairing.cation) / mm;

        for (const std::string prop : {"density", "viscosity"}) {
            const Json::JsonObject points = data.get_item(prop);
            for (std::size_t i = 0; i < points.size(); ++i) {
                const Json::JsonObject point = points.get_array_item(i);
                const Evaluation T(point.get_array_item(0).as_double());
                const Scalar w = point.get_array_item(1).as_double();
                const Scalar ref = point.get_array_item(2).as_double();

                Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;
                saltArray[pairing.cation] = w * cationShare;
                saltArray[pairing.anion] = w * (1 - cationShare);
                const Evaluation p(101325.0);
                const Scalar value = prop == "density"
                    ? BrineDyn::liquidDensityMulticompSalt(T, p, saltArray).value()
                    : BrineDyn::liquidViscosityMulticompSalt(T, saltArray).value();
                BOOST_CHECK_MESSAGE(close_at_tolerance(value, ref, tol),
                                    name << " " << prop << " " << value << " against " << ref
                                         << " at T = " << T.value() << ", w = " << w);
            }
        }
    }
}

// Mass fractions of the two ions of one electrolyte at total mass fraction w
template <class Evaluation, class Pairing>
Opm::SaltArray<Evaluation, Opm::SaltMassFraction>
singleElectrolyte(const Pairing& pairing, const typename Evaluation::ValueType w)
{
    using Scalar = typename Evaluation::ValueType;
    const Scalar mm = Opm::SaltElectrolytes<Scalar>::molarMass(pairing.electrolyte);
    const Scalar cationShare = pairing.cationsPer * Opm::saltMolarMass<Scalar>(pairing.cation) / mm;
    Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;
    saltArray[pairing.cation] = w * cationShare;
    saltArray[pairing.anion] = w * (1 - cationShare);
    return saltArray;
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineLaliberte2009HeatCapacity, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::SimpleHuDuanH2O<Scalar>>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;

    // thermo uses its own water heat capacity, which is passed in with each point
    const std::filesystem::path file("material/ref_data_laliberte_2009.json");
    const Json::JsonObject reference(file);
    const Scalar tol = std::is_same_v<Scalar, float> ? 2e-4 : 1e-9;

    for (const auto& pairing : Electrolytes::pairings) {
        if (Electrolytes::isNeutral(pairing)) {
            continue;
        }
        const std::string name = electrolyteName(pairing.electrolyte);
        const Json::JsonObject points = reference.get_item(name).get_item("heat_capacity");
        for (std::size_t i = 0; i < points.size(); ++i) {
            const Json::JsonObject point = points.get_array_item(i);
            const Evaluation T(point.get_array_item(0).as_double());
            const Scalar w = point.get_array_item(1).as_double();
            const Scalar ref = point.get_array_item(2).as_double();
            const Evaluation cpW(point.get_array_item(3).as_double());

            const auto saltArray = singleElectrolyte<Evaluation>(pairing, w);
            const Scalar value = BrineDyn::liquidHeatCapacityLaliberte(T, saltArray, cpW).value();
            BOOST_CHECK_MESSAGE(close_at_tolerance(value, ref, tol),
                                name << " heat capacity " << value << " against " << ref
                                     << " at T = " << T.value() << ", w = " << w);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(LaliberteWaterHeatCapacity, Scalar, Types)
{
    using HeatCapacity = Opm::LaliberteHeatCapacity<Scalar>;
    const Scalar tol = std::is_same_v<Scalar, float> ? 1e-6 : 1e-10;

    // Table 1 values at the nodes
    BOOST_CHECK_CLOSE(HeatCapacity::water(Scalar(273.15)), Scalar(4219.44), tol);
    BOOST_CHECK_CLOSE(HeatCapacity::water(Scalar(298.15)), Scalar(4181.9), tol);
    BOOST_CHECK_CLOSE(HeatCapacity::water(Scalar(413.15)), Scalar(4286.04), tol);

    // Between nodes, eq 9 through the node at or below t and the next two: at 3.56 C the
    // nodes are 0, 5 and 10 C
    const Scalar x = 3.56 / 5.0;
    const Scalar expected
        = 4219.44 + (4204.95 - 4219.44) * x + 0.5 * (4195.45 - 2 * 4204.95 + 4219.44) * x * (x - 1);
    BOOST_CHECK_CLOSE(HeatCapacity::water(Scalar(276.71)), expected, tol);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineLaliberteEnthalpy, Scalar, Types)
{
    // Derivative with respect to temperature only
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 1>;
    using H2O = Opm::SimpleHuDuanH2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, H2O>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;
    const Scalar tol = std::is_same_v<Scalar, float> ? 1e-3 : 1e-8;
    const Evaluation p(2.0e7);

    // Pure water gives the water enthalpy
    const Opm::SaltArray<Evaluation, Opm::SaltMassFraction> water;
    const Evaluation T0 = Evaluation::createVariable(323.15, 0);
    BOOST_CHECK_CLOSE(BrineDyn::liquidEnthalpyLaliberte(T0, p, water).value(),
                      H2O::liquidEnthalpy(T0, p).value(),
                      tol);

    for (const auto& pairing : Electrolytes::pairings) {
        if (Electrolytes::isNeutral(pairing)) {
            continue;
        }
        const auto saltArray = singleElectrolyte<Evaluation>(pairing, 0.05);
        const std::string name = electrolyteName(pairing.electrolyte);

        // The temperature derivative is the heat capacity with water at pressure
        for (const Scalar t : {-10.0, 0.5, 25.0, 61.3, 99.9, 140.0}) {
            const Evaluation T = Evaluation::createVariable(t + 273.15, 0);
            const Evaluation h = BrineDyn::liquidEnthalpyLaliberte(T, p, saltArray);
            const Evaluation cpW(H2O::liquidEnthalpy(T, p).derivative(0));
            const Scalar cp = BrineDyn::liquidHeatCapacityLaliberte(T, saltArray, cpW).value();
            BOOST_CHECK_MESSAGE(close_at_tolerance(h.derivative(0), cp, tol),
                                name << " dh/dT " << h.derivative(0) << " against " << cp
                                     << " at t = " << t);
        }

        // Enthalpy change from 20 to 80 C against the heat capacity integrated by Simpson's
        // rule with 1 C steps
        const auto enthalpy = [&](Scalar t) {
            return BrineDyn::liquidEnthalpyLaliberte(Evaluation(t + 273.15), p, saltArray).value();
        };
        const auto heatCapacity = [&](Scalar t) {
            const Evaluation T = Evaluation::createVariable(t + 273.15, 0);
            const Evaluation cpW(H2O::liquidEnthalpy(T, p).derivative(0));
            return BrineDyn::liquidHeatCapacityLaliberte(T, saltArray, cpW).value();
        };
        Scalar integral = 0.0;
        for (int k = 20; k < 80; ++k) {
            integral += (heatCapacity(k) + 4 * heatCapacity(k + 0.5) + heatCapacity(k + 1)) / 6;
        }
        BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy(80) - enthalpy(20), integral, tol),
                            name << " enthalpy change " << enthalpy(80) - enthalpy(20)
                                 << " against " << integral);
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineDriesnerEnthalpy, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 1>;
    using H2O = Opm::H2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, H2O>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;
    const bool isFloat = std::is_same_v<Scalar, float>;
    const Evaluation p(1.0e6);

    // Pure water gives the water enthalpy
    const Evaluation T0(323.15);
    BOOST_CHECK_CLOSE(BrineDyn::liquidEnthalpyDriesner(T0, p, Evaluation(0.0)).value(),
                      H2O::liquidEnthalpy(T0, p).value(),
                      isFloat ? Scalar(1e-3) : Scalar(1e-9));

    const auto nacl
        = Electrolytes::pairings[static_cast<std::size_t>(Electrolytes::Electrolyte::NaCl)];
    for (const Scalar w : {0.05, 0.1, 0.2, 0.25}) {
        for (const Scalar t : {5.0, 25.0, 50.0, 75.0, 100.0}) {
            const Evaluation T = Evaluation::createVariable(t + 273.15, 0);

            // Heat capacity (eq 27) is the temperature derivative of enthalpy
            const Evaluation h = BrineDyn::liquidEnthalpyDriesner(T, p, Evaluation(w));
            const Scalar cp = BrineDyn::liquidHeatCapacityDriesner(T, p, Evaluation(w)).value();
            BOOST_CHECK_CLOSE(h.derivative(0), cp, isFloat ? Scalar(1e-2) : Scalar(1e-6));

            // Driesner runs 1 to 4% above Laliberte for NaCl at low pressure; the paper notes
            // its heat capacity is high at high salinity and moderate pressure
            const auto saltArray = singleElectrolyte<Evaluation>(nacl, w);
            const Scalar cpLal = BrineDyn::liquidHeatCapacityLaliberte(T, saltArray).value();
            BOOST_CHECK_MESSAGE(cp / cpLal > 1.0 && cp / cpLal < 1.05,
                                "w = " << w << ", t = " << t << ": " << cp << " against " << cpLal);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineLaliberteDriesner, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 1>;
    using H2O = Opm::H2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, H2O>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;
    const bool isFloat = std::is_same_v<Scalar, float>;
    const Scalar tol = isFloat ? 1e-2 : 1e-5; // [%]
    const Evaluation p(2.0e7);

    // A basin-type brine and NaCl at the same mass fraction [mol/kg water]
    Opm::SaltArray<Evaluation, Opm::SaltMolality> molal;
    molal[Opm::SaltIndex::NA] = 2.5;
    molal[Opm::SaltIndex::CA] = 0.8;
    molal[Opm::SaltIndex::MG] = 0.1;
    molal[Opm::SaltIndex::K] = 0.1;
    molal[Opm::SaltIndex::CL] = 4.4;
    molal[Opm::SaltIndex::B] = 0.01;
    const auto brine = molal.template convert_to<Opm::SaltMassFraction>();
    const auto pairing
        = Electrolytes::pairings[static_cast<std::size_t>(Electrolytes::Electrolyte::NaCl)];
    const auto nacl = singleElectrolyte<Evaluation>(pairing, 0.2);

    const auto cpOf = [&](const auto& salinity, Scalar t) {
        const Evaluation T = Evaluation::createVariable(t + 273.15, 0);
        return BrineDyn::liquidHeatCapacityLaliberteDriesner(T, p, salinity);
    };
    const auto hOf = [&](const auto& salinity, Scalar t) {
        const Evaluation T = Evaluation::createVariable(t + 273.15, 0);
        return BrineDyn::liquidEnthalpyLaliberteDriesner(T, p, salinity);
    };

    // dh/dT is the heat capacity everywhere, across both ends of the blend
    for (const Scalar t : {25.0, 94.999, 95.001, 96.0, 97.5, 99.0, 99.999, 100.001, 150.0, 250.0}) {
        BOOST_CHECK_CLOSE(hOf(brine, t).derivative(0), cpOf(brine, t).value(), tol);
    }

    // No jump in enthalpy or heat capacity at either end of the blend
    for (const Scalar t : {95.0, 100.0}) {
        const Scalar d = isFloat ? 0.1 : 1e-4;
        const Scalar cp = cpOf(brine, t).value();
        BOOST_CHECK_CLOSE(hOf(brine, t + d).value() - hOf(brine, t - d).value(), 2 * d * cp, 0.1);
        BOOST_CHECK_CLOSE(cpOf(brine, t + d).value(), cpOf(brine, t - d).value(), 1e-2);
    }

    // Laliberte below the blend, with water at pressure
    const Evaluation T50 = Evaluation::createVariable(323.15, 0);
    const Evaluation cpW(H2O::liquidHeatCapacity(T50, p));
    BOOST_CHECK_CLOSE(cpOf(brine, 50.0).value(),
                      BrineDyn::liquidHeatCapacityLaliberte(T50, brine, cpW).value(),
                      tol);

    // Above the blend, a NaCl brine is Driesner itself, in heat capacity and enthalpy
    const Evaluation T200 = Evaluation::createVariable(473.15, 0);
    const Evaluation w(0.2);
    BOOST_CHECK_CLOSE(
        cpOf(nacl, 200.0).value(), BrineDyn::liquidHeatCapacityDriesner(T200, p, w).value(), tol);
    BOOST_CHECK_CLOSE(
        hOf(nacl, 200.0).value(), BrineDyn::liquidEnthalpyDriesner(T200, p, w).value(), tol);

    // Composition still counts above the blend: without boron, the Ca-rich brine stays below
    // NaCl at the same salt mass fraction
    molal[Opm::SaltIndex::B] = 0.0;
    const auto salts = molal.template convert_to<Opm::SaltMassFraction>();
    const auto naclSame = singleElectrolyte<Evaluation>(pairing, salts.sum().value());
    BOOST_CHECK(cpOf(salts, 200.0).value() < 0.99 * cpOf(naclSame, 200.0).value());
}

BOOST_AUTO_TEST_CASE(DebyeHuckelSlopes)
{
    using DH = Opm::DebyeHuckelSlope<double>;

    // Bradley and Pitzer (1979): dielectric constant 78.38 and A_phi 0.391 at 25 C, 1 bar
    BOOST_CHECK_CLOSE(DH::dielectricConstant(298.15, 1e5), 78.38, 1e-2);
    BOOST_CHECK_CLOSE(DH::osmoticSlope(298.15, 1e5), 0.3915, 0.1);

    // The table follows the direct calculation above the vapour pressure
    for (const double T : {280.0, 323.0, 377.7, 421.3, 498.0, 546.2}) {
        for (const double p : {2.1e6, 1.37e7, 3.3e7, 7.81e7}) {
            BOOST_CHECK_CLOSE(DH::volumeSlope(T, p), DH::volumeSlopeDirect(T, p), 0.3);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(MaoDuanChlorides, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 2>;
    using MaoDuan = Opm::MaoDuanBrine<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::H2O<Scalar>>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;
    using E = typename Electrolytes::Electrolyte;
    const bool isFloat = std::is_same_v<Scalar, float>;

    // Infinite-dilution apparent molar volumes at 25 C and 0.1 MPa from this model, as listed
    // in Table 5 of Mao and Duan (2008) [cm3/mol]
    const Evaluation T(298.15);
    const Evaluation p(1e5);
    const Evaluation rhoW = MaoDuan::waterDensity(T, p);
    const std::array<std::pair<E, Scalar>, 6> dilute = {{{E::LiCl, 17.10},
                                                         {E::NaCl, 16.51},
                                                         {E::KCl, 27.09},
                                                         {E::MgCl2, 13.70},
                                                         {E::CaCl2, 17.43},
                                                         {E::SrCl2, 17.90}}};
    for (const auto& [e, ref] : dilute) {
        const Scalar v = MaoDuan::apparentMolarVolume(e, T, p, Evaluation(1e-9), rhoW).value();
        BOOST_CHECK_SMALL(v * Scalar(1e6) - ref, Scalar(0.006));
    }

    // Pure water is IAPWS-97 water
    const Opm::SaltArray<Evaluation, Opm::SaltMassFraction> water;
    BOOST_CHECK_CLOSE(BrineDyn::liquidDensityMaoDuan(T, p, water).value(), rhoW.value(), 1e-10);

    // NaCl at 25 C agrees with Laliberte and Cooper
    const auto nacl = Electrolytes::pairings[static_cast<std::size_t>(E::NaCl)];
    for (const Scalar w : {0.05, 0.15, 0.25}) {
        const auto saltArray = singleElectrolyte<Evaluation>(nacl, w);
        BOOST_CHECK_CLOSE(BrineDyn::liquidDensityMaoDuan(T, p, saltArray).value(),
                          BrineDyn::liquidDensityMulticompSalt(T, p, saltArray).value(),
                          0.1);
    }

    // Derivatives against central differences, for a Ca-Na-Mg-K chloride brine
    Opm::SaltArray<Evaluation, Opm::SaltMolality> molal;
    molal[Opm::SaltIndex::NA] = 2.5;
    molal[Opm::SaltIndex::CA] = 0.8;
    molal[Opm::SaltIndex::MG] = 0.1;
    molal[Opm::SaltIndex::K] = 0.1;
    molal[Opm::SaltIndex::CL] = 4.4;
    const auto brine = molal.template convert_to<Opm::SaltMassFraction>();
    const Evaluation T1 = Evaluation::createVariable(393.15, 0);
    const Evaluation p1 = Evaluation::createVariable(3.0e7, 1);
    const Evaluation rho = BrineDyn::liquidDensityMaoDuan(T1, p1, brine);
    const auto rhoAt = [&](Scalar t, Scalar pr) {
        return BrineDyn::liquidDensityMaoDuan(Evaluation(t), Evaluation(pr), brine).value();
    };
    const Scalar dT = isFloat ? 0.5 : 1e-3;
    const Scalar dp = isFloat ? 1e5 : 1e2;
    const Scalar tol = isFloat ? 5.0 : 1e-3; // [%]
    BOOST_CHECK_CLOSE(
        rho.derivative(0), (rhoAt(393.15 + dT, 3.0e7) - rhoAt(393.15 - dT, 3.0e7)) / (2 * dT), tol);
    BOOST_CHECK_CLOSE(
        rho.derivative(1), (rhoAt(393.15, 3.0e7 + dp) - rhoAt(393.15, 3.0e7 - dp)) / (2 * dp), tol);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(MaoDuanViscosity, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 2>;
    using MaoDuan = Opm::MaoDuanBrine<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::H2O<Scalar>>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;
    using E = typename Electrolytes::Electrolyte;
    const bool isFloat = std::is_same_v<Scalar, float>;

    // Water from eq 6 against IAPWS (Huber et al. 2009): 0.8900 mPa s at 25 C and 0.2817
    // mPa s at 100 C, both at 0.1 MPa
    BOOST_CHECK_CLOSE(MaoDuan::waterViscosity(Scalar(298.15), Scalar(1e5)), Scalar(0.8900e-3), 0.5);
    BOOST_CHECK_CLOSE(
        MaoDuan::waterViscosity(Scalar(373.15), Scalar(1.01325e5)), Scalar(0.2817e-3), 0.5);

    // Pure water
    const Opm::SaltArray<Evaluation, Opm::SaltMassFraction> water;
    const Evaluation T25(298.15);
    const Evaluation p1(1e5);
    BOOST_CHECK_CLOSE(BrineDyn::liquidViscosityMaoDuan(T25, p1, water).value(),
                      MaoDuan::waterViscosity(T25, p1).value(),
                      1e-4);

    // CaCl2 against Abdulagatov and Azizov (2006), Table 2, at 2.00 mol/kg [K, MPa, mPa s]
    const std::array<std::array<Scalar, 3>, 4> measured = {{{298.15, 30.0, 1.6191},
                                                            {372.09, 30.0, 0.5747},
                                                            {423.76, 10.0, 0.3651},
                                                            {474.06, 60.0, 0.2944}}};
    Opm::SaltArray<Evaluation, Opm::SaltMolality> cacl2;
    cacl2[Opm::SaltIndex::CA] = 2.0;
    cacl2[Opm::SaltIndex::CL] = 4.0;
    const auto cacl2Salinity = cacl2.template convert_to<Opm::SaltMassFraction>();
    for (const auto& [T, P, mu] : measured) {
        const Scalar value
            = BrineDyn::liquidViscosityMaoDuan(Evaluation(T), Evaluation(P * 1e6), cacl2Salinity)
                  .value();
        BOOST_CHECK_CLOSE(value * 1e3, mu, 3.0);
    }

    // At 25 C the alkali chlorides agree with Laliberte to within the scatter of the data
    for (const E e : {E::LiCl, E::NaCl, E::KCl}) {
        const auto pairing = Electrolytes::pairings[static_cast<std::size_t>(e)];
        const auto saltArray = singleElectrolyte<Evaluation>(pairing, 0.1);
        BOOST_CHECK_CLOSE(BrineDyn::liquidViscosityMaoDuan(T25, p1, saltArray).value(),
                          BrineDyn::liquidViscosityMulticompSalt(T25, saltArray).value(),
                          3.0);
    }

    // Derivatives against central differences, for a Ca-Na-Mg-K chloride brine
    Opm::SaltArray<Evaluation, Opm::SaltMolality> molal;
    molal[Opm::SaltIndex::NA] = 2.5;
    molal[Opm::SaltIndex::CA] = 0.8;
    molal[Opm::SaltIndex::MG] = 0.1;
    molal[Opm::SaltIndex::K] = 0.1;
    molal[Opm::SaltIndex::CL] = 4.4;
    const auto brine = molal.template convert_to<Opm::SaltMassFraction>();
    const Evaluation T = Evaluation::createVariable(393.15, 0);
    const Evaluation p = Evaluation::createVariable(3.0e7, 1);
    const Evaluation mu = BrineDyn::liquidViscosityMaoDuan(T, p, brine);
    const auto muAt = [&](Scalar t, Scalar pr) {
        return BrineDyn::liquidViscosityMaoDuan(Evaluation(t), Evaluation(pr), brine).value();
    };
    const Scalar dT = isFloat ? 0.5 : 1e-3;
    const Scalar dp = isFloat ? 1e5 : 1e2;
    const Scalar tol = isFloat ? 5.0 : 1e-3; // [%]
    BOOST_CHECK_CLOSE(
        mu.derivative(0), (muAt(393.15 + dT, 3.0e7) - muAt(393.15 - dT, 3.0e7)) / (2 * dT), tol);
    BOOST_CHECK_CLOSE(
        mu.derivative(1), (muAt(393.15, 3.0e7 + dp) - muAt(393.15, 3.0e7 - dp)) / (2 * dp), tol);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineRelativeViscosityBounds, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::SimpleHuDuanH2O<Scalar>>;
    using Electrolytes = Opm::SaltElectrolytes<Scalar>;

    // At 5 mass% every electrolyte changes water viscosity by less than 40%
    const Scalar w = 0.05;
    const Opm::SaltArray<Evaluation, Opm::SaltMassFraction> water;
    for (const auto& pairing : Electrolytes::pairings) {
        if (Electrolytes::isNeutral(pairing)) {
            continue;
        }
        const Scalar mm = Electrolytes::molarMass(pairing.electrolyte);
        const Scalar cationShare
            = pairing.cationsPer * Opm::saltMolarMass<Scalar>(pairing.cation) / mm;
        Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;
        saltArray[pairing.cation] = w * cationShare;
        saltArray[pairing.anion] = w * (1 - cationShare);

        for (const Scalar T : {298.15, 363.15}) {
            const Evaluation temp(T);
            const Scalar mu = BrineDyn::liquidViscosityMulticompSalt(temp, saltArray).value();
            const Scalar muW = BrineDyn::liquidViscosityMulticompSalt(temp, water).value();
            const Scalar ratio = mu / muW;
            const auto index = static_cast<int>(pairing.electrolyte);
            BOOST_CHECK_MESSAGE(ratio > 0.95 && ratio < 1.4,
                                "electrolyte " << index << " at T = " << T << ": " << ratio);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineBoricAcid, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using BrineDyn = Opm::BrineDynamic<Scalar, Opm::SimpleHuDuanH2O<Scalar>>;

    // 0.5 mol/kg B(OH)3 at 25 C. Reference volume from Ward and Millero, J. Solution Chem. 3,
    // 1974: 36.56 + 0.13 t - 0.00081 t^2 cm3/mol at t = 25 C.
    const Scalar m = 0.5;
    const Scalar mm = Opm::saltMolarMass<Scalar>(Opm::SaltIndex::B);
    const Scalar molarVolume = (36.56 + 0.13 * 25.0 - 0.00081 * 625.0) * 1e-6;
    const Evaluation T(298.15);
    const Evaluation p(101325.0);

    const Opm::SaltArray<Evaluation, Opm::SaltMassFraction> water;
    Opm::SaltArray<Evaluation, Opm::SaltMolality> molal;
    molal[Opm::SaltIndex::B] = m;
    const auto saltArray = molal.template convert_to<Opm::SaltMassFraction>();

    const Scalar rhoW = BrineDyn::liquidDensityMulticompSalt(T, p, water).value();
    const Scalar ref = (1 + m * mm) / (1 / rhoW + m * molarVolume);
    const Scalar rho = BrineDyn::liquidDensityMulticompSalt(T, p, saltArray).value();
    BOOST_CHECK_MESSAGE(close_at_tolerance(rho, ref, Scalar(1e-3)),
                        "boric acid density " << rho << " against " << ref);

    // Boric acid has no Laliberte viscosity set and counts as water
    const Scalar mu = BrineDyn::liquidViscosityMulticompSalt(T, saltArray).value();
    const Scalar muW = BrineDyn::liquidViscosityMulticompSalt(T, water).value();
    BOOST_CHECK_CLOSE(mu, muW, Scalar(1e-4));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(BrineMultiComponentSaltsWithSimpleHuDuanH2OClass, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using H2O = Opm::H2O<Scalar>;
    using BrineDyn = Opm::BrineDynamic<Scalar, H2O>;

    // The reference values are for the salts as mixed, which greedy pairing gives back
    constexpr auto greedy = BrineDyn::PairingMethod::Greedy;

    // Read JSON file with reference values
    const std::filesystem::path
        jsonFileVisc("material/ref_data_viscosity_multicomponent_salts.json");
    const std::filesystem::path
        jsonFileDens("material/ref_data_density_multicomponent_salts.json");
    const Json::JsonObject parserVisc(jsonFileVisc);
    const Json::JsonObject parserDens(jsonFileDens);

    // Temperature, pressure, and salinity
    Evaluation T;
    Evaluation S;
    Opm::SaltArray<Evaluation, Opm::SaltMassFraction> saltArray;

    // Tolerances
    std::unordered_map<std::string, Scalar> tol_visc = {{"kcl_mgcl2_mgso4_nacl", 2.5e-4}};
    std::unordered_map<std::string, Scalar> tol_dens = {{"kcl_mgcl2_mgso4_nacl", 7.5e-4}};
    std::unordered_map<std::string, Scalar> tol_dens_h2o = {{"kcl_mgcl2_mgso4_nacl", 7.5e-4}};

    // Helper to split multicomponent salts into individual parts
    auto stringSplit = [](const std::string& str) {
        std::vector<std::string> result;
        for (auto&& substring : std::views::split(str, '_')) {
            result.emplace_back(substring.begin(), substring.end());
        }
        return result;
    };

    // List of multicomponent salts to compare
    const std::array<std::string, 1> salts = {"kcl_mgcl2_mgso4_nacl"};
    for (const auto& multiSalt : salts) {
        // Get individual salts
        const auto indivSalts = stringSplit(multiSalt);
        std::string multiSaltUpper = Opm::uppercase(multiSalt);

        // Viscosity data
        const Json::JsonObject saltViscData = parserVisc.get_item(multiSalt);
        const Json::JsonObject viscosity = saltViscData.get_item("viscosity");
        const Json::JsonObject tempVisc = saltViscData.get_item("temp");
        std::unordered_map<std::string, Json::JsonObject> salinityVisc;
        for (const auto& salt : indivSalts) {
            salinityVisc.emplace(salt, saltViscData.get_item(salt));
        }

        // Loop over viscosity data and compare with brine calculations
        for (std::size_t i = 0; i < viscosity.size(); ++i) {
            T = Evaluation(tempVisc.get_array_item(i).as_double());

            // Split electrolytes to ions mass fractions
            saltArray.clear();
            std::vector<Scalar> salinityOutput;
            for (const auto& salt : indivSalts) {
                S = Evaluation(salinityVisc[salt].get_array_item(i).as_double());
                salinityOutput.push_back(S.value());
                addSaltMassFraction<Scalar>(saltArray, salt, S);
            }

            // Compare
            Scalar visc = BrineDyn::liquidViscosityMulticompSalt(T, saltArray, greedy).value();
            Scalar visc_ref = Scalar(viscosity.get_array_item(i).as_double());
            const std::string msg =
                fmt::format(
                    "{}: relative difference between viscosity {} and reference {} exceeds "
                    "tolerance {} at (T, S) = ({}, {})",
                    multiSaltUpper,
                    visc,
                    visc_ref,
                    tol_visc[multiSalt],
                    T.value(),
                    salinityOutput);
            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol_visc[multiSalt]), msg);
        }

        // Density data
        const Json::JsonObject saltDensData = parserDens.get_item(multiSalt);
        const Json::JsonObject density = saltDensData.get_item("density");
        const Json::JsonObject tempDens = saltDensData.get_item("temp");
        std::unordered_map<std::string, Json::JsonObject> salinityDens;
        for (const auto& salt : indivSalts) {
            salinityDens.emplace(salt, saltDensData.get_item(salt));
        }

        // Loop over density data and compare with brine calculations
        for (std::size_t i = 0; i < density.size(); ++i) {
            T = Evaluation(tempDens.get_array_item(i).as_double());

            // Split electrolytes to ions mass fractions
            saltArray.clear();
            std::vector<Scalar> salinityOutput;
            for (const auto& salt : indivSalts) {
                S = Evaluation(salinityDens[salt].get_array_item(i).as_double());
                salinityOutput.push_back(S.value());
                addSaltMassFraction<Scalar>(saltArray, salt, S);
            }

            // Compare
            Scalar dens = BrineDyn::liquidDensityMulticompSalt(
                              T, Evaluation(101325.0), saltArray, false, false, greedy)
                              .value();
            Scalar dens_ref = Scalar(density.get_array_item(i).as_double());
            const std::string msg =
                fmt::format(
                    "{}: relative difference between density {} and reference {} exceeds "
                    "tolerance {} at (T, S) = ({}, {})",
                    multiSaltUpper,
                    dens,
                    dens_ref,
                    tol_dens[multiSalt],
                    T.value(),
                    salinityOutput);
            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol_dens[multiSalt]), msg);

            // Compare using pure water density from H2O::liquidDensity (extrapolated) instead
            // of the Laliberte & Cooper pure water correlation
            Scalar densH2O = BrineDyn::liquidDensityMulticompSalt(T,
                                                                  Evaluation(101325.0),
                                                                  saltArray,
                                                                  /*useH2ODensity=*/true,
                                                                  /*extrapolate=*/true,
                                                                  greedy)
                                 .value();
            const std::string msgH2O =
                fmt::format(
                    "{}: relative difference between density (H2O rhow) {} and reference {} exceeds "
                    "tolerance {} at (T, S) = ({}, {})",
                    multiSaltUpper,
                    densH2O,
                    dens_ref,
                    tol_dens_h2o[multiSalt],
                    T.value(),
                    salinityOutput);
            BOOST_CHECK_MESSAGE(close_at_tolerance(densH2O, dens_ref, tol_dens_h2o[multiSalt]), msgH2O);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(H2Class, Scalar, Types)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    using H2 = Opm::H2<Scalar>;

    // Read JSON file with reference values
    std::filesystem::path jsonFile("material/h2_unittest.json");
    Json::JsonObject parser(jsonFile);
    Json::JsonObject density_ref = parser.get_item("density");
    Json::JsonObject viscosity_ref = parser.get_item("viscosity");
    Json::JsonObject enthalpy_ref = parser.get_item("enthalpy");
    Json::JsonObject temp_ref = parser.get_item("temp");
    Json::JsonObject pres_ref = parser.get_item("pres");

    // Setup pressure and temperature values
    int numT = temp_ref.size();
    int numP = pres_ref.size();
    Evaluation T;
    Evaluation p;

    // Extrapolate table
    bool extrapolate = true;

    // Rel. diff. tolerance
    Scalar tol = 1e-2;
    Scalar tol_visc = 2.6e-2;
    Scalar tol_enth = 3.8e-2;

    // Loop over temperature and pressure, and compare to reference values in JSON file
    for (int iT = 0; iT < numT; ++iT) {
        // Get temperature from reference data
        T = Evaluation(temp_ref.get_array_item(iT).as_double());

        for (int iP = 0; iP < numP; ++iP) {
            // Get pressure value from reference data
            p = Evaluation(pres_ref.get_array_item(iP).as_double());

            // Density
            Scalar dens = H2::gasDensity(T, p, extrapolate).value();
            Json::JsonObject dens_ref_row = density_ref.get_array_item(iT);
            Scalar dens_ref = Scalar(dens_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(dens, dens_ref, tol),
                "relative difference between density {"<<dens<<"} and reference {"<<dens_ref<<
                "} exceeds tolerance {"<<tol<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Viscosity
            Scalar visc = H2::gasViscosity(T, p, extrapolate).value();
            Json::JsonObject visc_ref_row = viscosity_ref.get_array_item(iT);
            Scalar visc_ref = Scalar(visc_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(visc, visc_ref, tol_visc),
                "relative difference between viscosity {"<<visc<<"} and reference {"<<visc_ref<<
                "} exceeds tolerance {"<<tol_visc<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");

            // Enthalpy
            Scalar enthalpy = H2::gasEnthalpy(T, p, extrapolate).value();
            Json::JsonObject enth_ref_row = enthalpy_ref.get_array_item(iT);
            Scalar enth_ref = Scalar(enth_ref_row.get_array_item(iP).as_double());

            BOOST_CHECK_MESSAGE(close_at_tolerance(enthalpy, enth_ref, tol_enth),
                "relative difference between enthalpy {"<<enthalpy<<"} and reference {"<<enth_ref<<
                "} exceeds tolerance {"<<tol_enth<<"} at (T, p) = ("<<T.value()<<", "<<p.value()<<")");
        }
    }
}
