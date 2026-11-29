#ifndef CONSTANTS_HPP__
#define CONSTANTS_HPP__

#include <numbers>

constexpr double kg_L = 1000.0;
constexpr double g_cm3 = 100.0 * 100.0 * 100.0 / 1000.0;
constexpr double seawater_density = 1.025 * kg_L;
constexpr double air_density = 1.225;
constexpr double pvc_density = 1.4 * g_cm3;
constexpr double pla_density_low = 1210.0;
constexpr double pla_density_high = 1430.0;
constexpr double pla_density_average = (pla_density_low + pla_density_high) / 2;
constexpr double lead_density = 11.348 * g_cm3;

constexpr double foot = 0.3048;
constexpr double inch = foot / 12;
constexpr double pvc_4in_schedule_40_inner_diameter = 4.026 * inch;
constexpr double pvc_4in_schedule_40_outer_diameter = 4.5 * inch;

constexpr double dynamic_viscosity_air_18c = 18.03e-6;
constexpr double dynamic_viscosity_seawater_18c = 0.00114;

constexpr double density_seawater_18c = 1025;
constexpr double density_air_18c = 1.212;
constexpr double gravitational_acceleration = 9.81;
constexpr double average_sea_wavelength = 130;
constexpr double low_sea_period = 0.2;
constexpr double high_sea_period = 9;
constexpr double average_sea_period = (low_sea_period + high_sea_period) / 2;
constexpr double lb = 0.4535924;

constexpr double deg = std::numbers::pi / 180;

constexpr double knot = 0.5144444;
constexpr double rpm = 2 * std::numbers::pi / 60;
constexpr double mm = 1e-3;

#endif