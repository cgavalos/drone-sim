#ifndef CONSTANTS_HPP__
#define CONSTANTS_HPP__

constexpr double kg_L = 1000.0;
constexpr double g_cm3 = 100.0 * 100.0 * 100.0 / 1000.0;
constexpr double seawater_density = 1.025 * kg_L;
constexpr double air_density = 1.225;
constexpr double pvc_density = 1.4 * g_cm3;
constexpr double pla_density_low = 1210.0;
constexpr double pla_density_high = 1430.0;
constexpr double pla_density = (pla_density_low + pla_density_high) / 2;
constexpr double lead_density = 11.348 * g_cm3;

constexpr double foot = 0.3048;
constexpr double inch = foot / 12;
constexpr double pvc_4in_schedule_40_inner_diameter = 4.026 * inch;
constexpr double pvc_4in_schedule_40_outer_diameter = 4.5 * inch;

#endif