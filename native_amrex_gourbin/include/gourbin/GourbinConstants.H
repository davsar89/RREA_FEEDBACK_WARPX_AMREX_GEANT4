#ifndef GOURBIN_CONSTANTS_H
#define GOURBIN_CONSTANTS_H

namespace gourbin {

inline constexpr double qe = 1.602176634e-19;
inline constexpr double eps0 = 8.8541878128e-12;
inline constexpr double default_ez_v_per_m = -400000.0;
inline constexpr double default_acceleration_z_max_m = 400.0;
inline constexpr double default_domain_radius_m = 1200.0;
inline constexpr double default_domain_height_m = 3000.0;
inline constexpr double density_floor_m3 = 1.0;
inline constexpr double minimum_beta = eps0;

}  // namespace gourbin

#endif

