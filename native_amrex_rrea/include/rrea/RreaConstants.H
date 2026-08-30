#ifndef RREA_CONSTANTS_H
#define RREA_CONSTANTS_H

namespace rrea {

inline constexpr double qe = 1.602176634e-19;
inline constexpr double eps0 = 8.8541878128e-12;
inline constexpr double pi = 3.141592653589793238462643383279502884;
inline constexpr double me_c2_eV = 510998.95000;
inline constexpr double c_m_per_s = 299792458.0;
// Loschmidt number density (dry air, 0 C, 1 atm): the density every REDUCED
// fluid mobility/attachment coefficient is quoted at, and the density the
// fluid transport density ratio is relative to.  1 Td = 1e-21 V m^2.
inline constexpr double n_loschmidt_m3 = 2.6868e25;
inline constexpr double townsend_v_m2 = 1.0e-21;
// Mean energy expended per ion pair in dry air.  ICRU Report 31 (1979),
// electron W value for air.  This is one project constant, not an optional
// transport-table property.
inline constexpr double mean_energy_per_ion_pair_air_eV = 33.97;

}  // namespace rrea

#endif
