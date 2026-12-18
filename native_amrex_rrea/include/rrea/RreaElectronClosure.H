#ifndef RREA_ELECTRON_CLOSURE_H
#define RREA_ELECTRON_CLOSURE_H

#include "rrea/RreaGpu.H"
#include <cmath>
#include <cstddef>

namespace rrea {

// The dry-air closure's piecewise model in E/N, shared by CPU and GPU. Every
// column interpolates log-linearly in E/N where both bracketing nodes are
// positive and linearly in log(E/N) otherwise, which carries the two-body
// attachment and ionization onsets across their zero nodes. Range policy
// remains explicit: hold below, report above, reject nonfinite/negative E/N.
// The validated CSV loader is LowEnergyElectronClosure::Load.
enum class RreaClosureRangeStatus { InRange, HeldBelow, AboveRange, Invalid };

// Column order of the view's row-major values, all at the reference density N0.
enum RreaClosureColumn : int {
    kClosureK0, kClosureNu2, kClosureNu3, kClosureNuIon, kClosureDL, kClosureDT,
    kClosureColumns
};

template<class Real>
struct ElectronClosureCoefficientsT {
    Real k0_flux_ref_m2_per_vs = Real(0.0);
    Real nu2_ref_per_s = Real(0.0);    // two-body attachment
    Real nu3_ref_per_s = Real(0.0);    // three-body attachment
    Real nu_ion_ref_per_s = Real(0.0); // impact ionization
    Real longitudinal_diffusion_ref_m2_per_s = Real(0.0);
    Real transverse_diffusion_ref_m2_per_s = Real(0.0);
};

template<class Real>
struct ElectronClosureViewT {
    std::size_t size = 0;
    double const* m_en_td = nullptr;
    double const* m_log_en_td = nullptr;
    double const* m_values = nullptr;     // [node * kClosureColumns + column]
    double const* m_log_values = nullptr; // log of positive values, else 0

    [[nodiscard]] RREA_HOST_DEVICE ElectronClosureCoefficientsT<Real> Evaluate(
        double en_td, RreaClosureRangeStatus& status) const noexcept
    {
        if (size == 0 || !std::isfinite(en_td) || en_td < 0.0) {
            status = RreaClosureRangeStatus::Invalid;
            return {};
        }
        status = en_td < m_en_td[0] ? RreaClosureRangeStatus::HeldBelow
            : en_td > m_en_td[size - 1] ? RreaClosureRangeStatus::AboveRange
            : RreaClosureRangeStatus::InRange;
        // End nodes hold; an exact interior node returns its stored values.
        std::size_t lo = en_td <= m_en_td[0] ? 0 : size - 1U;
        std::size_t hi = lo;
        double f = 0.0;
        if (en_td > m_en_td[0] && en_td < m_en_td[size - 1]) {
            // upper_bound on the immutable device view (no host STL iterator).
            std::size_t first = 0, last = size;
            while (first < last) {
                auto const middle = first + (last - first) / 2;
                if (m_en_td[middle] <= en_td) { first = middle + 1; }
                else { last = middle; }
            }
            lo = first - 1U;
            hi = en_td == m_en_td[lo] ? lo : first;
            f = hi == lo ? 0.0 : (std::log(en_td) - m_log_en_td[lo])
                / (m_log_en_td[hi] - m_log_en_td[lo]);
        }
        double v[kClosureColumns];
        for (int c = 0; c < kClosureColumns; ++c) {
            double const y0 = m_values[lo * kClosureColumns + c];
            double const y1 = m_values[hi * kClosureColumns + c];
            double const l0 = m_log_values[lo * kClosureColumns + c];
            double const l1 = m_log_values[hi * kClosureColumns + c];
            v[c] = hi == lo ? y0
                : y0 > 0.0 && y1 > 0.0 ? std::exp(l0 + f * (l1 - l0))
                : y0 + f * (y1 - y0);
        }
        return {static_cast<Real>(v[kClosureK0]), static_cast<Real>(v[kClosureNu2]),
                static_cast<Real>(v[kClosureNu3]), static_cast<Real>(v[kClosureNuIon]),
                static_cast<Real>(v[kClosureDL]), static_cast<Real>(v[kClosureDT])};
    }
};

} // namespace rrea
#endif
