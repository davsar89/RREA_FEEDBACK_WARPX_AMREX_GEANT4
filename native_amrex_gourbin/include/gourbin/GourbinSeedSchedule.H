#ifndef GOURBIN_SEED_SCHEDULE_H
#define GOURBIN_SEED_SCHEDULE_H

#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <cstddef>
#include <string>

namespace gourbin {

struct GourbinSeedEvent {
    std::string case_id;
    int macro_index = -1;
    amrex::Real time_s = 0.0;
    amrex::Real x_m = 0.0;
    amrex::Real y_m = 0.0;
    amrex::Real z_m = 0.0;
    amrex::Real r_m = 0.0;
    amrex::Real kinetic_energy_eV = 0.0;
    amrex::Real ux = 0.0;
    amrex::Real uy = 0.0;
    amrex::Real uz = 0.0;
    amrex::Real weight_real_electrons = 0.0;
};

class GourbinSeedSchedule {
public:
    void Load(std::string const& path, std::string const& case_id);

    [[nodiscard]] bool Empty() const noexcept;
    [[nodiscard]] std::size_t Size() const noexcept;
    [[nodiscard]] std::string const& Path() const noexcept;
    [[nodiscard]] std::string const& CaseId() const noexcept;
    [[nodiscard]] std::string const& Sha256() const noexcept;
    [[nodiscard]] GourbinSeedEvent const& Event(std::size_t index) const;

private:
    std::string m_path;
    std::string m_case_id;
    std::string m_sha256;
    amrex::Vector<GourbinSeedEvent> m_events;
};

}  // namespace gourbin

#endif
