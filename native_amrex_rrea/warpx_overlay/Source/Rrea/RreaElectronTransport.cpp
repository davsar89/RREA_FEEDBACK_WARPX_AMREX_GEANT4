#include "RreaTransportStep.H"

namespace rrea::warpx {
void TransportStep::ApplyElectronTransport()
{
    DispatchSpecies<RreaSecondarySpecies::Electron>(coupling.ElectronSpeciesName(),
        invalidated_particles, repositioned_electrons);
}
} // namespace rrea::warpx
