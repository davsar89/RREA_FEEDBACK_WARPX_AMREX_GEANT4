#include "RreaTransportStep.H"

namespace rrea::warpx {
void TransportStep::ApplyPhotonTransport()
{
    DispatchSpecies<RreaSecondarySpecies::Photon>(coupling.PhotonSpeciesName(),
        invalidated_photons, repositioned_photons);
}
} // namespace rrea::warpx
