#include "RreaTransportStep.H"

namespace rrea::warpx {
void TransportStep::ApplyPositronTransport()
{
    DispatchSpecies<RreaSecondarySpecies::Positron>(coupling.PositronSpeciesName(),
        invalidated_positrons, repositioned_positrons);
}
} // namespace rrea::warpx
