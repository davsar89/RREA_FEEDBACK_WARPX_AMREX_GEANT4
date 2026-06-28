# Required implementation patch for full RREA MC/PIC without photon feedback

Replace production-mode `GourbinParticleInteraction::Apply` with a true particle loop:

```cpp
for each tile of rrea_electrons:
  for each particle p:
    x,z = particle position
    E = gather_E_from_WarpX(x,z)
    p_hat = normalized momentum
    E_parallel = dot(E, p_hat)

    energy = kinetic_energy(p)
    density_ratio = air_density_ratio(x,z)
    drag = drag_table(energy) * density_ratio
    collision_loss = collision_loss_table(energy) * density_ratio
    ion_pair_mfp = ion_pair_mfp_table(energy) / density_ratio
    hard_mfp = hard_moller_mfp_table(energy) / density_ratio
    theta_rms = theta_rms_table(energy) * sqrt(ds * density_ratio)

    // continuous energy evolution
    dE_field = E_parallel * ds
    dE_drag = drag * ds
    energy_new = energy + dE_field - dE_drag

    // low-energy ion pairs
    n_low_pairs = weight * collision_loss * ds / W_air
    deposit S_low_electron and S_positive_ion with n_low_pairs

    // hard Moller secondary
    if random() < 1 - exp(-ds/hard_mfp):
        Tsec = sample_moller_secondary_cdf(primary_energy, random())
        if Tsec >= low_energy_cutoff:
            create native rrea_electrons secondary
        else:
            deposit low-energy source
        subtract Tsec from primary energy

    // scattering
    rotate momentum by sampled small-angle Gaussian with theta_rms

    if energy_new < low_energy_cutoff or E_parallel <= drag:
        demote to low-energy mesh / remove from kinetic species
    else:
        update momentum with energy_new and direction
```

Photon creation and photon interaction must be disabled for this no-photon-feedback campaign.
