"""Independent, focused checks for the optical-source coupling."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import rrea_cloud_scattering as cloud
from compute_rrea_optical_emissions import (
    E_PHOTON_337_J,
    E_PHOTON_777_J,
    enhancement_337,
    fy337_ph_per_mev,
    native_pair_source_series,
)


def test_photon_energies_are_hc_over_lambda() -> None:
    h, c = 6.62607015e-34, 299792458.0
    assert E_PHOTON_337_J == pytest.approx(h * c / 337.1e-9, rel=1e-3)
    assert E_PHOTON_777_J == pytest.approx(h * c / 777.4e-9, rel=1e-3)


def test_fy337_matches_the_airfly_absolute_yield() -> None:
    # AIRFLY final absolute 337 nm yield in dry air: 5.61 +/- 0.06 (stat)
    # +/- 0.21 (syst) photons/MeV at 1013 hPa, 293 K (Ave et al., Astropart.
    # Phys. 42 (2013) 90) -- independent of the 800 hPa anchor the code uses.
    assert fy337_ph_per_mev(np.array([1013.25]), np.array([293.0]))[0] == (
        pytest.approx(5.61, abs=0.22))
    # More pressure quenches harder, monotonically.
    yields = fy337_ph_per_mev(
        np.array([100.0, 400.0, 1013.25]), np.full(3, 260.0))
    assert yields[0] > yields[1] > yields[2] > 0.0


def test_xu_enhancement_is_not_extrapolated_below_16_td() -> None:
    values = enhancement_337(np.array([0.0, 10.0, 15.999, 16.0, 46.5]))
    np.testing.assert_array_equal(values[:3], np.ones(3))
    assert values[3] == 1.0  # Xu's 16 Td point is the deposition baseline
    assert values[4] > values[3]


def test_zero_native_pair_source_is_rejected() -> None:
    native_cumulative = np.zeros(5)
    with pytest.raises(SystemExit, match="no positive native ion-pair source"):
        native_pair_source_series(
            np.arange(5.0), native_cumulative, native_cumulative, 3.0
        )


def test_native_source_moments_recover_rate_and_altitude() -> None:
    t = np.array([0.0, 1.0, 2.0, 3.0])
    cumulative_weight = np.array([0.0, 2.0, 2.0, 6.0])
    cumulative_z_weighted = np.array([0.0, 200.0, 200.0, 1400.0])
    rate, mean_z = native_pair_source_series(
        t, cumulative_weight, cumulative_z_weighted, 0.0
    )
    np.testing.assert_allclose(
        rate,
        [2.0, 1.0, 2.0, 4.0],
    )
    np.testing.assert_allclose(mean_z, [100.0, 150.0, 250.0, 300.0])


def test_cloudscat_boundary_preserves_timeline_geometry_and_normalization(
    monkeypatch,
) -> None:
    c = 299792458.0
    emission_t = np.array([0.0, 10.0e-6])
    altitude_m = np.array([10_000.0, 12_000.0])
    observer_m = 20_000.0
    expected_arrival = emission_t + (observer_m - altitude_m) / c

    def record_config(config):
        points = config["source"]["points"]
        assert [p["time"] for p in points] == list(emission_t)
        assert [p["position"][2] for p in points] == list(altitude_m)
        assert config["params"]["sigma_ray"] == 0
        return Path("unused")

    monkeypatch.setattr(cloud, "run_cached", record_config)
    monkeypatch.setattr(
        cloud,
        "read_timeline",
        lambda out_dir: (expected_arrival.copy(), np.array([3.0, 4.0])),
    )
    returned_t, flux = cloud.scattered_flux(
        emission_t,
        np.array([1.0e12, 2.0e12]),
        altitude_m,
        band="337",
        observer_alt_m=observer_m,
        cloud={"droplet_n_cm3": 0.0},
        rayleigh=False,
    )

    np.testing.assert_array_equal(returned_t, expected_arrival)
    assert returned_t[1] - emission_t[1] != returned_t[0] - emission_t[0]
    # Trapezoidal emitted photons = (1e12 + 2e12) * 10 us / 2.
    np.testing.assert_allclose(flux, np.array([3.0, 4.0]) * 1.5e7)
