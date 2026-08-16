"""Cloud/atmosphere radiative transfer for the optical bands, via cloudscat.

The optical source rates from compute_rrea_optical_emissions.py are emitted
INSIDE a thundercloud (~9-11 km) and observed from the ER-2 at 20 km, so
source/(4 pi d^2) is not the observed irradiance: the direct beam is attenuated
and a scattered tail arrives late.  This module hands the source series to
cloudscat_cpp (the ALOFT campaign's Monte Carlo radiative-transfer code,
Luque et al., Geosci. Model Dev. 13, 5549, 2020) and returns what the
photometer would actually see.

Coupling.  cloudscat's `source.type: "list"` takes sub-sources
{position, energy, time}: a photon is drawn from sub-source i with probability
Q_i/sum(Q) and weight 1, isotropically, at r_i and t_i (src/sources.cpp), and
the estimator is divided by N (src/engine.cpp), so the emitted timeline.csv is
photons m^-2 s^-1 PER EMITTED SOURCE PHOTON.  Feeding our own series in makes
the whole coupling one scaling:

    Q_i         = rate(t_i) * dt_i        photons emitted in bin i
    position_i  = [0, 0, alt_m(t_i)]      the series' own emission altitude
    observed(t) = timeline(t) * sum(Q_i)  ph m^-2 s^-1 at the observer

`energy` is only a relative sampling weight (cloudscat normalises it), so the
absolute scale enters solely through sum(Q_i).  Three properties that follow,
each read out of the cloudscat source rather than assumed:

* The DIRECT (unscattered) term is included -- cloudscat next-event estimates
  the initial isotropic emission through exp(-tau) (src/runner.cpp).  This
  therefore REPLACES source/(4 pi d^2); the two must never be added.
* Time is absolute from t = 0 and includes light travel (tobs = t + s_obs/c),
  and the list source applies no extra delay, so the direct pulse arrives at
  ~d/c (33 us for d = 10 km), not at t = 0.  The returned axis is on that same
  absolute clock as the input series.
* Passing the series directly assumes no linearity and no fixed source
  position: the sub-source altitudes follow the beam as it drifts, which a
  single impulse-response kernel could not do without an altitude grid.

Cloud defaults are the campaign's own (doc/configs/aloft_337.json): a
7-12 km cylinder of radius 200 km, homogeneous 100 cm^-3 / 10 um water
droplets (Hale.dat), domain 7-60 km, observer at [0, 0, 20 km].  They are
keyword arguments, not assumptions baked into the code.  The cloud dominates
the result, so a case with a different cloud must say so.

cloudscat lives in external/cloudscat_cpp as a pristine untracked clone,
pinned to the SHA below; nothing third-party enters this repository.  The
binary is an ELF executable built under WSL, and on Windows it is invoked
through `wsl`.
"""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from pathlib import Path

import numpy as np

CLOUDSCAT_SHA = "0ff2bf6ac216e18338ce875d13f95ae2a45b9d72"
REPO_ROOT = Path(__file__).resolve().parent.parent
CLOUDSCAT_DIR = REPO_ROOT / "external" / "cloudscat_cpp"
CLOUDSCAT_BIN = CLOUDSCAT_DIR / "build" / "cloudscat_run"
CACHE_DIR = REPO_ROOT / "tmp" / "cloudscat_runs"

CLONE_HINT = (
    f"git clone https://git.app.uib.no/aloft/cloudscat_cpp.git "
    f"{CLOUDSCAT_DIR} && git -C {CLOUDSCAT_DIR} checkout {CLOUDSCAT_SHA}")
BUILD_HINT = (
    f"wsl cmake -S {CLOUDSCAT_DIR} -B {CLOUDSCAT_DIR}/build "
    f"-DCMAKE_BUILD_TYPE=Release -DCLOUDSCAT_BUILD_TESTS=OFF && "
    f"wsl cmake --build {CLOUDSCAT_DIR}/build -j --target cloudscat_run")

# Cloud as shipped in cloudscat's own doc/configs/aloft_337.json, EXCEPT the
# top: upstream uses 12 km, which is below this campaign's 12.0-12.4 km
# emission altitude and would leave the source outside the cloud entirely.
# A 16 km top puts it ~4 km inside, which is the intracloud case and is
# ordinary for the deep convection ALOFT flew over.  The top dominates the
# result, so it is a CLI flag (--cloud-top-km) and is stated on the figure.
# Upstream reference top, for provenance: 12000.0 m.
ALOFT_CLOUD = {
    "bottom_m": 7000.0,
    "top_m": 16000.0,
    "radius_m": 200000.0,
    "droplet_n_cm3": 100.0,
    "droplet_radius_m": 10e-6,
    "refindex": "Hale.dat",
}
DOMAIN_TOP_M = 60000.0
BAND_WAVELENGTH_M = {"337": 337.1e-9, "777": 777.4e-9}
# The project's standing observer: the ER-2 aircraft at 20 km MSL.  Single
# owner -- every figure/render default imports this instead of repeating
# the literal (2026-07-27 audit: duplicated defaults are how the video
# radius regressed).
OBSERVER_ALTITUDE_M_MSL = 20000.0


def _wsl_path(path: Path) -> str:
    """Windows path -> /mnt/<drive>/... so the WSL binary can read it."""
    text = str(Path(path).resolve()).replace("\\", "/")
    if len(text) > 1 and text[1] == ":":
        return f"/mnt/{text[0].lower()}{text[2:]}"
    return text


def _command(config_path: Path, out_dir: Path) -> list[str]:
    binary, cfg, out = CLOUDSCAT_BIN, config_path, out_dir
    if platform.system() == "Windows":
        return ["wsl", "-e", _wsl_path(binary), _wsl_path(cfg), _wsl_path(out)]
    return [str(binary), str(cfg), str(out)]


def ensure_cloudscat(build: bool = True) -> None:
    """Fail closed unless the pinned clone and its binary are present."""
    if not CLOUDSCAT_DIR.exists():
        raise SystemExit(
            f"cloudscat is not cloned at {CLOUDSCAT_DIR}\n  {CLONE_HINT}")
    head = subprocess.run(
        ["git", "-C", str(CLOUDSCAT_DIR), "rev-parse", "HEAD"],
        capture_output=True, text=True, check=False).stdout.strip()
    if head != CLOUDSCAT_SHA:
        raise SystemExit(
            f"cloudscat is at {head or '(unknown)'} but this module is pinned "
            f"to {CLOUDSCAT_SHA}.  Scattering results are only reproducible "
            f"against the pin; check it out or update CLOUDSCAT_SHA after "
            f"re-verifying the self-test.")
    if CLOUDSCAT_BIN.exists():
        return
    if not build:
        raise SystemExit(f"cloudscat_run is not built\n  {BUILD_HINT}")
    print(f"building cloudscat_run (one time) in {CLOUDSCAT_DIR / 'build'}")
    for stage in (
        ["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release",
         "-DCLOUDSCAT_BUILD_TESTS=OFF"],
        ["cmake", "--build", "build", "-j", "--target", "cloudscat_run"],
    ):
        joined = " ".join(stage)
        cmd = (["wsl", "-e", "bash", "-lc",
                f"cd {_wsl_path(CLOUDSCAT_DIR)} && {joined}"]
               if platform.system() == "Windows"
               else stage)
        result = subprocess.run(
            cmd, cwd=None if platform.system() == "Windows" else CLOUDSCAT_DIR,
            capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise SystemExit(
                f"cloudscat build failed at `{joined}`:\n{result.stderr[-2000:]}"
                f"\nBuild it by hand with:\n  {BUILD_HINT}")
    if not CLOUDSCAT_BIN.exists():
        raise SystemExit(f"cloudscat build reported success but no binary\n  {BUILD_HINT}")


def _trapezoid_node_weights(t: np.ndarray) -> np.ndarray:
    """Trapezoid-rule node weights: half intervals at both endpoints."""
    dt = np.diff(t)
    w = np.empty_like(t)
    w[0] = 0.5 * dt[0]
    w[-1] = 0.5 * dt[-1]
    w[1:-1] = 0.5 * (t[2:] - t[:-2])
    return w


def emission_weighted_altitude(alt_m, weights) -> float:
    """Emission-rate-weighted source altitude [m MSL].

    Single owner: compute_rrea_optical_emissions.observer_geometry and
    scattered_flux both use this, so "how high is the source" cannot
    drift between the optical, EFCM and cloud-transport paths.
    """
    w = np.clip(np.asarray(weights, dtype=float), 0.0, None)
    alt = np.asarray(alt_m, dtype=float)
    return (float(np.average(alt, weights=w))
            if float(np.sum(w)) > 0.0 else float(np.mean(alt)))


def build_config(
    t_s: np.ndarray,
    rate_ph_per_s: np.ndarray,
    alt_m: np.ndarray,
    *,
    band: str,
    n_photons: int = 1_000_000,
    seed: int = 20200,
    observer_alt_m: float = OBSERVER_ALTITUDE_M_MSL,
    tsample_s: float = 2e-6,
    nsamples: int = 2000,
    cloud: dict | None = None,
    rayleigh: bool = True,
    threads: int = 0,
) -> tuple[dict, float]:
    """Return (cloudscat config, total emitted photons sum(Q)).

    cloud=None uses the ALOFT campaign cloud; pass droplet_n_cm3=0 with
    rayleigh=False for the clear-air, direct-only reference.
    """
    if band not in BAND_WAVELENGTH_M:
        raise ValueError(f"band must be one of {sorted(BAND_WAVELENGTH_M)}")
    t_s = np.asarray(t_s, dtype=float)
    rate = np.clip(np.asarray(rate_ph_per_s, dtype=float), 0.0, None)
    alt = np.asarray(alt_m, dtype=float)
    if not (t_s.shape == rate.shape == alt.shape) or t_s.size < 2:
        raise ValueError("t_s, rate_ph_per_s and alt_m must share a shape of >= 2")

    # Photons per sample: trapezoid node weights, so sum(Q) is the integral
    # of the rate.  (np.gradient matched the trapezoid rule only in the
    # interior; its one-sided endpoints doubled the first/last weights,
    # overcounting sum(Q) by 1/(N-1) on a uniform grid.)
    if not np.all(np.isfinite(alt)):
        raise SystemExit("alt_m is not finite; nothing to transport")
    weights = _trapezoid_node_weights(t_s)
    q = rate * weights
    total_photons = float(np.sum(q))
    if not (total_photons > 0.0):
        raise SystemExit(
            "source rate integrates to zero (or is non-finite); "
            "nothing to transport")

    # Empty bins would only waste sampling probability of exactly zero, but
    # they still cost a binary search per photon -- drop them.
    keep = q > 0.0
    cfg_cloud = dict(ALOFT_CLOUD if cloud is None else {**ALOFT_CLOUD, **cloud})
    params = {
        "N": int(n_photons),
        "lambda": BAND_WAVELENGTH_M[band],
        "seed": int(seed),
    }
    if not rayleigh:
        params["sigma_ray"] = 0
    config = {
        "params": params,
        "source": {
            "type": "list",
            "points": [
                {"position": [0.0, 0.0, float(z)], "energy": float(w),
                 "time": float(t)}
                for t, w, z in zip(t_s[keep], q[keep], alt[keep], strict=True)
            ],
        },
        "cloud": {
            "type": "cylinder",
            "bottom": cfg_cloud["bottom_m"],
            "top": cfg_cloud["top_m"],
            "r": cfg_cloud["radius_m"],
        },
        "domain": {
            "type": "cylinder",
            "bottom": cfg_cloud["bottom_m"],
            "top": DOMAIN_TOP_M,
            "r": cfg_cloud["radius_m"],
        },
        "composition": {
            "type": "homogeneous",
            "n_cm3": cfg_cloud["droplet_n_cm3"],
            "radius": cfg_cloud["droplet_radius_m"],
            "refindex": cfg_cloud["refindex"],
        },
        "observers": [{
            "position": [0.0, 0.0, float(observer_alt_m)],
            "tsample": float(tsample_s),
            "nsamples": int(nsamples),
            "fov": 80,
            "pixels": 8,
        }],
        "depth": False,
        "threads": int(threads),
    }
    return config, total_photons


def run_cached(config: dict, *, cache_dir: Path | None = None,
               verbose: bool = True) -> Path:
    """Run cloudscat for this config, or reuse an identical earlier run.

    Keyed by a hash of the config, so the Monte Carlo runs once per distinct
    physical case no matter how often the figures are redrawn.
    """
    ensure_cloudscat()
    root = Path(cache_dir) if cache_dir is not None else CACHE_DIR
    blob = json.dumps(config, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(blob.encode()).hexdigest()[:16]
    out_dir = root / digest
    timeline = out_dir / "obs00001" / "timeline.csv"
    if timeline.exists():
        if verbose:
            print(f"cloudscat: reusing cached run {out_dir}")
        return out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    config_path = out_dir / "config.json"
    config_path.write_text(blob, encoding="utf-8")
    if verbose:
        print(f"cloudscat: transporting {config['params']['N']:,} photons "
              f"at {config['params']['lambda']*1e9:.1f} nm "
              f"({len(config['source']['points'])} sub-sources)")
    result = subprocess.run(_command(config_path, out_dir),
                            capture_output=True, text=True, check=False)
    if result.returncode != 0 or not timeline.exists():
        raise SystemExit(
            f"cloudscat run failed (exit {result.returncode}):\n"
            f"{(result.stderr or result.stdout)[-2000:]}")
    if verbose:
        print(f"cloudscat: {result.stderr.strip().splitlines()[-1]}"
              if result.stderr.strip() else "cloudscat: done")
    return out_dir


def read_timeline(out_dir: Path) -> tuple[np.ndarray, np.ndarray]:
    """(t_s, flux per source photon) from a cloudscat observer directory."""
    rows = np.genfromtxt(out_dir / "obs00001" / "timeline.csv",
                         delimiter=",", names=True)
    return np.atleast_1d(rows["t"]), np.atleast_1d(rows["flux"])


def scattered_flux(
    t_s: np.ndarray,
    rate_ph_per_s: np.ndarray,
    alt_m: np.ndarray,
    *,
    band: str,
    resample_to_input: bool = True,
    **kwargs,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Observed photon flux [ph m^-2 s^-1] at the observer, with transport.

    Returns (t_s, flux, captured) where `captured` is the fraction of the
    transported fluence that falls inside the returned window -- 1.0 on the
    native grid, and typically well below 1 after resampling, because the
    cloud delays light past the end of the source window.  Callers must
    surface it: a panel showing 15% of the signal without saying so is wrong.

    The time axis is absolute and includes light travel, so the direct pulse
    sits ~d/c after its emission.  With resample_to_input the result is
    interpolated back onto the input times, which keeps it plottable against
    the source curves on one shared axis; the cloudscat photometer grid is
    returned unchanged otherwise.
    """
    config, total_photons = build_config(
        t_s, rate_ph_per_s, alt_m, band=band, **kwargs)
    out_dir = run_cached(config)
    t_obs, flux_per_photon = read_timeline(out_dir)
    flux = flux_per_photon * total_photons
    if not resample_to_input:
        return t_obs, flux, 1.0
    t_in = np.asarray(t_s, dtype=float)
    # cloudscat times are ABSOLUTE (emission + propagation); every other panel
    # of these figures is on SOURCE time with retardation not applied.  Leaving
    # the offset in makes d/c look like a scattering delay -- at the ER-2 it is
    # 25 us against a genuine scattering delay of ~7 us, i.e. it would inflate
    # the effect four-fold.  Remove the geometric light travel from the
    # emission-weighted source altitude so any residual lag IS scattering.
    src_alt_m = emission_weighted_altitude(alt_m, rate_ph_per_s)
    light_travel_s = abs(kwargs.get("observer_alt_m", OBSERVER_ALTITUDE_M_MSL)
                         - src_alt_m) / 299792458.0
    t_obs = t_obs - light_travel_s
    # Scattering delays light by O(100 us) past the source window, so
    # resampling onto the source grid throws the tail away.  Say how much:
    # the figures share one timeline across gamma/optical/radio, so the
    # truncation is deliberate, but it must not be silent.
    resampled = np.interp(t_in, t_obs, flux, left=0.0, right=0.0)
    total = float(np.trapezoid(flux, t_obs))
    inside = float(np.trapezoid(resampled, t_in))
    captured = inside / total if total > 0.0 else 1.0
    if captured < 0.9:
        print(f"WARN: only {captured:.0%} of the scattered "
              f"{config['params']['lambda']*1e9:.0f} nm fluence falls inside "
              f"the {t_in[0]*1e6:.0f}-{t_in[-1]*1e6:.0f} us source window; "
              f"the cloud delays the rest past it (peak at "
              f"{t_obs[int(np.argmax(flux))]*1e6:.0f} us)")
    return t_in, resampled, captured


def self_test() -> int:
    """Closed-form check of the whole coupling.

    With no droplets and no Rayleigh scattering the only contribution is the
    direct term, whose next-event estimator is 1/(4 pi s^2 N) per photon.  The
    time-integrated observed fluence must then equal sum(Q)/(4 pi d^2) -- the
    same number the geometric panel of compute_rrea_optical_emissions.py
    computes -- which pins units, normalisation, geometry and the sum(Q)
    scaling at once.  The direct pulse must also land at d/c.
    """
    failures = []
    src_alt, obs_alt = 10000.0, 20000.0
    d = obs_alt - src_alt
    t = np.linspace(0.0, 40e-6, 5)
    rate = np.full_like(t, 1e12)
    alt = np.full_like(t, src_alt)

    # Independent quadrature oracle first: for a constant rate the emitted
    # total has the closed form rate*(t_end - t_start), computable with no
    # transport at all.  The direct-only check below CANNOT see a wrong
    # sum(Q) (build_config sits on both of its sides), so this line is the
    # one that pins the time integral itself.
    _, total = build_config(t, rate, alt, band="337")
    expected_q = float(rate[0]) * float(t[-1] - t[0])
    rel_q = abs(total / expected_q - 1.0)
    print(f"{'PASS' if rel_q < 1e-12 else 'FAIL'}  trapezoid sum(Q) = "
          f"{total:.6e} vs closed form {expected_q:.6e} (rel {rel_q:.2e})")
    if rel_q >= 1e-12:
        failures.append("trapezoid quadrature")

    t_obs, flux, _ = scattered_flux(
        t, rate, alt, band="337", resample_to_input=False,
        n_photons=20000, tsample_s=1e-6, nsamples=200,
        cloud={"droplet_n_cm3": 0.0}, rayleigh=False)
    fluence = float(np.sum(flux) * (t_obs[1] - t_obs[0]))
    expected = total / (4.0 * np.pi * d * d)
    rel = abs(fluence / expected - 1.0)
    print(f"PASS  direct-only fluence = {fluence:.6e} vs analytic "
          f"{expected:.6e} (rel {rel:.2e})"
          if rel < 1e-6 else
          f"FAIL  direct-only fluence = {fluence:.6e} vs analytic "
          f"{expected:.6e} (rel {rel:.2e})")
    if rel >= 1e-6:
        failures.append("direct-only normalisation")

    # The source spans 0-40 us and the light takes d/c = 33.4 us, so first
    # light must arrive at d/c and the last at 40 us + d/c.
    lit = t_obs[flux > 0.0]
    first, last = float(lit[0]), float(lit[-1])
    want_first, want_last = d / 299792458.0, 40e-6 + d / 299792458.0
    ok_time = abs(first - want_first) <= 1e-6 and abs(last - want_last) <= 1e-6
    print(f"{'PASS' if ok_time else 'FAIL'}  direct arrival window "
          f"{first*1e6:.1f}-{last*1e6:.1f} us vs expected "
          f"{want_first*1e6:.1f}-{want_last*1e6:.1f} us")
    if not ok_time:
        failures.append("light-travel time origin")

    # A source 2 km below the top of the ALOFT cloud sits behind a Mie optical
    # depth of order 100 (mean free path ~16 m at 100 cm^-3 / 10 um), so the
    # direct beam is extinguished, not merely dimmed: what the ER-2 sees is
    # multiply-scattered light, delayed well past d/c.  Note there is NO
    # inequality between this and the clear-air fluence -- scattering redirects
    # photons that would otherwise have missed the observer entirely, so the
    # cloudy fluence legitimately exceeds the bare line-of-sight value.
    t_cl, flux_cl, _ = scattered_flux(
        t, rate, alt, band="337", resample_to_input=False,
        n_photons=20000, tsample_s=1e-6, nsamples=2000)
    dt_cl = t_cl[1] - t_cl[0]
    fluence_cl = float(np.sum(flux_cl) * dt_cl)
    direct = float(np.sum(flux_cl[(t_cl >= want_first) & (t_cl <= want_last)])
                   * dt_cl)
    direct_share = direct / max(fluence_cl, 1e-300)
    ok_buried = direct_share < 0.5 and t_cl[int(np.argmax(flux_cl))] > want_first
    print(f"{'PASS' if ok_buried else 'FAIL'}  buried source: direct window "
          f"holds {direct_share:.1%} of the fluence, peak delayed to "
          f"{t_cl[int(np.argmax(flux_cl))]*1e6:.0f} us (direct at "
          f"{want_first*1e6:.0f} us)")
    if not ok_buried:
        failures.append("buried-source diffusion")

    # Resampled onto the input grid the series must be on SOURCE time, with
    # the geometric light travel removed -- otherwise d/c (25 us at the ER-2)
    # reads as a scattering delay against the free-space curve, which is four
    # times the real effect.  Direct-only, so the answer must land back on the
    # emission times themselves.
    t_src, flux_src, _ = scattered_flux(
        t, rate, alt, band="337", n_photons=20000, tsample_s=1e-6,
        nsamples=200, cloud={"droplet_n_cm3": 0.0}, rayleigh=False)
    lit_src = t_src[flux_src > 0.0]
    ok_src = lit_src.size > 0 and abs(float(lit_src[0])) <= 2e-6
    print(f"{'PASS' if ok_src else 'FAIL'}  resampled series is on source time: "
          f"direct light starts at {float(lit_src[0])*1e6 if lit_src.size else float('nan'):.1f} us "
          f"(emission at 0.0 us, light travel {d/299792458.0*1e6:.1f} us removed)")
    if not ok_src:
        failures.append("source-time convention")

    # The sum(Q) scaling must be exactly linear in the source rate: the
    # sampling probabilities are normalised, so scaling every Q by 10 leaves
    # cloudscat's per-photon timeline identical and only moves our factor.
    _, flux_x10, _ = scattered_flux(
        t, rate * 10.0, alt, band="337", resample_to_input=False,
        n_photons=20000, tsample_s=1e-6, nsamples=2000)
    ratio = float(np.max(flux_x10) / np.max(flux_cl))
    ok_linear = abs(ratio - 10.0) < 1e-9
    print(f"{'PASS' if ok_linear else 'FAIL'}  sum(Q) scaling is linear: "
          f"x10 source -> x{ratio:.9f} flux")
    if not ok_linear:
        failures.append("sum(Q) linearity")

    if failures:
        print(f"self-test FAIL ({len(failures)}: {', '.join(failures)})")
        return 1
    print("self-test PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(self_test())
