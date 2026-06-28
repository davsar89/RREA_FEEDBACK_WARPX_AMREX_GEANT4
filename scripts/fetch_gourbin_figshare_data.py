"""Download and verify Gourbin/Celestin 2024 author figure data.

The files are small MATLAB ``.fig`` artifacts hosted on Figshare.  This script
keeps source metadata and hashes next to the downloaded files so later
reproduction steps can prove which paper targets were used.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


ARTICLE_API = "https://api.figshare.com/v2/articles/24608922"
DEFAULT_OUTPUT_DIR = Path("data/gourbin_2024")

KNOWN_MD5 = {
    "Figure1.fig": "783b4e314e0e18bbf9eac93f71d01dc0",
    "Figure2.fig": "b6d41d922da6dc240b234bfaadad5d76",
    "Figure3.fig": "c90655c1c23ca79c5315911a8eb226bf",
    "Figure4.fig": "efee166a8a4909f8a6b4d005c1cdfd65",
}


def fetch_json(url: str, timeout_s: float) -> dict[str, Any]:
    req = Request(url, headers={"User-Agent": "WarpX-Gourbin-reproduction/1.0"})
    try:
        with urlopen(req, timeout=timeout_s) as response:
            return json.loads(response.read().decode("utf-8"))
    except (HTTPError, URLError) as exc:
        raise SystemExit(f"Failed to fetch {url}: {exc}") from exc


def md5_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url: str, path: Path, timeout_s: float, force: bool) -> None:
    if path.exists() and not force:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".part")
    req = Request(url, headers={"User-Agent": "WarpX-Gourbin-reproduction/1.0"})
    try:
        with urlopen(req, timeout=timeout_s) as response, tmp_path.open("wb") as out:
            while True:
                chunk = response.read(1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
    except (HTTPError, URLError) as exc:
        if tmp_path.exists():
            tmp_path.unlink()
        raise SystemExit(f"Failed to download {url}: {exc}") from exc
    tmp_path.replace(path)


def normalize_metadata(article: dict[str, Any]) -> dict[str, Any]:
    files = []
    for item in article.get("files", []):
        name = item.get("name", "")
        files.append(
            {
                "id": item.get("id"),
                "name": name,
                "size": item.get("size"),
                "download_url": item.get("download_url"),
                "computed_md5": item.get("computed_md5"),
                "known_md5_from_plan": KNOWN_MD5.get(name),
            }
        )
    return {
        "title": article.get("title"),
        "doi": article.get("doi"),
        "url": article.get("url_public_api") or ARTICLE_API,
        "figshare_url": article.get("url"),
        "published_date": article.get("published_date"),
        "license": article.get("license"),
        "files": sorted(files, key=lambda item: item["name"]),
    }


def write_targets(path: Path) -> None:
    targets = {
        "paper": {
            "citation": (
                "Gourbin, P. and Celestin, S. (2024), On the Self-Quenching "
                "of Relativistic Runaway Electron Avalanches Producing "
                "Terrestrial Gamma Ray Flashes, Geophysical Research Letters, "
                "51, e2023GL107488."
            ),
            "doi": "10.1029/2023GL107488",
        },
        "source_data": {
            "figshare_article_api": ARTICLE_API,
            "figshare_doi": "10.6084/m9.figshare.24608922.v1",
            "expected_md5": KNOWN_MD5,
        },
        "configuration": {
            "altitude_m": 12_000.0,
            "density_ratio_eta_local_target": 0.25,
            "domain_height_m": 3_000.0,
            "domain_radius_m": 1_200.0,
            "acceleration_zone_z_min_m": 0.0,
            "acceleration_zone_z_max_m": 400.0,
            "electric_field_formula": "E = 16 * (N/N0) kV/cm",
            "electric_field_for_eta_0p25_v_per_m": 400_000.0,
            "field_above_acceleration_zone_initial_v_per_m": 0.0,
            "seed_region": "hemisphere centered at lower origin",
            "seed_region_radius_m": 42.0,
            "seed_energy_eV": 1_000_000.0,
            "final_time_s": 1.67e-6,
            "injection_rates_per_s": [2.94 * 10.0**power for power in range(13, 22)],
        },
        "claimed_scales": {
            "low_energy_split_eV": 1_000.0,
            "high_energy_electron_threshold_eV": 1_000_000.0,
            "photon_threshold_eV": 1_000.0,
            "low_energy_density_visible_quench_m3": 1.0e14,
            "low_energy_density_saturation_m3": 1.0e15,
            "rrea_characteristic_time_s": 5.16e-7,
            "attachment_time_s": 0.5e-6,
            "ionization_mean_free_path_m": 2.0e-3,
            "saturated_high_energy_count_range": [1.0e17, 1.0e18],
            "example_injected_electrons": 5.0e15,
            "example_final_high_energy_electrons": 4.0e17,
        },
        "macro_particle_policy": {
            "local_pilot_max_seed_macro_particles": 10_000,
            "strongest_case_seed_weight_for_pilot": 4.91e11,
            "all_counts_for_comparison_are_weighted_physical_counts": True,
            "low_energy_electrons_are_grid_density_not_tracked_real_particles": True,
        },
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(targets, indent=2, sort_keys=True), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--api-url", default=ARTICLE_API)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--metadata-only", action="store_true")
    parser.add_argument("--timeout-s", type=float, default=60.0)
    args = parser.parse_args()

    out = args.output_dir
    figure_dir = out / "figure_files"
    out.mkdir(parents=True, exist_ok=True)

    article = fetch_json(args.api_url, args.timeout_s)
    metadata = normalize_metadata(article)
    metadata_path = out / "source_metadata.json"
    metadata_path.write_text(json.dumps(metadata, indent=2, sort_keys=True), encoding="utf-8")
    write_targets(out / "targets.json")

    manifest_rows = []
    if not args.metadata_only:
        for item in metadata["files"]:
            name = item["name"]
            if name not in KNOWN_MD5:
                continue
            url = item["download_url"]
            if not url:
                raise SystemExit(f"No download_url found for {name}")
            target = figure_dir / name
            download_file(url, target, args.timeout_s, args.force)
            observed = md5_file(target)
            expected = item.get("computed_md5") or KNOWN_MD5[name]
            known = KNOWN_MD5[name]
            ok = observed == expected == known
            manifest_rows.append(
                {
                    "name": name,
                    "path": str(target),
                    "size_bytes": target.stat().st_size,
                    "download_url": url,
                    "observed_md5": observed,
                    "figshare_md5": expected,
                    "known_md5_from_plan": known,
                    "md5_ok": ok,
                }
            )
            if not ok:
                raise SystemExit(
                    f"MD5 mismatch for {name}: observed {observed}, "
                    f"figshare {expected}, known {known}"
                )

    manifest_path = out / "download_manifest.json"
    manifest_path.write_text(
        json.dumps({"files": sorted(manifest_rows, key=lambda row: row["name"])}, indent=2),
        encoding="utf-8",
    )
    print(f"Wrote {metadata_path}")
    print(f"Wrote {out / 'targets.json'}")
    if not args.metadata_only:
        print(f"Downloaded and verified {len(manifest_rows)} figure files")
        print(f"Wrote {manifest_path}")


if __name__ == "__main__":
    main()
