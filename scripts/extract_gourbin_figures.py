"""Extract numeric data from Gourbin/Celestin MATLAB ``.fig`` files.

The author source files are MATLAB figure files.  MATLAB stores plotted data in
handle-graphics objects, so the extractor walks the loaded object tree and
collects any object that exposes numeric ``XData``/``YData`` pairs.  Image-like
``CData`` payloads are stored as compact ``.npz`` files.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import struct
import subprocess
import tempfile
from dataclasses import dataclass
from io import BytesIO
from pathlib import Path
from typing import Any, Iterable

import numpy as np


DEFAULT_INPUT_DIR = Path("data/gourbin_2024/figure_files")
DEFAULT_OUTPUT_DIR = Path("data/gourbin_2024/extracted_figures")
DEFAULT_REPLOT_DIR = Path("results/gourbin_2024/target_replots")


@dataclass
class LineData:
    figure: str
    path: str
    label: str
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray | None = None


@dataclass
class ImageData:
    figure: str
    path: str
    x: np.ndarray | None
    y: np.ndarray | None
    c: np.ndarray


class ExtractionState:
    def __init__(self, max_nodes: int) -> None:
        self.max_nodes = max_nodes
        self.nodes_seen = 0
        self.object_ids: set[int] = set()
        self.lines: list[LineData] = []
        self.images: list[ImageData] = []

    def visit_node(self, obj: Any) -> bool:
        self.nodes_seen += 1
        if self.nodes_seen > self.max_nodes:
            return False
        obj_id = id(obj)
        if obj_id in self.object_ids:
            return False
        self.object_ids.add(obj_id)
        return True


def finite_numeric_array(value: Any) -> np.ndarray | None:
    try:
        arr = np.asarray(value)
    except Exception:
        return None
    if arr.dtype.kind not in "biufc":
        return None
    if arr.size == 0:
        return None
    arr = np.asarray(arr, dtype=float).squeeze()
    if arr.ndim > 3:
        return None
    if not np.any(np.isfinite(arr)):
        return None
    return arr


def scalar_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, str):
        return value
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return ""
        if value.dtype.kind in "SU":
            return " ".join(str(item) for item in value.ravel()).strip()
        if value.dtype == object and value.size <= 4:
            return " ".join(scalar_text(item) for item in value.ravel()).strip()
    return ""


def object_fields(obj: Any) -> dict[str, Any]:
    if isinstance(obj, dict):
        return obj
    if hasattr(obj, "_fieldnames"):
        return {name: getattr(obj, name) for name in obj._fieldnames}
    if isinstance(obj, np.void) and obj.dtype.fields:
        return {name: obj[name] for name in obj.dtype.fields}
    return {}


def iter_children(obj: Any) -> Iterable[tuple[str, Any]]:
    fields = object_fields(obj)
    if fields:
        for key, value in fields.items():
            if key.startswith("__"):
                continue
            yield str(key), value
        return

    if isinstance(obj, np.ndarray):
        if obj.dtype.fields:
            for field in obj.dtype.fields:
                yield str(field), obj[field]
            return
        if obj.dtype == object or obj.ndim == 0:
            flat = obj.ravel()
            for idx, value in enumerate(flat[:500]):
                yield f"[{idx}]", value
            return

    if isinstance(obj, (list, tuple)):
        for idx, value in enumerate(obj[:500]):
            yield f"[{idx}]", value


def add_line_if_present(figure: str, path: str, fields: dict[str, Any], state: ExtractionState) -> None:
    x = finite_numeric_array(fields.get("XData"))
    y = finite_numeric_array(fields.get("YData"))
    if x is None or y is None:
        return
    x = x.ravel()
    y = y.ravel()
    if x.size != y.size or x.size < 2:
        return

    z_arr = finite_numeric_array(fields.get("ZData"))
    z = z_arr.ravel() if z_arr is not None and z_arr.size == x.size else None
    label = (
        scalar_text(fields.get("DisplayName"))
        or scalar_text(fields.get("Tag"))
        or scalar_text(fields.get("String"))
    )
    state.lines.append(LineData(figure=figure, path=path, label=label, x=x, y=y, z=z))


def add_image_if_present(figure: str, path: str, fields: dict[str, Any], state: ExtractionState) -> None:
    c = finite_numeric_array(fields.get("CData"))
    if c is None or c.ndim not in (2, 3) or c.size < 4:
        return
    x = finite_numeric_array(fields.get("XData"))
    y = finite_numeric_array(fields.get("YData"))
    state.images.append(ImageData(figure=figure, path=path, x=x, y=y, c=c))


def walk_mat_object(figure: str, path: str, obj: Any, state: ExtractionState, depth: int = 0) -> None:
    if depth > 80:
        return
    if not state.visit_node(obj):
        return

    fields = object_fields(obj)
    if fields:
        add_line_if_present(figure, path, fields, state)
        add_image_if_present(figure, path, fields, state)

    for key, child in iter_children(obj):
        walk_mat_object(figure, f"{path}/{key}", child, state, depth + 1)


def load_with_scipy(path: Path) -> dict[str, Any]:
    try:
        from scipy.io import loadmat
    except ImportError as exc:
        raise RuntimeError("scipy is required to parse MATLAB v7 .fig files") from exc
    try:
        return loadmat(path, simplify_cells=True)
    except TypeError:
        return loadmat(path, squeeze_me=True, struct_as_record=False)


def load_with_h5py(path: Path) -> dict[str, Any]:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is not installed") from exc

    lines: dict[str, Any] = {}
    with h5py.File(path, "r") as handle:
        def visitor(name: str, obj: Any) -> None:
            if hasattr(obj, "shape") and getattr(obj, "dtype", None) is not None:
                try:
                    if obj.dtype.kind in "biufc" and math.prod(obj.shape or (1,)) <= 5_000_000:
                        lines[name] = np.asarray(obj)
                except Exception:
                    return

        handle.visititems(visitor)
    return lines


def matlab_string(path: Path) -> str:
    return str(path.resolve()).replace("\\", "/").replace("'", "''")


def external_script(fig_path: Path, csv_path: Path) -> str:
    fig = matlab_string(fig_path)
    csv_out = matlab_string(csv_path)
    return f"""
function s = clean_for_csv(value)
  try
    if iscell(value)
      value = value{{1}};
    end
    if isnumeric(value)
      value = num2str(value);
    end
    s = char(value);
  catch
    s = '';
  end
  s = strrep(s, ',', ';');
  s = strrep(s, char(10), ' ');
  s = strrep(s, char(13), ' ');
end

fig_path = '{fig}';
csv_path = '{csv_out}';
f = openfig(fig_path, 'invisible');
objects = findall(f, '-property', 'XData');
fid = fopen(csv_path, 'w');
fprintf(fid, 'line_id,path,label,point_index,x,y,z\\n');
for i = 1:numel(objects)
  try
    x = get(objects(i), 'XData');
    y = get(objects(i), 'YData');
  catch
    continue;
  end
  if isempty(x) || isempty(y) || numel(x) ~= numel(y) || numel(x) < 2
    continue;
  end
  try
    z = get(objects(i), 'ZData');
  catch
    z = nan(size(x));
  end
  if isempty(z) || numel(z) ~= numel(x)
    z = nan(size(x));
  end
  label = '';
  try
    label = get(objects(i), 'DisplayName');
  catch
  end
  if isempty(label)
    try
      label = get(objects(i), 'Tag');
    catch
    end
  end
  label = clean_for_csv(label);
  obj_path = sprintf('external_handle_%d', i);
  x = x(:);
  y = y(:);
  z = z(:);
  for j = 1:numel(x)
    fprintf(fid, '%d,%s,%s,%d,%.17g,%.17g,%.17g\\n', i, obj_path, label, j - 1, x(j), y(j), z(j));
  end
end
fclose(fid);
try
  close(f);
catch
end
"""


def external_command_args(command: str, script_path: Path) -> list[str] | None:
    if command == "none":
        return None
    chosen = command
    if command == "auto":
        for candidate in ("matlab", "octave"):
            if shutil.which(candidate):
                chosen = candidate
                break
        else:
            return None

    exe = shutil.which(chosen) or chosen
    name = Path(exe).name.lower()
    script = matlab_string(script_path)
    if "matlab" in name:
        return [exe, "-batch", f"run('{script}')"]
    if "octave" in name:
        return [exe, "--quiet", "--eval", f"run('{script}')"]
    return [exe, "-batch", f"run('{script}')"]


def load_external_lines(figure: str, csv_path: Path) -> list[LineData]:
    grouped: dict[str, dict[str, Any]] = {}
    if not csv_path.exists():
        return []
    with csv_path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            line_id = row["line_id"]
            item = grouped.setdefault(
                line_id,
                {
                    "path": row.get("path", ""),
                    "label": row.get("label", ""),
                    "x": [],
                    "y": [],
                    "z": [],
                    "z_is_real": False,
                },
            )
            item["x"].append(float(row["x"]))
            item["y"].append(float(row["y"]))
            z = float(row["z"]) if row.get("z") else float("nan")
            item["z"].append(z)
            if math.isfinite(z):
                item["z_is_real"] = True
    lines = []
    for line_id, item in sorted(grouped.items(), key=lambda pair: int(pair[0])):
        z = np.asarray(item["z"], dtype=float) if item["z_is_real"] else None
        lines.append(
            LineData(
                figure=figure,
                path=item["path"],
                label=item["label"],
                x=np.asarray(item["x"], dtype=float),
                y=np.asarray(item["y"], dtype=float),
                z=z,
            )
        )
    return lines


def extract_with_external(path: Path, command: str) -> tuple[list[LineData], str | None]:
    args = external_command_args(command, Path("dummy.m"))
    if args is None:
        return [], "external_extractor_unavailable"
    with tempfile.TemporaryDirectory(prefix="gourbin_fig_") as tmp:
        tmp_dir = Path(tmp)
        script_path = tmp_dir / "export_fig_lines.m"
        csv_path = tmp_dir / "external_lines.csv"
        script_path.write_text(external_script(path, csv_path), encoding="utf-8")
        args = external_command_args(command, script_path)
        if args is None:
            return [], "external_extractor_unavailable"
        proc = subprocess.run(args, capture_output=True, text=True, timeout=180)
        if proc.returncode != 0:
            detail = (proc.stderr or proc.stdout).strip().splitlines()
            tail = detail[-1] if detail else "no output"
            return [], f"external_extractor_failed: {tail}"
        return load_external_lines(path.name, csv_path), None


def carve_mcos_workspace_array(path: Path) -> np.ndarray | None:
    try:
        raw = load_with_scipy(path)
    except Exception:
        return None
    workspace = raw.get("__function_workspace__")
    arr = finite_numeric_array(workspace)
    if arr is None:
        return None
    payload = bytes(np.asarray(workspace, dtype=np.uint8).ravel())
    if len(payload) < 24 or payload[2:4] != b"IM":
        return None

    first_matrix_offset = None
    first_matrix_size = None
    for offset in range(0, min(64, len(payload) - 8), 4):
        tag, size = struct.unpack("<II", payload[offset : offset + 8])
        if tag == 14 and size > 0 and offset + 8 + size <= len(payload):
            first_matrix_offset = offset
            first_matrix_size = size
            break
    if first_matrix_offset is None or first_matrix_size is None:
        return None

    end = first_matrix_offset + 8 + first_matrix_size
    end += (-end) % 8
    header_text = b"MATLAB 5.0 MAT-file, reconstructed MCOS subsystem"
    header = header_text + b" " * (116 - len(header_text)) + b"\x00" * 8 + payload[:4]
    subsystem = header + payload[first_matrix_offset:end]
    try:
        parsed = load_with_scipy(BytesIO(subsystem))
    except Exception:
        return None
    workspace_struct = parsed.get("__function_workspace__")
    try:
        mcos = workspace_struct[0, 0].MCOS[0]
        return mcos["arr"].ravel()
    except Exception:
        return None


def array_text(value: Any) -> str:
    if isinstance(value, np.ndarray):
        if value.dtype.kind in "SU" and value.size:
            return " ".join(str(item) for item in value.ravel()).strip()
        if value.dtype == object:
            parts = [array_text(item) for item in value.ravel()]
            return " ".join(part for part in parts if part).strip()
    return scalar_text(value)


def one_dimensional_float(value: Any) -> np.ndarray | None:
    arr = finite_numeric_array(value)
    if arr is None or arr.ndim > 2:
        return None
    vec = arr.astype(float).ravel()
    if vec.size < 2 or not np.all(np.isfinite(vec)):
        return None
    return vec


def extract_figure3_mcos_lines(path: Path) -> list[LineData]:
    arr = carve_mcos_workspace_array(path)
    if arr is None:
        return []
    labels: list[tuple[int, str]] = []
    quantity_markers: list[tuple[int, str]] = []
    for idx, value in enumerate(arr):
        text = array_text(value)
        if "el/s" in text and "2.94e" in text:
            labels.append((idx, text))
        if "Number of photons" in text:
            quantity_markers.append((idx, "photons"))
        if "Number of electrons" in text:
            quantity_markers.append((idx, "electrons"))

    lines: list[LineData] = []
    seen: set[tuple[str, str]] = set()
    for label_idx, label in labels:
        quantity = ""
        for marker_idx, marker in quantity_markers:
            if marker_idx < label_idx:
                quantity = marker
            else:
                break
        if quantity not in {"electrons", "photons"}:
            continue
        for data_idx in range(label_idx + 1, min(label_idx + 12, arr.size - 1)):
            x = one_dimensional_float(arr[data_idx])
            y = one_dimensional_float(arr[data_idx + 1])
            if x is None or y is None or x.size != y.size:
                continue
            if x.size < 10 or np.min(x) < 0.0 or np.max(x) > 5.0e-6:
                continue
            if np.max(y) < 1.0e6:
                continue
            key = (quantity, label)
            if key in seen:
                continue
            seen.add(key)
            lines.append(
                LineData(
                    figure=path.name,
                    path=f"$/__function_workspace__/MCOS/arr/{label_idx}",
                    label=f"{quantity}: {label}",
                    x=x,
                    y=y,
                )
            )
            break
    return lines


def has_mcos_payload(payload: dict[str, Any]) -> bool:
    return "hgM_070000" in payload or "__function_workspace__" in payload


def extract_one(
    path: Path, max_nodes: int, external_command: str
) -> tuple[ExtractionState, str | None]:
    state = ExtractionState(max_nodes=max_nodes)
    error: str | None = None
    scipy_payload: dict[str, Any] | None = None
    try:
        scipy_payload = load_with_scipy(path)
        walk_mat_object(path.name, "$", scipy_payload, state)
    except Exception as exc:
        error = f"scipy_loadmat_failed: {exc}"
        try:
            payload = load_with_h5py(path)
            walk_mat_object(path.name, "$", payload, state)
        except Exception as h5_exc:
            error += f"; h5py_failed: {h5_exc}"

    if not state.lines and external_command != "none":
        external_lines, external_error = extract_with_external(path, external_command)
        if external_lines:
            state.lines.extend(external_lines)
            error = None
        elif external_error:
            error = f"{error}; {external_error}" if error else external_error

    if not state.lines and path.name == "Figure3.fig":
        mcos_lines = extract_figure3_mcos_lines(path)
        if mcos_lines:
            state.lines.extend(mcos_lines)
            error = None

    if (
        not state.lines
        and not state.images
        and scipy_payload is not None
        and has_mcos_payload(scipy_payload)
    ):
        note = (
            "matlab_mcos_payload_without_scipy_plot_children; "
            "rerun with --external-command matlab or --external-command octave"
        )
        error = f"{error}; {note}" if error else note
    return state, error


def write_lines_csv(path: Path, lines: list[LineData]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["figure", "line_id", "path", "label", "point_index", "x", "y", "z"],
        )
        writer.writeheader()
        for line_id, line in enumerate(lines):
            z_values = line.z if line.z is not None else ["" for _ in line.x]
            for point_index, (x, y, z) in enumerate(zip(line.x, line.y, z_values)):
                writer.writerow(
                    {
                        "figure": line.figure,
                        "line_id": line_id,
                        "path": line.path,
                        "label": line.label,
                        "point_index": point_index,
                        "x": float(x),
                        "y": float(y),
                        "z": "" if z == "" else float(z),
                    }
                )


def write_images(output_dir: Path, images: list[ImageData]) -> list[dict[str, Any]]:
    output_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for idx, image in enumerate(images):
        stem = Path(image.figure).stem
        npz_path = output_dir / f"{stem}_image_{idx:03d}.npz"
        payload = {"c": image.c}
        if image.x is not None:
            payload["x"] = image.x
        if image.y is not None:
            payload["y"] = image.y
        np.savez_compressed(npz_path, **payload)
        records.append(
            {
                "figure": image.figure,
                "image_id": idx,
                "path": image.path,
                "npz_path": str(npz_path),
                "c_shape": list(image.c.shape),
                "x_shape": list(image.x.shape) if image.x is not None else None,
                "y_shape": list(image.y.shape) if image.y is not None else None,
            }
        )
    return records


def maybe_log_y(lines: list[LineData]) -> bool:
    values = np.concatenate([line.y[np.isfinite(line.y)] for line in lines if line.y.size])
    positive = values[values > 0.0]
    if positive.size < 2:
        return False
    return float(np.nanmax(positive) / np.nanmin(positive)) > 100.0


def replot_lines(path: Path, lines: list[LineData]) -> None:
    if not lines:
        return
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    for idx, line in enumerate(lines):
        label = line.label or f"line {idx}"
        if len(lines) > 18:
            label = None
        ax.plot(line.x, line.y, linewidth=1.4, label=label)
    ax.set_title(Path(lines[0].figure).stem)
    ax.set_xlabel("extracted XData")
    ax.set_ylabel("extracted YData")
    if maybe_log_y(lines):
        ax.set_yscale("log")
    if len(lines) <= 18:
        ax.legend(fontsize=7)
    ax.grid(True, which="both", alpha=0.25)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def replot_first_image(path: Path, images: list[ImageData]) -> None:
    if not images:
        return
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    image = images[0]
    c = image.c
    if c.ndim == 3 and c.shape[-1] not in (3, 4):
        c = c[..., 0]
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(6.0, 4.5), constrained_layout=True)
    im = ax.imshow(np.squeeze(c), origin="lower", aspect="auto")
    fig.colorbar(im, ax=ax)
    ax.set_title(f"{Path(image.figure).stem} first CData payload")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--replot-dir", type=Path, default=DEFAULT_REPLOT_DIR)
    parser.add_argument("--max-nodes", type=int, default=200_000)
    parser.add_argument(
        "--external-command",
        default="none",
        help=(
            "Optional MATLAB/Octave fallback: none, auto, matlab, octave, or a "
            "path to a compatible executable. Used when SciPy cannot see plot data."
        ),
    )
    args = parser.parse_args()

    fig_files = sorted(args.input_dir.glob("Figure*.fig"))
    if not fig_files:
        raise SystemExit(f"No Figure*.fig files found in {args.input_dir}")

    all_lines: list[LineData] = []
    all_image_records: list[dict[str, Any]] = []
    summary = []
    for fig_path in fig_files:
        state, error = extract_one(fig_path, args.max_nodes, args.external_command)
        all_lines.extend(state.lines)
        image_records = write_images(args.output_dir, state.images)
        all_image_records.extend(image_records)
        write_lines_csv(args.output_dir / f"{fig_path.stem}_lines.csv", state.lines)
        replot_lines(args.replot_dir / f"{fig_path.stem}_lines.png", state.lines)
        replot_first_image(args.replot_dir / f"{fig_path.stem}_first_image.png", state.images)
        summary.append(
            {
                "figure": fig_path.name,
                "nodes_seen": state.nodes_seen,
                "line_count": len(state.lines),
                "image_count": len(state.images),
                "error": error,
            }
        )

    write_lines_csv(args.output_dir / "all_lines.csv", all_lines)
    (args.output_dir / "image_manifest.json").write_text(
        json.dumps({"images": all_image_records}, indent=2),
        encoding="utf-8",
    )
    summary_path = args.output_dir / "extraction_summary.json"
    summary_path.write_text(json.dumps({"figures": summary}, indent=2), encoding="utf-8")
    print(f"Extracted {len(all_lines)} line objects from {len(fig_files)} figure files")
    print(f"Wrote {summary_path}")
    print(f"Wrote replots to {args.replot_dir}")


if __name__ == "__main__":
    main()
