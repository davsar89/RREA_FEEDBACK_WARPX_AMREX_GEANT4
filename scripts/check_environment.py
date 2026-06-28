"""Report whether the local WarpX/RREA tooling is available."""

from __future__ import annotations

import importlib.util
import shutil


COMMANDS = ["warpx.3d", "warpx", "mpirun", "mpiexec", "conda", "python"]
MODULES = ["numpy", "scipy", "matplotlib", "openpmd_viewer", "openpmd_api"]


def main() -> None:
    print("Commands:")
    for command in COMMANDS:
        found = shutil.which(command)
        print(f"  {command:12s} {found or 'MISSING'}")

    print("\nPython modules:")
    for module in MODULES:
        spec = importlib.util.find_spec(module)
        print(f"  {module:16s} {'OK' if spec else 'MISSING'}")


if __name__ == "__main__":
    main()
