"""Regenerate the H3O+ Psi4 sample files used by the docs and tests.

Runs a HF/6-31G(d,p) frequency calculation on the optimized planar and
pyramidal H3O+ geometries (taken from ``planar_h3o.log`` / ``pyramidal_h3o.log``)
and writes, for each structure:

- ``<name>.vibrec`` — Psi4's vibrational analysis as JSON
  (``set hessian_write on``); the file ``IRWidget.load_file`` reads for Psi4
- ``<name>.molden_normal_modes`` — Molden normal modes
  (``set normal_modes_write on``); no IR intensities
- ``<name>.out`` — Psi4's text output, for reference

Usage (from the repository root)::

    pixi run python examples/sample_data/generate_h3o.py
"""

import os
import pathlib

import psi4

HERE = pathlib.Path(__file__).resolve().parent

GEOMETRIES = {
    # Saddle point (one imaginary out-of-plane mode).
    "planar_h3o": """
        1 1
        O  -0.000001769299  -0.000001047145   0.000000000000
        H   0.828627801624  -0.481419288587   0.000000000000
        H  -0.831204837651  -0.476863485208   0.000000000000
        H   0.002605116090   0.958299392747   0.000000000000
    """,
    # Minimum.
    "pyramidal_h3o": """
        1 1
        O  -0.000000026858  -0.000011230866   0.035704259771
        H   0.808211255657  -0.469419531730  -0.189308875274
        H  -0.810738385936  -0.464979424134  -0.189159644020
        H   0.002527556542   0.934577197857  -0.188183993128
    """,
}


def run(name: str, geometry: str) -> None:
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.set_memory("500 MB")
    psi4.core.set_output_file(str(HERE / f"{name}.out"), False)
    psi4.set_options({"hessian_write": True, "normal_modes_write": True})

    mol = psi4.geometry(geometry, name=name)
    psi4.frequency("hf/6-31g(d,p)", molecule=mol)

    # Psi4 names these files "<output stem>.<molecule name>.<pid>.<ext>" next
    # to the output file; give them stable names. hessian_write also writes a
    # Psi4-format .hess file, which isn't needed here.
    prefix = f"{name}.{name}.*"
    for ext in ("vibrec", "molden_normal_modes"):
        written = sorted(HERE.glob(f"{prefix}.{ext}"), key=os.path.getmtime)
        if not written:
            raise FileNotFoundError(f"Psi4 did not write a .{ext} file for {name}")
        written[-1].replace(HERE / f"{name}.{ext}")
    for leftover in HERE.glob(f"{prefix}.hess"):
        leftover.unlink()


if __name__ == "__main__":
    for name, geometry in GEOMETRIES.items():
        run(name, geometry)
        print(f"wrote {name}.vibrec, {name}.molden_normal_modes, {name}.out")
