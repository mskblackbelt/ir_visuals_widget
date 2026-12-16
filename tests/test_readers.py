"""Tests for ``ir_widget.readers`` and ``IRWidget.load_file`` on structured files."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from ir_widget import IRWidget, MolVisualizerWidget
from ir_widget import readers

SAMPLES = Path(__file__).resolve().parent.parent / "examples" / "sample_data"
GAUSSIAN = SAMPLES / "inputs" / "gaussian"

# HF/6-31G(d,p) results, matching the original Psi4 logs.
PLANAR_FREQS = [-577.7, 1746.6, 1746.6, 3872.2, 4043.6, 4044.0]
PLANAR_INTS = [764.7, 164.3, 164.4, 0.0, 733.7, 733.7]
PYRAMIDAL_FREQS = [783.0, 1788.5, 1788.9, 3858.2, 3992.9, 3995.6]
PYRAMIDAL_INTS = [628.6, 141.0, 141.2, 46.3, 630.1, 629.8]


def _distances(coords):
    coords = np.asarray(coords)
    return np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)


# ── shared conversions ───────────────────────────────────────────────────────

def test_normalize_displacements_scales_largest_atom_to_one():
    disps = np.array([
        [[0.0, 0.0, 0.2], [0.3, 0.4, 0.0]],   # largest atom |d| = 0.5
        [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],   # all zero: unchanged
    ])
    out = readers.normalize_displacements(disps)

    assert np.linalg.norm(out[0], axis=1).max() == pytest.approx(1.0)
    assert out[0][0][2] == pytest.approx(0.4)
    assert np.all(out[1] == 0.0)
    assert disps[0][0][2] == 0.2  # input not modified


def test_signed_frequencies_marks_imaginary_modes_negative():
    omega = np.array([1000.0 + 0j, 0.0 + 500j, 1e-5 + 2e-5j])
    assert readers.signed_frequencies(omega) == pytest.approx([1000.0, -500.0, -2e-5])


# ── Psi4 .vibrec ─────────────────────────────────────────────────────────────

@pytest.mark.parametrize(
    "name, freqs, ints",
    [("planar_h3o", PLANAR_FREQS, PLANAR_INTS),
     ("pyramidal_h3o", PYRAMIDAL_FREQS, PYRAMIDAL_INTS)],
)
def test_read_vibrec(name, freqs, ints):
    vib = readers.read_vibrec(SAMPLES / f"{name}.vibrec")

    assert vib.symbols == ["O", "H", "H", "H"]
    assert vib.frequencies == pytest.approx(freqs, abs=0.1)
    assert vib.intensities == pytest.approx(ints, abs=0.1)
    assert vib.displacements.shape == (6, 4, 3)
    assert np.linalg.norm(vib.displacements, axis=2).max(axis=1) == pytest.approx(np.ones(6))
    assert vib.source == "Psi4 .vibrec"


def test_read_vibrec_geometry_is_in_angstrom():
    vib = readers.read_vibrec(SAMPLES / "planar_h3o.vibrec")
    # O–H bonds of the optimized planar structure are ~0.958 Å.
    assert _distances(vib.coords)[0, 1:] == pytest.approx([0.958] * 3, abs=1e-3)


def test_read_vibrec_rejects_invalid_json(tmp_path):
    bad = tmp_path / "bad.vibrec"
    bad.write_text("{not json")
    with pytest.raises(ValueError, match="not valid JSON"):
        readers.read_vibrec(bad)


def test_read_vibrec_rejects_missing_fields(tmp_path):
    record = json.loads((SAMPLES / "planar_h3o.vibrec").read_text())
    del record["omega"]
    partial = tmp_path / "partial.vibrec"
    partial.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="'omega'"):
        readers.read_vibrec(partial)


def test_read_vibrec_without_ir_intensities(tmp_path):
    record = json.loads((SAMPLES / "planar_h3o.vibrec").read_text())
    del record["IR_intensity"]
    no_ir = tmp_path / "no_ir.vibrec"
    no_ir.write_text(json.dumps(record))

    vib = readers.read_vibrec(no_ir)
    assert vib.intensities is None
    assert len(vib.frequencies) == 6


# ── Molden ───────────────────────────────────────────────────────────────────

def test_psi4_molden_matches_vibrec_except_intensities():
    molden = readers.read_molden(SAMPLES / "planar_h3o.molden_normal_modes")
    vibrec = readers.read_vibrec(SAMPLES / "planar_h3o.vibrec")

    assert molden.symbols == vibrec.symbols
    assert molden.frequencies == pytest.approx(vibrec.frequencies, abs=1e-6)
    assert molden.coords == pytest.approx(vibrec.coords, abs=1e-6)
    assert molden.displacements == pytest.approx(vibrec.displacements, abs=1e-6)
    assert molden.intensities is None  # Psi4 writes no [INT] section


_MOLDEN_WITH_INT = """\
[Molden Format]
[FREQ]
0.0
1000.0
-250.0
[FR-COORD]
o 0.0 0.0 0.0
h 0.0 0.0 1.8
[FR-NORM-COORD]
vibration 1
0.0 0.0 0.1
0.0 0.0 0.1
vibration 2
0.0 0.0 -0.1
0.0 0.0 0.5
vibration 3
0.2 0.0 0.0
0.4 0.0 0.0
[INT]
0.0
12.5 0.0
3.0
"""


def test_read_molden_with_intensities_and_zero_modes(tmp_path):
    path = tmp_path / "hydroxide.molden"
    path.write_text(_MOLDEN_WITH_INT)

    vib = readers.read_molden(path)

    assert vib.symbols == ["O", "H"]
    assert vib.frequencies == pytest.approx([1000.0, -250.0])  # 0 cm⁻¹ dropped
    assert vib.intensities == pytest.approx([12.5, 3.0])
    assert vib.coords[1][2] == pytest.approx(1.8 * readers.BOHR_TO_ANGSTROM)
    assert vib.displacements[0][1] == pytest.approx([0.0, 0.0, 1.0])
    assert vib.displacements[1][1] == pytest.approx([1.0, 0.0, 0.0])


def test_read_molden_requires_vibration_sections(tmp_path):
    path = tmp_path / "orbitals.molden"
    path.write_text("[Molden Format]\n[Atoms] AU\nO 1 8 0.0 0.0 0.0\n")
    with pytest.raises(ValueError, match=r"\[FREQ\]"):
        readers.read_molden(path)


def test_read_molden_rejects_mismatched_sizes(tmp_path):
    path = tmp_path / "short.molden"
    path.write_text(_MOLDEN_WITH_INT.replace("vibration 3\n0.2 0.0 0.0\n0.4 0.0 0.0\n", ""))
    with pytest.raises(ValueError, match="FR-NORM-COORD"):
        readers.read_molden(path)


# ── Gaussian .fchk ───────────────────────────────────────────────────────────

# Gaussian 16 B.01 values for the same HF/6-31G(d,p) jobs (planar_h3o.log etc.).
GAUSSIAN_PLANAR_FREQS = [-577.1546, 1746.5142, 1746.5834, 3872.3914, 4043.8413, 4044.2468]
GAUSSIAN_PLANAR_INTS = [764.6423, 164.3240, 164.3468, 0.0019, 733.5369, 733.4803]


def test_read_fchk_matches_gaussian_log():
    vib = readers.read_fchk(GAUSSIAN / "planar_h3o.fchk")

    assert vib.source == "Gaussian .fchk"
    assert vib.symbols == ["O", "H", "H", "H"]
    assert vib.frequencies == pytest.approx(GAUSSIAN_PLANAR_FREQS, abs=1e-3)
    assert vib.intensities == pytest.approx(GAUSSIAN_PLANAR_INTS, abs=1e-3)
    assert vib.displacements.shape == (6, 4, 3)
    assert np.linalg.norm(vib.displacements, axis=2).max(axis=1) == pytest.approx(1.0)
    # Standard orientation from the log, in Å: first H at (0.836337, -0.467896, 0).
    assert vib.coords[1] == pytest.approx([0.836337, -0.467896, 0.0], abs=1e-5)


@pytest.mark.parametrize("name", ["planar_h3o", "pyramidal_h3o"])
def test_fchk_agrees_with_psi4_vibrec(name):
    gaussian = readers.read_fchk(GAUSSIAN / f"{name}.fchk")
    psi4 = readers.read_vibrec(SAMPLES / f"{name}.vibrec")

    assert gaussian.symbols == psi4.symbols
    assert gaussian.frequencies == pytest.approx(psi4.frequencies, abs=1.0)
    assert gaussian.intensities == pytest.approx(psi4.intensities, abs=0.5)
    # The programs orient the molecule differently; compare distances.
    assert _distances(gaussian.coords) == pytest.approx(_distances(psi4.coords), abs=1e-6)
    # Non-degenerate modes (0 and 3) are unique up to sign and orientation,
    # so each atom moves by the same amount in both programs.
    for k in (0, 3):
        assert np.linalg.norm(gaussian.displacements[k], axis=1) == pytest.approx(
            np.linalg.norm(psi4.displacements[k], axis=1), abs=0.01)


def _fchk_without_vibrations(src, dst):
    out, skip = [], False
    for line in src.read_text().splitlines():
        if line and not line[0].isspace():
            skip = line.startswith(("Vib-E2", "Vib-Modes"))
        if not skip:
            out.append(line)
    dst.write_text("\n".join(out) + "\n")


def test_read_fchk_without_normal_modes_explains_keyword(tmp_path):
    path = tmp_path / "no_modes.fchk"
    _fchk_without_vibrations(GAUSSIAN / "planar_h3o.fchk", path)

    with pytest.raises(ValueError, match="Freq=SaveNormalModes"):
        readers.read_fchk(path)


def test_read_fchk_rejects_truncated_array(tmp_path):
    lines = (GAUSSIAN / "planar_h3o.fchk").read_text().splitlines()
    cut = next(i for i, line in enumerate(lines) if line.startswith("Vib-Modes"))
    path = tmp_path / "truncated.fchk"
    path.write_text("\n".join(lines[:cut + 3]) + "\n")

    with pytest.raises(ValueError, match="malformed formatted checkpoint"):
        readers.read_fchk(path)


# ── dispatch ─────────────────────────────────────────────────────────────────

def test_read_vibrational_file_detects_formats_without_extensions(tmp_path):
    vibrec = tmp_path / "result.json"
    shutil.copy(SAMPLES / "planar_h3o.vibrec", vibrec)
    molden = tmp_path / "result.txt"
    shutil.copy(SAMPLES / "planar_h3o.molden_normal_modes", molden)
    fchk = tmp_path / "result.dat"
    shutil.copy(GAUSSIAN / "planar_h3o.fchk", fchk)

    assert readers.read_vibrational_file(vibrec).source == "Psi4 .vibrec"
    assert readers.read_vibrational_file(molden).source == "Molden"
    assert readers.read_vibrational_file(fchk).source == "Gaussian .fchk"


def test_read_vibrational_file_returns_none_for_other_files(tmp_path):
    other_json = tmp_path / "other.json"
    other_json.write_text('{"a": 1}')

    assert readers.read_vibrational_file(SAMPLES / "planar_h3o.log") is None
    assert readers.read_vibrational_file(other_json) is None
    # Mentioning Molden section names in prose isn't a Molden file.
    notes = tmp_path / "notes.md"
    notes.write_text("Molden files need `[FREQ]` and [FR-NORM-COORD] sections.\n")
    assert readers.read_vibrational_file(notes) is None
    assert readers.read_vibrational_file(tmp_path / "missing.log") is None


def test_read_vibrational_file_missing_known_extension_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        readers.read_vibrational_file(tmp_path / "missing.vibrec")


# ── output-log guidance ──────────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["planar_h3o.log", "planar_h3o.out"])
def test_detect_output_program_psi4(name):
    # planar_h3o.out was written by PsiAPI without the start-up banner.
    assert readers.detect_output_program(SAMPLES / name) == "Psi4"


@pytest.mark.parametrize("name", ["planar_h3o.log", "pyramidal_h3o.log"])
def test_detect_output_program_gaussian(name):
    assert readers.detect_output_program(SAMPLES / "inputs" / "gaussian" / name) == "Gaussian"


@pytest.mark.parametrize(
    "banner, program",
    [("                                 * O   R   C   A *", "ORCA"),
     (" Entering Gaussian System, Link 0=g16", "Gaussian"),
     ("nothing recognizable here", None)],
)
def test_detect_output_program_banners(tmp_path, banner, program):
    path = tmp_path / "job.out"
    path.write_text(f"\n{banner}\n")
    assert readers.detect_output_program(path) == program


def test_output_log_message_names_the_file_to_generate(tmp_path):
    assert "hessian_write on" in readers.output_log_message(SAMPLES / "planar_h3o.log")
    assert "Preparing input files" in readers.output_log_message(tmp_path / "x.log")


# ── IRWidget integration ─────────────────────────────────────────────────────

def test_load_file_vibrec_populates_geometry_and_modes():
    widget = IRWidget(SAMPLES / "pyramidal_h3o.vibrec")

    assert widget.error_message == ""
    assert widget.data["formula"] == "H3O"
    assert [a["symbol"] for a in widget.data["atoms"]] == ["O", "H", "H", "H"]
    modes = widget.data["modes"]
    assert [m["frequency"] for m in modes] == pytest.approx(PYRAMIDAL_FREQS, abs=0.1)
    assert [m["intensity"] for m in modes] == pytest.approx(PYRAMIDAL_INTS, abs=0.1)
    assert np.array(modes[0]["displacements"]).shape == (4, 3)


def test_load_file_fchk_populates_geometry_and_modes():
    widget = IRWidget(GAUSSIAN / "pyramidal_h3o.fchk", full_range=True)

    assert widget.error_message == ""
    assert widget.data["formula"] == "H3O"
    modes = widget.data["modes"]
    assert [m["frequency"] for m in modes] == pytest.approx(PYRAMIDAL_FREQS, abs=1.0)
    assert [m["intensity"] for m in modes] == pytest.approx(PYRAMIDAL_INTS, abs=0.5)
    assert np.array(modes[0]["displacements"]).shape == (4, 3)
    assert (widget.x_min, widget.x_max) == (400, 4100)  # highest mode 3995.8 cm⁻¹


def test_load_file_vibrec_works_with_mol_visualizer():
    widget = IRWidget(SAMPLES / "planar_h3o.vibrec")
    viz = MolVisualizerWidget(widget.data)

    viz._require_geometry()
    viz._require_displacements(0)
    frames, labels = viz._compute_mol_frames(amplitude=0.5, n_frames=4)
    assert len(frames) == len(labels) == 6


def test_load_file_vibrec_with_full_range():
    widget = IRWidget(SAMPLES / "planar_h3o.vibrec", full_range=True)
    assert (widget.x_min, widget.x_max) == (400.0, 4200.0)


def test_load_file_molden_without_intensities_uses_uniform_values():
    widget = IRWidget(SAMPLES / "planar_h3o.molden_normal_modes")

    assert widget.error_message == ""
    assert [m["intensity"] for m in widget.data["modes"]] == [1.0] * 6
    assert "atoms" in widget.data


def test_load_file_reports_reader_errors(tmp_path):
    bad = tmp_path / "bad.vibrec"
    bad.write_text("{not json")
    widget = IRWidget()
    widget.load_data([1000.0])

    widget.load_file(bad)

    assert "not valid JSON" in widget.error_message
    assert widget.data == {}


# ── consistency with the live Psi4 path ──────────────────────────────────────

@pytest.mark.slow
def test_vibrec_matches_load_from_psi4_wfn(tmp_path):
    psi4 = pytest.importorskip("psi4")

    psi4.core.clean()
    psi4.core.clean_options()
    psi4.core.set_output_file(str(tmp_path / "water.out"), False)
    psi4.set_options({"hessian_write": True})
    mol = psi4.geometry("""
        O
        H 1 0.96
        H 1 0.96 2 104.5
    """, name="water")
    # Optimize first: away from a stationary point Psi4's own analysis (the
    # .vibrec) keeps rotations, while load_from_psi4_wfn projects them out.
    psi4.optimize("hf/sto-3g", molecule=mol)
    _, wfn = psi4.frequency("hf/sto-3g", molecule=mol, return_wfn=True)
    vibrec_path = next(tmp_path.glob("*.vibrec"))
    psi4.core.clean_options()

    live = IRWidget()
    live.load_from_psi4_wfn(wfn)
    from_file = IRWidget(vibrec_path)

    assert live.error_message == from_file.error_message == ""
    assert len(live.data["modes"]) == len(from_file.data["modes"]) == 3
    for a, b in zip(live.data["modes"], from_file.data["modes"]):
        assert a["frequency"] == pytest.approx(b["frequency"], abs=1e-6)
        assert a["intensity"] == pytest.approx(b["intensity"], abs=1e-6)
        assert np.array(a["displacements"]) == pytest.approx(
            np.array(b["displacements"]), abs=1e-6)
    for a, b in zip(live.data["atoms"], from_file.data["atoms"]):
        assert (a["x"], a["y"], a["z"]) == pytest.approx((b["x"], b["y"], b["z"]), abs=1e-6)
