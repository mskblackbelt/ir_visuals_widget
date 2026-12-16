"""
Readers for structured vibrational-analysis files.

Each quantum chemistry program can write its vibrational analysis to a
structured file alongside its text output. Reading those files directly
avoids scraping text logs, whose layout changes between program versions.

Supported files
---------------
``.vibrec`` (Psi4)
    JSON written by Psi4 frequency jobs run with ``set hessian_write on``.
    Contains frequencies, IR intensities (when dipole derivatives are
    available), normal modes, and the geometry.
Molden normal modes (``.molden``, ``.molden_normal_modes``, …)
    The ``[FREQ]``, ``[FR-COORD]``, ``[FR-NORM-COORD]`` and optional ``[INT]``
    sections of the Molden format. Psi4 writes one with
    ``set normal_modes_write on``, but without ``[INT]``, so it carries no
    IR intensities.
``.fchk`` / ``.fch`` (Gaussian formatted checkpoint)
    Written by ``formchk`` from the ``.chk`` of a ``Freq`` job; the
    ``Vib-E2`` and ``Vib-Modes`` fields need ``Freq=SaveNormalModes``.
    Contains frequencies, IR intensities, normal modes, and the geometry
    (in Gaussian's standard orientation, the same frame as the modes).

All readers return a :class:`VibrationalData`, with the same units and
conventions whatever the source.
"""

from __future__ import annotations

import json
import pathlib
import re
from dataclasses import dataclass

import numpy as np

BOHR_TO_ANGSTROM = 0.52917721067

#: File extensions recognized as Molden files.
MOLDEN_EXTENSIONS = (".molden", ".molden_normal_modes", ".mold", ".mol_nm")

# Molden files have no translation/rotation labels, so modes this close to
# zero (cm⁻¹) are treated as translations/rotations and dropped.
_MOLDEN_ZERO_FREQ = 1.0

# A Molden section header alone on its line, as the content sniff looks for.
_MOLDEN_HEADER = re.compile(r"^[ \t]*\[(molden format|freq|fr-norm-coord)\][ \t]*$",
                            re.IGNORECASE | re.MULTILINE)

#: File extensions recognized as Gaussian formatted checkpoints.
FCHK_EXTENSIONS = (".fchk", ".fch")

#: Element symbols indexed by atomic number (index 0 is a placeholder).
ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
    "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te "
    "I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir "
    "Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No "
    "Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()


@dataclass
class VibrationalData:
    """
    Vibrational analysis in the widget's conventions.

    Attributes
    ----------
    symbols : list of str
        Element symbols, one per atom.
    coords : ndarray, shape (n_atoms, 3)
        Equilibrium geometry in Å.
    frequencies : ndarray, shape (n_modes,)
        Harmonic frequencies in cm⁻¹. Imaginary modes are negative.
    intensities : ndarray, shape (n_modes,), or None
        IR intensities in km/mol, or ``None`` if the file has none.
    displacements : ndarray, shape (n_modes, n_atoms, 3), or None
        Cartesian normal-mode displacements, scaled so the largest single-atom
        displacement in each mode is 1 (see :func:`normalize_displacements`).
    source : str
        Short description of where the data came from, e.g. ``"Psi4 .vibrec"``.
    """

    symbols: list
    coords: np.ndarray
    frequencies: np.ndarray
    intensities: "np.ndarray | None"
    displacements: "np.ndarray | None"
    source: str = ""


# ── shared conversions ───────────────────────────────────────────────────────

def normalize_displacements(displacements) -> np.ndarray:
    """
    Scale each mode so its largest single-atom displacement has length 1.

    Programs size normal-mode vectors differently (mass-weighted or not,
    normalized over all coordinates or not). With this scaling, a viewer's
    ``amplitude`` is the largest atom displacement in Å for every source.

    Parameters
    ----------
    displacements : array-like, shape (n_modes, n_atoms, 3)

    Returns
    -------
    ndarray, shape (n_modes, n_atoms, 3)
        A scaled copy. Modes that are all zeros are returned unchanged.
    """
    disps = np.array(displacements, dtype=float)
    largest = np.linalg.norm(disps, axis=2).max(axis=1)
    largest[largest == 0.0] = 1.0
    return disps / largest[:, None, None]


def signed_frequencies(omega) -> np.ndarray:
    """
    Convert complex frequencies to real ones, negative for imaginary modes.

    Uses the same rule as Psi4: a mode is imaginary when its imaginary part
    is larger than its real part.
    """
    omega = np.asarray(omega, dtype=complex)
    return np.where(omega.imag > omega.real, -omega.imag, omega.real)


def from_harmonic_analysis(symbols, geom_bohr, omega, x, trv,
                           ir_intensity=None, source="") -> VibrationalData:
    """
    Build :class:`VibrationalData` from Psi4-style harmonic-analysis arrays.

    This is the layout of Psi4's ``vibinfo`` dictionary (from
    ``qcdb.vib.harmonic_analysis`` or ``wfn.frequency_analysis``) and of the
    ``.vibrec`` file, which is that dictionary saved as JSON.

    Parameters
    ----------
    symbols : list of str
        Element symbols.
    geom_bohr : array-like, shape (n_atoms, 3)
        Geometry in Bohr.
    omega : array-like of complex, shape (n_dof,)
        Frequencies in cm⁻¹ for every degree of freedom.
    x : array-like, shape (3 * n_atoms, n_dof)
        Normal-mode displacement vectors, one per column.
    trv : sequence of str, length n_dof
        ``"V"`` for vibrations; anything else (``"TR"``, …) is dropped.
    ir_intensity : array-like, shape (n_dof,), optional
        IR intensities in km/mol.
    source : str
        Value for :attr:`VibrationalData.source`.
    """
    geom = np.asarray(geom_bohr, dtype=float).reshape(-1, 3)
    n_atoms = geom.shape[0]
    vib = np.array([label == "V" for label in trv])

    x = np.asarray(x, dtype=float).reshape(3 * n_atoms, len(vib))
    displacements = x[:, vib].T.reshape(-1, n_atoms, 3)

    intensities = None
    if ir_intensity is not None:
        intensities = np.asarray(ir_intensity, dtype=float)[vib]

    return VibrationalData(
        symbols=list(symbols),
        coords=geom * BOHR_TO_ANGSTROM,
        frequencies=signed_frequencies(omega)[vib],
        intensities=intensities,
        displacements=normalize_displacements(displacements),
        source=source,
    )


# ── Psi4 .vibrec ─────────────────────────────────────────────────────────────

def read_vibrec(path) -> VibrationalData:
    """
    Read a Psi4 ``.vibrec`` file (``set hessian_write on``).

    Raises
    ------
    ValueError
        If the file is not a ``.vibrec`` file or lacks the needed fields.
    """
    path = pathlib.Path(path)
    with open(path, encoding="utf-8") as handle:
        try:
            record = json.load(handle)
        except json.JSONDecodeError as exc:
            raise ValueError(f"{path.name} is not valid JSON: {exc}") from exc

    def field(key, required=True):
        # Psi4 stores each vibinfo entry as a JSON string inside the JSON.
        value = record.get(key)
        if value is None:
            if required:
                raise ValueError(f"{path.name} has no '{key}' field; "
                                 "is it a Psi4 .vibrec file?")
            return None
        if isinstance(value, str):
            value = json.loads(value)
        return value.get("data") if isinstance(value, dict) else value

    if not isinstance(record, dict) or "molecule" not in record:
        raise ValueError(f"{path.name} has no 'molecule' field; "
                         "is it a Psi4 .vibrec file?")
    molecule = record["molecule"]
    geom = np.asarray(molecule["geom"], dtype=float).reshape(-1, 3)
    units = str(molecule.get("units", "Angstrom")).lower()
    if units.startswith("angstrom"):
        geom = geom / BOHR_TO_ANGSTROM
    elif not units.startswith("bohr"):
        raise ValueError(f"{path.name}: unknown geometry units {units!r}")

    omega = np.asarray(field("omega"), dtype=float)
    omega = omega[:, 0] + 1j * omega[:, 1] if omega.ndim == 2 else omega

    return from_harmonic_analysis(
        symbols=molecule["elem"],
        geom_bohr=geom,
        omega=omega,
        x=field("x"),
        trv=field("TRV"),
        ir_intensity=field("IR_intensity", required=False),
        source="Psi4 .vibrec",
    )


# ── Molden normal modes ──────────────────────────────────────────────────────

def _molden_sections(text: str) -> dict:
    """Split Molden text into ``{SECTION_NAME: [lines]}`` (names upper-case)."""
    sections, current = {}, None
    for line in text.splitlines():
        stripped = line.strip()
        match = re.match(r"^\[([^\]]+)\]", stripped)
        if match:
            current = match.group(1).strip().upper()
            sections[current] = []
        elif current is not None and stripped:
            sections[current].append(stripped)
    return sections


def read_molden(path) -> VibrationalData:
    """
    Read the normal modes from a Molden file.

    Needs the ``[FREQ]``, ``[FR-COORD]`` and ``[FR-NORM-COORD]`` sections;
    ``[INT]`` (IR intensities, first column) is optional. Per the Molden
    format, coordinates are in Bohr. Modes with ``|frequency| < 1 cm⁻¹`` are
    treated as translations/rotations and dropped.

    Raises
    ------
    ValueError
        If a required section is missing or the sections disagree in size.
    """
    path = pathlib.Path(path)
    sections = _molden_sections(path.read_text(encoding="utf-8", errors="replace"))

    for name in ("FREQ", "FR-COORD", "FR-NORM-COORD"):
        if name not in sections:
            raise ValueError(
                f"{path.name} has no [{name}] section; Molden files need "
                "[FREQ], [FR-COORD] and [FR-NORM-COORD] for vibrations."
            )

    try:
        freqs = np.array([float(line.split()[0]) for line in sections["FREQ"]])

        symbols, coords = [], []
        for line in sections["FR-COORD"]:
            parts = line.split()
            symbols.append(parts[0].capitalize())
            coords.append([float(v) for v in parts[1:4]])
        coords = np.array(coords)
        n_atoms = len(symbols)

        modes, current = [], None
        for line in sections["FR-NORM-COORD"]:
            if line.lower().startswith("vibration"):
                current = []
                modes.append(current)
            elif current is not None:
                current.append([float(v) for v in line.split()[:3]])
        displacements = np.array(modes, dtype=float)

        intensities = None
        if sections.get("INT"):
            intensities = np.array([float(line.split()[0]) for line in sections["INT"]])
    except (ValueError, IndexError) as exc:
        raise ValueError(f"{path.name}: malformed Molden vibration data ({exc})") from exc

    if displacements.shape != (len(freqs), n_atoms, 3):
        raise ValueError(
            f"{path.name}: [FR-NORM-COORD] has shape {displacements.shape}, "
            f"expected ({len(freqs)}, {n_atoms}, 3) from [FREQ] and [FR-COORD]."
        )
    if intensities is not None and len(intensities) != len(freqs):
        raise ValueError(
            f"{path.name}: [INT] has {len(intensities)} entries but [FREQ] "
            f"has {len(freqs)}."
        )

    keep = np.abs(freqs) >= _MOLDEN_ZERO_FREQ
    return VibrationalData(
        symbols=symbols,
        coords=coords * BOHR_TO_ANGSTROM,
        frequencies=freqs[keep],
        intensities=None if intensities is None else intensities[keep],
        displacements=normalize_displacements(displacements[keep]),
        source="Molden",
    )


# ── Gaussian formatted checkpoint ────────────────────────────────────────────

# Rows of the Vib-E2 field, each one value per mode (Gaussian 16 layout).
_FCHK_E2_FREQ = 0
_FCHK_E2_IR = 3


def _fchk_fields(text: str, wanted) -> dict:
    """
    Parse the numeric fields named in *wanted* from formatted-checkpoint text.

    Each field starts with a header line: the name in columns 1–40, the type
    (``I``, ``R``, ``C``, ``L`` or ``H``) in column 44 and, for arrays,
    ``N=`` and the element count; scalars give their value on the header line
    instead. Array values follow on indented lines. Returns ``{name: int,
    float or ndarray}`` for the wanted integer and real fields found.
    """
    fields = {}
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        i += 1
        if not line or line[0].isspace() or len(line) < 44:
            continue
        name, kind, rest = line[:40].strip(), line[43], line[44:]
        if name not in wanted or kind not in "IR":
            continue
        cast = int if kind == "I" else float
        if rest[3:5] == "N=":
            count = int(rest[5:])
            values = []
            while len(values) < count and i < len(lines):
                values.extend(lines[i].split())
                i += 1
            if len(values) != count:
                raise ValueError(f"field '{name}' has {len(values)} values, expected {count}")
            fields[name] = np.array(values, dtype=int if kind == "I" else float)
        else:
            fields[name] = cast(rest.split()[0])
    return fields


def read_fchk(path) -> VibrationalData:
    """
    Read the vibrational analysis from a Gaussian formatted checkpoint.

    Uses ``Atomic numbers``, ``Current cartesian coordinates`` (Bohr),
    ``Number of Normal Modes``, ``Vib-E2`` (frequencies and IR intensities)
    and ``Vib-Modes``. Imaginary frequencies are already negative in the
    file.

    Raises
    ------
    ValueError
        If the vibrational fields are missing (the job wasn't run with
        ``Freq=SaveNormalModes``) or the fields disagree in size.
    """
    path = pathlib.Path(path)
    wanted = {"Atomic numbers", "Current cartesian coordinates",
              "Number of Normal Modes", "Vib-E2", "Vib-Modes"}
    try:
        f = _fchk_fields(path.read_text(encoding="utf-8", errors="replace"), wanted)
    except ValueError as exc:
        raise ValueError(f"{path.name}: malformed formatted checkpoint ({exc})") from exc

    for name in ("Atomic numbers", "Current cartesian coordinates"):
        if name not in f:
            raise ValueError(f"{path.name} has no '{name}' field; is it a Gaussian .fchk file?")
    if "Vib-E2" not in f or "Vib-Modes" not in f:
        raise ValueError(
            f"{path.name} has no vibrational data (Vib-E2/Vib-Modes). Run the "
            "frequency job with Freq=SaveNormalModes, then convert the .chk "
            "with formchk."
        )

    numbers = f["Atomic numbers"]
    n_atoms = len(numbers)
    try:
        symbols = [ELEMENTS[z] for z in numbers]
    except IndexError as exc:
        raise ValueError(f"{path.name}: unknown atomic number in {list(numbers)}") from exc
    coords = f["Current cartesian coordinates"].reshape(n_atoms, 3)

    e2, modes = f["Vib-E2"], f["Vib-Modes"]
    n_modes = f.get("Number of Normal Modes", len(modes) // (3 * n_atoms))
    if len(modes) != n_modes * n_atoms * 3 or len(e2) < (_FCHK_E2_IR + 1) * n_modes:
        raise ValueError(
            f"{path.name}: Vib-E2 ({len(e2)} values) and Vib-Modes "
            f"({len(modes)} values) don't match {n_modes} modes of {n_atoms} atoms."
        )

    def row(k):
        return e2[k * n_modes:(k + 1) * n_modes].copy()

    return VibrationalData(
        symbols=symbols,
        coords=coords * BOHR_TO_ANGSTROM,
        frequencies=row(_FCHK_E2_FREQ),
        intensities=row(_FCHK_E2_IR),
        displacements=normalize_displacements(modes.reshape(n_modes, n_atoms, 3)),
        source="Gaussian .fchk",
    )


# ── dispatch ─────────────────────────────────────────────────────────────────

def _sniff(path: pathlib.Path, size: int = 4096) -> str:
    with open(path, encoding="utf-8", errors="replace") as handle:
        return handle.read(size)


def _looks_like_vibrec(path: pathlib.Path) -> bool:
    try:
        with open(path, encoding="utf-8") as handle:
            record = json.load(handle)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return False
    return isinstance(record, dict) and {"molecule", "omega", "x"} <= record.keys()


def read_vibrational_file(path) -> "VibrationalData | None":
    """
    Read *path* with the matching reader, or return ``None`` if no reader
    recognizes it.

    The file extension is checked first (``.vibrec``, ``.fchk``, Molden
    extensions);
    otherwise the start of the file is inspected. A missing file with an
    unrecognized extension also returns ``None``.
    """
    path = pathlib.Path(path)
    suffix = path.suffix.lower()
    if suffix == ".vibrec":
        return read_vibrec(path)
    if suffix in MOLDEN_EXTENSIONS:
        return read_molden(path)
    if suffix in FCHK_EXTENSIONS:
        return read_fchk(path)

    if not path.is_file():
        return None
    head = _sniff(path)
    if head.lstrip().startswith("{") and _looks_like_vibrec(path):
        return read_vibrec(path)
    if _MOLDEN_HEADER.search(head):
        return read_molden(path)
    if re.search(r"^Number of atoms\s+I\s+\d", head, re.MULTILINE):
        return read_fchk(path)
    return None


# ── guidance for text output logs ────────────────────────────────────────────

#: Banner text that identifies each program's text output.
_OUTPUT_BANNERS = {
    # PsiAPI output files opened mid-session lack the start-up banner, but
    # every Psi4 module prints "*** tstart() called on <host>".
    "Psi4": ("Psi4: An Open-Source Ab Initio Electronic Structure Package",
             "*** tstart() called on"),
    "ORCA": ("* O   R   C   A *", "O   R   C   A"),
    "Gaussian": ("Entering Gaussian System", "Gaussian, Inc."),
}

#: What to generate instead of a text log, per program. ``None`` means the
#: program has no supported structured file yet.
INPUT_FILE_HINTS = {
    "Psi4": ("rerun the frequency job with `set hessian_write on` and load "
             "the `.vibrec` file it writes"),
    "ORCA": None,  # .hess reader planned
    "Gaussian": ("run the frequency job with `Freq=SaveNormalModes`, convert "
                 "the checkpoint with `formchk`, and load the `.fchk` file"),
}


def detect_output_program(path, size: int = 1 << 16) -> "str | None":
    """
    Return the program that wrote a text output log, or ``None``.

    Only the first *size* characters are read.
    """
    head = _sniff(pathlib.Path(path), size)
    for program, banners in _OUTPUT_BANNERS.items():
        if any(banner in head for banner in banners):
            return program
    return None


def output_log_message(path) -> str:
    """Explain which structured file to load instead of the text log *path*."""
    path = pathlib.Path(path)
    program = detect_output_program(path) if path.is_file() else None
    if program is None:
        return (f"{path.name} isn't a supported vibrational data file. Load a "
                "Psi4 .vibrec, Gaussian .fchk or Molden file instead; see the "
                "README section 'Preparing input files'.")
    hint = INPUT_FILE_HINTS[program]
    if hint is None:
        return (f"{path.name} is {program} text output, which isn't read "
                f"directly, and {program} files aren't supported yet. Load a "
                "Psi4 .vibrec, Gaussian .fchk or Molden file instead.")
    return (f"{path.name} is {program} text output, which isn't read directly. "
            f"Instead, {hint}.")
