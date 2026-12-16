import pathlib
import anywidget
import traitlets
import numpy as np

from . import readers


def _read_ccdata(cclib, path):
    """
    Parse *path* with cclib, working around cclib 1.8.1 bugs with Psi4 1.10.

    Psi4 output goes through a patched parser (see ``_psi4_compat_parser``);
    everything else goes through ``cclib.io.ccread`` unchanged.
    """
    log = cclib.io.ccopen(path)
    if isinstance(log, cclib.parser.Psi4):
        return _psi4_compat_parser(cclib)(path).parse()
    return cclib.io.ccread(path)


_PSI4_COMPAT = None


def _psi4_compat_parser(cclib):
    """
    Return a subclass of cclib's Psi4 parser that tolerates Psi4 1.10 output.

    cclib 1.8.1 (and its unreleased 1.9 branch, as of 2026-12) fails on two
    things Psi4 1.10 conda builds print:

    - ``Git: Rev {} zzzzzzz`` turns into the invalid version
      ``1!1.10.dev+-zzzzzzz`` and raises ``InvalidVersion``.
    - The reworded ``Thermochemistry Energy Analysis`` block (``Vibrational
      ZPVE`` rather than ``Vibrational ZPE``) trips an assertion. That block
      only gives the zero-point energy, which this widget does not use, so it
      is skipped.
    """
    global _PSI4_COMPAT
    if _PSI4_COMPAT is not None:
        return _PSI4_COMPAT

    import re
    from packaging.version import InvalidVersion, parse as parse_version

    class _Psi4Compat(cclib.parser.Psi4):
        def extract(self, inputfile, line):
            if "Thermochemistry Energy Analysis" in line:
                return
            try:
                super().extract(inputfile, line)
            except InvalidVersion:
                # parse_version is the last statement of the version block, so
                # only package_version is missing; rebuild it from the numbers.
                raw = self.metadata.get("package_version", "")
                match = re.search(r"\d+(?:\.\d+)*", raw.split("!")[-1])
                self.package_version = parse_version(match.group(0) if match else "0")

    _PSI4_COMPAT = _Psi4Compat
    return _PSI4_COMPAT


class IRWidget(anywidget.AnyWidget):
    """
    A widget for displaying IR vibrational frequencies and spectra from
    quantum chemistry calculations.

    Vibrational data can be loaded in these ways:
    - From a Psi4 wavefunction object via PsiAPI (recommended for Psi4 1.10+)
    - By running a Psi4 frequency calculation directly from the widget
    - From a structured vibrational file: Psi4 ``.vibrec``, Gaussian
      ``.fchk`` or Molden normal modes (see ``load_file``)
    - From other quantum chemistry output files via cclib (to be removed in 2.0)
    - Directly from arrays via load_data()
    """
    
    _esm = pathlib.Path(__file__).parent / "ir_widget.js"
    _css = pathlib.Path(__file__).parent / "ir_widget.css"
    
    # Input/Output traits
    file_path = traitlets.Unicode("").tag(sync=True)
    data = traitlets.Dict({}).tag(sync=True)
    error_message = traitlets.Unicode("").tag(sync=True)
    
    # Display options
    show_table = traitlets.Bool(True).tag(sync=True)
    show_plot = traitlets.Bool(True).tag(sync=True)
    
    # Spectrum options
    broadening = traitlets.Enum(
        ["none", "lorentzian", "gaussian"],
        default_value="lorentzian"
    ).tag(sync=True)
    fwhm = traitlets.Float(15.0).tag(sync=True)  # Full-width at half-maximum in cm⁻¹
    # Default window is the mid-IR range accessible to typical FTIR instruments.
    x_min = traitlets.Float(400.0).tag(sync=True)  # Minimum wavenumber
    x_max = traitlets.Float(4000.0).tag(sync=True)  # Maximum wavenumber
    resolution = traitlets.Float(1.0).tag(sync=True)  # Points per cm⁻¹
    # When True, x_min/x_max are widened automatically so every real vibration
    # (plus its broadened wings) is visible. See _compute_full_range().
    full_range = traitlets.Bool(False).tag(sync=True)

    # Fraction of the strongest peak below which a wing counts as "zero".
    _WING_CUTOFF = 0.01
    # Edge margin (cm⁻¹) used for stick spectra, which have no wings.
    _STICK_MARGIN = 100.0
    # Auto-range limits are rounded outward to a multiple of this (cm⁻¹).
    _RANGE_ROUNDING = 100.0

    def __init__(self, file_path=None, **kwargs):
        # The window to restore when full_range is switched off.
        self._manual_range = (
            float(kwargs.get("x_min", self.__class__.x_min.default_value)),
            float(kwargs.get("x_max", self.__class__.x_max.default_value)),
        )
        super().__init__(**kwargs)
        if file_path:
            self.file_path = str(file_path)
            self.load_file(file_path)
        self._apply_full_range()

    @traitlets.observe("full_range")
    def _on_full_range_change(self, change):
        if change["new"]:
            self._manual_range = (self.x_min, self.x_max)
            self._apply_full_range()
        else:
            with self.hold_sync():
                self.x_min, self.x_max = self._manual_range

    @traitlets.observe("data", "broadening", "fwhm")
    def _on_spectrum_inputs_change(self, change):
        self._apply_full_range()

    def _apply_full_range(self):
        """Set x_min/x_max from the data when ``full_range`` is enabled."""
        if not self.full_range:
            return
        bounds = self._compute_full_range()
        if bounds is not None:
            with self.hold_sync():
                self.x_min, self.x_max = bounds

    def _compute_full_range(self):
        """
        Return ``(x_min, x_max)`` covering the default window plus every
        real-frequency mode, or ``None`` if there is no data.

        Each mode is padded by the distance at which its broadened line shape
        falls below ``_WING_CUTOFF`` of the strongest mode's intensity (but
        never less than one FWHM), so the trace reaches approximately zero at
        the plot edges. Stick spectra get a fixed ``_STICK_MARGIN``. Imaginary
        (negative) frequencies are ignored, the lower bound never goes below
        0 cm⁻¹, and the result never shrinks the default 400–4000 cm⁻¹ window.
        """
        modes = (self.data or {}).get("modes") or []
        freqs = np.array([m["frequency"] for m in modes], dtype=float)
        ints = np.abs(np.array([m["intensity"] for m in modes], dtype=float))
        real = freqs > 0
        freqs, ints = freqs[real], ints[real]
        if freqs.size == 0:
            return None

        i_max = ints.max()
        if self.broadening == "none" or i_max <= 0:
            pad = np.full_like(freqs, self._STICK_MARGIN)
        else:
            # Ratio of each peak height to the "approximately zero" level.
            ratio = np.maximum(ints / (self._WING_CUTOFF * i_max), 1.0)
            if self.broadening == "lorentzian":
                gamma = self.fwhm / 2.0
                pad = gamma * np.sqrt(ratio - 1.0)
            else:  # gaussian
                sigma = self.fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
                pad = sigma * np.sqrt(2.0 * np.log(ratio))
            pad = np.maximum(pad, self.fwhm)

        step = self._RANGE_ROUNDING
        lo = np.floor((freqs - pad).min() / step) * step
        hi = np.ceil((freqs + pad).max() / step) * step
        default_lo = self.__class__.x_min.default_value
        default_hi = self.__class__.x_max.default_value
        return float(max(0.0, min(lo, default_lo))), float(max(hi, default_hi))

    @traitlets.observe("file_path")
    def _on_file_path_change(self, change):
        """Automatically load data when file_path changes."""
        new_path = change["new"]
        if new_path:
            self.load_file(new_path)
    
    def load_file(self, file_path):
        """
        Load vibrational data from a file.

        Structured vibrational files are read directly, and also provide the
        geometry and normal modes needed by ``MolVisualizerWidget``:

        - Psi4 ``.vibrec`` (JSON): run the frequency job with
          ``set hessian_write on``.
        - Gaussian formatted checkpoint (``.fchk``): run the job with
          ``Freq=SaveNormalModes``, then convert the ``.chk`` with ``formchk``.
        - Molden normal modes (``.molden``, ``.molden_normal_modes``, …).
          Intensities come from the optional ``[INT]`` section; Psi4's
          ``set normal_modes_write on`` file has none.

        Any other file is passed to cclib (frequencies and intensities only).
        
        Parameters
        ----------
        file_path : str or Path
            Path to the file
        """
        try:
            vib = readers.read_vibrational_file(file_path)
        except Exception as e:
            self.error_message = f"Error loading file: {e}"
            self.data = {}
            return
        if vib is not None:
            self.error_message = ""
            self.data = self._data_from_vibrational(vib)
            return

        try:
            import cclib
            
            self.error_message = ""
            
            # Parse the file
            parser = _read_ccdata(cclib, str(file_path))
            
            if parser is None:
                self.error_message = f"Unable to parse file: {file_path}"
                self.data = {}
                return
            
            # Extract vibrational data
            if not hasattr(parser, "vibfreqs"):
                self.error_message = "No vibrational frequency data found in file"
                self.data = {}
                return
            
            frequencies = parser.vibfreqs
            
            # IR intensities (may not always be present)
            intensities = None
            if hasattr(parser, "vibirs"):
                intensities = parser.vibirs
            
            # Extract molecular formula if available
            formula = ""
            if hasattr(parser, "atomnos"):
                formula = self._generate_formula(parser.atomnos)
            
            # Prepare data dictionary
            self.data = self._prepare_data(frequencies, intensities, formula)
            
        except ImportError:
            self.error_message = "cclib not installed. Install with: pip install cclib"
            self.data = {}
        except Exception as e:
            self.error_message = f"Error loading file: {str(e)}"
            self.data = {}
    
    def load_data(self, frequencies, intensities=None, formula=""):
        """
        Load vibrational data directly (without parsing a file).
        
        Parameters
        ----------
        frequencies : array-like
            Vibrational frequencies in cm⁻¹
        intensities : array-like, optional
            IR intensities in km/mol
        formula : str, optional
            Molecular formula
        """
        self.error_message = ""
        self.data = self._prepare_data(
            np.array(frequencies),
            np.array(intensities) if intensities is not None else None,
            formula
        )

    def load_from_psi4_wfn(self, wfn):
        """
        Load vibrational data from a Psi4 wavefunction after a frequency calculation.

        This is the recommended method for Psi4 1.10+ users. It extracts frequencies,
        IR intensities, normal mode displacement vectors, and atom coordinates directly
        from the wavefunction object returned by ``psi4.frequency(..., return_wfn=True)``.

        Parameters
        ----------
        wfn : psi4.core.Wavefunction
            Wavefunction returned by ``energy, wfn = psi4.frequency(method, return_wfn=True)``

        Examples
        --------
        >>> import psi4
        >>> mol = psi4.geometry(\"\"\"
        ...   O
        ...   H 1 0.96
        ...   H 1 0.96 2 104.5
        ... \"\"\")
        >>> energy, wfn = psi4.frequency('hf/sto-3g', molecule=mol, return_wfn=True)
        >>> widget = IRWidget()
        >>> widget.load_from_psi4_wfn(wfn)
        """
        try:
            # Import psi4 itself first: if psi4.driver is already cached in
            # sys.modules, importing only the submodule wouldn't notice psi4
            # being unavailable.
            import psi4  # noqa: F401
            from psi4.driver import qcdb

            self.error_message = ""

            mol = wfn.molecule()
            mol.update_geometry()

            n_atoms = mol.natom()
            symbols = [mol.symbol(i) for i in range(n_atoms)]
            masses = np.array([mol.mass(i) for i in range(n_atoms)])
            geom = np.asarray(mol.geometry())           # shape (nat, 3) in Bohr
            hess = np.asarray(wfn.hessian())            # (3*nat, 3*nat) non-mass-weighted, Eh/a0²
            irrep_labels = mol.irrep_labels()

            # Dipole gradient drives IR intensities; may be absent for methods without
            # analytic dipole derivatives (e.g., MP2 finite-difference hessian).
            dipder_raw = wfn.variables().get("CURRENT DIPOLE GRADIENT", None)
            dipder = np.asarray(dipder_raw).T if dipder_raw is not None else None

            # Compute harmonic analysis without triggering Psi4's print routines
            vibinfo, _ = qcdb.vib.harmonic_analysis(
                hess, geom, masses, wfn.basisset(), irrep_labels,
                dipder=dipder, project_trans=True, project_rot=True
            )

            ir = vibinfo.get("IR_intensity")
            vib = readers.from_harmonic_analysis(
                symbols, geom,
                omega=vibinfo["omega"].data,
                x=vibinfo["x"].data,
                trv=vibinfo["TRV"].data,
                ir_intensity=None if ir is None or ir.data is None or ir.data.size == 0
                else ir.data,
                source="Psi4 wavefunction",
            )
            self.data = self._data_from_vibrational(vib)

        except ImportError:
            self.error_message = (
                "psi4 not available. Activate the psi4 environment before calling this method."
            )
        except Exception as e:
            self.error_message = f"Error loading Psi4 wavefunction: {e}"

    def run_psi4_frequency(self, geometry, method_basis, memory="2 GB", num_threads=1,
                           psi4_options=None, psi4_output_file="psi4_output.dat"):
        """
        Run a Psi4 harmonic frequency calculation and load the results into the widget.

        Parameters
        ----------
        geometry : str
            Psi4 geometry specification (Z-matrix or Cartesian, same syntax as
            ``psi4.geometry()``).
        method_basis : str
            Method and basis set string, e.g. ``'b3lyp/6-31g*'`` or ``'hf/sto-3g'``.
        memory : str, optional
            Memory allocation for Psi4, e.g. ``'4 GB'``.
        num_threads : int, optional
            Number of OpenMP threads for the calculation.
        psi4_options : dict, optional
            Extra Psi4 keyword options passed to ``psi4.set_options()``.
        psi4_output_file : str, optional
            File path for Psi4's text output. Set to ``None`` to suppress output.

        Examples
        --------
        >>> widget = IRWidget()
        >>> widget.run_psi4_frequency(
        ...     geometry=\"\"\"
        ...       O
        ...       H 1 0.96
        ...       H 1 0.96 2 104.5
        ...     \"\"\",
        ...     method_basis='hf/sto-3g',
        ...     memory='2 GB',
        ... )
        """
        try:
            import psi4

            self.error_message = ""

            psi4.set_memory(memory)
            psi4.set_num_threads(num_threads)
            if psi4_output_file:
                psi4.core.set_output_file(psi4_output_file, False)
            if psi4_options:
                psi4.set_options(psi4_options)

            mol = psi4.geometry(geometry)
            _, wfn = psi4.frequency(method_basis, molecule=mol, return_wfn=True)
            self.load_from_psi4_wfn(wfn)

        except ImportError:
            self.error_message = (
                "psi4 not available. Activate the psi4 environment before calling this method."
            )
        except Exception as e:
            self.error_message = f"Psi4 frequency calculation failed: {e}"

    def _data_from_vibrational(self, vib):
        """Convert a ``readers.VibrationalData`` into the widget's data dict."""
        atoms = [
            {"symbol": sym, "x": float(x), "y": float(y), "z": float(z)}
            for sym, (x, y, z) in zip(vib.symbols, vib.coords)
        ]
        normal_modes = None if vib.displacements is None else vib.displacements.tolist()
        return self._prepare_data(
            vib.frequencies, vib.intensities,
            self._generate_formula_from_symbols(vib.symbols),
            normal_modes, atoms,
        )

    def _prepare_data(self, frequencies, intensities, formula,
                      normal_modes=None, atoms=None):
        """
        Prepare vibrational data for transfer to frontend.
        
        Parameters
        ----------
        frequencies : ndarray
            Vibrational frequencies in cm⁻¹
        intensities : ndarray or None
            IR intensities in km/mol
        formula : str
            Molecular formula
        normal_modes : list of list, optional
            Normal mode Cartesian displacements, shape (n_modes, n_atoms, 3) in Angstrom
        atoms : list of dict, optional
            Atom equilibrium positions: [{"symbol": str, "x": float, "y": float, "z": float}]
            
        Returns
        -------
        dict
            Data dictionary with frequencies, intensities, modes, and optional geometry
        """
        n_modes = len(frequencies)
        
        # If no intensities provided, use uniform values
        if intensities is None:
            intensities = np.ones(n_modes)
        
        # Ensure arrays are the same length
        if len(intensities) != n_modes:
            if len(intensities) < n_modes:
                intensities = np.pad(
                    intensities,
                    (0, n_modes - len(intensities)),
                    constant_values=0
                )
            else:
                intensities = intensities[:n_modes]
        
        modes = []
        for i, (freq, intensity) in enumerate(zip(frequencies, intensities)):
            mode = {
                "mode": i + 1,
                "frequency": float(freq),
                "intensity": float(intensity),
            }
            if normal_modes is not None and i < len(normal_modes):
                mode["displacements"] = normal_modes[i]
            modes.append(mode)
        
        result = {
            "modes": modes,
            "formula": formula,
            "n_modes": n_modes,
        }
        if atoms is not None:
            result["atoms"] = atoms

        return result

    def _generate_formula_from_symbols(self, symbols):
        """
        Generate a molecular formula string from a list of element symbols.

        Parameters
        ----------
        symbols : list of str
            Element symbols, e.g. ['C', 'H', 'H', 'H', 'H']

        Returns
        -------
        str
            Hill-order formula, e.g. 'CH4'
        """
        from collections import Counter
        counts = Counter(symbols)
        parts = []
        for elem in ['C', 'H']:
            if elem in counts:
                n = counts.pop(elem)
                parts.append(f"{elem}{n if n > 1 else ''}")
        for elem in sorted(counts):
            n = counts[elem]
            parts.append(f"{elem}{n if n > 1 else ''}")
        return "".join(parts)

    def _generate_formula(self, atomnos):
        """
        Generate molecular formula from atomic numbers.
        
        Parameters
        ----------
        atomnos : array-like
            Atomic numbers
            
        Returns
        -------
        str
            Molecular formula (e.g., "C6H6")
        """
        _elements = [
            "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
            "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
            "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
            "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
            "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
            "Sb", "Te", "I", "Xe",
        ]
        symbols = [_elements[n] for n in atomnos if 0 < n < len(_elements)]
        return self._generate_formula_from_symbols(symbols)
