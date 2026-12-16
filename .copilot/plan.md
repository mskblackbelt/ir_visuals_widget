# IR Vibrational Widget Implementation Plan

**Status:** ✅ Phase 1 & 2 COMPLETE — Phase 3 (remove cclib, v2.0.0) in progress
**Current version:** 1.1.0

## Problem Statement
Build a notebook-native (Jupyter + Marimo) toolkit for visualizing quantum
chemistry vibrational/electronic-structure results without a server backend:
- Parse calculation output (cclib) or pull data directly from a live Psi4
  wavefunction
- Display a table + spectrum of IR frequencies and intensities
- Visualize the 3-D molecular structure, animate individual vibrational
  normal modes, and render molecular orbital isosurfaces from `.cube` files

## Phase 1: IR Spectrum Widget ✅ COMPLETE (2026-02-12)

Self-contained anywidget with a Python backend (cclib parsing) and vanilla
JS/Canvas frontend.

- [x] `ir_widget/widget.py` — `IRWidget` class
- [x] cclib-based `load_file()` parsing (Gaussian, ORCA, Psi4, NWChem, GAMESS,
      Q-Chem, Molpro, MOPAC, …)
- [x] Direct array loading via `load_data()`
- [x] Molecular formula generation (Hill order)
- [x] `ir_widget.js` — sortable frequency table + Canvas IR spectrum plot
- [x] Three broadening modes: none (stick), Lorentzian, Gaussian
- [x] `ir_widget.css` styling, responsive layout
- [x] Sample data (`examples/sample_data.py`, 7 molecules), example notebooks
      (Jupyter + Marimo), docs (`docs/GETTING_STARTED.md`,
      `docs/IMPLEMENTATION_SUMMARY.md`)

## Phase 2: Psi4 Integration + 3-D Molecular Visualization ✅ COMPLETE (2026-03-13 → 2026-04-14)

Not part of the original plan — added after Phase 1 shipped. Two major
additions to `IRWidget` plus an entirely new `mol_visualizer` module.

### 2a. Direct Psi4 data path (`ir_widget/widget.py`)
- [x] `load_from_psi4_wfn(wfn)` — extracts frequencies, IR intensities, atom
      geometry, and Cartesian normal-mode displacement vectors straight from
      a `psi4.frequency(..., return_wfn=True)` result via
      `psi4.driver.qcdb.vib.harmonic_analysis`, bypassing cclib/file I/O
      entirely (PsiAPI path, recommended for Psi4 1.10+)
- [x] `run_psi4_frequency(geometry, method_basis, ...)` — runs the Psi4
      calculation itself and feeds the result into `load_from_psi4_wfn`
- [x] `_prepare_data()` extended to carry optional `atoms` (equilibrium
      Cartesian coords) and per-mode `displacements`, consumed by
      `mol_visualizer`
- [x] Psi4 result caching in the example notebook to avoid re-running
      expensive calculations on every Marimo reload

### 2b. `mol_visualizer.py` — py3Dmol-based 3-D viewers
- [x] `MolVisualizerWidget` — factory built from an `IRWidget.data` dict
  - [x] `view_structure()` — static ball-and-stick model (CPK/Jmol coloring,
        proportional H spheres)
  - [x] `view_mode(mode_index, amplitude, n_frames)` — single-mode animation
        using cosine-envelope frames for a seamless animation loop
  - [x] `view_orbital(cube_data, isovalue, ...)` — one-shot ± isosurface
        render from a Gaussian `.cube` file
  - [x] `view_linked(...)` — combined spectrum + animated-molecule inset,
        with matplotlib-style `loc=` placement including an auto `'best'`
        heuristic that minimizes overlap with spectrum ink
  - [x] `view_mode_selector(...)` → `ModeViewWidget` — standalone animated
        viewer with a mode-selection dropdown
  - [x] `view_orbital_selector(cube_files, homo_index=..., ...)` →
        `OrbitalViewWidget` — dropdown orbital viewer with HOMO/LUMO-relative
        auto-labeling; only the active orbital's cube data is synced to JS
        per selection change (keeps comm messages small)
- [x] Three dedicated anywidget subclasses (`LinkedViewWidget`,
      `ModeViewWidget`, `OrbitalViewWidget`), all exported from
      `ir_widget/__init__.py`
- [x] Marimo compatibility layer: `_make_iframe_html()` wraps the py3Dmol
      viewer in an `<iframe srcdoc>` because Marimo's `renderHTML` silently
      drops inline `<script>` tags (only `<script src>` is processed), so the
      3Dmol.js CDN loader never fired outside an iframe's own browsing context
- [x] Hardening against a long tail of 3Dmol/Marimo rendering bugs (see
      git history 2026-03-26 → 2026-03-30 for the blow-by-blow):
  - dropdown UI hidden behind 3Dmol's WebGL canvas stacking context (fixed
    with `position:relative;z-index:1` on the control row)
  - stale isosurfaces accumulating across rapid dropdown changes (fixed by
    recreating the viewer per orbital change rather than trying to clear it)
  - camera/zoom state getting reset on every mode/orbital switch (fixed by
    capturing `getView()`/`setView()` around the swap)
  - async isosurface compute races when switching orbitals quickly (fixed
    with a monotonic `_updateSeq` guard so stale continuations bail out)
  - atom coordinates loaded from XYZ rather than parsed out of the `.cube`
    file, since cube-format atom parsing isn't reliable across
    3Dmol.js/py3Dmol versions

### Dependencies added
- `psi4`, `py3dmol`, `nglview` (superseded by py3dmol, still in pixi.toml),
  `scipy`, `matplotlib`, `jupyter-marimo-proxy` (see `pixi.toml`)

## Phase 3: Remove cclib — structured input files (v2.0.0) 🚧 IN PROGRESS (started 2026-12-16)

Branch: `v2-remove-cclib`.

### Why
cclib is used in one place, `IRWidget.load_file`, which keeps only
`vibfreqs`, `vibirs`, and `atomnos` (for the formula). It reads text logs from
~15 programs without extra user steps, but:
- Text logs change between program versions. Psi4 1.10 broke cclib 1.8.1 in
  two places (version line, thermochemistry block); we carry a patched
  parser subclass. Neither bug is fixed on cclib's `release-1.9` branch.
- cclib's last release is 1.8.1 (2024-03); the v2 rewrite (`main`) has
  stalled and has no vibrational parser at all.
- `load_file` discards geometry and normal modes, so file-loaded data can't
  drive `MolVisualizerWidget`.
- Extra dependencies (`scipy`, `periodictable`, `packaging`).

### Approach
Read the structured files each program writes instead of scraping text logs.
Users must generate a specific file; this is a documented requirement.

| Program | File | How to produce it | Verified |
|---|---|---|---|
| Psi4 | `<name>.vibrec` (JSON) | `set hessian_write on` | ✅ 2026-12-16: has molecule geometry (a0), `omega` as [re, im] pairs (cm⁻¹), `IR_intensity` (km/mol), `x` normal modes ("normalized un-mass-weighted", a0, flat 3N×ndof), `TRV` labels |
| ORCA | `<name>.hess` | Written by any `Freq` job | ⏳ needs sample files |
| Gaussian 16 | `.fchk` | `Freq=SaveNormalModes`, then `formchk` on the checkpoint | ✅ 2026-12-16 (G16 B.01): `Atomic numbers`, `Current cartesian coordinates` (a0, standard orientation = mode frame), `Vib-E2` rows of n_modes (freq with imaginary negative, red. mass, force const, IR km/mol, …), `Vib-Modes` (n_modes × 3N, Cartesian) |
| Others | Molden normal modes (`[FREQ]`, `[FR-COORD]`, `[FR-NORM-COORD]`, optional `[INT]`) | Program-specific | Psi4's writer omits `[INT]` (no intensities) |

### Phase A — no external files needed ✅
- [x] `ir_widget/readers.py` (numpy only): common result (symbols, coords Å,
      signed frequencies, intensities or None, displacements Å per mode);
      translation/rotation modes dropped
- [x] Psi4 `.vibrec` reader; `load_from_psi4_wfn` shares its conversion
- [x] Molden normal-mode reader (intensities optional; modes < 1 cm⁻¹ dropped)
- [x] Standardize displacement scale: largest atom displacement per mode
      = 1, so `amplitude` is that atom's max displacement in Å
- [x] `load_file` dispatch by extension + content sniff; unrecognized files
      still go to cclib until Phase C
- [x] `readers.output_log_message()`: names the file to generate for a
      detected Psi4/ORCA/Gaussian log (wired into `load_file` in Phase C)
- [x] File-loaded data populates `atoms`/`displacements` (enables
      `MolVisualizerWidget` from files)
- [x] Regenerate H3O+ samples (planar, pyramidal; HF/6-31G(d,p)) as
      `.vibrec` + `.molden_normal_modes` (`examples/sample_data/generate_h3o.py`)
- [x] Tests: imaginary modes, missing intensities, malformed files;
      `.vibrec` vs `load_from_psi4_wfn` agree (slow test)
- Note: away from a stationary point Psi4's own analysis (`.vibrec`) keeps
  rotations, while `load_from_psi4_wfn` always projects them out; they
  agree at optimized geometries.

### Phase B — ORCA and Gaussian (needs user-run calculations)
- [x] Provide ORCA and Gaussian 16 inputs (`examples/sample_data/inputs/`): same H3O+ geometries and
      HF/6-31G(d,p) as the Psi4 samples, options matched (e.g. no RI/COSX
      in ORCA) so frequencies agree across programs
- [x] Gaussian `.fchk` reader, written against the real G16 files
      (`.fchk`/`.fch` extensions plus content sniff)
- [x] Cross-program test (Gaussian vs Psi4): frequencies within 1 cm⁻¹,
      intensities within 0.5 km/mol, same interatomic distances, and
      matching per-atom amplitudes for the non-degenerate modes
- [ ] ORCA `.hess` reader and cross-program test (paused: ORCA not yet
      running on the user's machine)

### Phase C — remove cclib and release
- [x] Drop cclib from `pixi.toml`, the Psi4 compat parser, cclib-mocking tests
      (env rebuilt from scratch to confirm nothing imports cclib)
- [x] `load_file`: text logs, unknown and missing files set `error_message`
      via `readers.output_log_message` ("File not found" for missing files);
      ORCA logs say ORCA isn't supported yet
- [x] Docs: "Preparing input files" (per-program table + exact keywords) in
      README, `load_file` docstring, error messages; GETTING_STARTED,
      IMPLEMENTATION_SUMMARY (header note; kept as 1.0 snapshot), notebook
      and `.py` example; migration note in CHANGELOG
- [ ] Optional: widget-native JSON `save()`/load
- [ ] Bump to 2.0.0 and date the CHANGELOG — **waiting on the ORCA `.hess`
      reader** (decided 2026-12-16), so ORCA users aren't left without a
      loader when cclib goes

### Phase D — Molden coverage (the route for every other program)

Molden normal-mode files are the fallback for programs without a dedicated
reader (NWChem, GAMESS, Q-Chem, Molpro, …). The reader exists (Phase A) but
has only been checked against Psi4's writer, which omits `[INT]`. Which
programs write vibrational Molden files, and how, is still unverified.
- [x] Survey writers (2026-12-16, from manuals and docs; nothing below is
      checked against a real file except Psi4 — see table)
- [ ] Sample files from real runs (same H3O+ HF/6-31G(d,p) jobs), at least
      one writer that includes `[INT]`; cross-program test against the Psi4
      `.vibrec` like the Gaussian one. CP2K, OpenMolcas and xtb are free; the
      others need a licence
- [ ] Q-Chem: the Molden block is appended to the log, past what the content
      sniff reads. Extract an embedded `[Molden Format]` block from logs
      (needs a sample to find where the block ends), or document copying it
      out by hand as the Q-Chem manual itself suggests
- [ ] CP2K: confirm the file extension (`<project>-VIBRATIONS-1.mol`?) and
      whether `[INT]` is written; `.mol` clashes with MDL molfiles, so rely on
      the content sniff rather than adding the extension
- [ ] Molpro: document `DUMPALL` (default `DUMP` drops imaginary and
      low-frequency modes, per the 2006 manual; check the current one)
- [ ] Harden the reader for variations the samples show: translations/
      rotations kept (dropped below 1 cm⁻¹ today), sign convention for
      imaginary modes (spec is silent; Psi4 uses negative), blank and comment
      lines
- [x] Molden files with both orbitals (`[GTO]`/`[MO]`) and vibrations:
      already work, unknown sections are ignored; orbital-only files get the
      "needs [FREQ], [FR-COORD] and [FR-NORM-COORD]" error
- [ ] Candidate second interchange format: Gaussian-98-style frequency
      output (`g98.out`), written by xtb (`--hess`) and by Turbomole's
      `actual`/`aoforce2g98` converters. A frozen legacy layout, unlike live
      logs; needs samples before deciding
- [ ] README "Preparing input files": per-program Molden keywords from the
      survey

#### Survey: who writes vibrational Molden files (2026-12-16)

Spec (molden_format.html): `[FR-COORD]` and `[FR-NORM-COORD]` are in Bohr,
with no Å option (the `Angs/AU` switch is only on `[Atoms]`); `[INT]` is
`ir_intensity [raman_intensity]` per mode, optional. The spec gives no
frequency or intensity units and doesn't say whether imaginary modes are
negative or translations/rotations included. The reader matches this: Bohr,
first `[INT]` column.

| Program | Vibrational Molden? | How | `[INT]`? | Status |
|---|---|---|---|---|
| Psi4 | Yes | `set normal_modes_write on` → `.molden_normal_modes` | No | ✅ real files |
| Q-Chem | Yes, embedded | `$rem MOLDEN_FORMAT TRUE` → block appended to the log | Unknown | docs only |
| CP2K | Yes | `VIBRATIONAL_ANALYSIS/PRINT/MOLDEN_VIB` → `<project>-VIBRATIONS-…` | Unknown | docs only |
| OpenMolcas | Yes | MCLR (frequency jobs, also via MCKINLEY) → `$Project.freq.molden` | Unknown | docs only |
| Molpro | Yes (2006 manual) | `FREQUENCIES` then `put,molden,<file>`; `DUMPALL` to keep imaginary/low modes | Unknown | old docs only |
| NWChem | No | VIB writes xyz animations (`freq.m-*`) | — | — |
| Turbomole | No (tm2molden = orbitals) | `actual`/`aoforce2g98` → Gaussian-98-style output | — | — |
| xtb | No | `--hess` writes `g98.out` (Gaussian-98 style) | — | — |
| GAMESS-US | No native file found | Molden itself parses GAMESS output | — | — |
| ORCA | No (orca_2mkl = orbitals) | `.hess` reader planned instead (Phase B) | — | — |
| CFOUR, Dalton | Not found | — | — | — |

Sources: theochem.ru.nl/molden/molden_format.html and others.html;
manual.q-chem.com/6.3 (Ch10.S5.SS2); manual.cp2k.org (VIBRATIONAL_ANALYSIS/
PRINT/MOLDEN_VIB); molcas.gitlab.io/OpenMolcas/sphinx (tools, mclr, slapaf,
mckinley); Molpro 2006.1 manual (frequencies, quickstart); nwchemgit.github.io
(Vibration); manual.turbomole.org v8.0 (tools); xtb-docs (hessian); ORCA 6.1
manual (utilities).
- [ ] Possible later: write Molden from `IRWidget.data` (export for
      Molden/Jmol/Avogadro), and read orbitals from Molden `[MO]` as an
      alternative to `.cube` files for `OrbitalViewWidget`

## Backlog

- [ ] Export spectrum as PNG/SVG
- [ ] Export frequency/intensity data as CSV
- [ ] Multiple spectrum overlay (compare molecules/conformers)
- [ ] Experimental spectrum overlay
- [ ] Automatic peak assignment / peak picking & annotation
- [ ] Zoom/pan controls on the Canvas spectrum plot
- [ ] Raman spectroscopy support
- [ ] Isotope effects visualization

## Technical Notes

### Spectrum Broadening Formulas
- **Lorentzian**: I(ν) = I₀ · γ² / ((ν − ν₀)² + γ²)
- **Gaussian**: I(ν) = I₀ · exp(−((ν − ν₀)/σ)²)

Where γ is FWHM/2 for Lorentzian, σ = FWHM/(2√(2ln2)) for Gaussian.

### Supported input paths
1. Structured files (`IRWidget.load_file` / `file_path=`, `ir_widget/readers.py`):
   Psi4 `.vibrec`, Gaussian `.fchk`, Molden normal modes; ORCA `.hess` planned.
   Text logs give an `error_message` naming the file to generate. (cclib, used
   through 1.x, was removed in Phase C.)
2. Direct array input (`IRWidget.load_data`)
3. Live Psi4 wavefunction (`IRWidget.load_from_psi4_wfn`) or an in-widget
   Psi4 run (`IRWidget.run_psi4_frequency`)

Paths 1 and 3 populate `atoms`/`displacements` for 3-D visualization.

### Widget/class inventory
- `IRWidget` — table + spectrum (`ir_widget.py`/`.js`/`.css`)
- `MolVisualizerWidget` — plain Python factory, not itself an anywidget
- `LinkedViewWidget`, `ModeViewWidget`, `OrbitalViewWidget` — anywidget
  subclasses returned by `MolVisualizerWidget`'s `view_linked()` /
  `view_mode_selector()` / `view_orbital_selector()`

## Project Status

**Phase 1 completed:** 2026-02-12
**Phase 2 completed:** 2026-04-14 (last commit: `a73353a`, "Ignore calculated
cube files")
**Phase 3:** in progress on `v2-remove-cclib` (started 2026-12-16). Phases A
and C done; B done for Gaussian, ORCA pending; D (Molden coverage) planned.
2.0.0 waits on the ORCA reader.
