# ORCA and Gaussian sample inputs

HF/6-31G(d,p) harmonic frequency jobs on the planar (saddle point) and
pyramidal (minimum) H3O+ geometries used by the Psi4 samples in
`examples/sample_data/` (`generate_h3o.py`). They provide real `.hess` and
`.fchk` files for the ORCA and Gaussian readers and a cross-program check.

Frequencies are expected to agree with Psi4 to within a few cm⁻¹ rather than
exactly: the Psi4 samples use density fitting for the SCF, and ORCA uses
spherical d functions where Psi4 and Gaussian use Cartesian ones for
6-31G(d,p).

## ORCA 6

```bash
cd orca
orca planar_h3o.inp > planar_h3o.out
orca pyramidal_h3o.inp > pyramidal_h3o.out
```

Use the full path to the `orca` binary if your setup requires it. Keep
`<name>.hess` (written automatically by the `Freq` job) and `<name>.out`.

## Gaussian 16

```bash
cd gaussian
g16 < planar_h3o.gjf > planar_h3o.log
g16 < pyramidal_h3o.gjf > pyramidal_h3o.log
formchk planar_h3o.chk planar_h3o.fchk
formchk pyramidal_h3o.chk pyramidal_h3o.fchk
```

Keep `<name>.fchk` and `<name>.log`.
