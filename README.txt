Supplementary Software: in-house explicit finite element solver for microneedle (MN) insertion

Files
  mnfe.c       solver (C, 352 lines): two-dimensional axisymmetric explicit finite element model of a rigid MN
               inserted into three-layer skin (stratum corneum, dermis, hypodermis) with element erosion
  LICENSE.txt  MIT License
  run_mnfe.py  driver (Python): compiles the solver on the first call, runs one MN and reports the metrics
               used in the paper (mean force over 50-200 um, force at 200 um, work over 0-200 um)

Licence
  MIT License, copyright (c) 2026 InciLab, Bilkent University (see LICENSE.txt).

Requirements
  A C compiler (gcc or clang; on Windows MSYS2 or WSL, or "pip install ziglang"), Python 3.9 or later, NumPy,
  and Matplotlib for plots. No other libraries are needed.

Run
  Put both files in the same folder and run, with lengths in micrometres
  (H = MN height, W = base width, D = tip diameter):

    python run_mnfe.py 1105 409 15 --depth 200 --out B9 --plot

  This runs MN B-9 (about 4 min on one processor core) and writes B9_hist.csv (force and energies versus
  displacement), B9_hole.csv and B9_force_displacement.png. Expected output for B-9:
    mean force over 50-200 um   about 5.6 mN
    force at 200 um             about 10-11 mN
    work over 0-200 um          about 0.9 uJ
  The force at 200 um can differ by up to about 10% between compilers and platforms, because element erosion
  is sensitive to round-off; the mean force is the more robust check.
  A short run checks the installation in about 20 s:  python run_mnfe.py 1105 409 15 --depth 20
  Other MNs: use the measured H, W and D in Table S7 of the Supplementary Information.

Solver options
  Defaults reproduce the settings in the Methods. They can be changed by calling the compiled solver directly,
  for example:  mnfe H=1105 W=409 D=15 depth=200 rec=50 out=B9 mu=0.2 ref=2
    depth   insertion depth (um), default 200        V       insertion velocity (m/s), default 1
    mu      friction coefficient, default 0.42        ref     mesh refinement factor, default 1 (2 halves the element size)
    Esc     SC Young's modulus (MPa), default 224.69  sigsc   SC tensile failure stress (MPa), default 20
    tausc   SC shear failure stress (MPa), default 11.5   noshear  1 switches the SC shear limit off
    sigd    dermis tensile failure stress (MPa), default 7    dt  time step (s), default 1e-9
