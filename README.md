# mnfe

Explicit finite element solver for microneedle (MN) insertion into skin, written for the paper
"Uncertainty-aware inverse design of 3D-printed microneedles: learning the gap between design and print
in low-cost stereolithography" (manuscript in preparation).

The model is two-dimensional axisymmetric: a rigid MN with a spherical tip is pushed into three-layer skin
(stratum corneum, dermis, hypodermis), and failed skin elements are eroded. In the paper it was used to
cross-check the mean force between 50 and 200 µm computed with ANSYS Explicit Dynamics.

## Files

- `mnfe.c` - the solver (C, single file)
- `run_mnfe.py` - compiles the solver on the first call, runs one MN and prints the metrics used in the paper
- `LICENSE.txt` - MIT License

## Requirements

A C compiler (gcc or clang; on Windows, MSYS2, WSL or `pip install ziglang`), Python 3.9+ and NumPy.
Matplotlib is only needed for `--plot`.

## Usage

Lengths are in micrometres: H = MN height, W = base width, D = tip diameter.

```
python run_mnfe.py 1105 409 15 --depth 200 --out B9 --plot
```

This runs MN B-9 from the paper in about 4 min on one core and writes `B9_hist.csv`, `B9_hole.csv` and
`B9_force_displacement.png`. You should get roughly:

| Metric | Value |
|---|---|
| Mean force, 50-200 µm | 5.6 mN |
| Force at 200 µm | 10-11 mN |
| Work, 0-200 µm | 0.9 µJ |

The force at 200 µm can vary by up to about 10% between compilers, because element erosion is sensitive to
round-off; the mean force is the more stable check. For a quick test (about 20 s), use `--depth 20`.
The geometries of the other MNs are in Table S7 of the Supplementary Information.

## Options

The defaults are the settings in the paper. To change them, call the compiled solver directly, e.g.

```
mnfe H=1105 W=409 D=15 depth=200 rec=50 out=B9 mu=0.2 ref=2
```

| Option | Meaning | Default |
|---|---|---|
| `depth` | insertion depth (µm) | 200 |
| `V` | insertion velocity (m/s) | 1 |
| `mu` | friction coefficient | 0.42 |
| `ref` | mesh refinement (2 halves the element size) | 1 |
| `Esc` | SC Young's modulus (MPa) | 224.69 |
| `sigsc` | SC tensile failure stress (MPa) | 20 |
| `tausc` | SC shear failure stress (MPa) | 11.5 |
| `noshear` | 1 turns the SC shear limit off | 0 |
| `sigd` | dermis tensile failure stress (MPa) | 7 |
| `dt` | time step (s) | 1e-9 |

## Citation

If you use this code, please cite the paper (reference to be added on publication).

## License

MIT, copyright (c) 2026 InciLab, Bilkent University. See `LICENSE.txt`.
