#!/usr/bin/env python3
"""Run one microneedle (MN) insertion with mnfe.c and report the metrics used in the paper.

Usage:  python run_mnfe.py H W D [--depth 200] [--mu 0.42] [--out run1] [--plot]
        (H, W, D in micrometres: MN height, base width, tip diameter)
Needs:  a C compiler (gcc or clang; or "pip install ziglang"), Python >= 3.9, numpy
        (matplotlib for --plot).
"""
import argparse, csv, math, os, shutil, subprocess, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('H', type=float); ap.add_argument('W', type=float); ap.add_argument('D', type=float)
ap.add_argument('--depth', type=float, default=200.0); ap.add_argument('--mu', type=float, default=0.42)
ap.add_argument('--out', default='run'); ap.add_argument('--plot', action='store_true')
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(here, 'mnfe.exe' if os.name == 'nt' else 'mnfe')
if not os.path.exists(exe):                                   # compile once
    src = os.path.join(here, 'mnfe.c')
    cc = shutil.which('gcc') or shutil.which('clang')
    if cc:
        cmd = [cc]
    else:
        try:
            import ziglang                                    # noqa: F401  (pip install ziglang)
            cmd = [sys.executable, '-m', 'ziglang', 'cc']
        except ImportError:
            sys.exit('No C compiler found: install gcc or clang, or run "pip install ziglang".')
    subprocess.check_call(cmd + ['-O3', '-fno-math-errno', '-o', exe, src, '-lm'])
subprocess.check_call([exe, f'H={a.H}', f'W={a.W}', f'D={a.D}', f'depth={a.depth}', 'rec=50',
                       f'mu={a.mu}', f'out={a.out}'])         # writes <out>_hist.csv and <out>_hole.csv
rows = list(csv.DictReader(open(a.out + '_hist.csv')))
h = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
d, F = h['depth_um'], h['F_mN']
theta = math.atan((a.W - a.D) / (2 * a.H))
print(f'cone half-angle = {math.degrees(theta):.2f} deg (tan = {math.tan(theta):.3f}), aspect ratio H/W = {a.H / a.W:.2f}')
end = (d >= a.depth - 5) & (d <= a.depth)
print(f'force at {a.depth:.0f} um (mean over {a.depth - 5:.0f}-{a.depth:.0f} um) = {F[end].mean():.2f} mN')
if a.depth > 50:
    mid = (d >= 50) & (d <= a.depth)
    print(f'mean force over 50-{a.depth:.0f} um = {F[mid].mean():.2f} mN')
print(f'work over 0-{a.depth:.0f} um = {h["Wneedle_uJ"][-1]:.3f} uJ')
if a.plot:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.plot(d, F, lw=0.6)
    plt.xlabel('Displacement (um)'); plt.ylabel('Force (mN)')
    plt.savefig(a.out + '_force_displacement.png', dpi=200); print('saved', a.out + '_force_displacement.png')
