#!/usr/bin/env python3
"""Profiles of MOSE (lines) and of reference_lowmach.py (markers) at the times of the given fields.

    plot.py <prefix> [field1.tec ...] [--output-dir <folder>]     default: reference/field*.tec, docs/vv/images

Runs in the folder of the case. Writes <prefix>_T.svg, <prefix>_CH4.svg and <prefix>_N2.svg (prefix: diffusion for
diff1, multicomp for diff2), and prints the table of the V&V page.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import reference_lowmach as ref
from verify import read_field

HERE = Path(__file__).resolve().parent
plt.rcParams.update({'figure.facecolor': 'none', 'axes.facecolor': 'none', 'savefig.facecolor': 'none',
                     'svg.fonttype': 'none'})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('prefix')
    ap.add_argument('fields', nargs='*', type=Path)
    ap.add_argument('--output-dir', type=Path, default=HERE.parents[2] / 'docs' / 'vv' / 'images')
    args = ap.parse_args()
    snaps = sorted((read_field(str(f)) for f in args.fields or sorted(Path('reference').glob('field*.tec'))),
                   key=lambda s: s[0])
    refs = ref.solve([s[0] for s in snaps])
    print('t [ms], at the cell next to the centre (MOSE / reference): T, Y_CH4, Y_N2; then RMS errors of T, Y_CH4, Y_N2')
    data = []
    for (t, x, T, Y, _), r in zip(snaps, refs):
        Tr, Yr = ref.sample(r['T'], x), ref.sample(r['Y'], x)
        data.append((t, x, (T, Y[0], Y[2]), (Tr, Yr[0], Yr[2])))
        c = len(x) // 2
        rms = [np.sqrt(((a - b)**2).mean()) for a, b in zip(*data[-1][2:])]
        print('%5.0f  %.2f / %.2f  %.5f / %.5f  %.5f / %.5f   %.3f K  %.1e  %.1e' % (
            t * 1e3, T[c], Tr[c], Y[0][c], Yr[0][c], Y[2][c], Yr[2][c], *rms))

    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(data)))
    for q, (label, name) in enumerate((('Temperature [K]', 'T'), (r'CH$_4$ mass fraction', 'CH4'),
                                       (r'N$_2$ mass fraction', 'N2'))):
        fig, ax = plt.subplots(figsize=(9, 5.5))
        for (t, x, mose, reference), color in zip(data, colors):
            every = max(1, len(x) // 18)
            ax.plot(x * 1e3, mose[q], '-', color=color, lw=2.0, label='MOSE %.0f ms' % (t * 1e3))
            ax.plot(x[::every] * 1e3, reference[q][::every], 'o', color=color, ms=5, mfc='none', mew=1.4,
                    label='Reference %.0f ms' % (t * 1e3))
        ax.set_xlabel('x [mm]')
        ax.set_ylabel(label)
        ax.grid(True, alpha=0.3)
        ax.legend(frameon=False, ncol=2, fontsize=9)
        fig.tight_layout()
        fig.savefig(str(args.output_dir / ('%s_%s.svg' % (args.prefix, name))), bbox_inches='tight', transparent=True)
        plt.close(fig)


if __name__ == '__main__':
    main()
