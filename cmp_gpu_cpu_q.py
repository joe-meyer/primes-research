"""Compare the GPU quartic histogram (qtgpu) with the CPU one (quartictorus): all rings and sets.
Differences are expected only as +-1 swaps between adjacent cells (points exactly on a symmetry plane of the torus,
e.g. elements of the quadratic subfield, whose coordinate is 0 up to rounding)."""
import sys, json, numpy as np
M = 128; cells = M ** 3
def load(p, rings=7, sets=4):
    return np.fromfile(p, dtype='<u4').reshape(rings, sets, cells).astype(np.int64)
for tag in sys.argv[1:]:
    A = load(f'out/qt/hist_{tag}.bin'); B = load(f'out/qtgpu/hist_{tag}.bin')
    ja = json.load(open(f'out/qt/hist_{tag}.json')); jb = json.load(open(f'out/qtgpu/hist_{tag}.json'))
    d = A - B
    tot = int(np.abs(d).sum()); n = int(A[:, 1:].sum())
    ok_counts = ja['counts'] == jb['counts']
    set0 = int(np.abs(d[:, 0]).sum())
    # classify differences: each nonzero cell must pair with an adjacent one of opposite sign (same ring/set)
    bad = 0; axes = {0: 0, 1: 0, 2: 0}
    for r in range(d.shape[0]):
        for s in range(d.shape[1]):
            nz = np.nonzero(d[r, s])[0]
            seen = set()
            for c in nz:
                if c in seen: continue
                v = d[r, s, c]; found = False
                for ax, st in ((0, M * M), (1, M), (2, 1)):
                    for sg in (1, -1):
                        c2 = c + sg * st
                        if 0 <= c2 < cells and d[r, s, c2] == -v and c2 not in seen and (ax != 2 or c // M == c2 // M) and (ax != 1 or c // (M * M) == c2 // (M * M)):
                            seen.add(c); seen.add(c2); axes[ax] += 1; found = True; break
                    if found: break
                if not found: bad += 1
    print(f'{tag}: counts equal {ok_counts}; set-0 abs diff {set0}; non-prime sets abs diff {tot} of {n} points; unpaired {bad}; swaps by axis {axes}')
