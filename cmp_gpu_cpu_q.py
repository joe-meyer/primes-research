"""Compare two histogram files of the unit-log torus tools (GPU `tgpu`/`qtgpu`/`ctgpu` against a CPU reference, or two GPU runs): all rings
and sets. Differences are expected only as +-1 swaps between adjacent cells (points exactly on a symmetry plane of the torus, e.g.
elements of a subfield, whose coordinate is 0 up to rounding).
Usage: python cmp_gpu_cpu_q.py out/qt/hist_QT17_1e9 out/tgpu/hist_QT17_1e9 [more pairs...]"""
import sys, json, numpy as np

def compare(a, b):
    ja = json.load(open(a + '.json')); jb = json.load(open(b + '.json'))
    M, rings, sets = ja['m'], ja['rings'] + 1, 1 + len(ja['z'])
    A = np.fromfile(a + '.bin', dtype='<u4'); B = np.fromfile(b + '.bin', dtype='<u4')
    if A.shape != B.shape:
        print(f'{a} vs {b}: shapes differ {A.shape} {B.shape}'); return
    cells = A.size // (rings * sets); dim = round(np.log(cells) / np.log(M))
    A = A.reshape(rings, sets, cells).astype(np.int64); B = B.reshape(rings, sets, cells).astype(np.int64)
    d = A - B
    tot = int(np.abs(d).sum()); n = int(A[:, 1:].sum())
    set0 = int(np.abs(d[:, 0]).sum())
    strides = [M ** (dim - 1 - k) for k in range(dim)]
    bad = 0; axes = [0] * dim
    for r in range(rings):
        for s in range(sets):
            nz = np.nonzero(d[r, s])[0]
            seen = set()
            for c in nz:
                if c in seen: continue
                v = d[r, s, c]; found = False
                for ax, st in enumerate(strides):
                    for sg in (1, -1):
                        c2 = c + sg * st
                        # the neighbour must differ in coordinate ax only (no wrap into the next row)
                        if 0 <= c2 < cells and d[r, s, c2] == -v and c2 not in seen and (c // (st * M)) == (c2 // (st * M)):
                            seen.add(c); seen.add(c2); axes[ax] += 1; found = True; break
                    if found: break
                if not found: bad += 1
    same = 'IDENTICAL' if tot == 0 else ''
    print(f'{b}: counts equal {ja["counts"] == jb["counts"]}; set-0 abs diff {set0}; other sets abs diff {tot} of {n} points; unpaired {bad}; swaps by axis {axes} {same}')

args = sys.argv[1:]
for i in range(0, len(args), 2):
    compare(args[i], args[i + 1])
