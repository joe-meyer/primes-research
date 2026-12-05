"""Ulam spiral: write 1,2,3,... on a square spiral outward from the centre; mark primes.  Usage: python ulam_plot.py [side=401] [out.png]"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

side = int(sys.argv[1]) if len(sys.argv) > 1 else 401
out = sys.argv[2] if len(sys.argv) > 2 else "out/ulam.png"
N = side * side
sieve = np.ones(N + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(N ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False

grid = np.zeros((side, side), dtype=np.uint8)
x = y = side // 2           # start at the centre with n = 1
dx, dy = 1, 0               # first step: right
steps, turn_after, turns = 0, 1, 0
for n in range(1, N + 1):
    grid[y, x] = sieve[n]
    x += dx; y += dy; steps += 1
    if steps == turn_after:  # turn left (counter-clockwise); every second turn the run length grows by 1
        dx, dy = -dy, dx
        steps = 0; turns += 1
        if turns % 2 == 0: turn_after += 1
plt.figure(figsize=(8, 8), dpi=110)
plt.imshow(grid, cmap="gray_r", interpolation="nearest")
plt.axis("off"); plt.title(f"Ulam spiral, 1..{N} (black = prime)")
plt.tight_layout(); plt.savefig(out)
print("wrote", out)
