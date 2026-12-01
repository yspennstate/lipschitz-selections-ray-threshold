# Lipschitz selections through a prescribed value on stars of many rays

Yitzchak Shmalo

A 1-Lipschitz set-valued map on a star of n planar rays, scaling along each ray as F(ru) = rA_u with compact convex
values in R^d that contain the origin, has a 1-Lipschitz selection through every prescribed value when n <= 3. For
n >= 4 a selection exists whenever the prescribed value has length at most an explicit number b_n, which decreases
like pi sqrt(2/n). For values in R^3 this is sharp, and the failing maps extend to the whole disk, so four rays can
fail in space although they never fail in the plane. A selection also exists when the rays leave an empty arc of
length 2 arcsin|z*|, and this length is sharp. For values in the plane the least failing number of rays is bounded
within two, and an interval computation determines it at five lengths.

Contents

- `paper/main.tex`, `paper/main.pdf`: the paper.
- `certify.js`: the interval computation of the section on certified configurations, in exact rational interval
  arithmetic; it is part of the proof of Theorem D(5). It needs only Node.js.
- `certificates.txt`: its output.
- `check_threshold.py`: computes b_n by bisection, compares it with the closed forms, and checks the configurations
  of Theorem B for 4 <= n <= 12.
- `check_controls.py`: maximises the terminal excess over all gap sizes just below and just above b_n, and checks
  the disk extension of Proposition 5.2(2) on 200,000 random pairs of points (fixed seed).
- `check_angular_gap.py`: finds witnesses for Theorem C(b).
- `check_exact_counts.py`: recomputes the five configurations of the table of certified configurations with 60
  significant digits. It chooses its own turn signs, so its margins differ from the table; all are positive.
- `*.out`: the output of each Python script.

The Python scripts use the standard library, and `check_exact_counts.py` also uses `mpmath`. Run
`node certify.js` and `python <script>.py` to reproduce the outputs.
