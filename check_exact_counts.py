"""High-precision check of the five exact planar counts in the table of certified configurations.
Lower bound: both sides of 1-b^2 > cos^n(2pi/n) are printed at the stated least n.
Upper bound: the rational-angle witness. Turns get signs by a greedy subset choice aimed at phi = pi;
check h_L h_R + v_L v_R cos(phi) < cos D < h_L h_R - v_L v_R cos(phi) and 0 < D < pi.
"""
from mpmath import mp, mpf, cos, sin, acos, asin, sqrt, pi, atan

mp.dps = 60
ROWS = [  # b, n, kL, kR, numL, numR
    (mpf(99) / 100, 6, 2, 3, 520438083, 453185839),
    (mpf(4) / 5, 19, 9, 9, 158384440, 158384440),
    (mpf(1) / 2, 68, 33, 34, 45896816, 45236397),
    (mpf(1) / 4, 305, 152, 152, 10267003, 10267003),
    (mpf(1) / 10, 1964, 981, 982, 1599183, 1598370),
]


def branch(a, k, h0):
    h, out = h0, []
    c = cos(a)
    for _ in range(k):
        v = sqrt(1 - h * h)
        out.append(asin(sin(a) / v))
        h = h / c
        assert h < 1
    return h, sqrt(1 - h * h), out


for b, n, kL, kR, nL, nR in ROWS:
    h0 = sqrt(1 - b * b)
    lower_lhs, lower_rhs = 1 - b * b, cos(2 * pi / n) ** n
    tL, tR = mpf(nL) / 10 ** 9, mpf(nR) / 10 ** 9
    aL, aR = 2 * atan(tL), 2 * atan(tR)
    D = 2 * pi - kL * aL - kR * aR
    hL, vL, dL = branch(aL, kL, h0)
    hR, vR, dR = branch(aR, kR, h0)
    turns = sorted(dL + dR, reverse=True)
    # greedy: choose signs so the signed sum is as close to pi as possible
    total = sum(turns)
    target = (total - pi) / 2  # amount to flip negative
    neg = mpf(0)
    for t in turns:
        if neg + t <= target:
            neg += t
    phi = total - 2 * neg
    if len(turns) <= 20:
        import itertools
        phi = min((sum(s * t for s, t in zip(sg, turns)) for sg in itertools.product((1, -1), repeat=len(turns))), key=lambda x: cos(x))
    best = None
    for cand in (phi,):
        lo = hL * hR + vL * vR * cos(cand)
        hi = hL * hR - vL * vR * cos(cand)
        best = (lo, hi)
    lo, hi = best
    cD = cos(D)
    print("b=%s n=%d rays=%d D=%.6f (0<D<pi: %s) lower test 1-b^2 - cos^n = %+.3e | phi-pi=%+.2e "
          "margin1 cosD-lo=%+.3e margin2 hi-cosD=%+.3e"
          % (mp.nstr(b, 3), n, kL + kR + 1, float(D), 0 < D < pi, float(lower_lhs - lower_rhs),
             float(phi - pi), float(cD - lo), float(hi - cD)))
