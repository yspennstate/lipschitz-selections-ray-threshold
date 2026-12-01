"""Sharpness of the angular-gap theorem.

For 0 < D < 2 arcsin b take two planar branches of m equal steps of angle a = (2 pi - D)/(2 m) from the anchor,
closing gap D. Along a branch the heights are h_k = h_0 / cos^k a with h_0 = sqrt(1 - b^2), the horizontal norms
v_k = sqrt(1 - h_k^2), and the horizontal turns delta_k = arcsin(sin a / v_{k-1}). One branch turns positively;
the other turns negatively on the prefix whose sum S is nearest pi/2 and positively afterwards, so the terminal
azimuth difference is phi = 2 S. With h, v the common terminal height and horizontal norm, the obstruction needs
    lower = h^2 + v^2 cos(phi) < cos D      (the forced terminal points are too far apart)
    upper = h^2 - v^2 cos(phi) >= cos D     (the seam of the field closes)
together with a < D, a < pi/2 and every height below 1. The first margin must exceed 1e-9, so that rounding
error cannot pass a case of equality. For each (b, D) the script reports the least m found
by increasing m that satisfies all of these, with both margins.
"""
import math


def witness(b, D, m):
    a = (2 * math.pi - D) / (2 * m)
    if not (a < D and a < math.pi / 2):
        return None
    h = math.sqrt(1 - b * b)
    c = math.cos(a)
    deltas = []
    for _ in range(m):
        v = math.sqrt(1 - h * h)
        if math.sin(a) >= v:
            return None
        deltas.append(math.asin(math.sin(a) / v))
        h = h / c
        if h >= 1:
            return None
    v = math.sqrt(1 - h * h)
    prefix, best = 0.0, 0.0
    for dl in deltas:
        prefix += dl
        if abs(prefix - math.pi / 2) < abs(best - math.pi / 2):
            best = prefix
    phi = 2 * best
    lower = h * h + v * v * math.cos(phi)
    upper = h * h - v * v * math.cos(phi)
    return math.cos(D) - lower, upper - math.cos(D), a


for b in (1.0, 0.99, 0.8, 0.5, 0.25, 0.1):
    Dmax = 2 * math.asin(b)
    for frac in (0.5, 0.9, 0.99):
        D = frac * Dmax
        found = None
        for m in range(2, 200000):
            w = witness(b, D, m)
            if w and w[0] > 1e-9 and w[1] >= 0:
                found = (m, w)
                break
        if found:
            m, (m1, m2, a) = found
            print("b=%.2f D=%.6f (%.2f of 2 arcsin b) least m=%d rays=%d step a=%.6f margins %+.3e %+.3e"
                  % (b, D, frac, m, 2 * m + 1, a, m1, m2))
        else:
            print("b=%.2f D=%.6f (%.2f of 2 arcsin b) no witness up to m=200000" % (b, D, frac))
