"""Two controls for the ray-threshold paper.
A. Upper-bound side: over n gaps (any sizes) and any split k of the n-1 non-closing gaps into a left and a right
   branch, maximise F = arccos(h0/prod cos A) + arccos(h0/prod cos D) - (2pi - sum A - sum D), the excess of the
   forced terminal colatitudes over the closing gap. Expect max F <= 0 just below B_n and > 0 just above.
B. Whole-disk field of the three-dimensional witness (n = 4, 5, 6, 7): lifts on the arcs, reversal on the seam
   sector, exact Hausdorff distance of centred segments for random and adversarial pairs at arbitrary radii,
   and the cap |x(theta)| <= b on the whole circle.
"""
import math, random
random.seed(7)
TWO_PI = 2 * math.pi


def h_n(n):
    l, s = (n + 1) // 2, (n + 2) // 2
    lo, hi = 0.0, 1.0
    for _ in range(200):
        h = (lo + hi) / 2
        if l * math.acos(h ** (1 / l)) + s * math.acos(h ** (1 / s)) > TWO_PI:
            lo = h
        else:
            hi = h
    return (lo + hi) / 2


def excess(gaps, k, h0):
    A, D = gaps[:k], gaps[k:-1]
    if min(gaps) <= 0 or any(g >= math.pi / 2 for g in gaps[:-1]):
        return -9.0
    G = TWO_PI - sum(A) - sum(D)
    if G <= 0:
        return -9.0
    pl = h0
    for g in A:
        pl /= math.cos(g)
    pr = h0
    for g in D:
        pr /= math.cos(g)
    if pl >= 1 or pr >= 1:
        return -9.0
    return math.acos(pl) + math.acos(pr) - G


def max_excess(n, h0, restarts=50, iters=2500):
    best = -9.0
    for k in range(0, n):
        for _ in range(restarts):
            g = [random.uniform(0.05, 1.5) for _ in range(n - 1)]
            g.append(TWO_PI - sum(g))
            f = excess(g, k, h0)
            step = 0.2
            for it in range(iters):
                i = random.randrange(n - 1)
                old = g[i]
                g[i] = old + random.gauss(0, step)
                g[-1] = TWO_PI - sum(g[:-1])
                f2 = excess(g, k, h0)
                if f2 >= f:
                    f = f2
                else:
                    g[i] = old
                    g[-1] = TWO_PI - sum(g[:-1])
                if it % 600 == 599:
                    step *= 0.5
            best = max(best, f)
    return best


print("== A. upper-bound control (max over gap sizes and splits of the terminal excess)")
for n in range(4, 11):
    h = h_n(n)
    for label, hh in (("below B_n", h * (1 + 1e-3)), ("above B_n", h * (1 - 1e-3))):
        print("n=%2d %s  b=%.10f  max excess %+.3e" % (n, label, math.sqrt(1 - hh * hh), max_excess(n, hh)))


# ---------- B. whole-disk field ----------
def unit(x):
    m = math.sqrt(sum(t * t for t in x))
    return [t / m for t in x]


def dot(x, y):
    return sum(p * q for p, q in zip(x, y))


def rot_step(w, delta, bearing):
    a = [1.0, 0.0, 0.0] if abs(w[0]) < 0.9 else [0.0, 1.0, 0.0]
    e1 = unit([a[i] - dot(a, w) * w[i] for i in range(3)])
    e2 = [w[1] * e1[2] - w[2] * e1[1], w[2] * e1[0] - w[0] * e1[2], w[0] * e1[1] - w[1] * e1[0]]
    t = [math.cos(bearing) * e1[i] + math.sin(bearing) * e2[i] for i in range(3)]
    return [math.cos(delta) * w[i] + math.sin(delta) * t[i] for i in range(3)]


def chain(deltas, be):
    ws = [[0.0, 0.0, 1.0]]
    for d, b_ in zip(deltas, be):
        ws.append(rot_step(ws[-1], d, b_))
    return ws


def antipodal(deltas):
    best = None
    for _ in range(40):
        be = [random.uniform(0, TWO_PI) for _ in deltas]
        f = -dot(chain(deltas, be)[0], chain(deltas, be)[-1])
        step = 0.8
        for it in range(4000):
            i = random.randrange(len(be))
            old = be[i]
            be[i] = old + random.gauss(0, step)
            ws = chain(deltas, be)
            f2 = -dot(ws[0], ws[-1])
            if f2 >= f:
                f = f2
            else:
                be[i] = old
            if it % 500 == 499:
                step *= 0.5
        if best is None or f > best[0]:
            best = (f, list(be))
        if best[0] > 1 - 1e-12:
            break
    return chain(deltas, best[1]), best[0]


def slerp(P, Q, s):
    c = max(-1.0, min(1.0, dot(P, Q)))
    om = math.acos(c)
    if om < 1e-15:
        return list(P)
    a, b_ = math.sin((1 - s) * om) / math.sin(om), math.sin(s * om) / math.sin(om)
    return [a * p + b_ * q for p, q in zip(P, Q)]


def build(n, b):
    l, s = (n + 1) // 2, (n + 2) // 2
    h = h_n(n)
    a, d = math.acos(h ** (1 / l)), math.acos(h ** (1 / s))
    h0 = math.sqrt(1 - b * b)

    def br(gap, k):
        hh, out = h0, []
        for _ in range(k):
            v = math.sqrt(1 - hh * hh)
            out.append((math.asin(math.sin(gap) / v), hh / math.cos(gap)))
            hh = hh / math.cos(gap)
        return out
    L, R = br(a, l - 1), br(d, s - 1)
    deltas = [x[0] for x in reversed(L)] + [x[0] for x in R]
    ws, anti = antipodal(deltas)
    angles = [-(l - 1 - i) * a for i in range(l - 1)] + [0.0] + [(i + 1) * d for i in range(s - 1)]
    heights = [x[1] for x in reversed(L)] + [h0] + [x[1] for x in R]
    lifts = [[math.sqrt(1 - hh * hh) * wi for wi in w] + [hh] for hh, w in zip(heights, ws)]
    # sectors: consecutive sites, then the seam from the last site round to the first, first lift reversed
    sectors = []
    for i in range(len(angles) - 1):
        sectors.append((angles[i], angles[i + 1], lifts[i], lifts[i + 1]))
    PL = lifts[0]
    PLr = [-c for c in PL[:3]] + [PL[3]]
    sectors.append((angles[-1], angles[0] + TWO_PI, lifts[-1], PLr))
    return sectors, anti, a, d


def field(sectors, th):
    base = sectors[0][0]
    t = (th - base) % TWO_PI + base
    for t0, t1, P, Q in sectors:
        if t0 - 1e-15 <= t <= t1 + 1e-15:
            Z = slerp(P, Q, (t - t0) / (t1 - t0))
            return Z[:3]
    raise RuntimeError("no sector")


def seg_dist(X, Y):
    # distance from point X to segment [-Y, Y]
    yy = dot(Y, Y)
    if yy == 0:
        return math.sqrt(dot(X, X))
    t = max(-1.0, min(1.0, dot(X, Y) / yy))
    return math.dist(X, [t * y for y in Y])


def dH(X, Y):
    return max(seg_dist(X, Y), seg_dist(Y, X))


print("== B. whole-disk field of the 3D witness")
for n in (4, 5, 6, 7):
    Bn = math.sqrt(1 - h_n(n) ** 2)
    b = Bn + 0.3 * (1 - Bn)
    sectors, anti, a, d = build(n, b)
    cap = max(math.sqrt(dot(field(sectors, th), field(sectors, th))) for th in [i * TWO_PI / 20000 for i in range(20000)])
    worst = 0.0
    seam0, seam1 = sectors[-1][0], sectors[-1][1]
    for trial in range(200000):
        mode = trial % 4
        t1 = random.uniform(0, TWO_PI)
        if mode == 0:
            t2 = random.uniform(0, TWO_PI)
        elif mode == 1:
            t2 = t1 + math.pi + random.gauss(0, 0.05)
        elif mode == 2:
            t1 = random.uniform(seam0, seam1)
            t2 = random.uniform(seam0 - 0.5, seam1 + 0.5)
        else:
            t2 = t1 + random.gauss(0, 0.3)
        r1, r2 = random.random(), random.random()
        X = [r1 * c for c in field(sectors, t1)]
        Y = [r2 * c for c in field(sectors, t2)]
        din = math.hypot(r1 * math.cos(t1) - r2 * math.cos(t2), r1 * math.sin(t1) - r2 * math.sin(t2))
        if din > 1e-9:
            worst = max(worst, dH(X, Y) / din)
    print("n=%d b=%.8f antipodal -cos %.12f  max |x(theta)| %.9f (b=%.9f)  max dH/dist over 200000 pairs %.12f"
          % (n, b, anti, cap, b, worst))
