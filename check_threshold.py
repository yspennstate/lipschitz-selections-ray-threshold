"""Checks of the ray-threshold results.
1. h_n from the angle equation by bisection; closed forms for n=4 and odd n.
2. Three-dimensional obstruction for b above B_n, n=4..12: forced values by projection, terminal violation,
   and an upper bound on the Hausdorff distance of the centred segments on every pair of sites.
3. Planar regular-ray obstruction for odd n and b^2 > 1 - cos^n(2pi/n).
4. The bracket for N_2(b) at the table values.
"""
import math, random
random.seed(1)


def h_n(n):
    l, s = (n + 1) // 2, (n + 2) // 2
    lo, hi = 0.0, 1.0
    for _ in range(200):
        h = (lo + hi) / 2
        val = l * math.acos(h ** (1 / l)) + s * math.acos(h ** (1 / s))
        if val > 2 * math.pi:
            lo = h
        else:
            hi = h
    return (lo + hi) / 2


print("== 1. thresholds")
h4 = h_n(4)
print("h_4 bisection %.15f closed form %.15f" % (h4, (3 * math.sqrt(3) - 5) / 4))
print("B_4 = %.13f" % math.sqrt(1 - h4 ** 2))
for n in range(5, 16, 2):
    h = h_n(n)
    print("n=%2d B_n^2 %.15f odd formula %.15f" % (n, 1 - h * h, 1 - math.cos(2 * math.pi / (n + 1)) ** (n + 1)))
for n in range(4, 13):
    print("n=%2d B_n %.12f" % (n, math.sqrt(1 - h_n(n) ** 2)))


def unit(x):
    m = math.sqrt(sum(t * t for t in x))
    return [t / m for t in x]


def dot(x, y):
    return sum(p * q for p, q in zip(x, y))


def ang(x, y):
    return math.acos(max(-1.0, min(1.0, dot(x, y))))


def rot_step(w, delta, bearing):
    a = [1.0, 0.0, 0.0] if abs(w[0]) < 0.9 else [0.0, 1.0, 0.0]
    e1 = unit([a[i] - dot(a, w) * w[i] for i in range(3)])
    e2 = [w[1] * e1[2] - w[2] * e1[1], w[2] * e1[0] - w[0] * e1[2], w[0] * e1[1] - w[1] * e1[0]]
    t = [math.cos(bearing) * e1[i] + math.sin(bearing) * e2[i] for i in range(3)]
    return [math.cos(delta) * w[i] + math.sin(delta) * t[i] for i in range(3)]


def chain(start, deltas, bearings):
    ws = [start]
    w = start
    for d, be in zip(deltas, bearings):
        w = rot_step(w, d, be)
        ws.append(w)
    return ws


def antipodal_chain(deltas, tries=60):
    start = [0.0, 0.0, 1.0]
    best = None
    for _ in range(tries):
        be = [random.uniform(0, 2 * math.pi) for _ in deltas]
        f = ang(start, chain(start, deltas, be)[-1])
        step = 0.8
        for it in range(4000):
            i = random.randrange(len(be))
            old = be[i]
            be[i] = old + random.gauss(0, step)
            f2 = ang(start, chain(start, deltas, be)[-1])
            if f2 >= f:
                f = f2
            else:
                be[i] = old
            if it % 500 == 499:
                step *= 0.5
        if best is None or f > best[0]:
            best = (f, list(be))
        if math.pi - best[0] < 1e-7:
            break
    return best


def branch(gap, k, h0):
    hh, r, out = h0, 1.0, []
    for _ in range(k):
        c = math.cos(gap)
        v = math.sqrt(1 - hh * hh)
        h2 = hh / c
        delta = math.asin(math.sin(gap) / v)
        r = r * c
        out.append((delta, h2, r))
        hh = h2
    return out


print("== 2. three-dimensional obstructions")
for n in range(4, 13):
    l, s = (n + 1) // 2, (n + 2) // 2
    h = h_n(n)
    Bn = math.sqrt(1 - h * h)
    for frac in (0.3, 1.0):
        b = Bn + frac * (1 - Bn)
        h0 = math.sqrt(1 - b * b)
        t = h0 / h
        a, d = math.acos(h ** (1 / l)), math.acos(h ** (1 / s))
        L, R = branch(a, l - 1, h0), branch(d, s - 1, h0)
        p, q = math.acos(t * math.cos(a)), math.acos(t * math.cos(d))
        deltas = [x[0] for x in reversed(L)] + [x[0] for x in R]
        fbest, be = antipodal_chain(deltas)
        ws = chain([0.0, 0.0, 1.0], deltas, be)
        angles = [-(l - 1 - i) * a for i in range(l - 1)] + [0.0] + [(i + 1) * d for i in range(s - 1)]
        heights = [x[1] for x in reversed(L)] + [h0] + [x[1] for x in R]
        radii = [x[2] for x in reversed(L)] + [1.0] + [x[2] for x in R]
        sites = [(r * math.cos(th), r * math.sin(th)) for r, th in zip(radii, angles)]
        xs = [[r * math.sqrt(max(0.0, 1 - hh * hh)) * wi for wi in w3] for r, hh, w3 in zip(radii, heights, ws)]
        # forced: child endpoint is the projection of the parent endpoint onto the child line
        k0 = l - 1
        worst_force = 0.0
        for i in range(len(sites) - 1):
            j = i + 1
            din = math.dist(sites[i], sites[j])
            pa, ch = (j, i) if i < k0 else (i, j)
            P, C = xs[pa], xs[ch]
            Cu = unit(C)
            proj = dot(P, Cu)
            dline = math.sqrt(max(0.0, dot(P, P) - proj * proj))
            worst_force = max(worst_force, abs(dline - din), abs(proj - math.sqrt(dot(C, C))))
        vio = math.dist(xs[0], xs[-1]) - math.dist(sites[0], sites[-1])
        worst_h = -1e9
        for i in range(len(sites)):
            for j in range(i + 1, len(sites)):
                x, y = xs[i], xs[j]
                dH = min(math.dist(x, y), math.dist(x, [-u for u in y]))
                worst_h = max(worst_h, dH - math.dist(sites[i], sites[j]))
        cap = max(math.sqrt(dot(v_, v_)) / r for v_, r in zip(xs, radii))
        print("n=%2d B_n=%.10f b=%.6f p+q-(a+d)=%+.3e |p-q|-|a-d|=%+.2e antip gap %.1e force err %.1e "
              "violation %+.3e max(dH_ub-dist) %+.1e max half/r %.6f"
              % (n, Bn, b, p + q - a - d, abs(p - q) - abs(a - d), math.pi - fbest, worst_force, vio, worst_h, cap))

print("== 3. planar regular obstructions")
for n in range(5, 26, 2):
    m = (n - 1) // 2
    a = 2 * math.pi / n
    c = math.cos(a)
    bth = math.sqrt(1 - c ** n)
    b = bth + 0.3 * (1 - bth)
    hh = math.sqrt(1 - b * b)
    deltas = []
    for _ in range(m):
        v = math.sqrt(1 - hh * hh)
        deltas.append(math.asin(math.sin(a) / v))
        hh = hh / c
    vstar = math.sqrt(1 - hh * hh)
    ps = [0.0]
    for dl in deltas:
        ps.append(ps[-1] + dl)
    S = min(ps, key=lambda x: abs(x - math.pi / 2))
    e = abs(2 * S - math.pi)
    need = 2 * math.sin(a / 2)
    print("n=%2d b=%.6f threshold %.6f sum(delta)-pi/2 %+.3f unflipped-need %+.3e need-flipped %+.3e"
          % (n, b, bth, ps[-1] - math.pi / 2, 2 * vstar * math.cos(e / 2) - need, need - 2 * vstar * math.sin(e / 2)))

print("== 4. N_2 brackets")
for b in [0.99, 0.80, 0.50, 0.25, 0.10]:
    target = math.log(1 - b * b)
    lo, hi = 4.0 + 1e-9, 1e7
    for _ in range(300):
        mid = (lo + hi) / 2
        if mid * math.log(math.cos(2 * math.pi / mid)) < target:
            lo = mid
        else:
            hi = mid
    x = lo
    up = math.floor(x) + 1
    if up % 2 == 0:
        up += 1
    print("b=%.2f x=%.6f bracket [%d, %d] asymptotic 2pi^2/b^2 - pi^2 = %.3f"
          % (b, x, math.floor(x), up, 2 * math.pi ** 2 / b ** 2 - math.pi ** 2))
