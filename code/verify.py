#!/usr/bin/env python3
"""Exact checks for the paper "When does SARSA with a softmax policy converge?".

Python standard library only. No floating point enters a decision: numbers are fractions, or intervals [lo, hi] of
integers in units of 2^-P that are rounded outward. Every part has negative controls, that is, false claims close to
the true ones which the same code must refuse. They catch wrong constants, but they do not show that the code is right.

  python3 verify.py            all parts, a few seconds
  python3 verify.py NAME ...   some of: discount, rings, lower, upper

discount  the numbers gamma_n                                       (Theorem 1)
rings     the two rings: tables, uniqueness and instability         (Example 2, Section 5)
lower     an admissible function on [0, 3.49], so c_2 >= 3.49     (Theorem 3(c), Section 7)
upper     no admissible function on [0, 3.5], so c_2 <= 3.5         (Theorem 3(c), Section 7)

For two actions with gap t >= 0 the code writes q = sigma(t) = 1/(1+e^t), D = t q and A = -a(t) = t q(1-q) - q = -D'(t).
"""
import json
import os
import sys
from bisect import bisect_right
from fractions import Fraction as Fr
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
P = 100
ONE = 1 << P


# ---------------------------------------------------------------- interval arithmetic, units of 2^-P
def iv(x, y=None):
    """Smallest interval that contains the fractions x and y (x <= y)."""
    x = Fr(x)
    y = x if y is None else Fr(y)
    return x.numerator*ONE // x.denominator, -(-y.numerator*ONE // y.denominator)


def add(a, b): return a[0] + b[0], a[1] + b[1]
def sub(a, b): return a[0] - b[1], a[1] - b[0]
def neg(a): return -a[1], -a[0]


def mul(a, b):
    c = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])
    return min(c) >> P, -(-max(c) >> P)


def over(a, k):
    """a / k for a positive integer k."""
    return a[0] // k, -(-a[1] // k)


def inv(a):
    if a[0] <= 0:
        raise ArithmeticError("division by an interval that is not positive")
    return ONE*ONE // a[1], -(-ONE*ONE // a[0])


I1, I2, I3 = iv(1), iv(2), iv(3)


def expo(x):
    """Enclosure of exp(x) for a fraction x >= 0: Taylor polynomial of exp(x/2^k) with x/2^k <= 1/4, then k squarings."""
    x, k = Fr(x), 0
    while x > Fr(1, 4):
        x, k = x/2, k + 1
    y = iv(x)
    s = t = I1
    for j in range(1, 24):
        t = over(mul(t, y), j)
        s = add(s, t)
    s = s[0], s[1] + 2*t[1] + 1                     # the tail is below twice the last term
    for _ in range(k):
        s = mul(s, s)
    return s


def low_prob(t1, t2):
    """q(t) = 1/(1+e^t), the probability of the lower of two values at distance t, for t in [t1, t2]; q decreases."""
    return inv(add(I1, expo(t2)))[0], inv(add(I1, expo(t1)))[1]


# ---------------------------------------------------------------- the numbers gamma_n
def side(n, g):
    """Sign of (n-1)(1+g)/(1-g) - exp(2/g), which increases in g."""
    e, left = expo(2/Fr(g)), iv((n - 1)*(1 + Fr(g))/(1 - Fr(g)))
    return 1 if left[0] > e[1] else -1 if left[1] < e[0] else 0


GAMMA = {2: "0.833556", 3: "0.753392", 5: "0.667193", 10: "0.571812", 100: "0.371984"}


def discount():
    ok = True
    for n, text in GAMMA.items():
        g, d = Fr(text), Fr(1, 10**6)
        good = side(n, g - d) < 0 < side(n, g + d)
        wrong = side(n, g + d) < 0 < side(n, g + 3*d)             # control: a shifted value
        ok &= good and not wrong
        print(f"  gamma_{n} = {text} +- 1e-6: {good}, shifted value refused: {not wrong}")
    return ok


# ---------------------------------------------------------------- the rings of Example 2: scaled values, b = beta
def inside(a, lo, hi):
    """The interval a lies strictly between the fractions lo and hi."""
    return iv(lo)[1] < a[0] and a[1] < iv(hi)[0]


def gap_loss(t):
    """D(t) = t/(e^t + 1), the distance of the softmax average below the larger of two values with gap t >= 0."""
    return mul(iv(t), low_prob(t, t))


def equal_values(g, b):
    """Value v and probability of staying at the table with equal values: v = 1 - D(b)/b + g v."""
    stay = sub(I1, low_prob(b, b))
    return mul(stay, inv(iv(1 - g))), stay


def second_table(g, b, d1, d2):
    """Ring of two states. If a self-consistent table with d1 < b (v_1 - v_2) < d2 is proved: enclosures of v_1, v_2.
    With d = b (v_1 - v_2) the gaps are b + g d and b - g d, and d has to solve f(b + g d) - f(b - g d) = (1 + g) d,
    where f(y) = y - D(y) increases for y >= 0."""
    def f(y): return sub(iv(y), gap_loss(y))
    def h(d): return sub(sub(f(b + g*d), f(b - g*d)), iv((1 + g)*d))
    if not (b - g*d2 > 0 and h(d1)[0] > 0 > h(d2)[1]):
        return None
    high = f(b + g*d1)[0], f(b + g*d2)[1]
    low = f(b - g*d2)[0], f(b - g*d1)[1]
    scale = iv(1/(b*(1 - g*g)))                                   # v_1 = high + g v_2 and v_2 = low + g v_1
    return mul(add(high, mul(iv(g), low)), scale), mul(add(low, mul(iv(g), high)), scale)


def one_table(g, b, top="1.2785", lo="0.7", hi="4.5"):
    """The inequalities in the proof of Lemma 9 for a ring with an odd number of states. Here k = g/(1-g), Gamma in the paper."""
    top, lo, hi = map(Fr, (top, lo, hi))
    k = iv(g/(1 - g))
    checks = [side(2, Fr(5, 6)) < 0 and g/(1 - g)*Fr(1, 10) < 1,  # gamma_2 > 5/6, so -D' <= 1/10 and t + k D(t) increases
              mul(iv(top - 1), expo(top))[0] > ONE,               # (t-1) e^t > 1 at t = top, so t_* < top and D <= top - 1
              top < b < hi,
              add(iv(hi), mul(k, gap_loss(hi)))[0] > add(iv(b), mul(k, iv(top - 1)))[1],            # t_max < hi
              add(iv(lo), mul(k, gap_loss(lo)))[1] < add(iv(b), mul(k, gap_loss(hi)))[0],           # t_min > lo
              gap_loss(lo)[0] > gap_loss(b)[1]]                                                     # D(lo) > D(b)
    return all(checks)


def steepness(b):
    """-D'(b) = b q (1-q) - q."""
    q = low_prob(b, b)
    return sub(mul(iv(b), mul(q, sub(I1, q))), q)


def unstable(g, b, w1, w2, rate=0):
    """Ring of three states, intervals w1, w2: the matrix (14) with zeta = exp(2 pi i/3) has an eigenvalue with real part above rate >= 0.
    Its characteristic polynomial at s + rate is s^2 + (a1 + i a2) s + (b1 + i b2). For the two zeros
        a1^2 b1 + a1 a2 b2 - b2^2 = Re(s_1) Re(s_2) |s_1 + conj(s_2)|^2,
    so if the left side is negative, one of them has positive and the other one negative real part."""
    mu = steepness(b)
    half, root = iv(Fr(1, 2)), isqrt(3*ONE*ONE)
    im = root // 2, root // 2 + 1                                 # sqrt(3)/2; zeta = -1/2 + i im
    G, one_mu = iv(g), add(I1, mu)
    gm, first = mul(G, mu), sub(mul(G, one_mu), I1)
    a1 = sub(mul(w2, sub(I1, mul(gm, half))), mul(w1, first))     # minus the trace
    a2 = mul(w2, mul(gm, im))
    w = mul(w1, w2)
    b1 = mul(w, neg(add(first, mul(gm, half))))                   # the determinant w (1 - g(1+mu) + g mu zeta)
    b2 = mul(w, mul(gm, im))
    r = iv(rate)
    b1, b2 = add(b1, mul(r, add(a1, r))), add(b2, mul(r, a2))     # shift by the rate
    a1 = add(a1, mul(I2, r))
    return sub(add(mul(mul(a1, a1), b1), mul(mul(a1, a2), b2)), mul(b2, b2))[1] < 0


def rings():
    g, b = Fr("0.9"), Fr("2.4")
    v, stay = equal_values(g, b)
    ok = inside(v, Fr("9.165"), Fr("9.175")) and inside(stay, Fr("0.9165"), Fr("0.9175"))
    print(f"  table with equal values: value 9.17, probability of staying 0.917: {ok}")
    pair = second_table(g, b, Fr("1.768"), Fr("1.769"))
    two = pair is not None and inside(pair[0], Fr("9.695"), Fr("9.705")) and inside(pair[1], Fr("8.955"), Fr("8.965"))
    moved = second_table(g, b, Fr("1.769"), Fr("1.770")) or second_table(g, b, Fr("1.767"), Fr("1.768"))    # controls
    below = second_table(Fr("0.83"), b, Fr("0.001"), Fr("2"))                          # control: discount below gamma_2
    print(f"  two states, second table with values 9.70 and 8.96: {two}; refused: neighbouring places {not moved}, gamma = 0.83 {not below}")
    one, more = one_table(g, b), one_table(Fr("0.91"), b)         # control: the inequalities fail
    wrong = [one_table(g, b, **x) for x in ({"top": "1.278"}, {"hi": "4.4"}, {"lo": "0.73"}, {"lo": "0.54"})]  # controls
    print(f"  three states, only one table: {one}; refused: gamma = 0.91 {not more}, four wrong constants {not any(wrong)}")
    q = low_prob(b, b)
    stay_speed, cells = sub(I1, q), 64                            # speeds w and 1 - w, 1/2 <= w <= p, so ratios 1 to e^b
    at = [Fr(1, 2) + Fr(i, cells)*(Fr(stay_speed[1], ONE) - Fr(1, 2)) for i in range(cells + 1)]
    every = all(unstable(g, b, iv(x, y), iv(1 - y, 1 - x)) for x, y in zip(at, at[1:]))
    good = every and inside(steepness(b), Fr("0.09975"), Fr("0.09985"))
    clock, visits = (stay_speed, q), (I1, I1)
    exact = unstable(g, b, *clock, Fr("0.0327")) and unstable(g, b, *visits, Fr("0.0347"))
    fast = unstable(g, b, *clock, Fr("0.0328")) or unstable(g, b, *visits, Fr("0.0348"))                    # controls
    calm = unstable(Fr("0.85"), b, *clock) or unstable(Fr("0.869"), b, *visits)        # controls: it is stable there
    print(f"  three states, unstable for all ratios of speeds between 1 and e^b, -D'(b) = 0.0998: {good}")
    print(f"  growth rates at the two ends above 0.0347 and 0.0327: {exact}; refused: above 0.0348 and 0.0328 {not fast},"
          f" gamma = 0.869 and 0.85 {not calm}")
    return ok and two and one and good and exact and not (moved or below or more or any(wrong) or fast or calm)


# ---------------------------------------------------------------- lower bound for c_2
class Weight:
    """The function W of Section 7. Points are integers in units of 1/U, so knots and midpoints are exact.
    Between knots W is affine in -exp(-kappa y) on the rising part and affine in y on the falling part."""
    U = 10**6 << 24

    def __init__(self, d, stretch=Fr(1)):
        self.kappa = Fr(d["kappa"])
        self.y = [int(Fr(k, d["knot_unit"])*stretch*self.U) for k in d["knots"]]
        rise, fall = ([Fr(s, d["value_unit"]) for s in d[key]] for key in ("rising_slopes", "falling_slopes"))
        ok = self.y[0] == 0 and all(a < b for a, b in zip(self.y, self.y[1:])) and len(rise) + len(fall) == len(self.y) - 1
        ok &= all(a >= b for a, b in zip(rise, rise[1:])) and rise[-1] >= 0      # W' e^{kappa y} >= 0 and nonincreasing
        ok &= all(a >= b for a, b in zip(fall, fall[1:])) and fall[0] <= 0       # W' <= 0 and nonincreasing
        self.m, self.c, self.memo = len(rise), self.y[-1], {}
        self.s = [iv(s) for s in rise + fall]
        w = iv(Fr(d["value_at_0"], d["value_unit"]))
        ok &= w[0] > 0
        self.w = [w]
        for i in range(len(self.s)):
            w = add(w, mul(self.s[i], sub(self.arg(i, self.y[i+1]), self.arg(i, self.y[i]))))
            self.w.append(w)
        self.shape = ok and w[0] > 0                                             # concave with positive ends, so W > 0

    def arg(self, i, y):
        """The variable in which piece i is affine."""
        return neg(inv(expo(self.kappa*Fr(y, self.U)))) if i < self.m else iv(Fr(y, self.U))

    def at(self, y):
        """Enclosures of W(y) and of a slope of a line that touches W from above at y."""
        if y not in self.memo:
            i = min(bisect_right(self.y, y) - 1, len(self.s) - 1)
            z = self.arg(i, y)
            slope = mul(mul(self.s[i], neg(z)), iv(self.kappa)) if i < self.m else self.s[i]
            self.memo[y] = add(self.w[i], mul(self.s[i], sub(z, self.arg(i, self.y[i])))), slope
        return self.memo[y]


def small_gaps(kappa, end):
    """a e^{kappa t} + 1 - a >= e^{kappa t q} for 0 <= t <= end, where a = q - t q(1-q) (Lemma 14). By Taylor's formula the
    difference divided by t^2 is at least
        -kappa q(1-q) + sum_{j=2}^{8} kappa^j t^{j-2} (a - q^j)/j!,   with q^8 replaced by q^8 e^{kappa t q}.  Bisection in t."""
    kappa, k = Fr(kappa), iv(kappa)
    todo, cells = [(Fr(0), Fr(end))], 0
    while todo:
        t1, t2 = todo.pop()
        q, t = low_prob(t1, t2), iv(t1, t2)
        r = mul(q, sub(I1, q))
        a = sub(q, mul(t, r))
        total, power, factor = neg(mul(k, r)), q, k                              # factor = kappa^j t^{j-2} / j!
        for j in range(2, 9):
            power = mul(power, q)
            factor = over(mul(factor, k if j == 2 else mul(k, t)), j)
            last = mul(power, (ONE, expo(kappa*t2*Fr(q[1], ONE))[1])) if j == 8 else power
            total = add(total, mul(factor, sub(a, last)))
        if total[0] > 0 and a[0] > 0:
            cells += 1
        elif t2 - t1 < Fr(1, 10**6):
            return False, cells
        else:
            todo += [(t1, (t1 + t2)/2), ((t1 + t2)/2, t2)]
    return True, cells


def large_gaps(W, start, factor=Fr(1)):
    """(1+A(t)) W(l+t) + |A(t)| W(l) <= W(l+t-D(t)) for t >= start, l >= 0, l+t <= c, by bisection of boxes in (l, t).
    On a box the two values on the left are replaced by touching lines and the one on the right by a chord. The difference is then
    affine in l, and in t it is at least the smaller end value minus (length)^2/8 times a bound of the second derivative."""
    U, c, f = W.U, W.c, iv(factor)
    points, pieces = {}, {}

    def point(t):
        """A, D and the offset t - D at a grid point."""
        if t not in points:
            x = Fr(t, U)
            q = low_prob(x, x)
            a, d = sub(mul(iv(x), mul(q, sub(I1, q))), q), mul(iv(x), q)
            points[t] = a, d, sub(iv(x), d)
        return points[t]

    def piece(t1, t2):
        """A, A', A'' on an interval of gaps."""
        if (t1, t2) not in pieces:
            x = iv(Fr(t1, U), Fr(t2, U))
            q = low_prob(Fr(t1, U), Fr(t2, U))
            r, e = mul(q, sub(I1, q)), sub(I1, mul(I2, q))
            te = mul(x, e)
            pieces[t1, t2] = (sub(mul(x, r), q), mul(r, sub(I2, te)),
                              neg(mul(r, add(mul(e, sub(I3, te)), mul(I2, mul(x, r))))))
        return pieces[t1, t2]
    t0 = int(Fr(start)*U)
    n = 48
    ls, ts = [c*i//n for i in range(n + 1)], [t0 + (c - t0)*i//n for i in range(n + 1)]
    todo = [(l1, l2, t1, t2) for l1, l2 in zip(ls, ls[1:]) for t1, t2 in zip(ts, ts[1:])]
    boxes = 0
    while todo:
        l1, l2, t1, t2 = todo.pop()
        if l1 + t1 > c:
            continue
        lm, tm = (l1 + l2)//2, (t1 + t2)//2
        ym = min(lm + tm, c)
        (wy, sy), (wl, sl) = W.at(ym), W.at(lm)
        z1 = l1 + (point(t1)[2][0]*U >> P)
        z2 = min(l2 - (-point(t2)[2][1]*U >> P), c)
        wz = W.at(z1)[0][0], W.at(z2)[0][0]                                      # lower bounds at both ends of the chord
        al = iv(Fr(wz[1] - wz[0], ONE)*Fr(U, z2 - z1))
        A, A1, A2 = piece(t1, t2)
        signs = [s for s, no in ((1, A[1] < 0), (-1, A[0] > 0)) if not no]
        width = iv(Fr(t2 - t1, U)**2/8)
        good = True
        for l in (l1, l2):
            L = add(wl, mul(sl, iv(Fr(l - lm, U))))
            Yr = add(wy, mul(sy, iv(Fr(l + t1 - ym, U), Fr(l + t2 - ym, U))))
            for s in signs:
                sL = L if s > 0 else neg(L)
                ends = []
                for t in (t1, t2):
                    a, _, off = point(t)
                    right = add((wz[0], wz[0]), mul(al, add(iv(Fr(l - z1, U)), off)))
                    left = add(mul(add(I1, a), add(wy, mul(sy, iv(Fr(l + t - ym, U))))), mul(a, sL))
                    ends.append(sub(right, mul(f, left))[0])
                bend = add(add(mul(A2, Yr), mul(I2, mul(A1, sy))), mul(A2, sL))
                bend = sub(mul(al, A1), mul(f, bend))
                if min(ends) - max(0, mul(width, (0, max(bend[1], 0)))[1]) < 0:
                    good = False
        if good:
            boxes += 1
        elif max(l2 - l1, t2 - t1) < U >> 17:
            return False, boxes, (float(Fr(l1, U)), float(Fr(t1, U)))
        elif l2 - l1 > t2 - t1:
            todo += [(l1, lm, t1, t2), (lm, l2, t1, t2)]
        else:
            todo += [(l1, l2, t1, tm), (l1, l2, tm, t2)]
    return True, boxes, None


def lower():
    d = json.load(open(os.path.join(HERE, "lower_certificate.json")))
    W, start = Weight(d), Fr(d["small_gap_end"])
    c = Fr(W.c, W.U)
    small, large = small_gaps(d["kappa"], start), large_gaps(W, start)
    print(f"  shape of W on [0, {float(c)}]: {W.shape}; gaps up to {float(start)}: {small}; larger gaps: {large[:2]}")
    ok = W.shape and small[0] and large[0] and c == Fr("3.49")
    flat = small_gaps(Fr("1.99"), start)                          # control: false for every kappa < 2
    far = large_gaps(Weight(d, Fr("3.52")/c), start)              # control: impossible, because c_2 <= 3.5
    more = large_gaps(W, start, Fr("1.0001"))                     # control: left side enlarged by 0.01 per cent

    def altered(key, factor):                                     # controls: functions that are slightly not admissible
        return large_gaps(Weight({**d, key: [int(x*Fr(factor)) for x in d[key]]}), start)[0]
    bent = altered("rising_slopes", "1.001") or altered("falling_slopes", "0.98")
    print(f"  refused: kappa = 1.99 {not flat[0]}, W stretched to [0, 3.52] {not far[0]}, left side times 1.0001 {not more[0]}, other slopes {not bent}")

    long = small_gaps(d["kappa"], Fr("1.3"))[0]                   # control: (26) needs a > 0, which ends at t = 1.28
    s = d["falling_slopes"]
    dent = Weight({**d, "falling_slopes": s[:3] + [s[4], s[3]] + s[5:]}).shape         # control: W is not concave

    def small(kappa):
        """W = 2 - e^(-kappa y) up to y = 1, then constant up to 1.1. All gaps are below 1.28, so a > 0."""
        e = {"kappa": kappa, "knots": [0, 10, 11], "knot_unit": 10, "value_unit": 1, "value_at_0": 1,
             "rising_slopes": [1], "falling_slopes": [0]}
        return large_gaps(Weight(e), start)[0]
    gentle, steep = small("2"), small("4")                        # admissible for kappa = 4, control: not for kappa = 2
    print(f"  refused: small gaps up to 1.3 {not long}, W with a dent {not dent}; W on [0, 1.1]: kappa = 4 {steep}, kappa = 2 refused {not gentle}")
    return ok and steep and not (flat[0] or far[0] or more[0] or bent or long or dent or gentle)


# ---------------------------------------------------------------- upper bound for c_2
def growth(d, c):
    """Smallest ratio (Q h)_j / h_j. States u_j = c j/N with gap t_j = c k_j/M; h on the grid is extended by the lotteries between
    neighbouring vertices of a stored concave polygon that vanishes at 0 and c."""
    N, M = d["N"], d["M"]
    h = dict(zip(d["j"], map(Fr, d["h"])))
    if min(h.values()) <= 0:
        return Fr(0)
    h[0] = h[N] = Fr(0)
    v = d["hull"]
    if v[0] != 0 or v[-1] != N or any(a >= b for a, b in zip(v, v[1:])):
        return Fr(0)
    if any((h[q] - h[p])*(r - q) < (h[r] - h[q])*(q - p) for p, q, r in zip(v, v[1:], v[2:])):
        return Fr(0)

    def polygon(z):
        z = z*N/c
        i = min(bisect_right(v, z) - 1, len(v) - 2)
        return h[v[i]] + (h[v[i+1]] - h[v[i]])*(z - v[i])/(v[i+1] - v[i])
    worst = None
    for j, k in zip(d["j"], d["k"]):
        u, t = c*j/N, c*k/M
        q = low_prob(t, t)
        A = sub(mul(iv(t), mul(q, sub(I1, q))), q)
        A = Fr(A[0], ONE), Fr(A[1], ONE)
        D = t*Fr(q[0], ONE), t*Fr(q[1], ONE)
        if u + D[1] > c or u + D[0] - t < 0:
            return Fr(0)
        size = max(A[0], -A[1], Fr(0))                            # lower bound of |A|
        ratio = ((1 + A[0])*min(polygon(u + D[0]), polygon(u + D[1]))
                 + size*min(polygon(u + D[0] - t), polygon(u + D[1] - t)))/h[j]
        worst = ratio if worst is None else min(worst, ratio)
    return worst


def upper():
    d = json.load(open(os.path.join(HERE, "upper_certificate.json")))
    c = Fr(d["c"])
    r, s = growth(d, c), growth(d, c*Fr("0.99"))                  # control: same design on [0, 3.465], where W exists
    print(f"  smallest growth factor at c = {float(c)}: {float(r):.6f} > 1.0005: {r > Fr('1.0005')}; squeezed to {float(c)*.99:.3f}: {float(s):.6f}")
    return c == Fr("3.5") and r > Fr("1.0005") and s < 1


PARTS = {"discount": discount, "rings": rings, "lower": lower, "upper": upper}
if __name__ == "__main__":
    names = sys.argv[1:] or list(PARTS)
    if any(n not in PARTS for n in names):
        sys.exit("unknown part; choose from " + ", ".join(PARTS))
    result = True
    for n in names:
        print(n, flush=True)
        good = PARTS[n]()
        print("  PASS" if good else "  FAIL", flush=True)
        result &= good
    print("ALL PASSED" if result else "FAILED")
    sys.exit(not result)
