"""A second proof of c_2 >= 3.49 (Theorem 3(c), Section 7).  Python standard library only.

    python3 second_check.py              reads second_certificate.json, about 5 seconds

It is a shortened version of a program that was written before its author had seen verify.py, and it shares no code with it.
The certificate holds the same function W.  The method on the boxes is a different one: tangents of W and a mean value form instead of chords and second derivatives.
All real numbers are intervals [lo, hi] of integers in units of 2^-B, rounded outward.

Notation.  For a gap t = x_1 - x_2 >= 0: p = 1/(1+exp(-t)), q = 1-p, u = q t, d = p t, so that x_1 = y + u and
x_2 = y - d when m(x) = y.  Then d_1 m = A = p + p q t = d'(t), d_2 m = B = q - p q t = u'(t), A + B = 1, and
A' = -B' = p q (2 + t (q-p)).  Admissible means  A W(x_1) + |B| W(x_2) <= W(y).
In the paper q, u, B are called sigma(t), D, a(t).
"""
import json, os, sys
from fractions import Fraction as F
B_ = 90; ONE = 1 << B_

def fl(x): x = F(x); return (x.numerator << B_) // x.denominator
def cl(x): x = F(x); return -((-x.numerator << B_) // x.denominator)
def I(x, y=None): return (fl(x), cl(x if y is None else y))
def add(a, b): return (a[0]+b[0], a[1]+b[1])
def sub(a, b): return (a[0]-b[1], a[1]-b[0])
def neg(a): return (-a[1], -a[0])
def mul(a, b):
    c = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])
    return (min(c) >> B_, -((-max(c)) >> B_))
def inv(a):
    assert a[0] > 0; return ((ONE*ONE)//a[1], -((-ONE*ONE)//a[0]))
def hullI(a, b): return (min(a[0], b[0]), max(a[1], b[1]))
def rat(a): return F(a, ONE)

def exp_neg_point(n):
    """Enclosure of exp(-n/ONE) for an integer n >= 0: halve 8 times, Taylor, square 8 times."""
    assert n >= 0
    x = (n >> 8, -((-n) >> 8)); s = t = (ONE, ONE)
    assert x[1] < ONE
    for k in range(1, 40):
        t = mul(t, x); t = (t[0]//k, -((-t[1])//k)); s = add(s, t)
    s = (s[0], s[1] + 2*t[1] + 1)          # remainder of exp(x), 0 <= x < 1, below twice the last term
    r = inv(s)
    for _ in range(8): r = mul(r, r)
    return r
def exp_neg(a): return (exp_neg_point(a[1])[0], exp_neg_point(a[0])[1])      # exp(-a), a >= 0

I1 = (ONE, ONE); I2 = (2*ONE, 2*ONE)
def gap(t):
    """p, q, u, d, A, B, A' on an interval t of gaps.  p is increasing in t."""
    e = exp_neg(t); p = inv(add(I1, e)); q = sub(I1, p); pq = mul(p, q)
    A = add(p, mul(pq, t)); return p, q, mul(q, t), mul(p, t), A, sub(I1, A), mul(pq, add(I2, mul(t, sub(q, p))))

# ------------------------------------------------------------------------------ lower bound
def psi_check(al, t0):
    """f(t) = A exp(-al t) + B - exp(-al d) >= 0 on (0, t0]   (Lemma 14)."""
    al2 = mul(al, al)
    def jets(t):
        p, q, u, d, A, B, A1 = gap(t); r = sub(q, p); pq = mul(p, q)
        A2 = mul(pq, add(mul(r, add(I2, mul(t, r))), sub(r, mul(I2, mul(t, pq)))))
        e, g = exp_neg(mul(al, t)), exp_neg(mul(al, d))
        f = sub(add(mul(A, e), B), g)
        f1 = add(mul(sub(A1, mul(al, A)), e), sub(mul(mul(al, A), g), A1))
        f2 = add(mul(add(sub(A2, mul(I2, mul(al, A1))), mul(al2, A)), e),
                 sub(mul(sub(mul(al, A1), mul(al2, mul(A, A))), g), A2))
        return f, f1, f2
    n = 0; lo = 0; h = fl(F(1, 1000)); T = cl(t0)
    while lo < T:                             # f(0) = f'(0) = 0 and f'' > 0 on [0, t1]
        if jets((lo, lo+h))[2][0] <= 0: break
        lo += h; n += 1
    assert n > 0
    t1 = lo
    st = [(t1, min(T, t1+16*h)+1)]; x = t1
    st = []
    while x < T: st.append((x, min(T, x+8*h))); x = min(T, x+8*h)
    while st:                                 # f > 0 on [t1, t0] by the mean value form
        a, b = st.pop(); m = (a+b)//2; f = jets((m, m))[0]; f1 = jets((a, b))[1]
        if add(f, mul(f1, (a-m, b-m)))[0] > 0: n += 1; continue
        assert b-a > 1 << (B_-40), "psi check failed"
        st += [(a, m), (m, b)]
    return n, float(rat(t1))

class Weight:
    """W(0) = w0; slopes K_i in the variable z = -exp(-al y) on the increasing part, slopes s_j in y after it."""
    def __init__(self, c):
        self.al = I(F(c["alpha"])); S = c["scale"]
        self.kn = [F(k, c["knot_scale"]) for k in c["knots"]]; self.c = self.kn[-1]
        self.K = [F(k, S) for k in c["z_slopes"]]; self.s = [F(k, S) for k in c["y_slopes"]]
        assert self.kn[0] == 0 and all(a < b for a, b in zip(self.kn, self.kn[1:]))
        assert len(self.K)+len(self.s) == len(self.kn)-1 and self.K and self.s
        assert all(a >= b for a, b in zip(self.K, self.K[1:])) and self.K[-1] >= 0   # concave in z, increasing
        assert all(a >= b for a, b in zip(self.s, self.s[1:])) and self.s[0] <= 0    # concave in y, decreasing
        self.nk = [I(k) for k in self.kn]; self.m = len(self.K); w = I(F(c["w0"], S)); assert w[0] > 0
        self.w = [w]; self.zk = [neg(exp_neg(mul(self.al, k))) for k in self.nk[:self.m+1]]
        for i in range(len(self.kn)-1):
            step = mul(I(self.K[i]), sub(self.zk[i+1], self.zk[i])) if i < self.m else \
                   mul(I(self.s[i-self.m]), sub(self.nk[i+1], self.nk[i]))
            w = add(w, step); self.w.append(w)
        assert w[0] > 0                                                             # W(c) > 0, so W > 0
        self.lo = [k[0] for k in self.nk]; self.cache = {}
    def at(self, y):
        """Value and a supergradient (in y) at the point y (integer in units of 2^-B, 0 <= y <= ceil(c))."""
        if y in self.cache: return self.cache[y]
        import bisect
        i = min(max(bisect.bisect_right(self.lo, y)-1, 0), len(self.kn)-2); Y = (y, y)
        # knots are multiples of 2^-B only up to rounding; take the hull with the previous piece at a knot
        r = self.piece(i, Y)
        if i > 0 and y - self.lo[i] <= 1: q = self.piece(i-1, Y); r = (hullI(r[0], q[0]), hullI(r[1], q[1]))
        self.cache[y] = r; return r
    def piece(self, i, Y):
        if i < self.m:
            z = neg(exp_neg(mul(self.al, Y))); K = I(self.K[i])
            return add(self.w[i], mul(K, sub(z, self.zk[i]))), mul(K, mul(self.al, neg(z)))
        s = I(self.s[i-self.m]); return add(self.w[i], mul(s, sub(Y, self.nk[i]))), s

def lower(c, say=print):
    W = Weight(c); t0 = F(c["delta0"]); C = fl(W.c)
    n, t1 = psi_check(W.al, t0)
    say(f"  small gaps (0, {float(t0)}]: inequality holds, {n} pieces, second derivative used up to {t1:.4f}")
    assert gap(I(t0))[5][0] > 0                                                     # B > 0 up to delta0
    G = {}
    def gg(a, b):
        if (a, b) not in G:
            if len(G) > 200000: G.clear()
            G[a, b] = gap((a, b))
        return G[a, b]
    T0, N0 = fl(t0), 64
    ys = [C*i//N0 for i in range(N0+1)]; ys[-1] = cl(W.c); ts = [T0+(cl(W.c)-T0)*i//N0 for i in range(N0+1)]
    st = [(ys[i], ys[i+1], ts[j], ts[j+1]) for i in range(N0) for j in range(N0)]; done = out = 0; depth = 1 << (B_-24)
    while st:
        ya, yb, ta, tb = st.pop(); R = gg(ta, tb)
        if yb < R[3][0] or ya + R[2][0] > cl(W.c): out += 1; continue               # x_2 < 0 or x_1 > c
        tm = (ta+tb)//2; M = gg(tm, tm); ym = (ya+yb)//2
        x1 = max(0, min(C, ym+M[2][0])); x2 = max(0, min(C, ym-M[3][0]))
        v1, s1 = W.at(x1); v2, s2 = W.at(x2); ok = True
        signs = [1] if R[5][0] >= 0 else [-1] if R[5][1] <= 0 else [1, -1]
        for e in (ya, yb):
            v0 = W.at(e)[0]                                                    # at e = ceil(c) the last linear piece extends W
            # l1 = v1 + s1 (e + u(t) - x1),  l2 = v2 + s2 (e - d(t) - x2)
            def lines(g): return add(v1, mul(s1, add((e-x1, e-x1), g[2]))), add(v2, mul(s2, sub((e-x2, e-x2), g[3])))
            l1, l2 = lines(M); L1, L2 = lines(R)
            for sg in signs:
                b, bb, b1 = (M[5], R[5], neg(R[6])) if sg > 0 else (neg(M[5]), neg(R[5]), R[6])
                h = sub(add(mul(M[4], l1), mul(b, l2)), v0)
                # derivative in t: A' l1 + A s1 u' + b' l2 - b s2 d',  with u' = B, d' = A
                dh = add(add(mul(R[6], L1), mul(mul(R[4], s1), R[5])), sub(mul(b1, L2), mul(mul(bb, s2), R[4])))
                if add(h, mul(dh, (ta-tm, tb-tm)))[1] > 0: ok = False; break
            if not ok: break
        if ok: done += 1; continue
        assert max(yb-ya, tb-ta) > depth, ("failed near y, t =", float(rat(ya)), float(rat(ta)))
        if yb-ya > tb-ta: st += [(ya, ym, ta, tb), (ym, yb, ta, tb)]
        else: st += [(ya, yb, ta, tm), (ya, yb, tm, tb)]
    say(f"  gaps in [{float(t0)}, {float(W.c)}]: {done} boxes proved, {out} boxes outside the domain")
    say(f"  W(0) = {float(rat(W.w[0][0])):.4f}, max W = {float(rat(W.w[W.m][0])):.4f}, W(c) = {float(rat(W.w[-1][0])):.4f}")
    say(f"PROVED: an admissible W exists on [0, {W.c}], so c_2 >= {float(W.c)}")

if __name__ == "__main__":
    if not __debug__: sys.exit("run without -O: the checks are assert statements")
    cert = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "second_certificate.json")))
    lower(cert)
    false = {"W stretched to [0, 3.52] (impossible, since c_2 <= 3.5)": {"knots": [k*352 for k in cert["knots"]], "knot_scale": cert["knot_scale"]*349},
             "alpha = 1.99 (Lemma 14 needs at least 2)": {"alpha": "1.99"},
             "falling slopes times 0.98": {"y_slopes": [int(k*F("0.98")) for k in cert["y_slopes"]]}}
    for name, change in false.items():
        try: lower({**cert, **change}, say=lambda text: None)
        except AssertionError: print("  refused:", name)
        else: sys.exit("ERROR, a false certificate was accepted: " + name)
