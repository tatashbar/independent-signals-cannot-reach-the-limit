#!/usr/bin/env python3
"""Integer interval enclosure of the maximum of the tight public family.

The same computation as check_integer_intervals.cpp, line by line, with Python
integers in place of int64 and __int128. Every number is an integer multiple of
1/Q with Q = 2^50; floor and ceiling divisions are exact, so every interval is
rounded outward. No floating point is used.

The program evaluates the closed form of the tight family of the paper (a pure
leg of actor i, a tight hold, a pure leg of actor j) over the posterior odds r in
[1, 4] and the first-leg factor alpha in [3/4, 1], for the four topologies, with
first-order interval differentiation and centered forms, and checks the witness
r = 3.12882, alpha = 0.83111124.

Besides the range checks of the C++ program (endpoints below 2^61 in magnitude,
quotients below 2^62), it asserts that every endpoint product is below 2^122 in
magnitude, which is the range the C++ program needs for __int128. Its first six
output lines are the six lines of the output file that came with the C++
program; a seventh line says what the upper bound covers. Run time about 40
seconds.
"""
import sys

Q = 1 << 50
LIM = 1 << 61


def fl(x, y):
    assert y > 0
    a = x // y
    assert -(1 << 62) < a < (1 << 62)
    return a


def ce(x, y):
    return -fl(-x, y)


class I:
    """Closed interval [l/Q, h/Q] with integer endpoints."""
    __slots__ = ('l', 'h')

    def __init__(self, l=0, h=0):
        assert l <= h and l > -LIM and h < LIM, (l, h)
        self.l, self.h = l, h

    @staticmethod
    def rat(a, b=1):
        return I(fl(a * Q, b), ce(a * Q, b))

    def __add__(s, o):
        if isinstance(o, D):
            return D(s) + o
        return I(s.l + o.l, s.h + o.h)

    def __sub__(s, o):
        if isinstance(o, D):
            return D(s) - o
        return I(s.l - o.h, s.h - o.l)

    def __mul__(s, o):
        if isinstance(o, D):
            return D(s) * o
        ps = [s.l * o.l, s.l * o.h, s.h * o.l, s.h * o.h]
        assert max(abs(v) for v in ps) < (1 << 122)
        return I(fl(min(ps), Q), ce(max(ps), Q))

    def __truediv__(s, o):
        if isinstance(o, D):
            return D(s) / o
        assert o.l > 0
        return s * I(fl(Q * Q, o.h), ce(Q * Q, o.l))


def log_unit_p(t):
    """log(t/Q) for t/Q in [3/4, 1]: -2 sum_{k=0}^{12} z^(2k+1)/(2k+1), z = (1-t)/(1+t)."""
    assert 3 * Q // 4 <= t <= Q
    one = I.rat(1)
    z = (one - I(t, t)) / (one + I(t, t))
    z2 = z * z
    p = z
    sm = z
    for k in range(1, 13):
        p = p * z2
        sm = sm + p / I.rat(2 * k + 1)
    return I.rat(0) - I.rat(2) * sm - I(0, 1)


def log_unit(a):
    return I(log_unit_p(a.l).l, log_unit_p(a.h).h)


def exp_p(t):
    """exp(t/Q) for |t/Q| <= 16: Taylor degree 22 at t/16, then four squarings."""
    assert -16 * Q <= t <= 16 * Q
    T = I(t, t) / I.rat(16)
    term = I.rat(1)
    sm = term
    for k in range(1, 23):
        term = term * T / I.rat(k)
        sm = sm + term
    sm = sm + I(-1, 1)
    for _ in range(4):
        sm = sm * sm
    return sm


def ex(a):
    return I(exp_p(a.l).l, exp_p(a.h).h)


class D:
    """First-order interval differentiation in (r, alpha)."""
    __slots__ = ('a', 'r', 'f')

    def __init__(self, x, y=None, z=None):
        self.a = x
        self.r = y if y is not None else I()
        self.f = z if z is not None else I()

    @staticmethod
    def w(o):
        return o if isinstance(o, D) else D(o)

    def __add__(x, y):
        y = D.w(y)
        return D(x.a + y.a, x.r + y.r, x.f + y.f)

    def __radd__(x, y):
        return D.w(y) + x

    def __sub__(x, y):
        y = D.w(y)
        return D(x.a - y.a, x.r - y.r, x.f - y.f)

    def __rsub__(x, y):
        return D.w(y) - x

    def __mul__(x, y):
        y = D.w(y)
        return D(x.a * y.a, x.r * y.a + x.a * y.r, x.f * y.a + x.a * y.f)

    def __rmul__(x, y):
        return D.w(y) * x

    def __truediv__(x, y):
        y = D.w(y)
        p = x.a / y.a
        return D(p, (x.r - p * y.r) / y.a, (x.f - p * y.f) / y.a)

    def __rtruediv__(x, y):
        return D.w(y) / x


def lg(x):
    return D(log_unit(x.a), x.r / x.a, x.f / x.a)


def expd(x):
    z = ex(x.a)
    return D(z, z * x.r, z * x.f)


def ev(R, f, i, j, logg, expp, isD):
    """Closed form of the tight family; i, j = 0 or 1 for actors 1 or 2."""
    cv = (lambda v: D(v)) if isD else (lambda v: v)
    a = cv(I.rat(3, 10))
    s = cv(I.rat(0) - log_unit(I.rat(3, 4)))
    one, two, three, cap = cv(I.rat(1)), cv(I.rat(2)), cv(I.rat(3)), cv(I.rat(3, 5))
    u = a * f if i == 0 else a + two * a / R * (one - f)
    v = a * f / R if i == 1 else a / R + two * a * (one - f)
    t1 = s + logg(f) if i == 0 else s
    t2 = s + logg(f) if i == 1 else s
    A = v / (two * u + v)
    B = u / (u + two * v)
    Lft = t1 if j == 1 else t2
    E = (B / A) * Lft - t2 if j == 1 else (A / B) * Lft - t1
    H = expp(three * (B if j == 1 else A) * Lft)
    g = expp(E)
    U = H * (u + two * (one - g) * v if j == 1 else g * u)
    V = H * (v + two * (one - g) * u if j == 0 else g * v)
    return dict(U=U, V=V, F=one + R / (one + R) * (U + V), E=E, C=R * V - cap)


def centered(x, m, r, f, mr, mf):
    return m.a + x.r * I(r.l - mr, r.h - mr) + x.f * I(f.l - mf, f.h - mf)


def main():
    cap = I.rat(3, 5)
    ub = I.rat(140434902, 100000000)
    lb = I.rat(140434901, 100000000)
    w = ev(I.rat(312882, 100000), I.rat(83111124, 100000000), 0, 1, log_unit, ex, False)
    assert w['C'].h < 0 and w['U'].h < cap.l and w['E'].h < 0 and w['F'].l > lb.h
    print("witness passes all exact outward tests")
    for i in range(2):
        for j in range(2):
            todo = []
            for k in range(16):
                for l in range(16):
                    todo.append((I(Q + 3 * Q * k // 16, Q + 3 * Q * (k + 1) // 16),
                                 I(3 * Q // 4 + Q * l // 64, 3 * Q // 4 + Q * (l + 1) // 64)))
            n = keep = maxn = 0
            while todo:
                br, bf = todo.pop()
                n += 1
                maxn = max(maxn, len(todo))
                o = ev(br, bf, i, j, log_unit, ex, False)
                if o['U'].l > cap.h or o['C'].l > 0 or o['E'].l > 0 or o['F'].h < ub.l:
                    continue
                mr = (br.l + br.h) // 2
                mf = (bf.l + bf.h) // 2
                mid = ev(D(I(mr, mr)), D(I(mf, mf)), i, j, lg, expd, True)
                dd = ev(D(br, I.rat(1), I.rat(0)), D(bf, I.rat(0), I.rat(1)), i, j, lg, expd, True)
                if (centered(dd['C'], mid['C'], br, bf, mr, mf).l > 0 or
                        centered(dd['U'], mid['U'], br, bf, mr, mf).l > cap.h or
                        centered(dd['E'], mid['E'], br, bf, mr, mf).l > 0):
                    continue
                if centered(dd['F'], mid['F'], br, bf, mr, mf).h < ub.l:
                    continue
                lam = D(I.rat(1, 64))
                if centered(dd['F'] - lam * dd['C'], mid['F'] - lam * mid['C'], br, bf, mr, mf).h < ub.l:
                    continue
                keep += 1
                if br.h - br.l >= 12 * (bf.h - bf.l):
                    assert br.l < mr < br.h
                    todo.append((I(br.l, mr), bf))
                    todo.append((I(mr, br.h), bf))
                else:
                    assert bf.l < mf < bf.h
                    todo.append((br, I(bf.l, mf)))
                    todo.append((br, I(mf, bf.h)))
            print(f"topology {i+1}{j+1}: {n} boxes, {keep} subdivisions, maximum frontier {maxn}")
            sys.stdout.flush()
    print("certified 1.40434901 < public supremum < 1.40434902")
    print("note: the upper bound is certified for the tight family; it bounds the public supremum under Claim R of the paper")


if __name__ == "__main__":
    main()
