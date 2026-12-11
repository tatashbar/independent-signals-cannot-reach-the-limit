"""Exact two-player signal charts; verifies the smallest-equilibrium outcome.

The rational target, the three-label correlated chart, and five finite product
designs with n = 1, 2, 4, 8, 16 palindromic cells. The product designs discount
the funding conversion by 1 - 1/(10^4 n^2); the paper's text uses
1 - 1/(n^2 + 1). Any discount 1 - Theta(n^-2) gives the same order of error.
"""
from fractions import Fraction as F
from itertools import product

A, B, D = F(3, 10), F(1, 2), F(1, 4)
X = F(1, 100)
Y = A * ((1 - D * X) ** -2 - 1) / B
assert Y == F(799, 265335)


def gain(i, state, other_high):
    return A + B * other_high if i == state else -1 + D * other_high


def target(state):
    p = (X, Y) if state == 0 else (Y, X)
    return {
        a: (p[0] if a[0] else 1 - p[0]) * (p[1] if a[1] else 1 - p[1])
        for a in product((0, 1), repeat=2)
    }


def least(laws):
    assert all(sum(law.values()) == 1 and min(law.values()) >= 0 for law in laws)
    highs = [set(), set()]
    labels = [set(t[i] for law in laws for t, m in law.items() if m) for i in (0, 1)]
    while True:
        prev = [h.copy() for h in highs]
        for i in (0, 1):
            scores = {label: F(0) for label in labels[i] - prev[i]}
            for state, law in enumerate(laws):
                for t, m in law.items():
                    if t[i] in scores:
                        scores[t[i]] += m * gain(i, state, t[1-i] in prev[1-i])
            highs[i].update(label for label, score in scores.items() if score > 0)
        if prev == highs:
            break
    outcomes = []
    for law in laws:
        result = {a: F(0) for a in product((0, 1), repeat=2)}
        for t, m in law.items():
            result[tuple(int(t[i] in highs[i]) for i in (0, 1))] += m
        outcomes.append(result)
    return tuple(outcomes), highs


def correlated():
    q = X * Y
    h = (Y - q) / 2
    margin = A * X + B * q - Y
    g1 = (h + q + margin / 2) / A
    g2 = X - q - g1
    assert min(h, margin, g1, g2) > 0
    assert A*g1 - h - q == A*g2 + (A+B)*q - h == margin/2
    favorable_then_costly = {
        (0, 0): (1-X) * (1-Y), (1, 0): g1, (2, 0): g2,
        (0, 1): h, (0, 2): h, (2, 1): q,
    }
    laws = (favorable_then_costly, {(b, a): w for (a, b), w in favorable_then_costly.items()})
    out, highs = least(laws)
    assert highs == [{1, 2}, {1, 2}]
    assert out == (target(0), target(1))
    return margin


def independent(blocks):
    x = [F(0), F(0)]
    y = [F(0), F(0)]
    sources = [[], []]
    discount = 1 - F(1, 10000 * blocks * blocks)
    for _ in range(blocks):
        for i, dx in ((0, X/(2*blocks)), (1, X/blocks), (0, X/(2*blocks))):
            j = 1-i
            dy = discount * dx * (A + B*y[j]) / (1-D*x[j])
            assert dx * (A+B*y[j]) - dy*(1-D*x[j]) > 0
            x[i] += dx
            y[i] += dy
            sources[i].append((dx, dy))
    assert x == [X, X]
    laws = []
    for s in (0, 1):
        mass = []
        for i in (0, 1):
            positive = [pair[0 if i == s else 1] for pair in sources[i]]
            mass.append([1-sum(positive)] + positive)
        laws.append({(i, j): u*v for i, u in enumerate(mass[0]) for j, v in enumerate(mass[1])})
    out, highs = least(laws)
    assert all(0 not in highs[i] and len(highs[i]) == len(sources[i]) for i in (0, 1))
    err = max(sum(abs(out[s][a]-target(s)[a]) for a in target(s))/2 for s in (0, 1))
    return err


print(f"Exact target: favorable {X}, costly {Y}")
print(f"Exact correlated design: 3 labels per player; pooled high slack {correlated()/2}")
errors = []
for n in (1, 2, 4, 8, 16):
    err = independent(n)
    assert err > 0
    assert F(1, 10**8) < n*n*err < F(1, 10**5)
    if errors:
        assert F(3) < errors[-1] / err < F(5)
    errors.append(err)
    print(f"{n:2d} palindromes: scaled TV error {float(n*n*err):.6e} (exact rational checks)")
print("PASS")
