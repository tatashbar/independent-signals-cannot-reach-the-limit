"""Exact two-label public-bit example of the paper (rational game, x = 1/100).

Checks every number of the paragraph "Exact two-label check": the tight masses,
the averaged unfavorable mass, the common factor 79900/79933, the strict high
numerators, the strict low rows and the exact mixed full laws. It does not test
the general public-bit proposition, which rests on its proof.
"""
from fractions import Fraction as F

a, b, c, d = F(3, 10), F(1, 2), F(1), F(1, 4)
x, R, p = F(1, 100), F(2), F(2, 3)
q = 1 - p
target = (a / b) * ((c / (c - d*x)) ** int(b / d) - 1)
t1 = x * R*a/c
t2 = x*(a + b*t1)/(R*(c - d*x))
ybar = q*t1 + p*t2
lam = target/ybar
assert (target, t1, t2, ybar, ybar-target, lam) == (
    F(799,265335), F(3,500), F(101,66500), F(601,199500), F(11,8844500), F(79900,79933)
)
y1, y2 = lam*t1, lam*t2
assert q*y1 + p*y2 == target
assert R*x*a - c*y1 == F(99,39966500)
assert x*(a+b*y1)/R - (c-d*x)*y2 == F(99,159866000)
assert R*(1-x)*(a+b*y2) < (1-y1)*(c-d*x)
assert (1-x)*(a+b*y1)/R < (1-y2)*(c-d*x)
def product(m1, m2):
    return ((1-m1)*(1-m2), m1*(1-m2), (1-m1)*m2, m1*m2)
assert tuple(p*u+q*v for u,v in zip(product(x,y2), product(x,y1))) == product(x,target)
assert tuple(q*u+p*v for u,v in zip(product(y1,x), product(y2,x))) == product(target,x)
print("PASS: public Bayes plausibility; strict planned highs and terminal lows; exact full state-action laws")

