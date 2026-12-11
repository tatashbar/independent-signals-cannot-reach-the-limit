#!/usr/bin/env python3
"""Exact algebraic checks for the three-player product-signal example.

Derives the origin brackets a second way, via truncated rational polynomial
jets, without sharing code with check_three_player_origin.py. Checks the palindrome's exact principal iterated integrals and the
linear-axis energy identity. No positive time interval, actual strategy
error, or global comparison is certified by numerical calculation.
"""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict

N=6
O=(0,)*N


class Jet:
    """Rational Taylor algebra retaining ordinary monomials of degree ≤2."""
    def __init__(self, value):
        self.p=dict(value) if isinstance(value,dict) else ({O:Q(value)} if value else {})
    def __add__(self,other):
        other=other if isinstance(other,Jet) else Jet(other)
        result=defaultdict(Q,self.p)
        for m,c in other.p.items():
            result[m]+=c
        return Jet({m:c for m,c in result.items() if c})
    __radd__=__add__
    def __neg__(self):
        return Jet({m:-c for m,c in self.p.items()})
    def __sub__(self,other):
        return self + -asjet(other)
    def __rsub__(self,other):
        return asjet(other) + -self
    def __mul__(self,other):
        other=asjet(other)
        result=defaultdict(Q)
        for a,x in self.p.items():
            for b,y in other.p.items():
                c=tuple(i+j for i,j in zip(a,b))
                if sum(c)<=2:
                    result[c]+=x*y
        return Jet({m:c for m,c in result.items() if c})
    __rmul__=__mul__
    def __truediv__(self,other):
        other=asjet(other)
        constant=other.val()
        assert constant
        d=(other-constant)*(1/constant)
        return self*(1-d+d*d)*(1/constant)
    def diff(self,j):
        out={}
        for m,c in self.p.items():
            if m[j]:
                b=list(m); b[j]-=1
                out[tuple(b)]=c*m[j]
        return Jet(out)
    def val(self):
        return self.p.get(O,Q(0))


def asjet(v):
    return v if isinstance(v,Jet) else Jet(v)


def vsum(a,b):
    return tuple(i+j for i,j in zip(a,b))


def smul(k,a):
    return tuple(k*i for i in a)


def br(a,b):
    return tuple(sum((b[i].diff(j)*a[j]-a[i].diff(j)*b[j]
                      for j in range(N)),Jet(0)) for i in range(N))


def brackets():
    a=[]
    for j in range(N):
        m=[0]*N; m[j]=1
        a.append(Jet({tuple(m):Q(1)}))
    x1,x2,x3,y1,y2,y3=a
    f=((Q(3,10)+y2+y3+2*y2*y3)/(1-(x2+x3)/4+x2*x3/5),
       (Q(3,10)+Q(3,4)*y1+2*x3+2*y1*x3)/(1-x1/50-y3/20),
       (Q(3,10)+Q(3,4)*y1+2*x2+2*y1*x2)/(1-x1/50-y2/20))
    V=[]
    for i in range(3):
        v=[Jet(0) for _ in a]
        v[i]=Jet(1)
        v[i+3]=f[i]
        V.append(tuple(v))
    p=(0,0,0,Q(1),Q(125,77),Q(125,77))
    obj=lambda w:sum(x*y.val() for x,y in zip(p,w))
    J=smul(Q(1,2),vsum(V[1],V[2]))
    assert obj(br(V[0],J))==obj(br(V[1],V[2]))==0
    SF=obj(br(V[0],br(V[0],J)))
    SJ=obj(br(J,br(V[0],J)))
    assert (SF,SJ)==(Q(-447,1000),Q(112699,616000))
    u=SJ/(SJ-SF)
    assert u==Q(112699,388051)
    h=(u,(1-u)/2,(1-u)/2)
    F=vsum(smul(u,V[0]),smul(1-u,J))
    W=vsum(V[0],smul(-1,J)); Z=vsum(V[1],smul(-1,V[2]))
    print("initial singular shares:", ", ".join(map(str,h)))
    for k,A in enumerate(V):
        B=vsum(A,smul(Q(1,2),F))
        z=lambda w:obj(br(w,br(B,w)))
        a,b=z(W),z(Z)
        c=(z(vsum(W,Z))-a-b)/2
        det=a*b-c*c
        assert a==Q(1164153,1232000)
        assert b==(Q(27011551191,10865428000) if k==0 else Q(3425035309,10865428000))
        assert c==(Q(0) if k==0 else (-1)**k*Q(30391,56000))
        assert det==(Q(81034653573,34496000000) if k==0 else Q(28841059,8624000000))
        assert a>0 and det>0
        print(f"pure control {k+1}: diagonals {a}, {b}; off-diagonal {c}; determinant {det}")
    return h


def moments(stages):
    """Earlier-j, later-i iterated control integrals for a pure schedule."""
    totals=[Q(0)]*3
    out=[[Q(0) for _ in totals] for _ in totals]
    for i,t in stages:
        for j,total in enumerate(totals):
            out[i][j]+=t*total
        out[i][i]+=t*t/2
        totals[i]+=t
    return tuple(totals),out


def splitting(h):
    # Test the singular shares as well as a nonsymmetric block.
    for a in (h,tuple(map(Q,('1/11','2/11','4/11')))):
        seq=((0,a[0]/2),(1,a[1]/2),(2,a[2]),(1,a[1]/2),(0,a[0]/2))
        total,m=moments(seq)
        assert total==a
        assert all(m[i][j]==a[i]*a[j]/2 for i,j in product(range(3),repeat=2))
        nonpal=((0,a[0]),(1,a[1]),(2,a[2]))
        assert moments(nonpal)[1]!=m
    print("palindromic blocks: exact first and all ordered second integrals; nonsymmetric control differs")


def energy():
    # Exact identity for the straight-line extremal on an interval, with
    # arbitrary start value b and lower absolute slope c. General varying
    # slopes are treated by the covariance inequality in the proof.
    c=Q(7,13)
    for length,b in product((Q(1,8),Q(3,5),Q(13,4)),
                            (Q(-3),Q(0),Q(9,7))):
        integral=b*b*length-b*c*length**2+c*c*length**3/3
        lower=c*c*length**3/12
        assert integral-lower==length*(b-c*length/2)**2
    lengths=tuple(map(Q,('1/16','5/16','1/8','1/2')))
    assert sum(t**3 for t in lengths)>=sum(lengths)**3/len(lengths)**2
    print("pure-axis linear extremal: exact c^2*l^3/12 identity and cubic aggregation control")


def main():
    splitting(brackets())
    energy()


if __name__=="__main__":
    main()
