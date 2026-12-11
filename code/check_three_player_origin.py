#!/usr/bin/env python3
"""Exact origin certificate for the three-player example of the paper.

Checks rational derivatives, Goh/stationary rank conditions and the strict
pure-control quadratic forms, from hand-coded gradients and Hessians of the
gain ratios. The short-horizon comparison is analytic; this program does not
sample trajectories or try to optimize a finite game.
"""
from fractions import Fraction as Q

# Each player's own x is its mass in its positive state. Player 1 positive
# in V, players 2/3 in G. The bad-state probability is y, in opposite state.
N = 3
NODES = range(N)
F0 = [Q(3, 10)] * N
ROLE = (0, 1, 1)
GAIN = ((0, 1, 1), (Q(3, 4), 0, 2), (Q(3, 4), 2, 0))
COST_SLOPE = ((0, Q(1, 4), Q(1, 4)),
              (Q(1, 50), 0, Q(1, 20)),
              (Q(1, 50), Q(1, 20), 0))
GAIN_CROSS = (2, 2, 2)
COST_CROSS = (Q(1, 5), 0, 0)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def vadd(u, v):
    return [a+b for a,b in zip(u,v)]


def vsub(u, v):
    return [a-b for a,b in zip(u,v)]


def vmul(c, u):
    return [c*a for a in u]


GRAD = []
HESS = []
FIELDS = []
for i in NODES:
    g = [0]*6
    b = [0]*6
    gj, bj = [], []
    for j in NODES:
        if j == i:
            continue
        # Good numerator increases with the rival's same-state mass, bad
        # cost decreases with the rival's other-state mass.
        u = j + (0 if ROLE[j] == ROLE[i] else N)
        v = j + (N if ROLE[j] == ROLE[i] else 0)
        g[u] = GAIN[i][j]
        b[v] = COST_SLOPE[i][j]
        gj.append(u)
        bj.append(v)
    GRAD.append(vadd(g, vmul(F0[i], b)))
    H = [[g[j]*b[k] + b[j]*g[k] + 2*F0[i]*b[j]*b[k]
          for k in range(6)] for j in range(6)]
    H[gj[0]][gj[1]] += GAIN_CROSS[i]
    H[gj[1]][gj[0]] += GAIN_CROSS[i]
    H[bj[0]][bj[1]] -= F0[i]*COST_CROSS[i]
    H[bj[1]][bj[0]] -= F0[i]*COST_CROSS[i]
    HESS.append(H)
    V = [0]*6
    V[i] = 1
    V[i+N] = F0[i]
    FIELDS.append(V)


def deriv(i, v):
    out = [0]*6
    out[i+N] = dot(GRAD[i], v)
    return out


def second(i, v, w):
    return dot(v, [dot(row,w) for row in HESS[i]])


def pair(i, j):
    # [Vi,Vj] = DVj Vi - DVi Vj.
    return vsub(deriv(j,FIELDS[i]),deriv(i,FIELDS[j]))


def triple(k, i, j):
    # [Vk,[Vi,Vj]] = D[Vi,Vj] Vk - DVk [Vi,Vj].
    out = [0]*6
    out[j+N] += second(j,FIELDS[k],FIELDS[i]) + dot(GRAD[j],deriv(i,FIELDS[k]))
    out[i+N] -= second(i,FIELDS[k],FIELDS[j]) + dot(GRAD[i],deriv(j,FIELDS[k]))
    return vsub(out,deriv(k,pair(i,j)))


def main():
    p_y = [Q(1), Q(125,77), Q(125,77)]
    p = vmul(-F0[0],p_y)+p_y
    assert all(dot(p,x)==0 for x in FIELDS)
    assert all(dot(p,pair(i,j))==0 for i in NODES for j in NODES)
    T = [[[dot(p,triple(k,i,j)) for j in NODES] for i in NODES] for k in NODES]
    def project(k,i,j):
        return sum(k[a]*i[b]*j[c]*T[a][b][c] for a in NODES for b in NODES for c in NODES)
    F = [1,0,0]
    J = [0,Q(1,2),Q(1,2)]
    sF, sJ = project(F,F,J), project(J,F,J)
    assert (sF,sJ)==(Q(-447,1000),Q(112699,616000))
    h0 = sJ/(sJ-sF)
    h = [h0,(1-h0)/2,(1-h0)/2]
    assert h == list(map(Q,("112699/388051","137676/388051","137676/388051")))
    assert project(h,F,J)==0
    W,Z = [1,Q(-1,2),Q(-1,2)], [0,1,-1]
    determinants = []
    print("exact mixed-role origin; p_y =", *(str(v) for v in p_y))
    print("singular controls =", *(str(v) for v in h))
    for k in NODES:
        col = vmul(Q(1,2),h)
        col[k] += 1
        q11,q22 = project(W,col,W),project(Z,col,Z)
        q12 = (project(W,col,Z)+project(Z,col,W))/2
        det = q11*q22-q12*q12
        assert q11>0 and det>0
        assert q11==Q(1164153,1232000)
        print(f"axis {k+1}: q11={q11}; q12={q12}; q22={q22}; det={det}")
        determinants.append(det)
    assert min(determinants)==Q(28841059,8624000000)
    print("PASS: every pure vertex quadratic form is strictly positive")


if __name__ == "__main__":
    main()
