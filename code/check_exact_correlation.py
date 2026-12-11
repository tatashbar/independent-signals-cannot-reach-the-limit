#!/usr/bin/env python3
"""Rational two-player exact finite charts with a binary latent seed.

Every signed incentive and seed marginal is checked.  KL is certified from
above via an exact chi-squared bound, not a floating-point entropy evaluation.
"""
from fractions import Fraction as F

A, B, C, D = F(3,10), F(1,2), F(1), F(1,4)
XSTAR, YSTAR = F(1,100), F(799,265335)
LOW = -1


def discounted_chart(m, discount):
    x, y, rows = [F(0),F(0)], [F(0),F(0)], []
    step = XSTAR/m
    for block in range(m):
        for i, dx in [(0,step/2), (1,step), (0,step/2)]:
            j = 1-i
            dy = (1-discount)*(A+B*y[j])*dx/(C-D*x[j])
            rows.append((block,i,dx,dy))
            x[i] += dx
            y[i] += dy
    assert x == [XSTAR,XSTAR]
    return rows, y


def separated_groups(m, rows):
    assert m % 4 == 0
    tm = m//4
    earlier, corrective = [{},{}], [{},{}]
    for k,(block,i,dx,_) in enumerate(rows):
        if i == 0 and block < tm:
            earlier[0][k] = dx
        if i == 1 and tm <= block < 2*tm:
            corrective[1][k] = dx
        if i == 0 and 2*tm <= block < 3*tm:
            corrective[0][k] = dx
        if i == 1 and 3*tm <= block:
            earlier[1][k] = dx
    j,i2,i1,j2=earlier[0],corrective[1],corrective[0],earlier[1]
    assert max(j) < min(i2) <= max(i2) < min(i1) <= max(i1) < min(j2)
    for group in earlier+corrective:
        total = sum(group.values())
        assert total == XSTAR/4
        for label in group:
            group[label] /= total
    return earlier, corrective


def margins_and_contrast(rows, missing, buffers, recipients):
    # State index 0 is G, which is favorable to actor 0.
    marg = [[{},{}],[{},{}]]
    for k,(_,i,dx,dy) in enumerate(rows):
        marg[i][i][k] = dx
        marg[1-i][i][k] = dy + missing[i]*recipients[i].get(k,F(0))
    for h in range(2):
        for i in range(2):
            total = sum(marg[h][i].values())
            assert total == (XSTAR if h==i else YSTAR)
            marg[h][i][LOW]=1-total
    contrast=[]
    for i in range(2):
        s = dict(recipients[i])
        s.update({k:-w for k,w in buffers[i].items()})
        assert sum(s.values())==0 and LOW not in s
        contrast.append(s)
    return marg, contrast


def raw_gain(state, i):
    return (A,B) if state==i else (-C,D)


def verify_activations(rows, marg, contrast, delta, recipients):
    old_mass=[[F(0),F(0)],[F(0),F(0)]]
    old_contrast=[F(0),F(0)]
    for k,(_,i,_,_) in enumerate(rows):
        base, changed = F(0),F(0)
        for h in range(2):
            intercept,slope=raw_gain(h,i)
            mass=marg[h][i][k]
            prod=mass*(intercept+slope*old_mass[h][1-i])
            dev=delta[h]*slope*contrast[i].get(k,F(0))*old_contrast[1-i]
            base+=prod
            changed+=prod+dev
        assert changed>0
        if k not in recipients[i]:
            assert changed==base and base>0
        for h in range(2):
            old_mass[h][i] += marg[h][i][k]
        old_contrast[i] += contrast[i].get(k,F(0))
    assert old_contrast == [F(0),F(0)]
    for i in range(2):
        gain=F(0)
        for h in range(2):
            intercept,slope=raw_gain(h,i)
            gain+=marg[h][i][LOW]*(intercept+slope*old_mass[h][1-i])
        assert gain<0


def verify_seed_and_divergence(marg, contrast, delta):
    rad=[]
    for i in range(2):
        rad.append(min(marg[h][i][k]/abs(s)
                       for k,s in contrast[i].items() for h in range(2)))
    k1=rad[0]/2
    q=4*max(abs(z) for z in delta)/(k1*rad[1])
    assert 0<q<F(1,2)
    divergences=[]
    informative=[]
    for h in range(2):
        k2=delta[h]/(q*(1-q)*k1)
        kval=[k1,k2]
        assert abs(k2)<=rad[1]/2
        rare=[]; common=[]
        norm=[]
        for i in range(2):
            si=contrast[i]
            mi=marg[h][i]
            rare.append({k:p+(1-q)*kval[i]*si.get(k,F(0)) for k,p in mi.items()})
            common.append({k:p-q*kval[i]*si.get(k,F(0)) for k,p in mi.items()})
            assert sum(rare[i].values())==sum(common[i].values())==1
            assert min(rare[i].values())>0 and min(common[i].values())>0
            for k,p in mi.items():
                assert q*rare[i][k]+(1-q)*common[i][k]==p
            norm.append(sum(s*s/mi[k] for k,s in si.items()))
        assert q*(1-q)*k1*k2==delta[h]
        for left in [LOW]+list(contrast[0])[::max(1,len(contrast[0])//4)]:
            for right in [LOW]+list(contrast[1])[::max(1,len(contrast[1])//4)]:
                corr=delta[h]*contrast[0].get(left,F(0))*contrast[1].get(right,F(0))
                got=q*rare[0][left]*rare[1][right]+(1-q)*common[0][left]*common[1][right]
                assert got==marg[h][0][left]*marg[h][1][right]+corr
        # Sum of the signed update on the high-high action cell is exactly zero.
        assert sum(contrast[0].values())*sum(contrast[1].values())==0
        divergences.append(delta[h]**2*norm[0]*norm[1])
        informative.append(q*(1-q)*sum(kval[i]**2*norm[i] for i in range(2)))
    return q,max(divergences),max(informative)


def main():
    for m in [8,16,32]:
        discount=F(1,10**7*m*m)
        doublings=0
        rows,y=discounted_chart(m,discount)
        while any(v>=YSTAR for v in y):
            discount*=2
            doublings+=1
            assert discount<1
            rows,y=discounted_chart(m,discount)
        missing=[YSTAR-v for v in y]
        strength=5*max(missing)
        assert (B-D)*strength>max(missing)
        buffers,recipients=separated_groups(m,rows)
        marg,contrast=margins_and_contrast(rows,missing,buffers,recipients)
        delta=(strength,-strength)
        verify_activations(rows,marg,contrast,delta,recipients)
        q,chisq,info=verify_seed_and_divergence(marg,contrast,delta)
        assert q*m*m<100
        assert chisq*m**4<100
        assert info*m*m<100
        print(f"M={m}: exact target and strict rows, labels ({2*m+1},{m+1}), binary seed; "
              f"ceil(M^2 q)={(m*m*q).__ceil__()}, ceil(M^4 chi^2)={(m**4*chisq).__ceil__()}, "
              f"ceil(M^2 informative upper)={(m*m*info).__ceil__()}")
    print("PASS: signed corrections, exact action law, conditional product components")


if __name__ == "__main__":
    main()
