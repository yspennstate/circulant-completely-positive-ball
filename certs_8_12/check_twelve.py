"""Directly verify the parity witnesses supplementing the order-twelve certificate."""
from fractions import Fraction as F
from itertools import product

from check_certificates import I,cos_at,cos_turns


def overlap(a,b):
    return a.lo<=b.hi and b.lo<=a.hi


def run():
    d=12
    c=cos_at(12,1,1)
    s=1/(2+c)
    assert F(7,12)>(F(3,2)*s).hi
    assert ((5+c)/10).lo>(F(3,2)*s).hi
    assert F(1,4)>(F(15,8)*s*s).hi
    v=[1+cos_turns(F(j+(j%2==0),12))/c for j in range(12)]
    # Zeros are exact at phases 5pi/6 and 7pi/6.
    for j,x in enumerate(v):
        if (j+(j%2==0))%12 in (5,7):
            assert x.lo<=0<=x.hi
        else:
            assert x.lo>0
    ac=[sum(v[j]*v[(j+k)%12] for j in range(12))/12 for k in range(12)]
    b1,b5=(1+c)/5,(1-c)/5
    for j in range(12):
        expected=F(3,5)+b1*cos_at(12,1,j)+b5*cos_at(12,5,j)
        assert overlap(ac[j]/ac[0],expected)
    total=[0]*12
    for signs in product((-1,1),repeat=6):
        v=[1+x for x in signs]+[1-x for x in signs]
        for k in range(12):
            total[k]+=sum(v[j]*v[(j+k)%12] for j in range(12))
    for j in range(12):
        expected=F(1,2)+sum(cos_at(12,k,j) for k in (1,3,5))/6
        assert overlap(I(F(total[j],total[0])),expected)
    print('d=12 two-mode autocorrelation 12 lags; three-mode autocorrelation 64 factors, 12 lags')
    print('d=12 all three tangent/edge margin inequalities passed by rational enclosures')


if __name__=='__main__':
    run()
