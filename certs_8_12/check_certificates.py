"""Verify finite circulant ball certificates with rational interval arithmetic."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial, gcd
from pathlib import Path
import json


class I:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(hi) if hi is not None else self.lo

    def __add__(self, other):
        other = interval(other)
        return I(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        other = interval(other)
        values = [x*y for x in (self.lo,self.hi) for y in (other.lo,other.hi)]
        return I(min(values),max(values))

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * I(1/other.hi,1/other.lo)

    def __rtruediv__(self, other):
        return interval(other)/self

    __radd__ = __add__
    __rmul__ = __mul__


def interval(x):
    return x if isinstance(x,I) else I(x)


def atan_inverse(q):
    total = sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(30))
    return I(total,total+F(1,61*q**61))


# Machin's identity and alternating remainders give both pi endpoints.
PI = 16*atan_inverse(5)-4*atan_inverse(239)


@lru_cache(None)
def cos_turns(turns):
    turns = (F(turns)+F(1,2))%1-F(1,2)
    mid = turns*(PI.lo+PI.hi)
    value = sum((-1)**j*mid**(2*j)/factorial(2*j) for j in range(17))
    error = abs(mid)**34/factorial(34)+abs(turns)*(PI.hi-PI.lo)
    scale = 10**13
    # Outward integer rounding limits the size of later fraction denominators.
    return I(F((scale*(value-error))//1,scale),F(-((-scale*(value+error))//1),scale))


def cos_at(d, k, j):
    return cos_turns(F(k*j,d))


def powers(d, support, recipe, dc):
    zero = [I(0) for k in range(d//2)]
    mult = lambda k: 1 if 2*k == d else 2
    if recipe == 'endpoint':
        k, = support
        zero[k-1] = I(F(1,2)) if 2*k == d else 1/(2+cos_turns(F(gcd(d,k),d)))
        return zero
    if recipe == 'parity':
        k, alt = support
        assert 2*alt==d and gcd(k,d)==1
        h = (1-cos_at(d,1,1))/2
        energy = (1-h)*(1-h)+F(1,2)+h*h
        zero[k-1],zero[alt-1] = F(1,2)/energy,h*h/energy
        return zero
    if isinstance(recipe,dict):
        coeff = iter(recipe['coeff'])
        wave = [I(dc) for j in range(d)]
        for k in support:
            a = next(coeff)
            b = 0 if 2*k==d else next(coeff)
            for j in range(d):
                wave[j] += a*cos_at(d,k,j)+b*cos_turns(F(k*j,d)-F(1,4))
            zero[k-1] = I(F(a*a+b*b,mult(k)))
        assert list(coeff)==[] and min(x.lo for x in wave)>0
        mass = dc**2
    else:
        mass = F(dc,1000)**2
        for j in range(d):
            wave = F(dc,1000)+sum(mult(k)*cos_at(d,k,j-u) for u in recipe for k in support)
            assert wave.lo>0
        for k in support:
            zero[k-1] = mult(k)*sum(cos_at(d,k,u-v) for u in recipe for v in recipe)
    energy = mass+sum(zero)
    return [x/energy for x in zero]


def verify(path, excluded=()):
    total_faces = total_factors = 0
    for dimension, faces in json.loads(Path(path).read_text()).items():
        d = int(dimension)
        modes = tuple(range(1,d//2+1))
        expected = {','.join(map(str,face)) for r in range(2,len(modes)+1)
                    for face in combinations(modes,r)}
        assert expected-set(excluded) == set(faces), (d, expected-set(faces))
        margin = None
        count = 0
        for face,certificate in faces.items():
            support = set(map(int,face.split(',')))
            b = [I(0) for k in modes]
            assert sum(row[0] for row in certificate)==1000000
            for weight,sub,recipe,dc in certificate:
                assert weight>=0 and set(sub)<=support
                part = powers(d,sub,recipe,dc)
                b = [x+F(weight,1000000)*y for x,y in zip(b,part)]
                count += 1
            total = sum(b)
            for k in support:
                assert b[k-1].lo>0
                m = 1 if 2*k==d else 2
                v = (total+b[k-1]/m)*(2+cos_at(d,1,1))
                gap = v.lo**2-F(3,2)*(1+F(1,m))
                assert gap > 0,(d,face,k)
                margin = gap if margin is None else min(margin,gap)
        print(f'd={d} faces={len(faces)} factor terms={count} squared-test margin > {float(margin)*0.99999:.7g}')
        total_faces += len(faces)
        total_factors += count
    print(f'verified {total_faces} nonsingleton faces and {total_factors} factor terms')


if __name__=='__main__':
    verify(Path(__file__).with_name('certificates.json'))
    print('partial d=12, explicitly excluding (1,5) and (1,3,5)')
    verify(Path(__file__).with_name('partial_dimension_12.json'), {'1,5','1,3,5'})
