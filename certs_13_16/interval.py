"""Verify finite circulant ball certificates with rational interval arithmetic."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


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


