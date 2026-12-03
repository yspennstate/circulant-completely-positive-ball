"""Exact supporting segment on the critical dimension-sixteen face."""
from fractions import Fraction as F
from itertools import combinations, permutations

from interval import I, cos_at, cos_turns

ORDER = 16
SIGNS = [(p, (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4)))
         for p in permutations(range(4))]


def determinant(matrix):
    answer = I(0)
    for perm, sign in SIGNS:
        term = I(sign)
        for row,col in enumerate(perm):
            term *= matrix[row][col]
        answer += term
    return answer


def double_basis(j,k,sine):
    # 2 cos(t) = z^k + z^-k, 2 sin(t) = z^-4 (z^k - z^-k).
    shift = -4 if sine else 0
    return ((k*j+shift,1),(-k*j+shift,-1 if sine else 1))


def exact_zero(indices):
    # Integer coefficients of the determinant of twice the design matrix.
    # z^8=-1; 1,z,...,z^7 are independent over Q for a primitive 16th root.
    rows = [[double_basis(j,k,s) for k,s in ((1,False),(1,True),(6,False),(6,True))]
            for j in indices]
    answer = [0]*8
    for perm,sign in SIGNS:
        terms = [(0,sign)]
        for row,col in enumerate(perm):
            terms = [(i+j,a*b) for i,a in terms for j,b in rows[row][col]]
        for exponent,coefficient in terms:
            residue = exponent%16
            answer[residue%8] += coefficient*(1 if residue<8 else -1)
    return not any(answer)


from functools import lru_cache


@lru_cache(None)
def basis():
    return [[v for k in (1,6) for v in (cos_at(16,k,j),cos_turns(F(k*j,16)-F(1,4)))]
            for j in range(16)]


def solve(indices):
    rows=[basis()[j] for j in indices]
    den=determinant(rows)
    if den.lo<=0<=den.hi:
        assert exact_zero(indices)
        return None
    num=[determinant([[I(-1) if col==n else x for col,x in enumerate(row)]
                      for row in rows]) for n in range(4)]
    return [v/den if den.lo>0 else (-v)/(-den) for v in num]


def powers(x):
    p=[(x[i]*x[i]+x[i+1]*x[i+1])/2 for i in (0,2)]
    return [v/(1+sum(p)) for v in p]


@lru_cache(None)
def critical():
    x=solve((0,1,2,3))
    assert all((1+sum(a*b for a,b in zip(basis()[j],x))).lo>0 for j in range(4,16))
    w=powers(x)
    s=1/(2+cos_at(16,2,1))
    n=[s-w[1],w[0]]
    h=s*w[0]
    # G^{-1} has diagonal 6/5 and off diagonal -4/5.
    z=[(6*n[i]-4*n[1-i])/5 for i in (0,1)]
    nz=sum(a*b for a,b in zip(n,z))
    foot=[h*y/nz for y in z]
    radius2=h*h/nz
    assert min(a.lo for a in z)>0 and min((a-h).lo for a in n)>0
    assert 0<foot[0].lo<foot[0].hi<w[0].lo and sum(foot).hi<F(1,2)
    assert F(410945833,10**9)**2<radius2.lo<radius2.hi<F(410945835,10**9)**2
    return w,n,h,radius2


def orbit(indices):
    return {tuple(sorted((s*j+t)%16 for j in indices)) for s in (-1,1) for t in range(16)}


def main():
    assert __debug__
    w,n,h,radius2=critical()
    # Independent reflection-symmetric two-by-two solution, with half angles.
    u,v,c,e=[cos_turns(F(k,32)) for k in (1,3,6,18)]
    negdet=v*c-u*e
    a=(e-c)/negdet
    b=(u-v)/negdet
    denom=2+a*a+b*b
    wr=[a*a/denom,b*b/denom]
    assert all(max(t.lo,y.lo)<=min(t.hi,y.hi) for t,y in zip(w,wr))
    consecutive=orbit((0,1,2,3))
    pure=orbit((0,3,8,11))
    counts=[0]*4
    for tail in combinations(range(1,16),3):
        indices=(0,*tail)
        x=solve(indices)
        if x is None:
            counts[0]+=1
            continue
        if any((1+sum(a*b for a,b in zip(row,x))).hi<0 for row in basis()):
            counts[1]+=1
            continue
        if indices in consecutive or indices in pure:
            counts[2]+=1
            continue
        b=powers(x)
        assert (h-sum(a*v for a,v in zip(n,b))).lo>0,indices
        counts[3]+=1
    assert sum(counts)==455 and min(counts)>0
    print('d=16 independent active-row check: singular, excluded, on supporting line, strictly below:',*counts)
    print('1.643783332 < R_16 < 1.643783340; critical Fourier pairs 1 and 6')


if __name__=='__main__':
    main()
