"""A rigorous upper bound on power in the two-mode face {1,6} of order 16."""
from fractions import Fraction as F
from itertools import combinations, permutations

from check_certificates import I, cos_at, cos_turns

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


def run():
    basis = [[v for k in (1,6) for v in (cos_at(16,k,j),cos_turns(F(k*j,16)-F(1,4)))]
             for j in range(16)]
    singular = infeasible = accepted = 0
    high = F(0)
    for rest in combinations(range(1,16),3):
        indices = (0,*rest)
        rows = [basis[j] for j in indices]
        den = determinant(rows)
        if den.lo <= 0 <= den.hi:
            assert exact_zero(indices)
            singular += 1
            continue
        numerator = [determinant([[I(-1) if col==n else x for col,x in enumerate(row)]
                                   for row in rows]) for n in range(4)]
        coeff = [v/den if den.lo>0 else (-v)/(-den) for v in numerator]
        if any((1+sum(a*b for a,b in zip(line,coeff))).hi<0 for line in basis):
            infeasible += 1
            continue
        power = sum(a*a for a in coeff)/2
        high = max(high,power.hi)
        assert power.hi < F(293,500)
        accepted += 1
    assert singular+infeasible+accepted==455
    print(f'd=16 quartets=455 singular={singular} infeasible={infeasible} retained={accepted}')
    print(f'largest upper enclosure < {float(high)+1e-11:.11f}; certified bound 293/500')
    t = F(37,100)
    assert t/(1-t)>F(293,500) and t<F(1,2)
    # D^2/d = (5/4)t^2 < (3/2)/(2+cos(2pi/16))^2.
    assert F(5,4)*t*t*(2+cos_at(16,1,1).hi)**2<F(3,2)
    print('target b1=b6=37/200 is DNN, outside CP, inside the single-mode radius')


if __name__=='__main__':
    run()
