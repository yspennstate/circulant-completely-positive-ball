"""Exact certificate check. Run with normal Python assertions enabled."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd
from pathlib import Path
import json
from interval import I, cos_turns
from check_16 import critical


def mult(d,k):
    return 1 if 2*k==d else 2


@lru_cache(None)
def generator(d,sub,coeff):
    v=[I(0) for _ in range(d//2)]
    assert tuple(sorted(set(sub)))==sub and all(1<=k<=d//2 for k in sub)
    if coeff=='axis':
        k,=sub
        v[k-1]=I(F(1,2)) if 2*k==d else 1/(2+cos_turns(F(gcd(k,d),d)))
    else:
        it=iter(coeff)
        wave=[I(100020) for _ in range(d)]
        for k in sub:
            a=next(it)
            b=next(it) if mult(d,k)==2 else 0
            v[k-1]=I(F(a*a+b*b,mult(d,k)))
            for j in range(d):
                wave[j]+=a*cos_turns(F(k*j,d))+b*cos_turns(F(k*j,d)-F(1,4))
        assert not list(it) and min(x.lo for x in wave)>=0
        total=100020**2+sum(v)
        v=[x/total for x in v]
    return v


def point(d,face,recipe):
    sub,coeff=recipe
    assert set(sub)<=set(face)
    if coeff=='consecutive':
        assert d==16 and face==(1,6) and sub==[1,6]
        return critical()[0]
    v=generator(d,tuple(sub),coeff if coeff=='axis' else tuple(coeff))
    return [v[k-1] for k in face]


def metric(d,face,x,y):
    return sum(x)*sum(y)+sum(a*b/mult(d,k) for k,a,b in zip(face,x,y))


def det(rows):
    n=len(rows)
    out=I(0)
    for p in permutations(range(n)):
        term=I((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
        for i,k in enumerate(p):
            term*=rows[i][k]
        out+=term
    return out


def test(d,face,x,z,recipe=None):
    assert min(z)>=0 and max(z)>0
    z=list(map(F,z))
    # A singleton evaluated at its own tangent has its exact one-mode radius.
    if d!=16 and recipe is not None and recipe[1]=='axis' and sum(t>0 for t in z)==1:
        k,=recipe[0]
        if z[face.index(k)]>0:
            if mult(d,k)==1:
                assert (2+cos_turns(F(1,d))).lo**2>=3
            return
    if d==16:
        left=metric(d,face,x,z)
        assert left.lo>0 and left.lo**2>=critical()[3].hi*metric(d,face,z,z),(face,z)
        return
    left=metric(d,face,x,z)*(2+cos_turns(F(1,d)))
    assert left.lo>0 and left.lo**2>=F(3,2)*metric(d,face,z,z),(d,face,z,recipe)


def patch(d,face,entry):
    recipes=entry['generators']
    points=[point(d,face,r) for r in recipes]
    chain=Counter()
    for idx,z in entry['cells']:
        assert len(idx)==len(face) and len(set(idx))==len(idx)
        assert det([points[i] for i in idx]).lo>0
        if z=='critical':
            assert d==16 and face==(1,6)
            assert [recipes[i] for i in idx]==[[[1,6],'consecutive'],[[6],'axis']]
            critical()
        else:
            assert len(z)==len(face)
            for i in idx:
                test(d,face,points[i],z,recipes[i])
        for j in range(len(idx)):
            sub=idx[:j]+idx[j+1:]
            sign=(-1)**(j+sum(a>b for a,b in combinations(sub,2)))
            chain[tuple(sorted(sub))]+=sign
    support=[{j for j,p in enumerate(v) if p.hi>0} for v in points]
    if len(face)==2:
        boundary=Counter()
        for (i,),v in chain.items():
            if v:
                assert len(support[i])==1
                boundary[next(iter(support[i]))]+=v
        assert dict(boundary)=={0:-1,1:1}
    else:
        assert len(face)==3
        boundaries=[Counter() for _ in face]
        for (i,j),v in chain.items():
            if not v:
                continue
            missing=set(range(3))-support[i]-support[j]
            assert len(missing)==1
            side,=missing
            # All these oriented edges lie on the corresponding side. Checking
            # their endpoints determines their full signed chain on an interval.
            boundaries[side][i]-=v
            boundaries[side][j]+=v
        for side,endpoints in enumerate(boundaries):
            by_axis=Counter()
            for i,v in endpoints.items():
                if v:
                    assert len(support[i])==1
                    by_axis[next(iter(support[i]))]+=v
            j,k=[a for a in range(3) if a!=side]
            assert dict(by_axis)=={j:-(-1)**side,k:(-1)**side}


def main():
    assert __debug__
    data=json.loads(Path(__file__).with_name('certificates.json').read_text())
    assert set(data)=={'13','14','15','16'}
    for ds, entries in data.items():
        d=int(ds)
        modes=range(1,d//2+1)
        faces=[f for t in range(2,len(modes)+1) for f in combinations(modes,t)]
        def rep(f):
            return min(tuple(sorted(min(k*u%d,-k*u%d) for k in f))
                       for u in range(1,d) if gcd(u,d)==1)
        reps={rep(f) for f in faces}
        assert set(entries)=={','.join(map(str,f)) for f in reps}
        cells=mixtures=0
        for key,record in entries.items():
            face=tuple(map(int,key.split(',')))
            if 'mix' in record:
                rows=record['mix']
                assert sum(w for w,*_ in rows)==10**7
                b=[I(0) for _ in face]
                for w,*recipe in rows:
                    assert w>=0
                    b=[x+F(w,10**7)*y for x,y in zip(b,point(d,face,recipe))]
                assert min(v.lo for v in b)>0
                for j in range(len(face)):
                    test(d,face,b,[int(i==j) for i in range(len(face))])
                mixtures+=1
            else:
                patch(d,face,record)
                cells+=len(record['cells'])
        print(f'd={d} nonsingleton supports={len(faces)} unit orbits={len(reps)} mixtures={mixtures} patch simplices={cells}')
    print('Every directional cover and all tangent inequalities passed with rational enclosures.')


if __name__=='__main__':
    main()
