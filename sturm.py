"""Second root count on the finite grid, using only exact fractions."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter

def trim(p):
    while p and not p[-1]:
        p.pop()
    return p

def derivative(p):
    return [i*a for i,a in enumerate(p) if i]

def add(*args):
    length=max(map(len,args))
    return trim([sum(p[i] for p in args if i<len(p)) for i in range(length)])

def mul(*args):
    out=[Q(1)]
    for p in args:
        if not isinstance(p,list):
            p=[p]
        values=[Q(0)]*(len(p)+len(out)-1)
        for i,a in enumerate(out):
            for j,b in enumerate(p):
                values[i+j]+=a*b
        out=trim(values)
    return out

def sextic(a,b,g):
    # Ascending powers of h, using 36 times the comparison polynomial.
    j,k,t=[-g,-1],b-a-1,[-a-b,1]
    I=add(mul(12,g,t),[-3*k],mul(j,j))
    J=add(mul(72,g,j,t),mul(9,k,j),[-27*g*k*k],mul(-27,t),mul(-2,j,j,j))
    d=derivative
    D=add(mul(2,I,d(J)),mul(-3,J,d(I)))
    L=add(mul(4,I,I,I),mul(-1,J,J))
    first=add(mul(9,I,d(I),d(I)),mul(-1,d(J),d(J)),mul(-3,d(d(L))))
    return add(mul(D,first),mul(3,d(L),d(D)))

def lower_bound(a,b,g):
    lo,hi=Q(-1),Q(1)
    for _ in range(48):
        u=(lo+hi)/2
        if 1+2*g*u+a/(1-u)**2-b/(1+u)**2>0:
            hi=u
        else:
            lo=u
    min_square=0 if lo<=0<=hi else min(lo*lo,hi*hi)
    return lo+g*min_square+a/(1-lo)+b/(1+hi)

def changes(values):
    signs=[z>0 for z in values if z]
    return sum(i!=j for i,j in zip(signs,signs[1:]))

def sturm(p,v):
    polys=[p,derivative(p)]
    while len(polys[-1])>1:
        f=polys[-2][:]
        g=polys[-1]
        n=len(g)
        while len(f)>=n:
            f=add(f,mul(-f[-1]/g[-1],[0]*(len(f)-n)+g))
        if not f:
            raise ArithmeticError("this grid check requires simple roots")
        polys.append(mul(-1,f))
    values=[sum(t*v**i for i,t in enumerate(p)) for p in polys]
    if values[0]==0:
        raise ArithmeticError("endpoint root")
    return changes(values)-changes(p[-1] for p in polys)

if __name__=="__main__":
    data=list(map(Q,["1/1000","1/100","1/10","1/2","1","2","10"]))
    counts=Counter()
    for a,b,g in product(data,repeat=3):
        n=sturm(sextic(a,b,g),lower_bound(a,b,g))
        counts[n-1]+=1
    if counts!={0:157,1:137,2:18,3:31}:
        raise ArithmeticError("different distribution of bounds")
    print("343 simple-sextic tests verified",sorted(counts.items()))
