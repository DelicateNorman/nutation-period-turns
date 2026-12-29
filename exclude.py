"""Apply the sufficient root count test to positive rational A, B, gamma."""
import sys
from fractions import Fraction as Q
from itertools import product
from collections import Counter
import sympy as s
from identity import pair, polynomials, h, A, B, c

I,J=pair(c,1,-h-c,B-A-1,h-A-B)
R=polynomials(I,J,h)[2]
# Clear the halves before generating a Python expression.
s.Poly(2*R,h,A,B,c,domain=s.ZZ)
coeff=s.lambdify((A,B,c),s.Poly(2*R,h).all_coeffs(),modules="math")

def test(a,b,g):
    if not all(isinstance(v,Q) and v>0 for v in (a,b,g)):
        raise ValueError("positive rational inputs required")
    lo,hi=Q(-1),Q(1)
    for _ in range(64):
        u=(lo+hi)/2
        slope=1+2*g*u+a/(1-u)**2-b/(1+u)**2
        if slope>0:hi=u
        elif slope<0:lo=u
        else:break
    energy=u+g*u*u+a/(1-u)+b/(1+u)
    lower=energy+min(slope*(lo-u),slope*(hi-u))
    values=coeff(a,b,g)
    if not all(isinstance(v,(int,Q)) for v in values):
        raise ArithmeticError("inexact coefficient")
    poly=s.Poly.from_list(values,h,domain=s.QQ)
    if poly.degree()!=6 or poly.LC()!=-4*(108*g)**2:
        raise ArithmeticError("leading term")
    n=sum(int(m)*int(P.count_roots(s.Rational(lower),s.oo))
          for P,m in poly.sqf_list()[1])
    if not 1<=n<=6:raise ArithmeticError("root count")
    return n

if __name__=="__main__":
    if len(sys.argv)==4:
        n=test(*map(Q,sys.argv[1:]))
        print("sextic root upper bound",n,"stationary period upper bound",n-1)
    elif len(sys.argv)==1:
        data=list(map(Q,["1/1000","1/100","1/10","1/2","1","2","10"]))
        results=Counter(test(a,b,g) for a,b,g in product(data,repeat=3))
        print("triples",sum(results.values()))
        for n in sorted(results):
            print("stationary period upper bound",n-1,"triples",results[n])
        if test(data[0],data[0],Q(2))!=4:raise ArithmeticError("example")
        for wrong in [Q(0),Q(-1),.02]:
            try:test(wrong,Q(1),Q(1))
            except ValueError:print("rejected",repr(wrong))
            else:raise RuntimeError("negative control passed")
    else:
        raise ValueError("provide A B gamma as three rational numbers")
