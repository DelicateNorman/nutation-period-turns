"""Enclose five periods by root isolation and the arithmetic-geometric mean."""
from flint import arb,ctx
ctx.prec=200

def need(ok,why):
    if not ok:raise ArithmeticError(why)

def isolate(f,lo,hi,n):
    a,b=arb(lo),arb(hi)
    p=f(a)
    need(p*f(b)<0,"bracket")
    for _ in range(n):
        m=(a+b)/2
        v=f(m)
        if v*p>0:a=m
        elif v*p<0:b=m
        else:raise ArithmeticError("root sign")
    return (a+b)/2+arb(0,(b-a)/2)

def periods(A=1,steps=140,iterations=9,omit_return=False,show=False):
    # A/1000 is the common value of A and B.
    target=[3308,4545,3437,3863,2730]
    out=[]
    for h in range(5):
        f=lambda u:1000*(1-u*u)*(h-u-2*u*u)-2*A
        points=[-3,-1,-.25,1,3]
        l,a,b,r=[isolate(f,x,y,steps) for x,y in zip(points,points[1:])]
        need(l<a and a<b and b<r,"root separation")
        X=lambda u:(-8*l**3-3*l*l+2*(2+h)*l+1)/(4*(l-u))
        d=X(r)-X(a)
        z=(X(b)-X(a))/d
        need(0<z and z<1 and d>0,"parameter")
        upper=arb(1)
        lower=(1-z).sqrt()
        for j in range(iterations):
            upper,lower=(upper+lower)/2,(upper*lower).sqrt()
        numerator=arb.pi()/(2*d).sqrt()
        if omit_return:numerator/=2
        lo=numerator/upper
        hi=numerator/lower
        need(1000*lo>target[h] and 1000*hi<target[h]+1,"period bracket")
        out.append((lo,hi))
        if show:print("h",h,"1000*T strictly between",target[h],target[h]+1)
    need(out[0][1]<out[1][0] and out[1][0]>out[2][1] and
         out[2][1]<out[3][0] and out[3][0]>out[4][1],"sign pattern")

if __name__=="__main__":
    periods(show=True)
    for change in [dict(A=200),dict(steps=8),dict(iterations=1),dict(omit_return=True)]:
        try:periods(**change)
        except ArithmeticError as exc:print("rejected",change,str(exc))
        else:raise RuntimeError("negative control passed")
