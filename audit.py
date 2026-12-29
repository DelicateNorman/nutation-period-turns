"""Direct quadrature and root sensitivities without elliptic invariants."""
import mpmath as mp
mp.mp.dps=66

def need(ok):
    if not ok:raise ArithmeticError("comparison failed")

def evaluate(A,B,g,h):
    c=[1,-h-g,B-A-1,h-A-B]
    if g:c.insert(0,g)
    roots=mp.polyroots(c,maxsteps=500,extraprec=100)
    need(all(mp.im(v)==0 for v in roots))
    a,b,r=roots[-3:]
    l=roots[0] if g else None
    need(-1<a<b<1<r and (not g or l<-1))
    def speed(v):
        derivative=mp.polyval(c,v,derivative=True)[1]
        return (v*v-1)/derivative
    da,db,dr=map(speed,[a,b,r])
    dl=speed(l) if g else None
    def integrand(phi):
        v=mp.cos(phi)
        u=(a+b+(b-a)*v)/2
        du=(da+db+(db-da)*v)/2
        value=mp.sqrt(2/(r-u))
        deriv=(dr-du)/(r-u)
        if g:
            value/=mp.sqrt(g*(u-l))
            deriv+=(du-dl)/(u-l)
        return value*(1-mp.j*deriv/2)
    z=mp.quad(integrand,[0,mp.pi/2,mp.pi])
    return z.real,z.imag

if __name__=="__main__":
    A=mp.mpf('.001')
    for h,t in enumerate([3308,4545,3437,3863,2730]):
        T,dT=evaluate(A,A,mp.mpf(2),mp.mpf(h))
        need(t<1000*T<t+1)
        print("h",h,"T",mp.nstr(T,26),"slope",mp.nstr(dT,14))
    for c0 in [mp.mpf('1.25'),mp.sqrt(mp.mpf(15)/8),mp.mpf(2)]:
        A=(c0-1)/2
        B=(c0+1)/2
        signs=[]
        for u in ['1e-16','1e-8','.01','.1','.5','1','5']:
            T,dT=evaluate(A,B,mp.mpf(0),c0+mp.mpf(u))
            signs.append('+' if dT>0 else '-')
        need(''.join(signs) in ['+'*k+'-'*(7-k) for k in range(7)])
        need((signs[0]=='+')==(c0<mp.sqrt(mp.mpf(15)/8)))
        print("gravity c0",mp.nstr(c0,17),"slope signs",''.join(signs))
