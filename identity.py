"""Symbolic checks on the period equation and both root comparisons."""
import sympy as s
x,p,q,w,t,h,A,B,c,X,g,v,G,V=s.symbols('x p q w t h A B c X g v G V')
def need(cond,msg):
    if not cond: raise ArithmeticError(msg)

def zero(f,msg):
    need(s.cancel(f)==0,msg)

def pair(a,b,d,e,f):
    return 12*a*f-3*b*e+d*d,72*a*d*f+9*b*d*e-27*a*e**2-27*b*b*f-2*d**3

def polynomials(I,J,y):
    d=lambda z:s.diff(z,y)
    L=4*I**3-J**2
    D=2*I*d(J)-3*J*d(I)
    R=D*((9*I*d(I)**2-d(J)**2)/36-d(d(L))/12)+d(L)*d(D)/12
    return [s.expand(z) for z in (L,D,R)]

def cubic():
    l,u,a,b,f,m=s.symbols("l u a b f m")
    F=a*(u-l)+b*(u-l)**2+f*(u-l)**3+m*(u-l)**4
    I,J=pair(*s.Poly(F,u).all_coeffs())
    y=a/(4*(u-l))+b/12
    zero(4*y**3-y*I/12-J/432-s.diff(y,u)**2*F,"cubic change")
    disc=g**3-27*v*v
    U=-(g*g*G-18*v*V)/(4*disc)
    W=3*(2*g*V-3*v*G)/(2*disc)
    H0=-2*W*X**2+2*U*X+g*W/3
    H1=2*U*X**2-g*W*X/6-v*W/2
    P=4*X**3-g*X-v
    for i,(a,b,H) in enumerate([(U,W,H0),(-g*W/12,-U,H1)]):
        zero(X**i*(G*X+V)-2*(a+b*X)*P-2*P*H.diff(X)+H*P.diff(X),"period row")
    print("cubic change and both period rows verified")

def sextic():
    I=x**2+p
    J=2*x**3-t*x**2+q*x+w
    L,D,R=polynomials(I,J,x)
    d=lambda z:s.diff(z,x)
    zero((d(L)**2-4*I*D**2)-4*L*(9*I*d(I)**2-d(J)**2),"cancellation")
    U=-d(L)/(12*L)
    W=2*D/L
    E=d(U)+U**2-I*W**2/144-U*d(W)/W
    zero(s.factor(E*L*D)-R,"scalar multiplier")
    need(s.Poly(R,x).degree()==6 and s.Poly(R,x).LC()==-2*t*t,"degree")
    I,J=pair(c,1,-h-c,B-A-1,h-A-B)
    need(s.Poly(I.subs(h,x-7*c),x).nth(1)==0,"centering")
    need(s.Poly(J.subs(h,x-7*c),x).nth(2)==-108*c,"leading term")
    L,D,R=polynomials(I,J,h)
    y=c*(h-c)
    Q=8*y*y+10*y+8*c*c+1
    zero(R.subs({A:0,B:0})+2916*((h-c)**2-1)**2*Q,"zero momenta")
    print("scalar comparison, leading coefficient and limiting sextic verified")
    return R

def gravity():
    t,u,v,q,k=s.symbols("t u v q k")
    P=(v-t-2*u)/(2*(1+2*u-v))
    Z=(1+2*u)*P+u
    R=s.factor((1-P)/Z)
    dt=2*(Z-t*(1-P))
    du=P-u*(1-P)
    dv=-2*u*P-2*v*(1-P)
    slope=(dt*R.diff(t)+du*R.diff(u)+dv*R.diff(v))/dt
    val=((1+q*(1+2*u))*t+6*u+2)/(q+3)
    zero(R.subs(v,val)-q,"substitution")
    J=1/(3*u+1)
    comp=(12*q-q*q*(1+3*t)+2*(q+3)**2*J+
          (3*q*q*t-q*q+9*q*t+3*q+18)*J**2)
    zero(s.factor(slope).subs(v,val)-(q+3)*comp/(18*(1-t)*(1-q*t)),"gravity slope")
    print("ordinary top slope identity verified")

if __name__=="__main__":
    cubic()
    R=sextic()
    gravity()
    E=s.Poly(R.subs({A:s.Rational(1,1000),B:s.Rational(1,1000),c:2}),h)
    monic=E.monic()
    st=s.sturm(monic.as_expr(),h)
    need(st[0]==monic.as_expr() and st[1]==monic.diff().as_expr(),"Sturm normalization")
    need(s.degree(st[-1],h)==0,"multiple root")
    def changes(signs):
        return sum(i*j<0 for i,j in zip(signs,signs[1:]))
    signs=[int(s.sign(s.LC(z,h))) for z in st]
    neg=[v*(-1)**s.degree(z,h) for v,z in zip(signs,st)]
    count=int(changes(list(map(int,neg)))-changes(signs))
    need(count==4,"wrong root count")
    print("Sturm signs at -infinity",list(map(int,neg)))
    print("Sturm signs at +infinity",signs)
    print("simple real roots of example sextic",count)
