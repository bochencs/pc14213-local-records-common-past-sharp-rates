"""Independent checks of the two-bank formula in PC14213 §6.7."""
import sympy as sp
import numpy as np
a,b,c,d,z = sp.symbols('a b c d z', positive=True)
f=c*c*b+a*c*d
A=lambda e: sp.diff(e,a)-a/c*sp.diff(e,c)
B=lambda e: sp.diff(e,b)-b/d*sp.diff(e,d)
def reduce_unit(e):
    num,den=sp.together(e).as_numer_denom()
    for t,r in ((c,a),(d,b)):
        num=sp.rem(sp.expand(num),t*t+r*r-1,t)
    return sp.factor(num/den)
assert not reduce_unit(A(A(f))+2*b+a*(3-2*a*a)*d/c**3)
assert not reduce_unit(B(B(f))+a*c/d**3)
assert not reduce_unit(A(B(f))+2*a+(1-2*a*a)*b/(c*d))
t=z+c/a
g=(c*d)**2*(1+t*t)*(A(A(f))*B(B(f))-A(B(f))**2)
g=sp.factor(g.subs(b,d*t).subs(d,1/sp.sqrt(1+t*t)))
assert not reduce_unit(g-1/a**2-4*c*z/a-5*c*c*z*z-2*a*c**3*z**3)
for var in [f-c,A(f)+a/c,B(f)]:
    assert not reduce_unit(var.subs({b:c,d:a}))
l=a*b-c*d; h=c*b+a*d
for var in [l*l+h*h-1, a*l+c*h-b]:
    assert not reduce_unit(var)
print('Hessian, seam gradient, determinant at t=c/a+z and saturation identities verified')
rng=np.random.default_rng(14213)
def bound(p,q):
    aa=np.maximum(1-2*p,0); bb=np.maximum(1-2*q,0)
    cc=np.sqrt(1-aa*aa); dd=np.sqrt(1-bb*bb)
    return cc*np.where(bb<=cc,1,cc*bb+aa*dd)/2
# Generally complex compressed contractions, arbitrary signed discrepancy,
# independent mixing and tolerance values set to equal realized errors.
N=5000; M=8
r=rng.uniform(-1,1,(N,M))
cc=np.sqrt(1-r*r)
x=rng.normal(size=(3,N,M));x=x/np.linalg.norm(x,axis=0)
m=rng.uniform(-1,1,(N,M))
rad=(1-abs(m))*rng.random((N,M))
l,h,k=x*rad
p=(1-r)/2
q=(1-m-r*l-cc*h)/2
delta=h*cc/2
assert (abs(delta)<=bound(p,q)+1e-13).all()
weights=rng.dirichlet(np.ones(M),size=N)
avg=lambda y: np.sum(y*weights,axis=1)
assert (avg(bound(p,q))<=bound(avg(p),avg(q))+1e-13).all()
print('complex contractions',N*M,'Jensen mixtures',N,'passed')
