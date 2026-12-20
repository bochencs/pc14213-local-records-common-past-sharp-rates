"""Symbolic independent cross terms in PC14213, with explicit marker basis."""
import sympy as S
from sympy import eye, Matrix, sqrt, kronecker_product as kron
from itertools import product
c, s=S.symbols('c s', real=True)
def simp(f):
    return S.rem(S.expand(f),c*c+s*s-1,c)
def eq(a,b):
    assert simp(a-b)==0, (a,b)
def pr(v): return v*v.T
def ip(v,w): return v.dot(w)
b0,b1=eye(2).columnspace()
p=(b0+b1)/sqrt(2)
m=(b0-b1)/sqrt(2)
q=[pr(b0),pr(b1)]
for sign in (-1,1):
    # §6.1
    P=pr(c*p+sign*s*m)
    x,y=P*p,(eye(2)-P)*p
    eq(ip(x,y),0);eq(ip(y,y),s*s)
    for b in (0,1):
        eq(ip(q[b]*x,q[b]*y),(-1)**b*sign*c*s*(s*s-c*c)/2)
    # §6.2
    A=pr(c*b0+sign*s*b1)
    A=[A,eye(2)-A]
    v={(a,b):A[b]*q[a]*p for a,b in product(range(2),repeat=2)}
    for b in (0,1):
        eq(ip(v[0,b],v[1,b]),(-1)**b*sign*c*s/2)
    eq(sum(ip(v[a,a],q[a]*v[a,a]) for a in (0,1)),c**4)
print("Both spectator signs pass")
psi=kron(p,p,b0)
d=kron(m,m,b0)
w=kron(p,p,b1)
V=eye(8)-pr(w-d)
assert V*V==eye(8)
Q={(x,y):V*kron(q[x],q[y],eye(2))*V for x,y in product(range(2),repeat=2)}
U=kron(eye(4),q[1])
for x in (0,1):
    assert (Q[x,0]+Q[x,1])*psi==kron(q[x],eye(4))*psi
    assert (Q[0,x]+Q[1,x])*psi==kron(eye(2),q[x],eye(2))*psi
assert sum(ip(U*P*psi,U*P*psi) for P in Q.values())==S.Rational(1,4)
for (x,y),P in Q.items():
    sign=(-1)**(x+y)
    assert U*P*psi==sign*w/4
    A=kron(eye(4),pr(c*b0+s*b1))
    eq(ip(P*A*psi,P*(eye(8)-A)*psi),sign*c*s*(s*s-c*c)/4)
print("Tied-layer signed amplitude, marginal records and four interference terms pass")
# §6.6 imperfect protection, on the four-dimensional code.
psi = kron(p,p)
Q0 = kron(eye(2), q[0])
Q = kron(pr(p),q[0]) + kron(pr(m),pr(c*b0+s*b1))
for matrix in (Q*Q-Q, (Q-Q0)*psi, (Q-Q0)**2-s**2*kron(pr(m),eye(2))):
    for entry in matrix:
        eq(entry,0)
x,y = [Q*kron(A,eye(2))*psi for A in q]
eq(ip(x,y), -c*s/4)
print("Perturbed protected test, norm, exact records and overlap pass")

# §6.8 earlier event in a family that also participates in the last tie.
psi = kron(p,p,b0)
Q = {(x,y):V*kron(q[x],q[y],eye(2))*V for x,y in product(range(2),repeat=2)}
early = [c*c*psi+c*s*w, s*s*psi-c*s*w]
wrong = 0
for x in (0,1):
    Mx=Q[x,0]+Q[x,1]
    Rx=kron(q[x],eye(4))
    assert Mx*w==(w+(-1)**x*kron(p,m,b0))/2
    eq(ip(Mx*early[0],Mx*early[1]),0)
    wrong+=ip(Mx*early[0],(eye(8)-Rx)*Mx*early[0])+ip(Mx*early[1],Mx*early[1])
eq(wrong,s*s*(1+c*c/2))
print("Prefix-only last tie, marginal decoherence and exact error pass")
