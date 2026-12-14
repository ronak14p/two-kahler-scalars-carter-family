#!/usr/bin/env python3
"""Orthonormal Cartan calculation in t,r,cos(theta),phi. No imports from the other verifier."""
import sympy as sp
from itertools import combinations as choose, product as grid
import json

r,c,a,N,M,L,f,j,R1,R2,H1,H2=sp.symbols('r c a N M Lambda f j R1 R2 H1 H2')
ii=sp.I
p=N+a*c
D=r**2+p**2
chi=a*(1-c*c)-2*N*c
Z=r*r+a*a+N*N
H=(1-c**2)*(1+L*a*c*(4*N+a*c)/3)
Q=(r**2+a**2-N**2)-2*M*r-L*(r**4+(a*a+6*N*N)*r*r+3*N*N*(a*a-N*N))/3
n=N*(1+L*(a*a-4*N*N)/3)
labels={}
bad={}
def certify(key,terms):
    if key in labels:raise KeyError(key)
    labels[key]=0
    for term in terms:
        labels[key]+=1
        if term!=0 and sp.expand(sp.together(term).as_numer_denom()[0])!=0:raise ValueError(key,labels[key],sp.factor(term))
    if not labels[key]:raise ValueError(key)
def detect(key,term):
    if sp.cancel(term)==0:raise ValueError(key)
    bad[key]=str(sp.factor(term))
def clean(z):return sp.factor(sp.together(z))
R=range(4)
P=list(choose(R,2))
# f^2 = Q/D and j^2 = H/D. Derivatives use independent jets of Q and H.
fr=(R1/2-r*f*f)/(D*f)
jc=(H1/2-a*p*j*j)/(D*j)
def deriv(w,k):
    w=sp.sympify(w)
    if k==0:return f*(w.diff(r)+fr*w.diff(f)-r*j*w.diff(j)/D+R2*w.diff(R1))
    if k==2:return j*(w.diff(c)+jc*w.diff(j)-a*p*f*w.diff(f)/D+H2*w.diff(H1))
    return sp.S.Zero
# Compute d coframe by differentiating the rows, then convert both slots.
co=sp.Matrix([[0,1/f,0,0],[-ii*f,0,0,ii*f*chi],[0,0,1/j,0],[a*j,0,0,-Z*j]])
frame=sp.Matrix([[0,ii*Z/(D*f),0,-chi/(D*j)],[f,0,0,0],[0,0,j,0],[0,ii*a/(D*f),0,-1/(D*j)]])
certify('dual frame',co*frame-sp.eye(4))
derows=[(co.applyfunc(lambda v:deriv(v,k))*frame).applyfunc(clean) for k in R]
def de(i,k,l):return derows[k][i,l]-derows[l][i,k]
w=[sp.Matrix(4,4,lambda i,h:clean((de(i,h,k)+de(h,k,i)-de(k,i,h))/2)) for k in R]
certify('orthogonal connection',(entry for mat in w for entry in mat+mat.T))
certify('Cartan I',(de(i,k,l)+w[k][i,l]-w[l][i,k] for i in R for k,l in P))
def curvature(om,k,l):
    return (om[l].applyfunc(lambda v:deriv(v,k))-om[k].applyfunc(lambda v:deriv(v,l))+
        sum((de(h,k,l)*om[h] for h in R),sp.zeros(4))+om[k]*om[l]-om[l]*om[k]).applyfunc(clean)
cur=[curvature(w,k,l) for k,l in P]
C=sp.Matrix(6,6,lambda h,t:cur[t][P[h]])
certify('curvature matrix symmetry',C-C.T)
def specialize(w,radial=Q,angular=H):
    w=clean(w)
    # Every nonzero sectional component is independent of the square-root branches.
    raw=w.subs({f**2:radial/D,j**2:angular/D}).xreplace({
        R1:radial.diff(r),R2:radial.diff(r,2),H1:angular.diff(c),H2:angular.diff(c,2)})
    if raw.has(f,j):raise ArithmeticError(w)
    return clean(raw)
def ricci(curves):
    result=sp.zeros(4)
    for mat,(k,l) in zip(curves,P):
        result[:,l]+=mat[k,:].T
        result[:,k]-=mat[l,:].T
    return result.applyfunc(clean)
Ric=ricci(cur)
certify('Einstein in rotating coordinates',(specialize(v) for v in Ric-L*sp.eye(4)))
certify('off shell trace',[Ric.trace()+(R2+H2)/D])
detect('radial cubic',specialize(Ric.trace()-4*L,Q+r**3))
detect('angular quintic',specialize(Ric.trace()-4*L,Q,H+c**5))
C0=C.applyfunc(specialize)-L*sp.eye(6)/3
def unit(k,l):return sp.eye(4)[:,k]*sp.eye(4)[l,:]-sp.eye(4)[:,l]*sp.eye(4)[k,:]
U=unit(0,1)
V=unit(2,3)
def derivative_form(T,k):return (T.applyfunc(lambda v:deriv(v,k))+w[k]*T-T*w[k]).applyfunc(clean)
def conformal_connection(z):
    rho=sp.Matrix([-deriv(z,k)/z for k in R])
    return [w[k]+sp.eye(4)[:,k]*rho.T-rho*sp.eye(4)[k,:] for k in R]
def nij(J,cm):
    def cov(k):return cm[k]*J-J*cm[k]
    return (sum(J[h,k]*cov(h)[i,l]-J[h,l]*cov(h)[i,k]-J[i,h]*(cov(k)[h,l]-cov(l)[h,k]) for h in R)
        for k,l in P for i in R)
def closed(T):
    grad=[derivative_form(T,k) for k in R]
    return [grad[i][k,l]+grad[k][l,i]+grad[l][i,k] for i,k,l in choose(R,3)]
# Explicit spin lift in a normalized null coframe. Check the Lie algebra
# decomposition on six basis matrices before using it on the computed forms.
L0=sp.Matrix([1,ii,0,0])
N0=sp.Matrix([1,-ii,0,0])/2
M0=sp.Matrix([0,0,1,ii])
B0=sp.Matrix([0,0,1,-ii])/2
spin=sp.Matrix.hstack(L0,M0,-B0,N0)
def split(mat):
    W=spin.inv()*mat*spin
    left=sp.Matrix(2,2,lambda i,k:sum(W[2*i+h,2*k+h] for h in range(2))/2)
    right=sp.Matrix(2,2,lambda i,k:sum(W[2*h+i,2*h+k] for h in range(2))/2)
    rest=W-sp.kronecker_product(left,sp.eye(2))-sp.kronecker_product(sp.eye(2),right)
    return list(rest)+[left.trace(),right.trace()]
certify('spin lift',(res for mat in w+cur for res in split(mat)))
h=r*U+ii*p*V
xi=co[:,0]*ii
certify('principal equation',(derivative_form(h,k)[i,l]-int(k==i)*xi[l]+int(k==l)*xi[i] for k in R for i,l in P))
dual=ii*p*U+r*V
df=[derivative_form(dual,k) for k in R]
certify('Killing Yano',(df[k][i,l]+df[i][k,l] for k,i,l in grid(R,repeat=3)))
detect('lost principal closedness',closed(r*U+2*ii*p*V)[2])
for sign in [1,-1]:
    tag=' '+str(sign)
    z=r+sign*ii*p
    mu=M+sign*ii*n
    # Independent diagonalization using the three oriented bivectors.
    base=sp.Matrix.hstack(*(sp.eye(6)[:,k]+sign*(-1)**k*sp.eye(6)[:,5-k] for k in range(3)))
    certify('Weyl eigenvectors'+tag,C0*base-base*sp.diag(2,-1,-1)*mu/z**3)
    # Curvature on an isotropic bivector in this summand.
    t=sp.Symbol('t')
    vec=base*sp.Matrix([2*t,1-t*t,ii*(1+t*t)])/2
    certify('null bivector'+tag,[vec.dot(vec)])
    value=sp.factor(sp.together(vec.dot(C0*vec)),extension=ii)
    certify('principal quartic'+tag,[value-6*t**2*mu/z**3])
    detect('missing Weyl half'+tag,value)
    J=-U-sign*V
    cm=conformal_connection(z)
    certify('complex isometry'+tag,list(J.T*J-sp.eye(4))+list(J*J+sp.eye(4)))
    certify('parallel complex structure'+tag,(v for W in cm for v in W*J-J*W))
    certify('integrability'+tag,nij(J,w))
    certify('exterior derivative'+tag,closed(-J/z**2))
    detect('wrong chirality scale'+tag,closed(-J/(r-sign*ii*p)**2)[2])
    # Scalar of the rescaled unit coframe, from a fresh Cartan II calculation.
    # Only the six sectional entries contribute to the scalar.
    sections=[]
    for k,l in P:
        term=(deriv(cm[l][k,l],k)-deriv(cm[k][k,l],l)+
              sum(de(h,k,l)*cm[h][k,l]+cm[k][k,h]*cm[l][h,l]-cm[l][k,h]*cm[k][h,l] for h in R))
        sections.append(term)
    top=sp.together(2*z*z*sum(sections)-12*mu/z).as_numer_denom()[0]
    # Reduce the numerator in the quadratic extension generated by f,j.
    coeffs=sp.Poly(top,f,j,domain='EX')
    reduction={}
    for (df0,dj0),coefficient in coeffs.terms():
        code=(df0%2,dj0%2)
        reduction[code]=reduction.get(code,0)+coefficient*(Q/D)**(df0//2)*(H/D)**(dj0//2)
    subsjets={R1:Q.diff(r),R2:Q.diff(r,2),H1:H.diff(c),H2:H.diff(c,2)}
    certify('scalar from rescaled curvature'+tag,[v.xreplace(subsjets) for v in reduction.values()] or [0])
# The a=N=Lambda=0 chart is regular in c. Use the metric before taking limits.
metric=co.T*co
metric=metric.applyfunc(lambda v:clean(v.subs({f**2:Q/D,j**2:H/D})))
sch=metric.subs({N:0,a:0,L:0})
F=1-2*M/r
certify('Schwarzschild metric',sch-sp.diag(-F,1/F,r*r/(1-c*c),r*r*(1-c*c)))
change=sp.eye(4)
change[0,1]=-(1-F)/F
null=sp.Matrix([1,1,0,0])
ks=sp.diag(-1,1,r*r/(1-c*c),r*r*(1-c*c))+(1-F)*null*null.T
certify('Kerr Schild Kahler metric',(change.T*sch*change-ks)/r**2)
# Check the parameter convention, the static symplectic forms and both
# real-slice numerators without using the canonical verifier.
k0=(a*a-N*N)*(1-L*N*N)
epsilon=1-L*(a*a+6*N*N)/3
certify('rotation parameter map',[k0-2*M*r+epsilon*r**2-L*r**4/3-Q,
    k0+2*n*p-epsilon*p**2-L*p**4/3-a*a*H])
detect('uncorrected latitude charge',k0+2*N*p-epsilon*p**2-L*p**4/3-a*a*H)
certify('Lorentzian Weyl product',[(M+ii*n)*(M-ii*n)-M*M-n*n])
for sign in [1,-1]:
    static_form=(co.T*(U+sign*V)*co).subs({N:0,a:0,L:0})/r**2
    certify('static Kahler form '+str(sign),change.T*static_form*change-ii*unit(0,1)/r**2+sign*unit(2,3))
# Independent section test. Dualize each 3-form to its four vector
# coefficients. Differentiate the quadratic expression by divergence.
from itertools import permutations
orient=[(tuple(i for i in row),int(sp.LeviCivita(*row))) for row in permutations(R)]
triples=[[(indices[1:],sign) for indices,sign in orient if indices[0]==x] for x in R]
nw=[sp.Matrix(4,4,lambda a0,b0:sum(eps*(w[a0][h,l]*int(b0==d0)-w[b0][h,l]*int(a0==d0))
           for (h,l,d0),eps in triples[i])/sp.Integer(2)) for i in R]
def sigma_component(i,k):
    expr=0
    for (h,l,d0),eps in triples[i]:
        for (a0,b0,c0),vol in triples[k]:
            expr+=eps*vol*(w[a0][h,l]*w[b0][d0,c0]-int(d0==c0)*(w[a0]*w[b0])[h,l])
    return clean(expr/2)
sig=sp.Matrix(4,4,sigma_component)
Ein=sp.eye(4)*Ric.trace()/2-Ric
def dnw(i,k):
    # epsilon contraction of the ordinary exterior derivative in a moving basis
    return clean(sum(vol*(deriv(nw[i][b0,c0],a0)+sum(de(h,a0,b0)*nw[i][h,c0] for h in R))
           for (a0,b0,c0),vol in triples[k])/2)
certify('section Nester Witten',(dnw(i,k)-sig[i,k]-Ein[i,k] for i,k in grid(R,repeat=2)))
div=[sum(w[a0][a0,h] for a0 in R) for h in R]
dsig=[clean(sum(deriv(sig[i,h],h)+div[h]*sig[i,h] for h in R)) for i in R]
certify('section Sparling derivative',(dsig[i]-sum(w[k][i,h]*Ein[h,k] for h,k in grid(R,repeat=2)) for i in R))
# Factor the remaining frame velocity before reducing its square.
corrected=[clean(dsig[i]+L*div[i]) for i in R]
certify('section corrected closure',[specialize(corrected[0]/f),corrected[1],specialize(corrected[2]/j),corrected[3]])
detect('section radial cubic closure',specialize(corrected[0]/f,Q+r**3))
print(json.dumps(dict(verifier='Cartan',sympy=sp.__version__,passed=labels,zero_components=sum(labels.values()),negative_witnesses=bad),sort_keys=True))
