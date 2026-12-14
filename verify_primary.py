#!/usr/bin/env python3
"""Coordinate calculation on the complex Carter chart. Run from this directory."""
from itertools import product, combinations, permutations
import sympy as S
import json
I=S.I
x,y,A,B,A1,B1,A2,B2,m,b,k,e,L,t=S.symbols('x y A B A1 B1 A2 B2 m b k e Lambda t')
D=x*x-y*y
u,v=A/D,B/D
idx=range(4)
pairs=list(combinations(idx,2))
passed={}; caught={}
def zero(name,items):
    count=0
    for item in items:
        count+=1
        if item!=0 and S.cancel(item)!=0:
            raise AssertionError((name,count,S.factor(item)))
    if count==0 or name in passed: raise AssertionError(name)
    passed[name]=count
def reject(name,item):
    result=S.factor(item)
    if S.cancel(result)==0: raise AssertionError(name)
    caught[name]=str(result)
def norm(a): return S.cancel(a) if a else S.S.Zero
def tidy(M): return M.applyfunc(norm)
def d(f,i):
    if i==0: return f.diff(x)+A1*f.diff(A)+A2*f.diff(A1)
    if i==2: return f.diff(y)+B1*f.diff(B)+B2*f.diff(B1)
    return S.S.Zero
def dm(M,i):return M.applyfunc(lambda z:d(z,i))
def shell(a=k+e*x*x-2*m*x-L*x**4/3,c=-k-e*y*y+2*b*y+L*y**4/3):
    return {A:a,A1:a.diff(x),A2:a.diff(x,2),B:c,B1:c.diff(y),B2:c.diff(y,2)}
on=shell()
# Coordinates x,T,y,S. The rows of W are dx,U,dy,V.
W=S.Matrix([[1,0,0,0],[0,1,0,-y*y],[0,0,1,0],[0,1,0,-x*x]])
H=W.inv()
g0=S.diag(1/u,u,1/v,v)
g=W.T*g0*W
gi=tidy(H*g0.inv()*H.T)
zero('inverse',g*gi-S.eye(4))
dg=[dm(g,i) for i in idx]
C=[tidy(gi*S.Matrix(4,4,lambda l,j:(dg[i][l,j]+dg[j][l,i]-dg[l][i,j])/2)) for i in idx]
zero('metric connection',(z for i in idx for z in dg[i]-C[i].T*g-g*C[i]))
zero('torsion',(C[i][a,j]-C[j][a,i] for a,i,j in product(idx,repeat=3)))
# Transform the coordinate connection on the vector index before differentiating.
K=[tidy(W*(C[i]*H+dm(H,i))) for i in idx]
Rij={(i,j):tidy(dm(K[j],i)-dm(K[i],j)+K[i]*K[j]-K[j]*K[i]) for i,j in pairs}
R={ab:tidy(g0*sum(((H[i,ab[0]]*H[j,ab[1]]-H[i,ab[1]]*H[j,ab[0]])*Rij[i,j] for i,j in pairs),S.zeros(4))) for ab in pairs}
zero('curvature skew',(z for T in R.values() for z in T+T.T))
Rm=S.Matrix(6,6,lambda a,c:R[pairs[c]][pairs[a]])
zero('pair symmetry',Rm-Rm.T)
zero('algebraic Bianchi',[Rm[0,5]-Rm[1,4]+Rm[2,3]])
def r(i,j,l,h):
    if l==h:return S.S.Zero
    return R[l,h][i,j] if l<h else -R[h,l][i,j]
ric=tidy(S.Matrix(4,4,lambda j,h:sum(r(i,j,i,h)/g0[i,i] for i in idx)))
sc=norm((g0.inv()*ric).trace())
zero('off shell trace',[sc+(A2+B2)/D])
zero('Einstein Ricci',(ric-L*g0).xreplace(on))
zero('trace free Ricci',(ric-sc*g0/4).xreplace(on))
G=tidy(ric-sc*g0/2)
zero('Lambda vacuum',(G+L*g0).xreplace(on))
def basis2(i,j):return S.eye(4)[:,i]*S.eye(4)[j,:]-S.eye(4)[:,j]*S.eye(4)[i,:]
E,F=basis2(0,1),basis2(2,3)
M2=S.diag(*(g0[i,i]*g0[j,j] for i,j in pairs))
star=S.Matrix(6,6,lambda i,j:S.LeviCivita(*pairs[i],*pairs[j]))*M2.inv()
zero('Hodge involution',star**2-S.eye(6))
Weyl=tidy(Rm*M2.inv()-L*S.eye(6)/3).xreplace(on)
target=S.zeros(6)
for s in (1,-1):
    z=x+s*y
    f=S.Matrix([1,0,0,0,0,s])
    target+=(m+s*b)/z**3*(3*f*f.T/2-(S.eye(6)+s*star)/2)
zero('full Weyl operator',Weyl-target.xreplace(on))
zero('chiral limits',[(m+s*b).subs(m,-s*b) for s in (1,-1)])
def form(h):return W.T*h*W
def ext(w):
    return [norm(d(w[j,l],i)+d(w[l,i],j)+d(w[i,j],l)) for i,j,l in combinations(idx,3)]
def cov2(w):return [tidy(dm(w,i)-C[i].T*w-w*C[i]) for i in idx]
def ccky(w):
    return [norm(T[a,j]-g[i,a]*g[1,j]+g[i,j]*g[1,a]) for i,T in enumerate(cov2(w)) for a,j in pairs]
h=form(x*E+y*F)
zero('closed principal form',ext(h))
zero('CCKY',ccky(h))
ky=cov2(form(y*E+x*F))
zero('dual Killing Yano',(ky[i][j,a]+ky[j][i,a] for i,j,a in product(idx,repeat=3)))
reject('wrong principal eigenvalue',next(w for w in ccky(form(2*x*E+y*F)) if w))
def nij(J):
    DJ=[dm(J,i) for i in idx]
    for i,j in pairs:
        for l in idx:
            yield sum(J[a,i]*DJ[a][l,j]-J[a,j]*DJ[a][l,i]-J[l,a]*(DJ[i][a,j]-DJ[j][a,i]) for a in idx)
for s in (1,-1):
    label=str(s)
    z=x+s*y
    w=form(E+s*F)
    J=tidy(-gi*w)
    zero('square '+label,J*J+S.eye(4))
    zero('Hermitian '+label,J.T*g*J-g)
    zero('closed Kahler '+label,ext(w/z**2))
    zero('Nijenhuis '+label,nij(J))
    alpha=S.Matrix([-1/z,0,-s/z,0])
    Chat=[C[i]+alpha[i]*S.eye(4)+S.eye(4)[:,i]*alpha.T-gi*alpha*g[i,:] for i in idx]
    zero('parallel J '+label,(a for i in idx for a in dm(J,i)+Chat[i]*J-J*Chat[i]))
    zero('metric from pair '+label,w*J-g)
    lap=sum(d(gi[i,j]*D*d(1/z,j),i) for i,j in product(idx,repeat=2))/D
    scalar=z*z*(sc-6*z*lap)
    zero('Kahler scalar '+label,[scalar.xreplace(on)-12*(m+s*b)/z])
    reject('incorrect scale '+label,next(a for a in ext(w/z**4) if a))
    # Similarity preserves J^2=-1 even in the corrupted example.
    T=S.diag(1,1,x,1)
    reject('nonintegrable J '+label,next(norm(a) for a in nij(T*J*T.inv()) if norm(a)))
# Lift the two generators by parallel transport of their null plane.
def dot(X,Y):return (X.T*g0*Y)[0]
def nab(X,Y):
    return tidy(sum(((H*X)[i]*(dm(Y,i)+K[i]*Y) for i in idx),S.zeros(4,1)))
def along(X,f):
    return X[0]*d(f,0)+X[2]*d(f,2)
ell=S.Matrix([1,I/u,0,0])
nn=S.Matrix([u/2,-I/2,0,0])
for s in (1,-1):
    mm=S.Matrix([0,0,1,s*I/v])
    bb=S.Matrix([0,0,v/2,-s*I/2])
    X=ell+t*bb
    Y=mm-t*nn
    zero('null plane '+str(s),[dot(X,X),dot(X,Y),dot(Y,Y),dot(X,nn)-1,dot(Y,bb)-1])
    XX,YX=nab(X,X),nab(Y,X)
    h1,h2=norm(-dot(XX,Y)),norm(-dot(YX,Y))
    bracket=tidy(nab(X,Y)-YX-h1*nn-h2*bb)
    a1,a2=norm(dot(bracket,nn)),norm(dot(bracket,bb))
    zero('projected bracket '+str(s),bracket-a1*X-a2*Y)
    tau=norm(along(X,h2)-along(Y,h1)+h1*h2.diff(t)-h2*h1.diff(t)-a1*h1-a2*h2)
    quartic=tau.xreplace(on)
    zero('vertical Frobenius '+str(s),[quartic+6*t*t*(m+s*b)/(x+s*y)**3])
    zero('integrable half '+str(s),[quartic.subs(m,-s*b)])
    reject('generic plane integrable '+str(s),quartic)
    reject('surviving half lost '+str(s),quartic.subs(m,s*b))
# Universal Cartan algebra on a local orthonormal frame bundle.
# Indices 0..3 are solder forms and 4..9 are independent connection forms.
def add(*forms):
    out={}
    for f in forms:
        for alpha,a in f.items():out[alpha]=out.get(alpha,0)+a
    return {alpha:a for alpha,a in out.items() if a!=0}
def mult(c,f):return {alpha:c*a for alpha,a in f.items()}
def wedge(*forms):
    out={():S.S.One}
    for form_ in forms:
        new={}
        for aa,a in out.items():
            for bb_,c in form_.items():
                if set(aa)&set(bb_):continue
                key=tuple(sorted(aa+bb_))
                sign=(-1)**sum(i>j for i in aa for j in bb_)
                new[key]=new.get(key,0)+a*c*sign
        out=new
    return out
def delta(f,df):
    return add(*(mult((-1)**j*c,wedge({key[:j]:1},df[i],{key[j+1:]:1}))
        for key,c in f.items() for j,i in enumerate(key)))
def diff_forms(f,h,degree):
    return [f.get(a,0)-h.get(a,0) for a in combinations(range(10),degree)]
th=[{(i,):S.S.One} for i in idx]
def sk(tab,i,j):
    if i==j:return {}
    return tab[i,j] if i<j else mult(-1,tab[j,i])
conn={ij:{(4+num,):1} for num,ij in enumerate(pairs)}
def gam(i,j):return sk(conn,i,j)
# Curvature in the unit coframe. Opposite index pairs have scale product 1.
zero('curvature sparse',(Rm[i,j] for i,j in product(range(6),repeat=2) if i!=j and i+j!=5))
zero('Ricci diagonal',(ric[i,j] for i,j in pairs))
Runit=tidy(Rm*M2.inv())
for i in range(6):Runit[i,5-i]=Rm[i,5-i]
def two(matrix):return {ij:{kl:matrix[i,j] for j,kl in enumerate(pairs) if matrix[i,j]!=0} for i,ij in enumerate(pairs)}
def contracted(tab,i):
    return add(*(mult(S.LeviCivita(i,j,l,h)/2,wedge(sk(tab,j,l),th[h]))
        for j,l,h in permutations([k0 for k0 in idx if k0!=i])))
dth=[mult(-1,add(*(wedge(gam(i,j),th[j]) for j in idx))) for i in idx]
gg={ij:add(*(wedge(gam(ij[0],l),gam(l,ij[1])) for l in idx)) for ij in pairs}
curv=two(Runit)
dt=dth+[add(curv[ij],mult(-1,gg[ij])) for ij in pairs]
flat=dth+[mult(-1,gg[ij]) for ij in pairs]
eta=[{tuple(j for j in idx if j!=i):(-1)**i} for i in idx]
Eins=[contracted(curv,i) for i in idx]
W0=[contracted(conn,i) for i in idx]
Sig=[delta(w0,flat) for w0 in W0]
EinCoef=[norm(-G[i,i]/g0[i,i]) for i in idx]
def action(table,i):return add(*(wedge(gam(i,j),table[j]) for j in idx))
for i in idx:
    lab=' '+str(i)
    zero('Einstein 3-form'+lab,diff_forms(Eins[i],mult(EinCoef[i],eta[i]),3))
    zero('Nester Witten'+lab,diff_forms(delta(W0[i],dt),add(Eins[i],Sig[i]),3))
    zero('Sparling differential'+lab,diff_forms(delta(Sig[i],dt),action(Eins,i),4))
    zero('cosmological primitive'+lab,diff_forms(delta(eta[i],dt),mult(-1,action(eta,i)),4))
    residual=add(delta(Sig[i],dt),mult(L,delta(eta[i],dt)))
    zero('closed corrected Sparling'+lab,(S.sympify(a).xreplace(on) for a in diff_forms(residual,{},4)))
    zero('Weyl annihilation'+lab,(S.sympify(a).xreplace(on) for a in diff_forms(contracted(two(Runit-L*S.eye(6)/3),i),{},3)))
for name,mut in [('radial quintic',shell(on[A]+x**5,on[B])),('angular sextic',shell(on[A],on[B]+y**6))]:
    reject(name+' Einstein',(EinCoef[1]-L).xreplace(mut))
    residual=add(delta(Sig[0],dt),mult(L,delta(eta[0],dt)))
    reject(name+' corrected Sparling',residual[0,2,3,4].xreplace(mut))
# Holomorphic charts, symplectic form, scalar converse and incidence quadric.
def grad(z):return S.Matrix([z.diff(x),0,z.diff(y),0])
def cross(a0,b0):return a0*b0.T-b0*a0.T
def scalar_test(s):
    z=x+s*y
    return -(A2+B2)*z*z+6*z*(A1+s*B1)-12*(A+B)-12*(m+s*b)*(x-s*y)
for s in (1,-1):
    z=x+s*y
    w=form(E+s*F)
    J=tidy(-gi*w)
    L1=S.Matrix([-I*x*x/A,1,I*s*y*y/B,0])
    L2=S.Matrix([-I/A,0,I*s/B,1])
    zero('incidence charts '+str(s),(a0 for row in [L1,L2] for a0 in J.T*row-I*row))
    zero('toric potentials '+str(s),cross(grad(-1/z),S.eye(4)[:,1])+cross(grad(-s*x*y/z),S.eye(4)[:,3])-w/z**2)
    zero('off shell scalar test '+str(s),[D*(z*z*(sc-6*z*sum(d(gi[i,j]*D*d(1/z,j),i)
        for i,j in product(idx,repeat=2))/D)-12*(m+s*b)/z)-scalar_test(s)])
zero('separation',[(scalar_test(1)-scalar_test(-1))/(4*x*y)-(-A2+3*A1/x+6*m/x-B2+3*B1/y-6*b/y)])
a0,b0,a4,b4=S.symbols('a0 b0 a4 b4')
general=shell(a0-2*m*x+e*x*x+a4*x**4,b0+2*b*y-e*y*y+b4*y**4)
zero('compatibility of constants',[scalar_test(s).xreplace(general)+12*(a0+b0+(a4+b4)*x*x*y*y) for s in (1,-1)])
reject('unmatched constant',scalar_test(1).xreplace(shell(on[A]+1,on[B])))
reject('unmatched quartic',scalar_test(-1).xreplace(shell(on[A],on[B]+y**4)))
px,py,pt,ps=S.symbols('px py pt ps')
pi=S.Matrix([px,pt,py,ps])
zero('null Hamiltonian',[D*(pi.T*gi*pi)[0]-A*px**2-B*py**2-(x*x*pt+ps)**2/A-(y*y*pt+ps)**2/B])
print(json.dumps(dict(verifier='coordinate',sympy=S.__version__,passed=passed,zero_components=sum(passed.values()),negative_witnesses=caught),sort_keys=True))
