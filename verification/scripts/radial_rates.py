"""Radial rates of the ten metric components at the homothetic cone, cf. (D.2).
With q=-2(1-a) all of them equal 1."""
# linearized Ricci with gauge term at the conical radial set: coefficient of d_y for modes with xi = dy
import sympy as sp
s,y,th,ph,a,g2,x1,q,k=sp.symbols('s y theta phi a g2 x1 q k')
X=[s,y,th,ph]
# flat angular sector approximated by exact sphere
G=a*y+g2*y**2; x=1+x1*y
e2=sp.exp(-2*s)
g=sp.Matrix([[G,-sp.Rational(1,2),0,0],[-sp.Rational(1,2),0,0,0],[0,0,x**2,0],[0,0,0,x**2*sp.sin(th)**2]])*e2
gi=g.inv().applyfunc(sp.simplify)
n=4
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m])) for m in range(n))/2) for j in range(n)] for i in range(n)] for l in range(n)]
def cov(T,rank):
    # T: dict idx->expr, all lower; returns nabla_c T_{..} with new index first
    import itertools
    out={}
    for c in range(n):
        for idx in itertools.product(range(n),repeat=rank):
            e=sp.diff(T[idx],X[c])
            for p in range(rank):
                for m in range(n):
                    Gm=Gam[m][c][idx[p]]
                    if Gm!=0:
                        j=list(idx); j[p]=m
                        e-=Gm*T[tuple(j)]
            out[(c,)+idx]=e
    return out
import itertools
# perturbation dg = e^{-2s} u_ij(s,y) ; u functions of (s,y) only times e^{iky}: extract d_s d_y u and d_y u coefficients
u={}
for i in range(n):
    for j in range(i,n):
        u[(i,j)]=sp.Function(f'u{i}{j}')(s,y)
def U(i,j): return u[(min(i,j),max(i,j))]
frame=[1,1,1,sp.sin(th)]
h={(i,j):e2*U(i,j)*frame[i]*frame[j] for i in range(n) for j in range(n)}
D1=cov(h,2)
D2=cov(D1,3)
tr=sum(gi[i,j]*h[(i,j)] for i in range(n) for j in range(n))
bar={(i,j):h[(i,j)]-g[i,j]*tr/2 for i in range(n) for j in range(n)}
# linearized Ricci: 1/2( nabla^a nabla_i h_ja + nabla^a nabla_j h_ia - box h_ij - nabla_i nabla_j tr h)
def dRic(i,j):
    e=0
    for c in range(n):
        for d in range(n):
            if gi[c,d]==0: continue
            e+=gi[c,d]*(D2[(c,i,j,d)]+D2[(c,j,i,d)]-D2[(c,d,i,j)]-D2[(i,j,c,d)])/2
    return e
vth=[q,0,0,0]
Db=cov(bar,2)
C={}
for nu in range(n):
    C[(nu,)]=sum(gi[c,d]*(Db[(c,d,nu)]-vth[c]*bar[(d,nu)]) for c in range(n) for d in range(n))
DC=cov(C,1)
def P(i,j): 
    return dRic(i,j)-sp.Rational(1,2)*(DC[(i,j)]+vth[i]*C[(j,)]+DC[(j,i)]+vth[j]*C[(i,)])
rates={}
names='s y t p'.split()
for i in range(n):
    for j in range(i,n):
        e=sp.expand((P(i,j)*(-2)/frame[i]/frame[j]).subs(y,0).doit()) if False else sp.expand(P(i,j)*(-2)/frame[i]/frame[j])
        row={}
        lead=None
        for kk,f in u.items():
            cy=sp.simplify(e.coeff(sp.Derivative(f,y)).subs(y,0))
            csy=sp.simplify(e.coeff(sp.Derivative(f,s,y)).subs(y,0))+sp.simplify(e.coeff(sp.Derivative(f,y,s)).subs(y,0)) if sp.Derivative(f,s,y)!=sp.Derivative(f,y,s) else sp.simplify(e.coeff(sp.Derivative(f,s,y)).subs(y,0))
            cyy=sp.simplify(sp.diff(e.coeff(sp.Derivative(f,(y,2))),y).subs(y,0))
            cyy0=sp.simplify(e.coeff(sp.Derivative(f,(y,2))).subs(y,0))
            if (cy,csy,cyy,cyy0)!=(0,0,0,0): row[kk]=(cy,csy,cyy,cyy0)
        # -4[ds dy + a y dyy + (a-r) dy]
        diag=row.get((i,j))
        r=sp.simplify(a-diag[0]/diag[1]*1) if diag else None
        print(names[i]+names[j],'r=',r,' lead',diag[1],diag[2],diag[3],' offdiag',{names[k[0]]+names[k[1]]:v for k,v in row.items() if k!=(i,j)})
