# Quadratic Ricci tensor of a single Gaussian gravitational wave packet on a curved background.
# packet: h = eps w^{-3/2} e^{i(P.z+zMz/2)/eps} [a0 + a1.z + (i/6eps) C zzz a0],  z=x-X(t), eps=w^2=1/N
# X,P,M,C,a0,a1 solve the ODEs of the linearised wave equation along a null geodesic (C = cubic phase, i.e. L_3; a1 = first variation of the amplitude and polarisation)
# quadratic Ricci: st-coefficient of Ric(A+s h+t hbar) from the coordinate formula; no derived symbol is used
import numpy as np, sympy as sp, itertools
from scipy.integrate import solve_ivp
# ---------- jets of degree <=3 in three variables ----------
MI=[m for d in range(4) for m in itertools.product(range(4),repeat=3) if sum(m)==d]
IX={m:i for i,m in enumerate(MI)}; NJ=len(MI)
T=np.zeros((NJ,NJ,NJ))
for a in MI:
    for b in MI:
        c=tuple(x+y for x,y in zip(a,b))
        if c in IX: T[IX[a],IX[b],IX[c]]=1
DZ=np.zeros((3,NJ,NJ))               # d/dz_i : coef -> coef
for m in MI:
    for i in range(3):
        if m[i]>0:
            n=list(m); n[i]-=1; DZ[i,IX[tuple(n)],IX[m]]=m[i]
def jm(sub,a,b):
    x,y=sub.split('->'); p,q=x.split(',')
    return np.einsum(p+'X,'+q+'Y,XYZ->'+y+'Z',a,b,T,optimize=True)
class J:                              # used by the lambdified metric functions
    __array_priority__=1000
    def __init__(s,c): s.c=np.asarray(c)
    def __add__(s,o):
        if isinstance(o,J): return J(s.c+o.c)
        c=s.c.astype(complex if np.iscomplexobj(o) else s.c.dtype).copy(); c[0]+=o; return J(c)
    __radd__=__add__
    def __neg__(s): return J(-s.c)
    def __sub__(s,o): return s+(-o)
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o): return J(np.einsum('i,j,ijk',s.c,o.c,T)) if isinstance(o,J) else J(s.c*o)
    __rmul__=__mul__
    def comp(s,d):                    # f(s), d=[f,f',f''/2,f'''/6] at the centre
        n=J(s.c.copy()); n.c[0]=0; r=J(np.zeros(NJ))+d[3]
        for k in (2,1,0): r=r*n+d[k]
        return r
    def __pow__(s,p):
        x=s.c[0]; return s.comp([x**p,p*x**(p-1),p*(p-1)/2*x**(p-2),p*(p-1)*(p-2)/6*x**(p-3)])
    def __truediv__(s,o): return s*(o**-1.) if isinstance(o,J) else s*(1/o)
    def __rtruediv__(s,o): return (s**-1.)*o
def _sin(x):
    if isinstance(x,J): a=x.c[0]; return x.comp([np.sin(a),np.cos(a),-np.sin(a)/2,-np.cos(a)/6])
    return np.sin(x)
def _cos(x):
    if isinstance(x,J): a=x.c[0]; return x.comp([np.cos(a),-np.sin(a),-np.cos(a)/2,np.sin(a)/6])
    return np.cos(x)
def _sqrt(x): return x**.5
# ---------- backgrounds ----------
class BG:
    def __init__(s,name):
        X=sp.symbols('t x y z',real=True); t,x,y,z=X; eta=sp.diag(-1,1,1,1); s.name=name
        if name=='schw':              # Schwarzschild in Kerr-Schild form, 2m=0.4 (exact vacuum, with shift)
            r=sp.sqrt(x*x+y*y+z*z); l=sp.Matrix([1,x/r,y/r,z/r]); g=eta+sp.Rational(2,5)/r*l*l.T
            s.th=np.zeros(4)
        elif name=='pert':            # delta + smooth time-dependent perturbation, with balancing one-form theta
            R=np.random.default_rng(4); g=sp.zeros(4)+eta
            for a in range(4):
                for b in range(a,4):
                    k=R.normal(size=4)*1.2; ph=R.random()*6; q=.12*R.normal()
                    f=q*sp.sin(sum(float(k[i])*X[i] for i in range(4))+float(ph)); g[a,b]+=f
                    if a!=b: g[b,a]+=f
            s.th=np.array([.5,.3,-.4,.2])
        elif name=='flat': g=eta; s.th=np.zeros(4)
        idx=[(a,b) for a in range(4) for b in range(a,4)]; s.idx=idx
        e=[g[a,b] for a,b in idx]; de=[sp.diff(f,v) for v in X for f in e]; dde=[sp.diff(f,v) for v in X for f in de]
        mod=[{'sin':_sin,'cos':_cos,'sqrt':_sqrt},'numpy']
        s.f0=sp.lambdify(X,e+de,mod,cse=True); s.f1=sp.lambdify(X,e+de+dde,mod,cse=True)
    def _pack(s,v,n,shape,cast):
        v=[cast(q) for q in v]; out=[]; pos=0
        for k in range(n):
            blk=np.array(v[pos:pos+10*4**k]).reshape((4,)*k+(10,)+shape); pos+=10*4**k
            M=np.zeros((4,)*k+(4,4)+shape)
            for c,(a,b) in enumerate(s.idx):
                M[(slice(None),)*k+(a,b)]=blk[(slice(None),)*k+(c,)]; M[(slice(None),)*k+(b,a)]=blk[(slice(None),)*k+(c,)]
            out.append(M)
        return out
    def jets(s,t,X):
        z=[]
        for i in range(3):
            c=np.zeros(NJ); c[0]=X[i]; m=[0,0,0]; m[i]=1; c[IX[tuple(m)]]=1; z.append(J(c))
        def cast(q):
            if isinstance(q,J): return q.c
            c=np.zeros(NJ); c[0]=q; return c
        return s._pack(s.f0(t,*z),2,(NJ,),cast)          # g, dg[c,a,b]
    def pts(s,t,x):                                     # x:(n,3) -> g(n,4,4), dg(n,c,a,b), ddg(n,d,c,a,b)
        n=len(x); r=s._pack(s.f1(t,x[:,0],x[:,1],x[:,2]),3,(n,),lambda q:np.broadcast_to(np.asarray(q,float),(n,)))
        return [np.moveaxis(q,-1,0) for q in r]
def jinv(g):
    Y=np.zeros_like(g); Y[...,0]=np.linalg.inv(g[...,0])
    for _ in range(3): Y=2*Y-jm('ab,bc->ac',Y,jm('ab,bc->ac',g,Y))
    return Y
# ---------- ODEs of the packet ----------
SYM=[(a,b) for a in range(4) for b in range(a,4)]
def pack(X,P,M,C,a0,a1): return np.concatenate([X,P,M.ravel(),C.ravel(),a0.ravel(),a1.ravel()]).astype(complex)
def unpack(c): return c[:3].real,c[3:6].real,c[6:15].reshape(3,3),c[15:42].reshape(3,3,3),c[42:58].reshape(4,4),c[58:106].reshape(3,4,4)
def jpoly(c0,c1=None,c2=None,c3=None):
    """c0+c1.z+zc2z/2+c3zzz/6, prefixed indices first"""
    sh=np.shape(c0); r=np.zeros(sh+(NJ,),complex); r[...,0]=c0
    for i in range(3):
        m=[0,0,0]; m[i]=1
        if c1 is not None: r[...,IX[tuple(m)]]+=c1[i]
        for j in range(3):
            m2=m.copy(); m2[j]+=1
            if c2 is not None: r[...,IX[tuple(m2)]]+=c2[i,j]/2
            for k in range(3):
                m3=m2.copy(); m3[k]+=1
                if c3 is not None: r[...,IX[tuple(m3)]]+=c3[i,j,k]/6
    return r
def coef(j,order):
    """jet -> derivative tensors, derivative indices first"""
    if order==0: return j[...,0]
    r=j
    if order==1: return np.array([np.einsum('...j,kj->...k',r,DZ[i])[...,0] for i in range(3)])
    return np.array([coef(np.einsum('...j,kj->...k',r,DZ[i]),order-1) for i in range(3)])
def wave(bg,t,X,P,M,C):
    """jet of the local wave covector k_a(z), a root of g^{ab}k_a k_b=0"""
    g,dg=bg.jets(t,X); gi=jinv(g); k=np.zeros((4,NJ),complex)
    for i in range(3): k[1+i]=jpoly(P[i],M[i],C[i])
    A0=gi[0,0,0].real; B0=(gi[0,1:,0]@P).real; C0=(P@gi[1:,1:,0]@P).real
    r=[(-B0+s*np.sqrt(B0*B0-A0*C0))/A0 for s in(1,-1)]
    tau=[q for q in r if A0*q+B0>0][0]                  # k^0>0
    k[0,0]=tau
    for _ in range(3):                                   # Newton
        ku=jm('ab,b->a',gi,k); H=jm('a,a->',ku,k); d=J(H)*(J(2*ku[0])**-1.); k[0]-=d.c
    return g,dg,gi,k
def rhs(bg,t,c,full=False):
    X,P,M,C,a0,a1=unpack(c); g,dg,gi,k=wave(bg,t,X,P,M,C)
    ku=jm('ab,b->a',gi,k); iu0=(J(ku[0])**-1.).c; V=(ku[1:,0]/ku[0,0]).real
    q=-k[0]                                              # Phi_t=-q
    dP=(-coef(q,1)+M@V).real; dM=-coef(q,2)+np.einsum('ijk,k->ij',C,V); dC=-coef(q,3)
    GL=.5*(np.einsum('abdX->dabX',dg)+np.einsum('badX->dabX',dg)-dg); Gam=jm('cd,dab->cab',gi,GL)
    dgi=-jm('ab,dbc->dac',gi,jm('dab,bc->dac',dg,gi))
    hess=np.zeros((4,4,NJ),complex)
    for i in range(3):
        hess[0,1+i]=hess[1+i,0]=k[0]@DZ[i].T
        for j in range(3): hess[1+i,1+j]=k[1+i]@DZ[j].T
    num=.5*jm('a,a->',k,jm('ab,b->a',dgi[0],k))+jm('i,i->',ku[1:],hess[0,1:]); hess[0,0]=-jm(',->',num,iu0)
    box=jm('ab,ab->',gi,hess-jm('cab,c->ab',Gam,k))
    a=jpoly(a0,a1)
    # connection: nabla_l a_{mn} = d_l a - G^r_{lm}a_{rn}-G^r_{ln}a_{mr}, plus K_l m^r=(th_m d_l^r - g_{lm}th^r)/2
    thu=np.einsum('abX,b->aX',gi,bg.th)
    K=-np.einsum('rlmX->lmrX',Gam).astype(complex)+.5*np.einsum('m,lr,X->lmrX',bg.th,np.eye(4),np.eye(NJ)[0])-.5*jm('lm,r->lmr',g,thu)
    Kk=jm('l,lmr->mr',ku,K); aa=jm('mr,rn->mn',Kk,a); aa=aa+np.einsum('mnX->nmX',aa)
    adv=sum(jm(',mn->mn',ku[1+i],np.einsum('mnX,YX->mnY',a,DZ[i])) for i in range(3))
    F=-jm(',mn->mn',iu0,adv+aa+.5*jm(',mn->mn',box,a))   # = a_t(x)
    da0=coef(F,0)+np.einsum('i,iab->ab',V,a1); da1=coef(F,1)
    return pack(V,dP,dM,dC,da0,da1)
def star(gi,U,V): tr=lambda Z:np.sum(gi*Z); return np.einsum('ab,ac,bd,cd->',U,gi,gi,V)-.5*tr(U)*tr(V)
def harm_basis(gi,k):
    M=np.zeros((4,10),complex)
    for c,(a,b) in enumerate(SYM):
        U=np.zeros((4,4)); U[a,b]=U[b,a]=1; M[:,c]=U@(gi@k)-.5*np.sum(gi*U)*k
    return np.linalg.svd(M)[2][4:].conj()
def tosym(v):
    U=np.zeros((4,4),complex)
    for c,(a,b) in zip(v,SYM): U[a,b]=U[b,a]=c
    return U
def init(bg,X,P,seed=2,cub=.3,gauge=True):
    """random harmonic polarisation (with trace and pure gauge parts), random chirp M, random cubic phase; a1 = particular solution preserving the gauge + random kernel element"""
    R=np.random.default_rng(seed); rn=lambda *s:R.normal(size=s)+1j*R.normal(size=s)
    S=R.normal(size=(3,3))*.3; M=1j*(np.eye(3)+.2*(S+S.T))+.3*(R.normal(size=(3,3))); M=(M+M.T)/2
    C=rn(3,3,3)*cub; C=sum(np.transpose(C,p) for p in itertools.permutations(range(3)))/6
    g,dg,gi,k=wave(bg,0.,X,P,M,C); k0=k[:,0]; gi0=gi[...,0]
    B=harm_basis(gi0,k0); a0=tosym(rn(6)@B); s=star(gi0,a0,a0.conj()).real
    if s<.3*np.abs(a0).max()**2: return init(bg,X,P,seed+100,cub,gauge)
    # L(z)a = k^#.a - tr a k/2 ; solve L0 a1_i = -(d_i L) a0
    ku=jm('ab,b->a',gi,k)
    L=np.einsum('aX,ab->bX',ku,a0)-.5*jm(',b->b',np.einsum('abX,ab->X',gi,a0),k); r=-coef(L,1)
    ML=np.zeros((4,10),complex)
    for c,(a,b) in enumerate(SYM):
        U=np.zeros((4,4)); U[a,b]=U[b,a]=1; ML[:,c]=U@(gi0@k0)-.5*np.sum(gi0*U)*k0
    a1=np.array([tosym(np.linalg.pinv(ML)@r[i]+(rn(6)@B)*.3) for i in range(3)]) if gauge else np.zeros((3,4,4),complex)
    n=1/np.sqrt(s); return pack(X,P,M,C,a0*n,a1*n)
# ---------- the packet and its first and second derivatives ----------
def field(bg,t,c,N,zeta,skew=None,freezeP=False,afix=None):
    """returns points x, weights dx, h, dh, ddh (normalised so that the integral is O(1))"""
    w=N**-.5; eps=1/N; X,P,M,C,a0,a1=unpack(c)
    cd=rhs(bg,t,c); d=1e-4; cdd=(rhs(bg,t+d,c+d*cd)-rhs(bg,t-d,c-d*cd))/(2*d)
    L=np.linalg.cholesky(M.imag); z=w*np.linalg.solve(L.T,zeta.T).T; n=len(z)
    U=[unpack(c),unpack(cd),unpack(cdd)]; V=cd[:3].real; Vd=cdd[:3].real
    # E=(i/eps)(P.z+zMz/2), time derivatives of the coefficients in the first index
    def phase(P,M): return (1j/eps)*(z@P+.5*np.einsum('ni,ij,nj->n',z,M,z)),(1j/eps)*(P+z@M),(1j/eps)*M
    def amp(Cs,A0s,A1s):              # product of the three groups of amplitude coefficients: A=a0+a1z+(i/6eps)C zzz a0
        pass
    E=[phase(u[1],u[2]) for u in U]
    c3=[(1j/6/eps)*np.einsum('ni,nj,nk,ijk->n',z,z,z,u[3]) for u in U]
    c3z=[(1j/2/eps)*np.einsum('nj,nk,ijk->ni',z,z,u[3]) for u in U]
    c3zz=[(1j/eps)*np.einsum('nk,ijk->nij',z,u[3]) for u in U]
    if skew is not None:              # positive control: a non-even packet (1+s.Y)
        c3=[q+(z@skew/w if i==0 else 0) for i,q in enumerate(c3)]; c3z=[q+(skew/w if i==0 else 0) for i,q in enumerate(c3z)]
    a=[u[4] for u in U]; b=[u[5] for u in U]
    f=lambda i,j:c3[i][:,None,None]*a[j]; fz=lambda i,j:np.einsum('ni,ab->niab',c3z[i],a[j]); fzz=lambda i,j:np.einsum('nij,ab->nijab',c3zz[i],a[j])
    lin=lambda j:a[j]+np.einsum('ni,iab->nab',z,b[j])
    A=lin(0)+f(0,0); At=lin(1)+f(1,0)+f(0,1); Att=lin(2)+f(2,0)+2*f(1,1)+f(0,2)      # d/dt|_z
    Az=b[0]+fz(0,0); Azt=b[1]+fz(1,0)+fz(0,1); Azz=fzz(0,0)
    def tot(f_t,f_z): return f_t-np.tensordot(V,np.moveaxis(f_z,1,0),1)
    # D_t=dt|_z - V.dz
    if afix is not None:                  # non-even packet preserving the gauge: amplitude=(1+s.Y)(a0+a1 z)+w a', with the product term of a1 and a'
        sz=z@skew/w; za=np.einsum('ni,iab->nab',z,b[0]); A=A+w*afix+sz[:,None,None]*za
        Az=Az+np.einsum('i,nab->niab',skew/w,za)+np.einsum('n,iab->niab',sz,b[0]); q2=np.einsum('i,jab->ijab',skew/w,b[0]); Azz=Azz+q2+np.swapaxes(q2,0,1)
    A_t=At-np.einsum('i,niab->nab',V,Az)
    A_ti=Azt-np.einsum('j,nijab->niab',V,Azz)
    A_tt=Att-np.einsum('i,niab->nab',Vd,Az)-2*np.einsum('i,niab->nab',V,Azt)+np.einsum('i,j,nijab->nab',V,V,Azz)
    e_z=E[0][1]; e_zz=np.broadcast_to(E[0][2],(n,3,3)); e_t=E[1][0]-e_z@V; e_ti=E[1][1]-E[0][2]@V
    if freezeP: e_z=np.broadcast_to((1j/eps)*P,(n,3)); e_t=-e_z@V     # ablation: freeze P+wD_Y to P
    e_tt=E[2][0]-e_z@Vd-2*E[1][1]@V+V@E[0][2]@V
    dE=np.concatenate([e_t[:,None],e_z],1); ddE=np.zeros((n,4,4),complex)
    ddE[:,0,0]=e_tt; ddE[:,0,1:]=ddE[:,1:,0]=e_ti; ddE[:,1:,1:]=e_zz
    dA=np.concatenate([A_t[:,None],Az+0*A_ti],1); ddA=np.zeros((n,4,4,4,4),complex)
    ddA[:,0,0]=A_tt; ddA[:,0,1:]=ddA[:,1:,0]=A_ti; ddA[:,1:,1:]=Azz
    ex=np.exp(E[0][0].real)*eps; exi=np.exp(1j*E[0][0].imag)                     # eps w^{-3/2}, w^{-3} cancels dx=w^3 dzeta/detL
    h=A; dh=dA+np.einsum('nc,nab->ncab',dE,A)
    ddh=ddA+np.einsum('nd,ncab->ndcab',dE,dA)+np.einsum('nc,ndab->ndcab',dE,dA)+np.einsum('ndc,nab->ndcab',ddE+np.einsum('nd,nc->ndc',dE,dE),A)
    fac=(ex*exi)
    return X+z,1/np.linalg.det(L),h*fac[:,None,None],dh*fac[:,None,None,None],ddh*fac[:,None,None,None,None]
# ---------- truncated algebra (1,s,t,st) and the exact Ricci tensor ----------
def mul(sub,a,b):
    e=lambda x,y:np.einsum(sub,x,y,optimize=True); o=[None]*4
    P=[(0,0,0),(1,0,1),(1,1,0),(2,0,2),(2,2,0),(3,0,3),(3,3,0),(3,1,2),(3,2,1)]
    for k,i,j in P:
        if a[i] is None or b[j] is None: continue
        r=e(a[i],b[j]); o[k]=r if o[k] is None else o[k]+r
    return o
add=lambda a,b,s=1:[(y if s==1 or y is None else -y) if x is None else (x if y is None else x+s*y) for x,y in zip(a,b)]
tr_=lambda a,sub:[None if x is None else np.einsum(sub,x) for x in a]
def ricci(A,dA,ddA,h,dh,ddh):
    """g=A+s h+t hbar : Ricci and C_n=g_{nr}g^{ab}(Gamma(g)-Gamma(A)); returns the four components in the algebra"""
    Ai=np.linalg.inv(A); up=lambda x:np.einsum('nab,nbc,ncd->nad',Ai,x,Ai,optimize=True); hb=h.conj()
    hu=up(h); X=np.einsum('nab,nbc,ncd->nad',hu,hb,Ai,optimize=True)
    gi=[Ai,-hu,-hu.conj(),X+np.swapaxes(X,1,2)]
    du=[dA,dh,dh.conj(),None]; ddu=[ddA,ddh,ddh.conj(),None]
    low=lambda x:None if x is None else .5*(np.einsum('n...abd->n...dab',x)+np.einsum('n...bad->n...dab',x)-x)
    GL=[low(x) for x in du]; dGL=[low(x) for x in ddu]
    dgi=[None if x is None else -x for x in mul('nab,ndbc->ndac',gi,mul('ndab,nbc->ndac',du,gi))]
    G=mul('ncd,ndab->ncab',gi,GL); dG=add(mul('necd,ndab->necab',dgi,GL),mul('ncd,nedab->necab',gi,dGL))
    R=add(tr_(dG,'nccab->nab'),tr_(dG,'nbcac->nab'),-1)
    R=add(R,mul('nd,ndab->nab',tr_(G,'nccd->nd'),G)); R=add(R,mul('ncbd,ndac->nab',G,G),-1)
    return R,G,dG,Ai
def quad(A,Ai,Y):
    """P_A(Y,Yb), S_A(Y,Yb) : st-coefficients, algebraic, A evaluated at the point; Y=nabla^A h"""
    n=len(A); du=[None,Y,Y.conj(),None]; gi=[Ai,None,None,None]
    # needs the quadratic part of d(g^{-1}): d g^{ab}=-(g du g)
    low=lambda x:None if x is None else .5*(np.einsum('nabd->ndab',x)+np.einsum('nbad->ndab',x)-x)
    GL=[low(x) for x in du]; dgi=[None if x is None else -x for x in mul('nab,ndbc->ndac',gi,mul('ndab,nbc->ndac',du,gi))]
    G=mul('ncd,ndab->ncab',gi,GL); dG=mul('necd,ndab->necab',dgi,GL)
    R=add(tr_(dG,'nccab->nab'),tr_(dG,'nbcac->nab'),-1); R=add(R,mul('nd,ndab->nab',tr_(G,'nccd->nd'),G)); R=add(R,mul('ncbd,ndac->nab',G,G),-1)
    div=mul('naab,nbmc->nmc',dgi,du)[3]; dC=mul('neab,ncab->nec',dgi,GL)[3]
    P=R[3]+.5*div-.5*(dC+np.swapaxes(dC,1,2)); return P,P-.5*div
def grid(m=10,r=6.):
    s=np.linspace(-r,r,2*m+1); G=np.stack(np.meshgrid(s,s,s,indexing='ij'),-1).reshape(-1,3); G=G[(G**2).sum(1)<r*r+1e-9]
    return G,(s[1]-s[0])**3
def evolve(bg,c0,ts):
    ts=list(ts)
    if max(ts)==0: return [c0]
    s=solve_ivp(lambda t,c:rhs(bg,t,c),(0,max(ts)),c0,method='DOP853',rtol=1e-11,atol=1e-12,t_eval=ts); return list(s.y.T)
def mass(bg,t,c):
    X,P,M,C,a0,a1=unpack(c); g,dg,gi,k=wave(bg,t,X,P,M,C); k0=k[:,0].real; g0=g[...,0]; gi0=gi[...,0]
    mu=np.sqrt(-np.linalg.det(g0)); nu=(gi0@k0)[0]
    return 2*mu*nu*star(gi0,a0,a0.conj()).real*np.pi**1.5/np.sqrt(np.linalg.det(M.imag)),mu,nu,k0,gi0
