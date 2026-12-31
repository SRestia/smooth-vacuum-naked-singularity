"""Random tests of Lemma F4.1: after the gauge correction the instantaneous quadratic symbol of two
harmonic waves vanishes to second order in the angle, in all ten components."""
import numpy as np
rng=np.random.default_rng(1)
# truncated algebra in s,t mod s^2,t^2 : arrays stacked on axis0 (1,s,t,st)
def mul(sub,a,b):
    o=[None]*4
    o[0]=np.einsum(sub,a[0],b[0])
    o[1]=np.einsum(sub,a[0],b[1])+np.einsum(sub,a[1],b[0])
    o[2]=np.einsum(sub,a[0],b[2])+np.einsum(sub,a[2],b[0])
    o[3]=np.einsum(sub,a[0],b[3])+np.einsum(sub,a[3],b[0])+np.einsum(sub,a[1],b[2])+np.einsum(sub,a[2],b[1])
    return np.array(o)
def randA():
    e=np.eye(3)+.25*rng.normal(size=(3,3)); g3=e@e.T
    al=1+.2*rng.random(); be=.2*rng.normal(size=3)
    A=np.zeros((4,4)); A[1:,1:]=g3; A[0,1:]=A[1:,0]=g3@be; A[0,0]=-al**2+be@g3@be
    return A,g3,al,be
def null(A,g3,al,be,xi,s):
    n=np.sqrt(xi@np.linalg.solve(g3,xi)); return np.r_[be@xi-s*al*n,xi],n   # (-p_s, xi)
def harm(A,k):   # random complex U with U(k#,.)=1/2 tr U k
    Ai=np.linalg.inv(A)
    idx=[(a,b) for a in range(4) for b in range(a,4)]
    M=np.zeros((4,10))
    for c,(a,b) in enumerate(idx):
        U=np.zeros((4,4)); U[a,b]=U[b,a]=1
        M[:,c]=U@(Ai@k)-.5*np.sum(Ai*U)*k
    u,s,vh=np.linalg.svd(M); N=vh[4:].T
    c=N@(rng.normal(size=6)+1j*rng.normal(size=6))
    U=np.zeros((4,4),complex)
    for cc,(a,b) in zip(c,idx): U[a,b]=U[b,a]=cc
    return U
def bil(A,U,V,k,l):
    """coefficient st of: P(du,du), S, full Ric for u=sU e^{ikx}+tV e^{ilx}, M=A const"""
    Ai=np.linalg.inv(A)
    Z=np.zeros((4,4),complex)
    g=np.array([A+0j,U,V,Z])
    gi=np.array([Ai+0j,-Ai@U@Ai,-Ai@V@Ai,Ai@U@Ai@V@Ai+Ai@V@Ai@U@Ai])
    du=np.zeros((4,4,4,4),complex); du[1]=1j*np.einsum('a,bc->abc',k,U); du[2]=1j*np.einsum('a,bc->abc',l,V)
    ddu=np.zeros((4,4,4,4,4),complex); ddu[1]=-np.einsum('d,a,bc->dabc',k,k,U); ddu[2]=-np.einsum('d,a,bc->dabc',l,l,V)
    dgi=-mul('dab,bc->dac',mul('ab,dbc->dac',gi,du),gi)
    def low(x): # Gamma_{d,ab}
        return .5*(np.einsum('...abd->...dab',x)+np.einsum('...bad->...dab',x)-np.einsum('...dab->...dab',x))
    GL=low(du); dGL=low(ddu)            # dGL[e,d,a,b]
    G=mul('cd,dab->cab',gi,GL)
    dG=mul('ecd,dab->ecab',dgi,GL)+mul('cd,edab->ecab',gi,dGL)
    Ric=np.einsum('zccab->zab',dG)-np.einsum('zbcac->zab',dG)+mul('ccd,dab->ab',G,G)-mul('cbd,dac->ab',G,G)
    # C_nu = g_{nu r} g^{ab} Gamma^r_{ab} = g^{ab} GL_{nu,ab}
    dC=mul('eab,nab->en',dgi,GL)+mul('ab,enab->en',gi,dGL)
    symC=.5*(dC+np.swapaxes(dC,1,2))
    div=mul('aab,bmn->mn',dgi,du)+mul('ab,abmn->mn',gi,ddu)
    P=Ric+.5*div-symC
    S=P-.5*mul('aab,bmn->mn',dgi,du)
    return P[3],S[3],Ric[3]
def E2(S,Pv,js=3):
    Ai=None; tot=0
    lam=rng.random(js); lam/=lam.sum(); Vs=[]
    for j in range(js):
        v=np.array([np.r_[1,.25*rng.normal(size=3)] for _ in range(4)]); w=rng.random(4); w/=w.sum()
        V=sum(wi*vi/(Pv@vi) for wi,vi in zip(w,v)); Vs.append(V)
        E=np.eye(4)-np.outer(Pv,V); tot=tot+lam[j]*E@S@E.T
    return tot,lam,Vs
def test(qK,HK,s0,s1,s2,geom):
    global rng
    A,g3,al,be=randA(); Ai=np.linalg.inv(A)
    e=np.linalg.cholesky(g3) # xi = e * orthonormal comps
    d=rng.normal(size=3); d/=np.linalg.norm(d); t=np.cross(d,rng.normal(size=3)); t/=np.linalg.norm(t)
    out=[]
    for th in [1e-1,1e-2,1e-3]:
        if geom=='in':  # two inputs at angle th (sign adjusted)
            k3=e@d*s1; l3=HK*(e@(np.cos(th)*d+np.sin(th)*t))*s2
        else:           # first input and output independent
            k3=e@d*s1; x3=qK*(e@(np.cos(th)*d+np.sin(th)*t))*s0; l3=x3-k3
        rs=np.random.default_rng(5)
        k,K=null(A,g3,al,be,k3,s1); l,H=null(A,g3,al,be,l3,s2); Pv,q=null(A,g3,al,be,k3+l3,s0)
        Om=(k+l-Pv)[0]
        rng=np.random.default_rng(7)
        U=harm(A,k); V=harm(A,l); 
        U/=K*np.abs(U).max(); V/=H*np.abs(V).max()
        Pq,S,R=bil(A,U,V,k,l)
        dU=-Ai@U@Ai; dV=-Ai@V@Ai
        S2=Pq+.5*((l@dV@k)*U+(k@dU@l)*V)
        assert np.abs(S-S2).max()<1e-9*(1+np.abs(S).max()),np.abs(S-S2).max()
        EE,_,_=E2(S,Pv)
        m=-2*EE-((Pv-l)@dV@k)*U-((Pv-k)@dU@l)*V
        n0=min(K,H,q); r=max(K,H)/min(K,H)
        out.append((abs(Om)/n0/th**2, np.abs(m).max()/(r*th**2), np.abs(S).max(), (np.abs(m)/(r*th**2)).round(2)))
    return out
rng=np.random.default_rng(3)
for name,args in {'equal signs, comparable':(0,.7,1,1,1,'in'),'equal signs, h<<k':(0,.03,1,1,1,'in'),'opposite signs, low output':(.02,0,1,1,-1,'out'),'opposite signs, comparable':(0,.5,1,1,-1,'in'),'opposite signs, low output, negative branch':(.02,0,-1,1,-1,'out')}.items():
    o=test(*args); print(name); 
    for x in o: print('   Om/(n0 th^2)=%.3g  max|m|/(r th^2)=%.3g  |S|=%.3g'%x[:3])
    print('   components |m|/(r th^2), th=1e-3:', [o[2][3][a,b] for a in range(4) for b in range(a,4)])
# same-beam limit
rng=np.random.default_rng(11)
A,g3,al,be=randA(); Ai=np.linalg.inv(A); k,K=null(A,g3,al,be,rng.normal(size=3),1); U=harm(A,k)
_,S,R=bil(A,U,U.conj(),k,-k)
tr=lambda X:np.sum(Ai*X)
pair=np.einsum('ab,ac,bd,cd->',U,Ai,Ai,U.conj())-.5*tr(U)*tr(U.conj())
print('same packet: S vs -1/2 k k <U,U*>:',np.abs(S+.5*np.outer(k,k)*pair).max(),np.abs(S).max(),np.abs(R-S).max())
