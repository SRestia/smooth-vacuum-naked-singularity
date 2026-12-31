"""Quadratic stress of one Gaussian packet tested against a smooth function, compared with null dust on the
central geodesic. Random start, momentum, polarisation, chirp, cubic phase and test function, at time 0.4.
The error should decrease like w^2 (no term of order w). Usage: python single_packet.py schw | pert"""
import sys,time; from packet_field import *
name=sys.argv[1]; t0=time.time(); bg=BG(name); zeta,dv=grid(8,5.6); R=np.random.default_rng(77)
Ns=[1e3,1e4,1e5]; W=np.array([N**-.5 for N in Ns]); allp=[]
for s in range(8):
    X=R.normal(size=3); X*=1.3/np.linalg.norm(X); P=R.normal(size=3); P/=np.linalg.norm(P)
    if name=='schw' and X@P<0: P=-P                       # do not aim at the singularity
    c0=init(bg,X,P,seed=10+s,cub=1.); m0=mass(bg,0,c0)[0]; t=.4; c=evolve(bg,c0,[t])[0]; Xt=c[:3].real
    xc=Xt+.6*R.normal(size=3); b=2*R.normal(size=3); phi=lambda x:np.exp(-((x-xc)**2).sum(-1)/2)*(1.3+np.sin(x@b))
    m,mu,nu,k,gi=mass(bg,t,c); pred=-m0*np.outer(k,k)/(4*mu*nu)*phi(Xt); E=[]
    for N in Ns:
        I=0
        for Z in np.array_split(np.arange(len(zeta)),4):
            x,dl,h,dh,ddh=field(bg,t,c,N,zeta[Z]); I=I+np.einsum('n,nab->ab',phi(x)*dl*dv,ricci(*bg.pts(t,x),h,dh,ddh)[0][3])
        E.append((I-pred).real)
    E=np.array(E); e=np.abs(E).reshape(3,-1).max(1); p=np.log(e[:-1]/e[1:])/np.log(10**.5); allp+=list(p)
    co=np.linalg.solve(np.stack([W,W**2,W**4],1),E.reshape(3,-1))
    print('  packet %d  |prediction|=%.3f  error at N=1e3,1e4,1e5: %.2e %.2e %.2e  power of w %.3f %.3f  |c1|/|c2|=%.1e'%(s,np.abs(pred).max(),*e,*p,np.abs(co[0]).max()/np.abs(co[1]).max()))
print(name,'range of powers %.3f to %.3f'%(min(allp),max(allp)),'time',round(time.time()-t0,1))
