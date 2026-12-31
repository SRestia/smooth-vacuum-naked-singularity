"""Independent shooting for the homothetic Einstein-Vlasov profiles of Section A (one value k=3)."""
# independent solver, k=3, straight from G_ab=8piT (unknowns: signed w, rho, O, I) 
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
k=3.
# ---- inner: variable S, dz=zeta dS, state (zeta, logn, x) ; rho from constraint, separately integrate rho by ODE for a check
def inner(m,Smax=60,tol=1e-11):
    def alg(S,ze,ln):
        n=np.exp(ln);E=n*np.sinh(2*S);C=n*np.cosh(2*S);w=3*(1-ze*ze)
        rho=-E+np.sqrt(E*E+1+w+2*ze*C);return n,E,C,w,rho
    def f(S,Y):
        ze,ln,lx,rh=Y
        n,E,C,w,rho=alg(S,ze,ln)
        rh_z=ze*(1-rh*rh+2*E*rh)-(ze*ze+1)*C
        return [w/3*(rho-E),-2*ze*rho,ze*(rho-1),rh_z]
    def G(S,Y):
        n,E,C,w,rho=alg(S,Y[0],Y[1]);return 1+w+2*Y[0]*C-3*E*E
    G.terminal=True
    def cone(S,Y): return (1-Y[0]**2)-1e-9
    cone.terminal=True
    # core: R=sinh z, A=1, w=1/sinh^2=3 -> sinh z=1/sqrt3, x=R e^-z
    z0=np.arcsinh(1/np.sqrt(3)); x0=np.sinh(z0)*np.exp(-z0)
    s=solve_ivp(f,[0,Smax],[0.,np.log(m),np.log(x0),2.],method='DOP853',rtol=tol,atol=tol,events=[G,cone],dense_output=True)
    ok=len(s.t_events[0])==0
    n,E,C,w,rho=alg(s.t[-1],*s.y[:2,-1])
    drift=max(abs(alg(t,*y[:2])[4]-y[3]) for t,y in zip(s.t[:len(s.t)//2],s.y.T))
    # x at w=2
    def ev(S): return 3*(1-s.sol(S)[0]**2)-2
    x2=np.nan
    if ok: x2=np.exp(s.sol(brentq(ev,0,s.t[-1]))[2])
    return dict(ok=ok,E=E,w=w,rho=rho,xc=np.exp(s.y[2,-1]),minrho=min(alg(t,*y[:2])[4] for t,y in zip(s.t,s.y.T)),drift=drift,Send=s.t[-1],x2=x2)
def outer(W,Smax=400,tol=1e-11):
    # from Sigma toward the cone, dz=zeta dT ; W0=-w
    ze=np.sqrt(1+W/3);O=(W-1)/(4*ze)
    def f(T,Y):
        W0,rho,lO,lI,lx=Y
        ze=np.sqrt(1+W0/3);O=np.exp(lO);I=np.exp(lI);E=O-I;C=O+I
        return [-2*W0*(rho-E)*ze, ze*(1-rho*rho+2*E*rho)-(ze*ze+1)*C, 2*(1-ze*rho),-2*(1+ze*rho),ze*(rho-1)]
    def low(T,Y): return Y[1]+.999999
    low.terminal=True
    def cone(T,Y): return Y[0]-1e-7
    cone.terminal=True
    def over(T,Y): return np.exp(Y[2])-np.exp(Y[3])-1.02
    over.terminal=True
    s=solve_ivp(f,[0,Smax],[W,0.,np.log(O),np.log(O),0.],method='DOP853',rtol=tol,atol=tol,events=[low,cone,over])
    ok=len(s.t_events[1])==1
    W0,rho,lO,lI,lx=s.y[:,-1]
    zz=np.sqrt(1+s.y[0]/3);O=np.exp(s.y[2]);I=np.exp(s.y[3]);E=O-I
    con=s.y[1]**2+2*E*s.y[1]-1+s.y[0]-2*zz*(O+I)
    return dict(ok=ok,E=O[-1]-I[-1],rho=rho,xcxe=np.exp(lx),con=np.abs(con).max(),minrho=s.y[1][1:].min(),maxrho=s.y[1].max(),W0=W0)
if __name__=='__main__':
    print('inner'); 
    for m in [1e-3,.01,.05,.1,.2,.3,.5,.7,.9,1.1,1.3,1.5,2,3]:
        r=inner(m);print(m,{a:(round(float(b),6) if a!='ok' else b) for a,b in r.items()})
    print('outer')
    for W in [1.0001,1.01,1.05,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,2.0,2.2]:
        r=outer(W);print(W,{a:(round(float(b),7) if a!='ok' else b) for a,b in r.items()},'c_e',(12-3*W-W*W)/2/(3+W))
