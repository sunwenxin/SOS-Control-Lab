"""Force-driven cart and point bob. Positive tilt = clockwise from upright."""
import numpy as np
import cvxpy as cp
from scipy.integrate import solve_ivp

M,m,L,g=1.,.15,.65,9.81
mu=m/M
wn=np.sqrt(g/L)
scale=np.array([L,L*wn,1.,wn])
E=np.eye(4)
def design(degrees=32,alpha=.70,force=27.,rail=2.,margin=.0002):
    """Design in dimensionless z, time tau=wn*time. The feedback uses polynomials only."""
    T=np.deg2rad(degrees)
    X=cp.Variable((4,4),symmetric=True)
    Y0=cp.Variable((1,4))
    Y1=cp.Variable((1,4))
    r=cp.Variable(nonneg=True)
    constraints=[X >> 1e-5*E, X-r*np.outer(E[2],E[2]) >> 0,
                 cp.diag(X) <= np.array([rail/L,3.5/(L*wn),T,6./wn])**2]
    # Reserve the centrifugal correction in the physical force budget.
    b=force/(M*g)-mu*T*(6./wn)**2
    if b<=0 or T<=0 or T>1.2:
        raise ValueError('Check angle/force constraints')
    for Y in (Y0,Y0+Y1):
        constraints.append(cp.bmat([[np.array([[b*b]]),Y],[Y.T,X]]) >> 0)
    def Q(t):
        c=1-T*T*t/2
        h=1-T*T*t/6
        D=1+mu-mu*c*c
        A=np.array([[0,D,0,0],[0,0,-mu*h*c,0],[0,0,0,D],[0,0,(1+mu)*h,0]])
        B=np.array([[0],[1],[0],[-c]])
        H=A@X+B@(Y0+t*Y1)
        return -H-H.T-2*alpha/wn*D*X
    # Q(t)-margin I = [I;tI]^T G [I;tI] + t(1-t)S, where t=theta²/T².
    G=cp.Variable((8,8),symmetric=True)
    S=cp.Variable((4,4),symmetric=True)
    constraints.extend([G >> 0,S >> 0])
    for t in (0.,.5,1.):
        W=np.vstack((E,t*E))
        constraints.append(Q(t)-margin*E==W.T@G@W+t*(1-t)*S)
    prob=cp.Problem(cp.Maximize(r-1e-4*(cp.sum_squares(Y0)+cp.sum_squares(Y1))),constraints)
    prob.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
    if prob.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError(prob.status)
    P=np.linalg.inv(X.value)
    return dict(T=T,X=X.value,P=P,K=np.vstack((Y0.value,Y1.value))@P,
                G=G.value,S=S.value,r=r.value,alpha=alpha,force=force,rail=rail,
                status=prob.status,margin=margin,
                residual=max(float(np.max(np.abs(c.violation()))) for c in constraints))

def command(z,sol):
    th,w=z[2],z[3]
    t=(th/sol['T'])**2
    k0,k1=sol['K']
    return (k0+t*k1)@z-mu*(th-th**3/6)*w*w  # F/(Mg)

def rhs(time,z,sol,real=True):
    th,w=z[2],z[3]
    s,c=(np.sin(th),np.cos(th)) if real else (th-th**3/6,1-th**2/2)
    u=command(z,sol)
    a=(u+mu*s*(w*w-c))/(1+mu-mu*c*c)
    return wn*np.array([z[1],a,w,s-a*c])

def sim(sol,deg=20,real=True,end=7,hz=300):
    times=np.linspace(0,end,round(end*hz)+1)
    z0=[0,0,np.deg2rad(deg),0]
    res=solve_ivp(rhs,[0,end],z0,args=(sol,real),method='DOP853',rtol=2e-11,atol=1e-13,
                  max_step=.01,t_eval=times)
    if not res.success:raise RuntimeError(res.message)
    z=res.y.T
    F=np.array([M*g*command(u,sol) for u in z])
    V=np.einsum('ij,jk,ik->i',z,sol['P'],z)
    return times,z*scale,F,V
