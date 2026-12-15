"""Rebuild both traces, verify the design and save all results. Units are SI."""
from pathlib import Path
from pendulum import *
import json
import argparse

if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE to enable certificate checks.")

ROOT=Path(__file__).resolve().parent

def check(sol):
    X,P,T,K=sol['X'],sol['P'],sol['T'],sol['K']
    G,S=sol['G'],sol['S']
    a=sol['alpha']
    # Evaluate the coefficient-matching discrepancy of the recovered gains.
    err=0.
    for u in (0.,.5,1.):
        c=1-T*T*u/2
        h=1-T*T*u/6
        D=1+mu-mu*c**2
        A=np.array([[0,D,0,0],[0,0,-mu*c*h,0],[0,0,0,D],[0,0,(1+mu)*h,0]])
        B=np.array([[0.,1.,0.,-c]]).T
        H=(A+B@(K[0]+u*K[1])[None,:])@X
        W=np.vstack([E,u*E])
        err=max(err,np.linalg.norm(-H-H.T-2*a/wn*D*X
                  -W.T@G@W-u*(1-u)*S-sol['margin']*E,ord=2))
    # Lagrange basis at 0,1/2,1 has absolute sum <= 5/4.
    lower=sol['margin']+2*min(0.,np.linalg.eigvalsh(G)[0])+.25*min(0.,np.linalg.eigvalsh(S)[0])-1.25*err
    assert lower>0 and np.linalg.eigvalsh(X)[0]>0 and sol['residual']<1e-6
    # If roundoff places X33 slightly above T², shrink V<=1.
    rho=min(1.,T*T/X[2,2])
    W=X[3,3]*rho
    R=np.sqrt(X[2,2])
    kmax=max(np.sqrt(k@X@k) for k in [K[0],K.sum(axis=0)])
    # On V<=rho, |a_hat|<=A sqrt(V), dimensionless acceleration.
    A=kmax+mu*R
    C=T**4/24
    J=R*T**4/120
    beta=mu*(J*(W+1)+R*C+2*C*A)
    gamma=J+C*A+beta
    loss=wn*(np.sqrt(P[1,1])*beta+np.sqrt(P[3,3])*gamma)
    Fmax=M*g*(kmax+mu*R*W)*np.sqrt(rho)
    assert Fmax<sol['force']+1e-5 and a>loss and np.sqrt(rho*X[0,0])*L<=sol['rail']+1e-6
    return dict(Gram_residual=err,Q_lower=lower,rho=rho,max_rest_angle_deg=np.rad2deg(np.sqrt(rho/P[2,2])),
                force_bound_N=Fmax,loss_per_s=loss,true_rate_per_s=a-loss)

def settle(t,e,tolerance):
    j=np.flatnonzero(abs(e)>tolerance)
    return 0. if not len(j) else (float(t[j[-1]+1]) if j[-1]<len(t)-1 else None)

def main(angle=20.):
    s=design()
    proof=check(s)
    if abs(angle)>proof['max_rest_angle_deg']:
        raise ValueError('Outside the verified ellipsoid. Choose a smaller angle or redesign.')
    t,x,F,V=sim(s,angle,True,end=8.)
    _,p,Fp,Vp=sim(s,angle,False,end=8.)
    z=x/scale
    deriv=np.array([2*u@s['P']@rhs(ti,u,s,True) for ti,u in zip(t,z)])
    assert V[0]<=proof['rho']+1e-8 and (deriv+2*proof['true_rate_per_s']*V).max()<1e-9
    assert np.max(abs(F))<=s['force'] and np.max(abs(x[:,0]))<=s['rail']
    # Independent force and moment balance on the exact model.
    zd=np.array([rhs(ti,u,s,True) for ti,u in zip(t,z)])*scale
    co,si=np.cos(x[:,2]),np.sin(x[:,2])
    np.testing.assert_allclose((M+m)*zd[:,1]+m*L*(co*zd[:,3]-si*x[:,3]**2),F,atol=1e-10)
    np.testing.assert_allclose(L*zd[:,3]+co*zd[:,1],g*si,atol=1e-10)
    theta=np.rad2deg(x[:,2])
    diff=np.rad2deg(x[:,2]-p[:,2])
    results=dict(theta0_deg=angle,max_abs_x_m=max(abs(x[:,0])),peak_x_time_s=t[np.argmax(abs(x[:,0]))],
                 peak_force_N=max(abs(F)),min_theta_deg=min(theta),max_angle_error_deg=max(abs(diff)),
                 max_x_error_mm=1000*max(abs(x[:,0]-p[:,0])),theta_1deg_settle_s=settle(t,theta,1.),
                 position_1cm_settle_s=settle(t,x[:,0],.01),V0=V[0],V_end=V[-1],
                 final_theta_deg=theta[-1],final_x_m=x[-1,0])
    header='time_s,x_m,velocity_m_s,theta_rad,omega_rad_s,force_N,V,dVdt,x_hat_m,v_hat_m_s,theta_hat_rad,omega_hat_rad_s,force_hat_N,V_hat,angle_error_deg'
    np.savetxt(ROOT/'traces.csv',np.column_stack((t,x,F,V,deriv,p,Fp,Vp,diff)),
               header=header,comments='',delimiter=',',fmt='%.13g')
    report=dict(plant=dict(M=M,m=m,L=L,g=g),solution=s,certificate=proof,results=results)
    (ROOT/'solution.json').write_text(json.dumps(report,indent=2,default=lambda a:a.tolist()),encoding='utf8')
    print(json.dumps(dict(proof=proof,simulation=results),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--angle',type=float,default=20.)
    main(p.parse_args().angle)
