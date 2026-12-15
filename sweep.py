"""Reproduce the four initial angles on the same feedback, without changing stored data."""
import sys,json
from pathlib import Path
import numpy as np
folder=Path(__file__).resolve().parent/'experiments'/'CartPendulumSOS'
sys.path.insert(0,str(folder))
from pendulum import sim,M,m,L,g,wn
run=json.loads((folder/'solution.json').read_text(encoding='utf8'))
sol=run['solution']
assert np.allclose([M,m,L,g],[run['plant'][k] for k in ('M','m','L','g')])
for key in ('X','P','K','G','S'):
    sol[key]=np.array(sol[key])
print('deg   V0        peak|x| m    peak|F| N     angle error deg')
for deg in [5.,10.,15.,20.]:
    t,z,f,v=sim(sol,deg,real=True,end=8)
    _,zhat,_,_=sim(sol,deg,real=False,end=8)
    assert v[0]<=run['certificate']['rho']
    val=abs(np.rad2deg(z[:,2]-zhat[:,2])).max()
    print(f'{deg:3.0f}   {v[0]:.6f}   {abs(z[:,0]).max():.6f}     {abs(f).max():.6f}     {val:.8g}')
p=sol['P']
theta=np.pi/9
rates=wn*np.roots([p[3,3],2*p[2,3]*theta,p[2,2]*theta**2-1])
print('Exercise 6, angular rate endpoints (rad/s)', np.sort(rates))
