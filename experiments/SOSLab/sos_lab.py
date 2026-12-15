"""SOS 控制器设计的四个实验。依赖 numpy、cvxpy 和 clarabel。
各函数均返回可直接序列化的字典。运行 python sos_lab.py --help 查看参数。
"""
import argparse
import json
import math
import numpy as np
import cvxpy as cp


def solve(problem):
    """只接受通过数值状态检查的解，不能用仿真替代 SDP。"""
    if not problem.is_dcp():
        raise ValueError("子问题非凸，请先固定其中一组变量。")
    problem.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9,
                  tol_feas=1e-9, max_iter=300)
    if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError("SDP 求解失败，状态为 " + str(problem.status))
    return problem.status


def mineig(M):
    return float(np.linalg.eigvalsh(np.array(M, dtype=float))[0])


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def mat(a, b, d):
    return cp.bmat([[a, b], [b, d]])


def scalar(a=2., rate=.4, price=.4):
    """01  x' = x + a x³ − x⁵ + u。固定 V=x²/2，求 u=−k1 x−k3 x³。"""
    if min(a, price, rate) <= 0:
        raise ValueError("a、rate、price 必须为正。")
    k1, k3 = cp.Variable(), cp.Variable()
    # −V' − 2 rate V = [x,x³] Q [x,x³]ᵀ。通过交叉项容纳负的 x⁴ 系数。
    Q = mat(k1-1-rate, (k3-a)/2, 1.)
    prob = cp.Problem(cp.Minimize(k1+price*k3), [Q >> 0, k3 >= 0])
    status = solve(prob)
    # 解析解复核。用解析值消除锥边界上的微小数值误差。
    b = min(price, a/2)
    gains = [1+rate+b*b, a-2*b]
    expected = gains[0]+price*gains[1]
    check(abs(prob.value-expected) < 1e-6 and mineig(Q.value) > -1e-6,
          "标量算例未通过解析复核。")
    return dict(a=a, rate=rate, price=price, k=gains, b=b,
                k_sdp=[float(k1.value), float(k3.value)], status=status,
                min_eig=mineig(Q.value), objective=expected, gap=abs(prob.value-expected))


def joint(alpha=.5, damping=1.):
    """02  q'=v, v'=q+q³+u。一次矩阵 SOS 联合搜索 P 和反馈增益。"""
    if alpha <= 0 or damping < 0:
        raise ValueError("alpha 必须为正，damping 非负。")
    X = cp.Variable((2, 2), symmetric=True)
    Y0 = cp.Variable((1, 2))
    d = cp.Variable()
    A = np.array([[0., 1.], [1., 0.]])
    B = np.array([[0.], [1.]])
    # Y₂ = −e₁ᵀX − d e₂ᵀ，让 −He(A₂X+BY₂) 精确等于 diag(0,2d)。
    Y2 = -X[0:1, :] - cp.reshape(d, (1, 1), order='F') @ np.array([[0., 1.]])
    F = A@X + B@Y0
    Q0 = -F-F.T-2*alpha*X
    obj = cp.sum_squares(Y0) + cp.sum_squares(Y2)
    prob = cp.Problem(cp.Minimize(obj), [cp.trace(X) == 3, X >> .1*np.eye(2),
                                        Q0 >> .1*np.eye(2), d >= damping])
    status = solve(prob)
    Xn, dn = X.value, float(d.value)
    P = np.linalg.inv(Xn)
    kl = -(Y0.value @ P)[0]
    # 统一记号 u=−k₁q−k₂v−k₃q³−k₄q²v。
    k = [*kl, 1+dn*P[1, 0], dn*P[1, 1]]
    check(min(mineig(Xn), mineig(Q0.value)) > .09999 and dn >= -1e-7
          and abs(np.trace(Xn)-3) < 1e-6 and dn >= damping-1e-6,
          "矩阵证书未通过复核。")
    return dict(alpha=alpha, damping=damping, k=k, P=P.tolist(), X=Xn.tolist(),
                Y0=Y0.value.tolist(), Y2=Y2.value.tolist(), d=dn,
                Q0=Q0.value.tolist(), lambdaX=mineig(Xn), lambda0=mineig(Q0.value),
                status=status, objective=float(prob.value))


def _mats(a, c, d, k):
    """−V'/2 = zᵀQ₂z + q² zᵀQ₄z，其中 z=(q,v)。"""
    h, s, j, l = k[0]-1, k[1], k[2]-1, k[3]
    return mat(c*h, (h+c*s-a)/2, s-c), mat(c*j, (j+c*l-2*d)/2, l)


def alternating(c0=.25, steps=12, budget=8., a0=None, d0=.5):
    """03  V=a q²+2c qv+v²+d q⁴，交替最大化下降裕量 t。"""
    if not (.05 <= c0 <= 2.0 and 1 <= steps <= 100 and budget >= 6):
        raise ValueError("要求 0.05 ≤ c0 ≤ 2，1 ≤ steps ≤ 100，budget ≥ 6。")
    a, c, d = 1.4375+c0*c0 if a0 is None else a0, c0, d0
    if min(a-c*c, d, (budget-2)*(1+c)-a-c-2*d)<=0:
        raise ValueError("初始 V 必须正定，且增益预算须允许严格正的初始裕量。")
    first = [a,c,d]
    hist = []
    eye = np.eye(2)
    for i in range(steps):
        t, K = cp.Variable(), cp.Variable(4)
        Q, S = _mats(a,c,d,K)
        p1 = cp.Problem(cp.Maximize(t),
                        [Q >> t*eye, S >> t*eye, cp.sum(K) <= budget, K >= 0])
        st1 = solve(p1)
        # 最大 t 下的解可能不唯一。解析选择增益和最小的一组，便于复现。
        t1 = min(c*(a-c*c)/(1+c*c), 2*c*d/(1+c*c),
                 ((budget-2)*(1+c)-a-c-2*d)/4)
        check(abs(p1.value-t1)<1e-5 and t1>0, "控制器子问题复核失败。")
        def pair(A,b):
            gamma = max(0., c*A-c*c*b-(1+c*c)*t1)
            s = b+t1+gamma/(1+c)**2
            h = (A+b+2*t1)/(1+c)-s
            return [1+h,s]
        k = pair(a,c)+pair(2*d,0.)
        Qn, Sn = _mats(a,c,d,k)
        l1 = min(mineig(Qn.value),mineig(Sn.value))
        check(l1 >= t1-1e-7 and min(k)>=-1e-8 and sum(k)<=budget+1e-7,
              "控制器或预算未通过复核。")
        # 反向步骤：固定控制器，搜索 V。v² 系数归一化为 1。
        av, cv, dv = cp.Variable(), cp.Variable(), cp.Variable()
        Q, S = _mats(av,cv,dv,k)
        p2 = cp.Problem(cp.Maximize(t), [Q >> t*eye, S >> t*eye,
                          mat(av,cv,1.) >> 0, dv >= 0, cv >= 0])
        st2 = solve(p2)
        # 令两个非对角元为 0，均衡 c*h 和 k₂−c，再复核这个最优解。
        h = min(k[0]-1,k[2]-1)
        c = k[1]/(1+h)
        a = k[0]-1+c*k[1]
        d = (k[2]-1+c*k[3])/2
        Q, S = _mats(a,c,d,k)
        t2 = min(mineig(Q.value),mineig(S.value))
        check(abs(t2-p2.value)<1e-5 and t2>=t1-1e-7 and a>c*c and d>0
              and (not hist or t1>=hist[-1]['t']-1e-7), "Lyapunov 子问题复核失败。")
        hist.append(dict(i=i+1, k=k, V=[a,c,d], tK=t1, t=t2, cost=sum(k),
                         statuses=[st1,st2], err=max(abs(t1-p1.value),abs(t2-p2.value))))
    # 仅针对上述结构及增益预算的全局上界，且可取等。
    cstar = math.sqrt(budget-1)-1
    tstar = cstar*(budget-2-cstar)/(2*(1+cstar))
    return dict(c0=c0,budget=budget,initial=first,hist=hist,tstar=tstar,cstar=cstar)


# 04  用 (p,w) 两变量的幂次字典逐项匹配系数。
def add(*polys):
    out = {}
    for f in polys:
        for e, v in f.items():
            out[e] = out.get(e,0.)+v
    return out


def mul(f,g):
    out = {}
    for (i,j),v in f.items():
        for (a,b),w in g.items():
            key=(i+a,j+b)
            out[key] = out.get(key,0.)+v*w
    return out


def gram(basis, name):
    M = cp.Variable((len(basis),len(basis)),symmetric=True,name=name)
    f = {}
    for i,(a,b) in enumerate(basis):
        for j,(c,d) in enumerate(basis):
            key=(a+c,b+d)
            f[key] = f.get(key,0.)+M[i,j]
    return f,M


def match(f,g):
    return [cp.Constant(0.)+f.get(key,0.) == g.get(key,0.)
            for key in sorted(set(f)|set(g))]


def bounded(R=1.8, rate=.35, linear=False, full=False):
    """04  在 q²+(q+v)²≤R² 最小化不触发限幅所需的峰值上界。"""
    if R<=0 or not 0<rate<1:
        raise ValueError("要求 R>0 且 0<rate<1。")
    # p=q/R，w=(q+v)/R；p'=w−p，w'=w+R²p³−H，u=−R H。
    k = cp.Variable(4)
    U = cp.Variable(nonneg=True)
    H = {(1,0):k[0], (0,1):k[1], (3,0):k[2], (2,1):k[3]}
    D = {(2,0):1-rate, (1,1):k[0]-1, (0,2):k[1]-1-rate,
         (3,1):k[2]-R**2, (2,2):k[3]}
    g = {(0,0):1.,(2,0):-1.,(0,2):-1.}
    b1=[(1,0),(0,1)]
    b2=b1+[(2,0),(1,1),(0,2)]
    S0,M0 = gram(b2,"D0")
    S1,M1 = gram(b1,"D1")
    T0,N0 = gram([(0,0)]+b2,"U0")
    T1,N1 = gram([(0,0)]+b1,"U1")
    # H 为奇函数，单位圆盘中心对称。U−R H ≥0 在圆盘上也推出 U+R H ≥0。
    cD=match(D,add(S0,mul(g,S1)))
    cU=match(add({(0,0):U},mul({(0,0):-R},H)),add(T0,mul(g,T1)))
    mats = [M0,M1,N0,N1]
    cons=[M >> 0 for M in mats]+cD+cU
    if linear:
        cons += [k[2:] == 0]
    prob = cp.Problem(cp.Minimize(U),cons)
    status=solve(prob)
    eig = [mineig(M.value) for M in mats]
    res = [max(float(eq.violation()) for eq in rows) for rows in (cD,cU)]
    check(min(eig)>-1e-6 and max(res)<1e-6, "Gram 矩阵或系数残差过大。")
    h = k.value.copy()
    if linear:
        h[2:]=0.
    # 转回原系统 u=−k₁q−k₂v−k₃q³−k₄q²v。
    gains=[h[0]+h[1], h[1], (h[2]+h[3])/R**2, h[3]/R**2]
    out=dict(R=R, rate=rate, linear=linear, k=gains, h=h.tolist(), U=float(U.value),
             min_eigs=eig, residuals=res, status=status)
    if full:
        out['grams']={M.name():M.value.tolist() for M in mats}
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description="SOS feedback synthesis. Output: JSON.")
    parser.add_argument("case",choices=["1","2","3","4","all"],nargs="?",default="all")
    parser.add_argument("--price",type=float,default=.4)
    parser.add_argument("--alpha",type=float,default=.5)
    parser.add_argument("--c0",type=float,default=.25)
    parser.add_argument("--a0",type=float,default=None)
    parser.add_argument("--d0",type=float,default=.5)
    parser.add_argument("--steps",type=int,default=12)
    parser.add_argument("--budget",type=float,default=8.)
    parser.add_argument("--radius",type=float,default=1.8)
    parser.add_argument("--rate",type=float,default=.35,help="case 4")
    parser.add_argument("--linear",action="store_true",help="case 4")
    parser.add_argument("--full",action="store_true",help="case 4: include Gram matrices")
    args=parser.parse_args()
    cases={"1":lambda:scalar(price=args.price), "2":lambda:joint(args.alpha),
           "3":lambda:alternating(args.c0,args.steps,args.budget,args.a0,args.d0),
           "4":lambda:bounded(args.radius,args.rate,args.linear,args.full)}
    result={n:f() for n,f in cases.items() if args.case in (n,"all")}
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
