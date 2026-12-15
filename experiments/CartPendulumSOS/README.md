# 用多项式 SOS 控制真实三角函数模型的小车倒立摆

## 复现

默认从竖直向右偏转 20° 静止释放，小车在原点。MP4 的前 1 秒为初始定格，仿真 0 至 3 秒以半速展示，随后 5 秒以原速展示，结束时定格 1.5 秒。图中深色实线表示已经走过的真实动力学轨迹，浅色线表示同一次仿真的完整轨迹。底部误差由两次独立闭环积分计算。

已附上控制器、SOS 证书与仿真数据。在解压目录运行以下命令。建议用 Python 3.11。重画动画需要系统中有 ffmpeg，含 libx264 编码器。中文字体默认查找微软雅黑等系统字体，可用环境变量 SOS_FONT 指向本地中文 ttc 或 ttf 文件。

~~~powershell
python -m pip install -r requirements.txt
python run.py --angle 20
python animate.py
~~~

换初始角可用 --angle 10 或 --angle -15。run.py 会重新求解，覆盖同目录的 solution.json 和 traces.csv。animate.py 读取这两份结果，生成 CartPendulum.mp4。只有默认参数的动画经过画面校核。若要改参数，请看 pendulum.py 中的 design() 和文件开头的物理常数。改变物理参数后须对应修改 animate.py 的文字、轨道位置与坐标量程。不要把超出检查范围的仿真当成稳定性证明。

- pendulum.py 实现 SOS 控制器综合、反馈律和两套动力学。
- run.py 检查矩阵正定性、泰勒余项影响、真实模型的力平衡与转动方程，并导出结果。
- solution.json 包含 X、P、K、两个 Gram 矩阵 G 和 S、残差及性能数据。
- traces.csv 每秒记录 300 个间隔。含 hat 的列对应近似模型，其余状态和控制输入来自真实模型。角度和角速度以弧度计，末列为以度表示的带符号角差。控制力以 N 计。

## 1. 真实动力学

无摩擦水平小车，质量 $M=1$ kg。轻质刚杆长度 $\ell=0.65$ m，末端质点 $m=0.15$ kg。$g=9.81$ m/s²。状态为 $(x,\dot x,\theta,\dot\theta)$。向右为正，摆杆竖直向上时 $\theta=0$，向右倾为正。小车受水平力 $F$，摆球坐标为 $(x+\ell\sin\theta,\ell\cos\theta)$。

$$
(M+m)\ddot x +m\ell(\cos\theta\,\ddot\theta-\sin\theta\,\dot\theta^2)=F,
\qquad \ell\ddot\theta=g\sin\theta-\ddot x\cos\theta .
$$

故

$$
\ddot x=\frac{F+m\sin\theta(\ell\dot\theta^2-g\cos\theta)}{M+m-m\cos^2\theta}.
$$

真实仿真始终在这组方程中使用真实三角函数。对照仿真将同一组方程中的正弦和余弦各自替换为

$$
s=\theta-\theta^3/6,\qquad c=1-\theta^2/2.
$$

两套仿真各自读取自身状态，用同一个多项式反馈律独立更新控制力。DOP853 积分，最大步长 0.01 s，相对容差 $2\times10^{-11}$，绝对容差 $10^{-13}$。这是理想连续状态反馈，未加入传感器噪声、时延、离散采样和摩擦。

## 2. 从控制力到矩阵 SOS

定义 $\nu=\sqrt{g/\ell}$、$\tau=\nu t$、$\mu=m/M$ 和无量纲状态

$$
z=\left(x/\ell,\ \dot x/(\ell\nu),\ \theta,\ \dot\theta/\nu\right)^T.
$$

设计区间 $|\theta|\le T=32^\circ$，计算中使用弧度。记 $p=\theta^2/T^2\in[0,1]$，$h=1-T^2p/6$，$c=1-T^2p/2$，$s=h\theta$，$D=1+\mu-\mu c^2$。选取力反馈

$$
F=Mg\left[(K_0+pK_1)z-\mu s z_4^2\right].
$$

最后一项补偿设计模型中的离心项。它使用三次泰勒式，即使在真实模型仿真中也不变。默认解的两行增益约为

$$
\begin{aligned}
K_0&=[0.113659,\ 0.713532,\ 3.130024,\ 1.953233],\\
K_1&=[0.358013,\ 2.042669,\ 2.179081,\ 3.471113].
\end{aligned}
$$

精确到求解器输出位数的系数见 solution.json。这里 K 直接用于正号公式。角度为正时小车先向右加速，使支点追上摆球。

代入近似模型，消去正分母后有

$$
D\,dz/d\tau=[A(p)+B(p)(K_0+pK_1)]z,
$$

$$
A(p)=\begin{bmatrix}
0&D&0&0\\0&0&-\mu hc&0\\0&0&0&D\\0&0&(1+\mu)h&0
\end{bmatrix},\qquad B(p)=(0,1,0,-c)^T.
$$

取 $V=z^TPz$，以 $X=P^{-1}$，$Y_i=K_iX$ 为决策变量，设 $\alpha=0.70$ s⁻¹。令 $\mathrm{He}(H)=H+H^T$，要求

$$
Q(p)=-\mathrm{He}(A(p)X+B(p)(Y_0+pY_1))-2(\alpha/\nu)DX
=\epsilon I+\begin{bmatrix}I\\pI\end{bmatrix}^{T}
G\begin{bmatrix}I\\pI\end{bmatrix}+p(1-p)S
$$

其中 $G\succeq0,\ S\succeq0,\ \epsilon=2\times10^{-4}$。两个矩阵多项式最高都是二次，因此在 $p=0,1/2,1$ 三点逐项要求矩阵**相等**就能确定恒等式。正性由整个区间上的 Gram 表示保证。设计模型因此满足 $\dot V\le-2\alpha V$。

约束 $X\succeq10^{-5}I$、$X\succeq r e_3 e_3^T$。限制 $X$ 对角线，使 $V\le1$ 的坐标投影不超过 2 m、3.5 m/s、32° 和 6 rad/s。再用 Schur 补在 $p=0,1$ 两端限制线性组合 $Y_0+pY_1$ 的椭球上界，预留离心补偿项，保证 27 N 的力预算。最大化 $r-10^{-4}(\|Y_0\|^2+\|Y_1\|^2)$，以扩大原点静止释放时可覆盖的偏角。一个凸 SDP 同时给出反馈与 Lyapunov 函数。32° 是多项式证书使用的区间边界，并不意味着任意状态或 32° 静止释放都满足椭球约束。

## 3. 真实模型上的余项复核

取 $\rho=\min(1,T^2/X_{33})$。在 $V\le\rho$ 内，令 $R=\sqrt{X_{33}}$，$W=\rho X_{44}$，$C=T^4/24$，$J=RT^4/120$。由泰勒余项和椭球上的线性函数上界有

$$
|\sin\theta-s|\le J\sqrt V,\quad |\cos\theta-c|\le C,\quad |z_4|^2\le W,\quad |\theta|\le R\sqrt V.
$$

设 $k=\max_{p=0,1}\sqrt{(K_0+pK_1)X(K_0+pK_1)^T}$，$A_*=k+\mu R$，则设计模型无量纲小车加速度满足 $|\hat a|\le A_*\sqrt V$。真实模型与设计模型的两个无量纲分母均不小于 1。比较分子和分母，得到

$$
|a-\hat a|\le\beta\sqrt V,\qquad
\beta=\mu[J(W+1)+RC+2CA_*].
$$

由转动方程，角加速度的无量纲差值不超过 $\gamma\sqrt V$，其中 $\gamma=J+CA_*+\beta$。利用 $|(Pz)_i|\le\sqrt{P_{ii}V}$，转回秒计时后

$$
\dot V_{\rm true}\le -2(\alpha-\delta)V,\qquad
\delta=\nu\left(\sqrt{P_{22}}\beta+\sqrt{P_{44}}\gamma\right).
$$

本次 $\rho=1$，$\delta\approx0.20236$ s⁻¹，$\alpha-\delta\approx0.49764$ s⁻¹，下降条件有正裕量。原点静止释放时，$V(0)=P_{33}\theta_0^2$，故本椭球覆盖的初始角为 $|\theta_0|\le\sqrt{\rho/P_{33}}\approx20.53^\circ$。这是一个充分范围，不能据此断言范围外必然失稳。

数值检查还把恢复增益后的矩阵恒等式残差、Gram 矩阵特征值的浮点偏差从裕量中扣除。默认计算得到 $Q(p)$ 最小特征值的估计下界约 $2\times10^{-4}$。上述数值证书使用浮点运算，未作有理数精确或区间算术形式化认证。

## 4. 默认结果

| 量 | 数值 |
| --- | ---: |
| 首次向右运动的最大位移 | 0.69169 m |
| 对应时间 | 0.6733 s |
| 最小摆角 | −13.3824° |
| 控制力绝对峰值 | 13.6331 N |
| 真实与近似模型最大摆角差 | 0.01085° |
| 真实与近似模型最大小车位移差 | 0.5249 mm |
| 8 s 时的摆角 | −0.00644° |
| 8 s 时的小车位置 | −0.5101 mm |

以上峰值由 300 Hz 输出序列统计。2.80 s 后摆角在剩余观测窗口内保持在 ±1°，3.74 s 后小车位置保持在 ±1 cm。
