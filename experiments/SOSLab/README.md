# SOS 控制实验室

四个连续时间、多项式状态反馈实验。先双击 **SOSLab.html** 即可离线操作。网页中的每档参数都已经求解，切换时会用对应控制器重新积分。若要改变多项式、目标函数或求解任意参数，请运行 Python 代码。

## 从这里开始

| 实验 | 先做什么 | 观察什么 |
| --- | --- | --- |
| 01 固定 V | 把三次项的代价从 0.4 拉到 1.0 | 三次项逐渐消失，线性增益从 1.56 增至 2.4 |
| 02 联合设计 | 取 α = 0.5，v₀ = 0，将 q₀ 从 1 增到 2.4 | 保持线性增益、删去非线性项后，轨迹可能逃逸 |
| 03 交替优化 | 固定第 12 轮，切换 A、B、C | 比较下降裕量与已知的结构内最优值 |
| 04 输入限幅 | 取 R = 1.8，限幅 4.9，在两种反馈间切换 | 既看轨迹，也看“初值与限幅均满足”提示 |

相图中的横坐标为位置 q，纵坐标为速度 v。可以拖动初值，拖动时间条或回放。场中的箭头仅表示方向。案例 02 和 03 的浅色线是初始 V 的等值线。案例 04 的椭圆是设计区域。每个实验下方都能展开推导。

## 重新求解

建议使用 Python 3.11。已有相应 Python 环境时可从第二组命令开始。以下命令在解压后的 SOSLab 文件夹内运行。

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe sos_lab.py 2 --alpha 0.5
~~~

以下命令中的 python 可替换为上面虚拟环境中的解释器。

~~~powershell
python sos_lab.py 1 --price 0.4
python sos_lab.py 2 --alpha 0.65
python sos_lab.py 3 --a0 6 --c0 1.6 --d0 1.6 --steps 12 --budget 8
python sos_lab.py 4 --radius 1.8 --rate 0.35 --full
python sos_lab.py 4 --radius 1.8 --rate 0.35 --linear
python test_lab.py
python build.py
~~~

- **sos_lab.py** 为核心模型。每个案例返回可直接转为 JSON 的字典。第四例使用 --full 可输出四个 Gram 矩阵。
- **build.py** 定义各档预设，重新求解后把数据嵌入 **template.html** 并生成 **SOSLab.html**。直接打开模板不会加载数据。生成时会覆盖同目录上次生成的页面。
- **test_lab.py** 把结果代回原方程核对。运行单个案例不会改变已有网页。要改变网页中的动力学、次数、初始档位、参数范围或公式时，同步调整模板与求解脚本。
- 求解使用 CLARABEL，无需商用求解器。输入超出设计范围时可能不可行，尤其案例 02 的归一化和特征值约束会限制可选 α。

## 01 · 固定 Lyapunov 函数，只求反馈

设

$$
\dot x=x+a x^3-x^5+u,\quad V=x^2/2,\quad u=-k_1x-k_3x^3.
$$

取 $a=2$，要求 $\dot V\le -2r V$，其中 $r=0.4$。最小化 $k_1+\lambda k_3$，约束 $k_3\ge0$。直接匹配系数有

$$
-\dot V-2rV=
\begin{bmatrix}x\\x^3\end{bmatrix}^{T}
\begin{bmatrix}k_1-1-r&(k_3-a)/2\\(k_3-a)/2&1\end{bmatrix}
\begin{bmatrix}x\\x^3\end{bmatrix}.
$$

要求中间矩阵半正定即可。用 Schur 补得到 $k_1\ge 1+r+(k_3-a)^2/4$。令 $b=\min(\lambda,a/2)$，最优增益为 $k_1=1+r+b^2,\ k_3=a-2b$。这也解释了为什么多项式含有负的四次项系数时仍然可以是平方和。

当 $\lambda=0.4$ 时，$u=-1.56x-1.2x^3$，有精确恒等式

$$
-\dot V-0.8V=(x^3-0.4x)^2.
$$

网页使用解析最优解，输出中的 k_sdp 保存数值解。此例的代价是增益的加权和，不能当作控制能量。

## 02 · 变量替换后一次联合求解

后面三个实验共用振子

$$
\dot q=v,\qquad \dot v=q+q^3+u,\qquad z=(q,v)^T.
$$

统一记 $u=-k_1q-k_2v-k_3q^3-k_4q^2v$。令

$$
A_0=\begin{bmatrix}0&1\\1&0\end{bmatrix},\quad
A_2=\begin{bmatrix}0&0\\1&0\end{bmatrix},\quad B=\begin{bmatrix}0\\1\end{bmatrix},
\quad \dot z=(A_0+q^2 A_2)z+Bu .
$$

取 $V=z^TPz$，令 $X=P^{-1}$，$u=(Y_0+q^2Y_2)Pz$。记 $\mathrm{He}(M)=M+M^T$。约束

$$
X\succeq0.1I,\quad \mathrm{tr}(X)=3,\quad
Q_0=-\mathrm{He}(A_0X+BY_0)-2\alpha X\succeq0.1I,
\quad Y_2=-e_1^TX-de_2^T,\quad d\ge1.
$$

这里 $e_i$ 为标准基向量。最小化 $\|Y_0\|_2^2+\|Y_2\|_2^2$。该目标约束变换变量的大小。最后一个等式让二次系数矩阵恰为 $\mathrm{diag}(0,2d)$，避免无界状态下近零交叉项影响符号。令 $y=Pz$，可以直接复核

$$
-\dot V-2\alpha V = y^TQ_0y+2d q^2y_2^2 .
$$

**手算对照。** 取 $\alpha=0.5$，$X=[1,-1;-1,2]$，$Y_0=[0,-3]$，$d=1$。这个可行点不一定最优。代回得

$$
u=-3q-3v-2q^3-q^2v,\qquad V=q^2+(q+v)^2,
$$
$$
-\dot V-V=v^2+2(q+v)^2+2q^2(q+v)^2 .
$$

可以先检验这组整数解，再看程序求出的方案。实验 02 中删去三次项后，若 $v_0=0,\ q_0>\sqrt{k_1-1}$，则初始加速度指向远离原点的方向，且在这一范围内速度不能由正穿过零变负。

## 03 · 交替求反馈和四次 V

取 $V=aq^2+2cqv+v^2+dq^4$，$a>c^2,\ d>0$。固定 $v^2$ 的系数用于归一化。令 $h=k_1-1,\ j=k_3-1$，则

$$
-\dot V/2=z^T Q_2 z+q^2 z^T Q_4 z ,
$$

$$
Q_2=\begin{bmatrix}ch&(h+ck_2-a)/2\\ *&k_2-c\end{bmatrix},\quad
Q_4=\begin{bmatrix}cj&(j+ck_4-2d)/2\\ *&k_4\end{bmatrix}.
$$

要求 $Q_2,Q_4\succeq tI$，$c\ge0$，$k_i\ge0$，$\sum k_i\le B$，两步均最大化 $t$。先固定 V 求 k，再固定 k 求 V。每一步都可保留上一步的可行解，因此最优裕量在精确计算下不下降。严格性由返回解的复核保证。

### 为什么需要多解选择规则

同一 SDP 可能有多组最优解，下一轮结果会受到影响。本例在两步均运行 SDP 后，另用解析公式复核最优值并选取可复现的解。

固定 V 时，把两个矩阵写成同一形式 $Q=[[ch,(h+cs-A)/2],[*,s-b]]$。两组 $(A,b)$ 分别是 $(a,c)$ 和 $(2d,0)$。在向量 $(1,-c)$ 和 $(1,1)$ 上检验 $Q-tI$ 的二次型，可得

$$
\gamma=cA-c^2 b-(1+c^2)t\ge0,\qquad (1+c)(h+s)\ge A+b+2t.
$$

所以取 $t$ 为以下三个上界中的最小值

$$
\frac{c(a-c^2)}{1+c^2},\quad \frac{2cd}{1+c^2},\quad
\frac{(B-2)(1+c)-a-c-2d}{4}.
$$

再取 $s=b+t+\gamma/(1+c)^2$，$h=(A+b+2t)/(1+c)-s$，使每组增益和最小，此时 $Q-tI$ 等于 $\gamma/(1+c)^2$ 乘以 $[1,-1;-1,1]$。

固定 k 时，用 $c=k_2/(1+\min(h,j))$ 平衡对角项，取 $a=h+ck_2,\ d=(j+ck_4)/2$ 消去两个非对角元。这些解析规则只适合本算例。更换基函数或约束后应重写消元部分，或直接使用 SDP 提供的数值解。

### 一个能求出联合最优值的对照

若 $t>0$，四个对角约束给出 $B\ge 2+2t/c+c+2t$。故

$$
t\le \frac{c(B-2-c)}{2(1+c)},\quad
c_*=\sqrt{B-1}-1,\quad t_*=c_*^2/2.
$$

取 $k_1=k_3=1+t_*/c_*$，$k_2=c_*+t_*$，$k_4=t_*$，按上式消去非对角元即可取等。这里的最优值仅针对所选模板和预算。

| 初始 (a,c,d) | 首轮 t | 第 12 轮 t |
| --- | ---: | ---: |
| (1.5, 0.25, 0.5) | 0.2353 | 0.3247 |
| (3, 1, 0.8) | 0.8000 | 0.8324 |
| (6, 1.6, 1.6) | 1.3254 | 1.3357 |

当 $B=8$ 时，$t_*=4-\sqrt7\approx1.35425$。此处 $t$ 衡量 $-\dot V/2$ 相对 $(1+q^2)\|z\|^2$ 的下界。它与实验 02 的指数衰减参数意义不同。

## 04 · 给定椭圆，求不饱和所需的峰值上界

固定 $V=q^2+(q+v)^2$，在 $V\le R^2$ 内要求 $\dot V\le-2rV$，$r=0.35$。设 $p=q/R,\ w=(q+v)/R$，令 $g=1-p^2-w^2$，则

$$
u=-R H,\quad H=h_1p+h_2w+h_3p^3+h_4p^2w,\quad
\dot p=w-p,\qquad \dot w=w+R^2p^3-H.
$$

禁止三次项时令 $h_3=h_4=0$。最小化 $U$，匹配下面两组多项式系数

$$
D=(1-r)p^2+(h_1-1)pw+(h_2-1-r)w^2+(h_3-R^2)p^3 w+h_4 p^2 w^2=S_0+gS_1 ,
$$
$$
U-RH=T_0+gT_1 .
$$

$D=-\dot V/(2R^2)-r(p^2+w^2)$。四个乘子都是 SOS，单位圆盘中心对称且 H 为奇函数，故第二式也保证 $U+RH\ge0$。程序按以下顺序导出 Gram 矩阵。

| 变量 | 单项式基 |
| --- | --- |
| D0 | p, w, p², pw, w² |
| D1 | p, w |
| U0 | 1, p, w, p², pw, w² |
| U1 | 1, p, w |

如果实际限幅覆盖设计上界且初值落在椭圆内，则由下降条件可知该区域正不变，整个过程中无须进入饱和区。限幅不足时，这套证明不再覆盖整个椭圆，不能直接推出闭环失稳。此例只对给定 V、反馈基和乘子次数优化。

## 计算边界与参考

网页用四阶 Runge–Kutta 法，标量步长 0.001，振子步长 0.002，每 0.01 记录一次。图中的输入峰值取记录点的最大绝对值。当 |q| 超过 6 或 |v| 超过 12 时停止记录。仿真用未舍入的参数。SDP 为浮点数值求解，下载的 Gram 矩阵可用于进一步的高精度复核，数值容差检查不等于有理数精确证明。

以上模型与参数是为演示构造的算例。方法背景可参阅 [Prajna、Papachristodoulou 和 Wu，2004](https://authors.library.caltech.edu/records/y29gh-9s335) 及 [Majumdar、Ahmadi 和 Tedrake，2013](https://dspace.mit.edu/entities/publication/56977800-640a-400a-87bd-831c19fb77db)。
