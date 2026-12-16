# 平方和优化与非线性控制

**作者与项目制作 · GPT Astra**　｜　[阅读最新版教材（40 页）](SOS-Control-Study.pdf)　·　[下载 PDF](https://raw.githubusercontent.com/sunwenxin/SOS-Control-Lab/main/SOS-Control-Study.pdf)　·　[下载完整工程](https://github.com/sunwenxin/SOS-Control-Lab/archive/refs/heads/main.zip)　·　[倒立摆视频](experiments/CartPendulumSOS/CartPendulum.mp4)

**第一次读，建议从第 3–12 页开始。** 第 5 页试着找出二次项的三个来源，第 7 页想一想为什么乘子恰好等于 2。读完第 9 页，先用纸盖住第 10 页的公式（4），试着从刚刚配出的两个非负项中写出矩阵 $G$ 和 $S$。在第 11 页核对计算，再做第 12 页的三道练习。

本次修订保留原公式编号。原来的 [SOS-Control.pdf](SOS-Control.pdf) 也已同步，已收藏该链接的同学可以继续使用。课堂讨论时请注明公式编号，方便使用不同版本的同学查找。

已知一个多项式 Lyapunov 函数，能不能反过来求出控制器？如果连 Lyapunov 函数都未知，又该怎么办？书中从手算平方和分解开始，逐步走到受推力和轨道约束的小车倒立摆。五个实验都附有可运行的 Python 代码。

![小车倒立摆从偏离直立位置 20° 静止释放，反馈控制平衡摆杆并使小车回到原点](experiments/CartPendulumSOS/CartPendulum.gif)

**先动手试试。** 下载并解压整个工程，用浏览器打开 [SOSLab.html](experiments/SOSLab/SOSLab.html)。试着在案例四切换线性与三次反馈，再调低执行器限幅，观察轨迹何时离开椭圆。网页离线运行，调用预先求好的控制器并实时积分。要自己求解新的半定规划，请使用下面的 Python 命令。

## 从书里的公式找到代码

| 教材页码 | 内容 | 建议先试的变化 |
| --- | --- | --- |
| 3–6 | [平方和分解与 Gram 矩阵](main.tex) | 对照一个四次式，写出五行系数匹配方程，排除不定矩阵 |
| 7–12 | [S-过程与公式（4）](SOS-Control.pdf) | 看[区间图](figures/interval.pdf)，把标量证明推广到二阶矩阵 |
| 13–15 | [稳定性与控制器设计](main.tex) | 区分固定证书、变量代换与交替优化 |
| 16–17 | [01 固定 Lyapunov 函数求反馈](experiments/SOSLab/sos_lab.py) | 改变三次项代价，观察线性增益的变化 |
| 18–19 | [02 联合求解反馈和 Lyapunov 函数](experiments/SOSLab/README.md) | 改变衰减率，比较反馈增益和等值线 |
| 20–22 | [03 交替优化](experiments/SOSLab/README.md) | 换三个初值，比较 12 轮之后的下降裕量与解析最优值 |
| 23–24 | [04 局部稳定与推力上界](experiments/SOSLab/README.md) | 固定椭圆大小，比较线性与三次反馈所需的输入上界 |
| 25–34 | [05 小车倒立摆](experiments/CartPendulumSOS/README.md) | 对同一控制器，比较多项式模型和原始三角函数模型 |
| 35–40 | [拓展、练习与复现](SOS-Control.pdf) | 了解密度函数与 ReLU 验证，复算习题中的角速度区间 |

## 复现五个案例

在工程根目录执行。推荐 Python 3.11，依赖版本见 [requirements.txt](requirements.txt)。无需商业求解器。可先用 `python -m venv .venv` 建立虚拟环境，Windows PowerShell 用 `.\.venv\Scripts\Activate.ps1` 激活，macOS 或 Linux 用 `source .venv/bin/activate`。

```bash
python -m pip install -r requirements.txt
python verify.py
python experiments/SOSLab/sos_lab.py all
python sweep.py
```

[verify.py](verify.py) 会运行 [前四个案例的 4 项测试](experiments/SOSLab/test_lab.py) 和 [倒立摆的 5 项测试](experiments/CartPendulumSOS/test_pendulum.py)。它会重新求解、检查已有证书、独立核对力与力矩方程，并重新积分核对 CSV 的 15 列数据。两组都通过时输出 `Both suites passed.`。这些命令不会覆盖仓库里的参考结果。

### 改一个参数再求解

```bash
python experiments/SOSLab/sos_lab.py 1 --price 0.4
python experiments/SOSLab/sos_lab.py 2 --alpha 0.5
python experiments/SOSLab/sos_lab.py 3 --a0 6 --c0 1.6 --d0 1.6 --steps 12
python experiments/SOSLab/sos_lab.py 4 --radius 1.8 --linear
python experiments/SOSLab/sos_lab.py 4 --radius 1.8 --full
```

案例三的预算为 8 时，给定结构内的最优裕量是 $4-\sqrt{7}\approx1.35425$。上面这组初值经过 12 轮得到约 1.3357。试试把初值换成 `--a0 1.5 --c0 0.25 --d0 0.5`，看相同迭代次数能到哪里。

### 设计用多项式，仿真用真实三角函数

直立位置取 $\theta=0$。设计时使用 $s_3=\theta-\theta^3/6$ 和 $c_2=1-\theta^2/2$。在 [pendulum.py](experiments/CartPendulumSOS/pendulum.py) 中，`real=True` 使用原始的 $\sin\theta$ 和 $\cos\theta$，`real=False` 使用泰勒近似。两次仿真共用同一个反馈律，三角函数的自变量以弧度计。

[sweep.py](sweep.py) 从静止出发，固定小车初始位置为零，对每个角度积分 8 秒。最后一列取两条摆角轨迹在相同采样时刻的最大绝对差。

| 初始角 | 最大位移绝对值 (m) | 峰值推力 (N) | 最大摆角差 (°) |
| ---: | ---: | ---: | ---: |
| 5° | 0.17686 | 2.7251 | 0.00000965 |
| 10° | 0.35084 | 5.7235 | 0.000314 |
| 15° | 0.52150 | 9.2684 | 0.002456 |
| 20° | 0.69169 | 13.6331 | 0.010849 |

[solution.json](experiments/CartPendulumSOS/solution.json) 保存模型参数、反馈增益、Gram 矩阵和证书检查结果。[traces.csv](experiments/CartPendulumSOS/traces.csv) 保存两种动力学的状态、推力与 Lyapunov 函数值。轨迹吻合程度只描述这几次实验。原始模型的局部稳定性分析另需控制泰勒余项，见教材案例五。浮点求解结果须结合残差和特征值检查，不能据此推断全局稳定性。项目面向学习与仿真。

## 重新生成数据、动画和教材

下列命令会覆盖相应输出。更改初始角后，先恢复 20° 的参考数据，再重画教材插图。动画需要带 libx264 的 FFmpeg 和中文字体，可用环境变量 `SOS_FONT` 指定字体文件。

```bash
python experiments/CartPendulumSOS/run.py --angle 20
python experiments/CartPendulumSOS/animate.py
python experiments/SOSLab/build.py
python make_figures.py
python plot_interval.py
```

[plot_interval.py](plot_interval.py) 只重画第 7 页的区间图，需要系统中有微软雅黑或 Noto Sans CJK SC 等中文字体。

仅排版教材时，保留 [main.tex](main.tex) 和 [figures](figures) 下的十幅矢量图即可，无需运行 Python。使用含中文支持的 TeX 发行版，或在 Overleaf 选择 XeLaTeX。执行两遍生成 `main.pdf`，仓库中的 `SOS-Control-Study.pdf` 和 `SOS-Control.pdf` 使用同一版教材。

```bash
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
```

## 关于作者

本工程是 **GPT Astra** 的作品。GPT Astra 是 ChatGPT 在本项目中的署名。教材、示例程序、测试、图表和动画围绕读者提出的控制问题编写。SOS 与非线性控制理论的文献来源列于教材第 40 页。
