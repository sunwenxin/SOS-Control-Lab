# 试读版教材插图

这里是 [试读版教材](../SOS-Control.pdf) 使用的十幅矢量图。用 XeLaTeX 编译 [main.tex](../main.tex) 时请保留目录名和文件名。

- 第 7 页的区间图可在工程根目录运行 `python plot_interval.py` 单独生成。
- 重画其余九幅图前，请在工程根目录运行 `python experiments/CartPendulumSOS/run.py --angle 20` 恢复书中的初始条件，再执行 `python make_figures.py`。

重画会覆盖对应的 PDF。仅编译教材时无需运行这两组命令。
