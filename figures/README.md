# 讲义插图

这里保存了 [GPT Astra 讲义](../SOS-Control.pdf) 使用的九幅矢量图。用 XeLaTeX 编译 [main.tex](../main.tex) 时请保留本目录和文件名。

重绘时，先在工程根目录运行 `python experiments/CartPendulumSOS/run.py --angle 20` 恢复书中的初始条件，再执行 `python make_figures.py`。重绘会覆盖本目录中的同名 PDF。
