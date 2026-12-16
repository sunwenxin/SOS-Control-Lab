"""Illustration for the S-procedure. Run with python plot_interval.py."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import font_manager as fm

fonts = {f.name for f in fm.fontManager.ttflist}
family = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC",
                            "SimHei", "Arial Unicode MS") if f in fonts), None)
if family is None:
    raise RuntimeError("Please install a Chinese font, e.g. Noto Sans CJK SC.")
mpl.rcParams.update({"font.family": family, "mathtext.fontset":"stix", "font.size":10,
                     "pdf.fonttype":42, "axes.unicode_minus":False})
ink, jade, rust, gray = "#14364a", "#00766f", "#b74f23", "#486172"
fig, ax = plt.subplots(figsize=(6.42, 2.06))
fig.subplots_adjust(left=.059, bottom=.162, top=.965, right=.972)
p=np.linspace(-.42,1.55,600)
ax.set_xlim(p[0],p[-1])
ax.set_ylim(-1.48,1.48)
ax.axvspan(0,1,color="#def1ee",lw=0)
ax.axhline(0,c=gray,lw=.75)
for i in [0,1]:
    ax.axvline(i,c="#82aaa6",lw=.85,ls=":")
ax.set_yticks([-1,0,1])
ax.set_xticks([0,.5,1,1.5],labels=["0","0.5","1","1.5"])
ax.tick_params(which="both", color="#abc2c6",labelcolor=gray, length=2,pad=3,labelsize=9)
ax.spines[["top","right","left"]].set_visible(False)
ax.spines["bottom"].set_color("#b6caca")
ax.plot(p,1-p**2,c=ink,lw=2.0,zorder=2)
ax.plot(p,2*p*(1-p),c=rust,lw=1.85,ls=(0,(4,1.5)),zorder=3)
ax.text(.5,1.17,"要证明非负的区间",color=jade,ha="center",fontsize=9.4)
ax.annotate(r"$f(p)=1-p^2$",xy=(-.30,.91),xytext=(-.405,1.135),color=ink,fontsize=11.6)
ax.annotate(r"$2g(p)=2p(1-p)$",xy=(.12,.21),xytext=(.14,-.68),color=rust,fontsize=11.6,
            arrowprops={"arrowstyle":"-","lw":.9,"color":rust})
ax.scatter([1],[0],c=ink,s=24,zorder=4)
ax.annotate("两条曲线在此相切",xy=(1,0),xytext=(1.05,.87),fontsize=9.2,color=ink,
            arrowprops={"arrowstyle":"->","color":ink,"lw":.8})
ax.text(1.54,.09,"$p$",ha="right",color=gray,fontsize=11)
ax.text(.53,-1.26,r"$f(p)-2g(p)=(1-p)^2\geq 0$",ha="center",color=jade,fontsize=11.4)
fig.savefig(Path(__file__).resolve().parent/"figures"/"interval.pdf",metadata={"Creator":"GPT Astra"})
