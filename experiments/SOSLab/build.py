"""重新求解浏览器实验的每一档参数，再把数据嵌入离线页面。"""
from pathlib import Path
import json
import sos_lab as lab

ROOT=Path(__file__).resolve().parent

def collect():
    print("01 | Fixed V", flush=True)
    fixed=[lab.scalar(price=i/10) for i in range(1,15)]
    print("02 | X, Y", flush=True)
    coupled=[lab.joint(alpha=a) for a in [.15,.25,.35,.50,.65,.80,1.,1.2]]
    print("03 | Alternating", flush=True)
    initial=[(1.5,.25,.5), (3.,1.,.8), (6.,1.6,1.6)]
    alt=[lab.alternating(c0=c,a0=a,d0=d) for a,c,d in initial]
    print("04 | Actuator bound", flush=True)
    local=[[lab.bounded(R=r,linear=lin) for lin in (False,True)]
           for r in [.6,1.,1.4,1.8,2.2,2.6,3.]]
    data=[fixed,coupled,alt,local]
    for z in alt:
        print(z['initial'],z['hist'][-1]['t'],set(v for h in z['hist'] for v in h['statuses']))
    print("Max coefficient residual:",max(max(s['residuals']) for pair in local for s in pair))
    print("Worst local Gram eigenvalue:",min(min(s["min_eigs"]) for pair in local for s in pair))
    return data


def render(data):
    src=(ROOT/"template.html").read_text(encoding="utf-8")
    assert src.count("/*DATA*/null")==1
    out=src.replace("/*DATA*/null",json.dumps(data,allow_nan=False,separators=(',',':')))
    (ROOT/"SOSLab.html").write_text(out,encoding="utf-8")
    print("Created SOSLab.html")


if __name__=="__main__":
    render(collect())
