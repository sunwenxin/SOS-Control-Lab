"""Create an offline 1600x900 H.264 video with time-locked traces and true geometry.
Requires Pillow, NumPy and ffmpeg. Select a CJK font using SOS_FONT if needed.
"""
import os, math, subprocess, sys, json
from pathlib import Path
from functools import lru_cache
import numpy as np
from PIL import Image,ImageDraw,ImageFont

root=Path(__file__).resolve().parent
A=np.loadtxt(root/'traces.csv',delimiter=',',skiprows=1)
meta=json.loads((root/'solution.json').read_text(encoding='utf-8'))
t,x,vel,th,om,F,V=A.T[:7]
theta=np.rad2deg(th)
angleerr=np.maximum.accumulate(abs(A[:,-1]))
ell=meta['plant']['L']
W,H=1600,900
R=2
fps=30
N=405
bg='#F1F4F6';ink='#102A3D';navy='#102C40';muted='#526C7E';guide='#D4DEE4';teal='#007F79';gold='#C26110';blue='#245FA1'
def fontfile(style):
    home=Path(os.environ.get('WINDIR',r'C:\Windows'))/'Fonts'
    custom=os.environ.get('SOS_FONT')
    if style in ('n','b','m','mb'):
        choices=[home/('consolab.ttf' if style=='mb' else 'consola.ttf' if style=='m' else 'segoeuib.ttf' if style=='b' else 'segoeui.ttf'),
            Path('/usr/share/fonts/truetype/dejavu')/('DejaVuSansMono.ttf' if style.startswith('m') else 'DejaVuSans.ttf')]
    else:choices=[]
    if custom:choices.append(Path(custom))
    choices += [home/('msyhbd.ttc' if style=='cb' else 'msyh.ttc'),
                Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'),Path('/System/Library/Fonts/PingFang.ttc')]
    for p in choices:
        if p.exists():return str(p)
    raise FileNotFoundError("Set SOS_FONT to the path of a CJK font")
@lru_cache(None)
def font(size,style):
    return ImageFont.truetype(fontfile(style),round(size*R))
def xy(a,b):return (round(a*R),round(b*R))
def box(a,b,c,d):return xy(a,b)+xy(c,d)
def txt(a,b,s,size,color=ink,style='c',anchor='lm'):
    dr.text(xy(a,b),s,font=font(size,style),fill=color,anchor=anchor)
def line(coords,color,width=1):
    dr.line([xy(a,b) for a,b in coords],fill=color,width=max(1,round(width*R)),joint='curve')
def circle(a,b,r,co,edge=None,w=1):
    dr.ellipse(box(a-r,b-r,a+r,b+r),co,edge,max(1,round(w*R)))
def rect(a,b,c,d,co,r=0,edge=None,w=1):
    dr.rounded_rectangle(box(a,b,c,d),round(r*R),co,edge,width=max(1,round(w*R)))
def dash(a,b,c,d,col,width=1,step=10):
    count=max(1,round(math.hypot(c-a,d-b)/step))
    for i in range(count):
        v=i/count;u=(i+.57)/count
        line([(a+(c-a)*v,b+(d-b)*v),(a+(c-a)*u,b+(d-b)*u)],col,width)
def blend(a,b,u):
    return tuple(int((1-u)*int(a[i:i+2],16)+u*int(b[i:i+2],16)) for i in (1,3,5))
def grad(a,b,c,d,c1,c2):
    for i in range(round((d-b)*R)):
        dr.line([xy(a,b+i/R),xy(c,b+i/R)],fill=blend(c1,c2,i/((d-b)*R)))
def arrow(a,b,c,d,col,w):
    line([(a,b),(c,d)],col,w)
    u=math.atan2(d-b,c-a)
    dr.polygon([xy(c+math.cos(u)*4,d+math.sin(u)*4)]+[xy(c-13*math.cos(u+q),d-13*math.sin(u+q)) for q in [-.53,.53]],fill=col)
def ball(a,b,r):
    circle(a,b,r+1.8,'#80360F')
    for i in range(60,-1,-1):
        h=1-i/60
        co=blend('#B94D11','#FEA22E',h/.57) if h<=.57 else blend('#FEA22E','#FFE6A5',(h-.57)/.43)
        circle(a-.31*h*r,b-.39*h*r,max(.5,r*i/60),co)
    circle(a-9,b-12,3.5,'#FFF3D0')
def wheel(a,b,phi):
    circle(a,b,19,'#112739');circle(a,b,14,'#637785');circle(a,b,11,'#C9D3D8')
    for i in range(5):
        u=phi+i*2*math.pi/5
        circle(a+8*math.cos(u),b+8*math.sin(u),2.1,'#546470')
    circle(a,b,5,'#3D5669');circle(a,b,2,'#CAD8E1')
def signed(num,n):
    if abs(num)<.5*10**-n:num=0.
    return f'{num:+.{n}f}'.replace('-','−')

# Use one fixed, isotropic scale for the entire shot.
scale=517.
origin=494-(max(x)+min(x))*scale/2
pivot=524
cx=origin+x*scale
bx=cx+ell*scale*np.sin(th)
by=pivot-ell*scale*np.cos(th)
charts=[(theta,'摆角','°',gold,-16,22,[20,0,-15],2),(x,'小车位移','m',blue,-.10,.8,[.8,.4,0],3),(F,'控制力','N',teal,-7,15,[15,0,-5],2)]
def axes(j):
    top=122+j*204
    lo,hi=charts[j][4:6]
    return (lambda a:1091+a*55), (lambda v:top+153-(v-lo)*99/(hi-lo))
def scene():
    global dr
    im=Image.new('RGB',(R*W,R*H),bg)
    dr=ImageDraw.Draw(im)
    rect(38,30,45,89,teal,3)
    txt(64,56,'小车倒立摆',38,ink,'cb')
    txt(293,59,'SOS 非线性反馈控制',28,muted,'cb')
    txt(65,93,'CART  /  INVERTED PENDULUM',14,muted,'mb')
    txt(1090,60,'仿真时间',21,muted)
    rect(36,122,986,724,'#FFFFFF',19,'#DFE7EB')
    rect(1010,122,1564,724,'#FFFFFF',19,'#DFE7EB')
    # Main view
    for j in range(-8,9):
        a=origin+j*.1*scale
        if 59<a<967:
            line([(a,157),(a,594)],'#F1F4F6',.75)
    for j in range(8):
        y=pivot-j*.1*scale
        line([(60,y),(963,y)],'#F1F4F6',.75)
    rect(58,144,259,183,'#E8F5F1',9)
    circle(79,163,5,teal)
    txt(94,163,'真实 sin θ、cos θ',18,'#00655B','cb')
    txt(961,163,'直立为 0°，向右为正',17,muted,'c','rm')
    # Wheel contact surface and ruler
    rect(57,592,965,610,'#40586A',4)
    grad(58,593,964,605,'#7A919F','#B5C5CE')
    line([(59,594),(963,594)],'#E1E9EC',2)
    for a in range(77,960,57):
        line([(a,614),(a+11,605)],'#A1B2BE',1.5)
    for j in range(-40,41):
        u=j*.05; a=origin+scale*u
        if not 62<a<956:continue
        line([(a,622),(a,622+(13 if j%5==0 else 6))],muted if j%5==0 else '#B6C4CE',1.5)
        if j%5==0 and 85<a<940:
            txt(a,651,'0' if j==0 else f'{u:.2f}'.replace('-','−'),16,ink if j==0 else muted,'mb' if j==0 else 'm','mm')
    txt(961,651,'m',17,muted,'b','rm')
    dr.polygon([xy(origin,620),xy(origin-7,611),xy(origin+7,611)],fill=teal)
    line([(60,673),(960,673)],'#E4EAEE')
    txt(68,697,'摆长 0.65 m',18,ink,'cb')
    txt(237,697,'小车 1.00 kg',18,ink,'cb')
    txt(423,697,'摆球 0.15 kg',18,ink,'cb')
    line([(685,697),(719,697)],'#E7A350',3)
    txt(731,697,'摆球轨迹',17,muted)
    arrow(846,697,870,697,teal,3)
    txt(889,697,'控制力',17,muted)
    for j,(v,name,unit,col,lo,hi,ticks,n) in enumerate(charts):
        top=122+204*j
        if j:line([(1032,top-5),(1542,top-5)],'#DBE4E8')
        rect(1036,top+19,1042,top+40,col,2)
        txt(1054,top+29,name,21,ink,'cb')
        X,Y=axes(j)
        for sec in range(0,9,2):
            a=X(sec);line([(a,Y(lo)),(a,Y(hi))],'#E7EDF0')
            txt(a,top+174,str(sec),15,muted,'m','mm')
        txt(1547,top+174,'s',15,muted,'n','mm')
        for val in ticks:
            line([(X(0),Y(val)),(X(8),Y(val))],'#B3C3CD' if val==0 else '#E7EDF0',1)
            txt(X(0)-13,Y(val),str(val).replace('-','−'),15,muted,'m','rm')
        line([(X(t[i]),Y(v[i])) for i in range(0,len(t),4)],blend('#FFFFFF',col,.23),2.5)
    rect(36,747,1564,868,navy,17)
    for a in (700,1193):line([(a,768),(a,846)],'#426071')
    txt(66,779,'控制器设计   /   零点泰勒展开',18,'#A8C8D7','cb')
    txt(66,827,'sin θ ≈ θ − θ³/6        cos θ ≈ 1 − θ²/2',28,'#FFFFFF','b')
    txt(732,779,'真实模型与泰勒模型的累计最大摆角差',18,'#A8C8D7','cb')
    txt(1222,779,'Lyapunov 函数  V(t)',18,'#A8C8D7','cb')
    return im

base=scene()
def frame(i,play):
    global dr
    im=base.copy();dr=ImageDraw.Draw(im)
    a,b,p=cx[i],bx[i],by[i]
    # Clock and speed identify the physical time even during slow motion.
    txt(1351,57,f'{t[i]:.2f} s',37,ink,'mb','rm')
    rect(1381,35,1563,83,'#DCE8EF',12)
    txt(1472,59,play,20,'#214C62','cb','mm')
    # Fading history of the bob, 0.8 simulated seconds.
    start=max(0,i-240)
    for n in range(start,i,3):
        j=min(n+3,i)
        line([(bx[n],by[n]),(bx[j],by[j])],blend('#FFFFFF','#E7A350',1-(i-n)/255),3)
    dash(a,152,a,pivot,'#9CB1BE',1.6,12)
    if abs(theta[i])>1.5:
        q=th[i]
        arc=[(a+118*math.sin(k*q/36),pivot-118*math.cos(k*q/36)) for k in range(37)]
        dr.polygon([xy(a,pivot)]+[xy(*pt) for pt in arc],fill='#FDECCE')
        line(arc,'#D2751F',2.2)
        side=1 if q>0 else -1
        txt(a+124*math.tan(q)+side*20,pivot-124,signed(theta[i],1)+'°',19,gold,'b','lm' if side==1 else 'rm')
    # Rotating wheels under a machined blue cart.
    for f in [-52,52]:wheel(a+f,574,(a-origin)/19)
    rect(a-87,515,a+87,567,'#122F48',11)
    rect(a-82,518,a+82,561,'#245985',8)
    grad(a-80,524,a+80,556,'#3A83B6','#205481')
    line([(a-75,521),(a+75,521)],'#78B6DB',2)
    for f in [-1,1]:
        for k in range(4):
            q=a+f*(45+k*7)
            line([(q,534),(q-3,547)],'#163F62',3)
        circle(a+f*75,554,2.3,'#AFCBDC')
    # Steel rod, bearing and ball. Rotation follows only the true theta.
    line([(a,pivot),(b,p)],'#243947',16)
    line([(a,pivot),(b,p)],'#A4B5BF',10)
    line([(a-2,pivot),(b-2,p)],'#E9F0F3',3)
    circle(a,pivot,22,'#102B45');circle(a,pivot,16,'#C3D1D9')
    circle(a,pivot,10,'#304958');circle(a,pivot,5.5,'#F1F5F7')
    ball(b,p,26)
    if abs(F[i])>.18:
        sign=np.sign(F[i]);a1=a+sign*94
        arrow(a1,541,a1+sign*(21+min(abs(F[i])*10,160)),541,teal,5)
    for j,(v,name,unit,col,lo,hi,ticks,n) in enumerate(charts):
        X,Y=axes(j)
        txt(1531,151+j*204,signed(v[i],n)+' '+unit,25,col,'mb','rm')
        if i:
            pts=[(X(t[k]),Y(v[k])) for k in range(0,i,3)]+[(X(t[i]),Y(v[i]))]
            line(pts,col,3)
        dash(X(t[i]),Y(lo),X(t[i]),Y(hi),'#8EA4B4',1.3,7)
        circle(X(t[i]),Y(v[i]),5.4,col,'#FFFFFF',1.5)
    txt(732,828,f'{angleerr[i]:.5f}°',31,'#FFD292','mb')
    val=f'{V[i]:.6f}' if V[i]>.0001 or V[i]==0 else f'{V[i]:.3e}'
    txt(1222,828,val,30,'#83E3CC','mb')
    return im.resize((W,H),Image.Resampling.LANCZOS)

def pick(k):
    u=k/fps
    if u<1:return 0,'初始状态'
    if u<7:return round((u-1)*150),'0.5× 慢放'
    if u<12:return min(len(t)-1,round((3+u-7)*300)),'1.0× 实时'
    return len(t)-1,'仿真结束'

def video():
    args=['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24',
          '-video_size',f'{W}x{H}','-framerate',str(fps),'-i','-','-an','-c:v','libx264',
          '-threads','6','-preset','fast','-crf','16','-pix_fmt','yuv420p','-movflags','+faststart',str(root/'CartPendulum.mp4')]
    proc=subprocess.Popen(args,stdin=subprocess.PIPE)
    prev=None
    try:
        for k in range(N):
            req=pick(k)
            if req!=prev:
                data=frame(*req).tobytes()
                prev=req
            proc.stdin.write(data)
            if k%90==0:print(k,'/',N,flush=True)
    finally:proc.stdin.close()
    if proc.wait()!=0:raise RuntimeError('ffmpeg failed')
if __name__=='__main__':
    if '--preview' in sys.argv:
        for k in (0,70,119,280,404):
            frame(*pick(k)).resize((1120,630),Image.Resampling.LANCZOS).save(root/f'check_{k}.png')
    else:video()
