"""Build the two-page study note from saved numerical arrays and tables."""
import csv
import numpy as np
from pathlib import Path
from io import BytesIO
from PIL import Image
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.lib.utils import ImageReader
import pymupdf as fitz
P=Path(__file__).resolve().parents[1]
R=P/'results'
def read(name):
    with (R/name).open(encoding='utf-8-sig') as fp:
        return {r['case']:{k:float(v) for k,v in r.items() if k!='case'} for r in csv.DictReader(fp)}
s=read('sweep.csv')
v=read('verification.csv')
field=np.load(R/'field.npz')
C=field['C']
assert len(s)==27 and C.shape[0]==2
for typ,f in [('a','msyh'),('b','msyhbd')]:
    fm.registerFont(TTFont(typ,'C:/Windows/Fonts/'+f+'.ttc',subfontIndex=0))
W,H=A4
ink='#172C3F'; navy='#143F60';teal='#016D70';lt='#E8F2F4';bg='#F0F5F8';slate='#466075';linecol='#C1D2DD';orange='#A94E24'
dest=P/'docs'/'simulation-report.pdf'
c=Canvas(str(dest),pagesize=A4,pageCompression=1)
c.setAuthor('heji-123')
c.setTitle('铜柱凸点电沉积与均匀性分析')
def txt(x,y,text,size=10,clr=ink,b=False,al=0,end=556):
    f='b' if b else 'a'
    width=fm.stringWidth(text,f,size)
    x-=width*al
    if x+width>end+1 or x<28: print('overflow',round(x+width-end,2),text)
    c.setFont(f,size)
    c.setFillColor(HexColor(clr))
    c.drawString(x,H-y,text)
def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color))
    c.rect(x,H-y-h,w,h,fill=True,stroke=False)
def line(x,y,a,b,col=linecol,w=.55):
    c.setLineWidth(w)
    c.setStrokeColor(HexColor(col))
    c.line(x,H-y,a,H-b)
def dot(x,y,col):
    c.setFillColor(HexColor(col))
    c.circle(x,H-y,2.9,fill=1,stroke=0)
def top(pg,title,caption):
    txt(39,41,'半导体工艺研发     /     COMSOL 6.3',10,teal,True)
    txt(555,41,'Cu Pillar Electrodeposition    /    2026',9.4,slate,False,1)
    txt(39,78,title,20,navy,True)
    txt(39,102,caption,10.2)
    line(39,778,555,778)
    txt(39,800,'先进封装     /     铜柱凸点电沉积与均匀性分析',9,slate)
    txt(555,800,f'0{pg}   /   02',9,teal,True,1)
def sec(y,name):
    txt(39,y,name,12,navy,True)
    line(39,y+6,555,y+6,'#7A9BB2',.8)
def table(y,cols,rows,dy=22):
    rect(39,y,516,dy,lt)
    for i,row in enumerate(rows):
        bottom=y+dy*(i+1)
        for k,word in enumerate(row):
            txt(cols[k]+6,bottom-6.5,word,9.3,navy if not i else (teal if k==0 else ink),not i,0,cols[k+1]-1)
        line(39,bottom,555,bottom)
def desc(y,key,body):
    txt(39,y,key,10,teal,True)
    txt(105,y,body,9.8)
def val(d,j,p,key='range_pct'):
    return s[f'D{d}_J{j}_P{p}'][key]
top(1,'铜柱凸点电沉积与均匀性分析','固定铜柱顶面至胶口的距离为 10 μm，比较开口直径、平均电流密度和脉冲占空比对单柱沉积速率的影响。')
rect(39,120,516,60,lt)
txt(50,143,'相同平均电流密度下，大开口的边缘与中心沉积速率差异更大。',12,teal,True)
txt(50,165,'在 5 A/dm²、50% 占空比下，开口直径从 30 μm 增至 70 μm，不均匀度从 0.50% 增至 2.97%。',10.2)
txt(39,209,'开口与电流的影响',11,navy,True)
txt(39,226,'径向不均匀度（%）  ·  占空比 50%',8.8,slate)
txt(314,209,'一个开口内的沉积速率分布',11,navy,True)
txt(314,226,'局部速率相对面均值的偏差（%）  ·  5 A/dm²，50%',8.8,slate)
cols=[teal,'#4574AE',orange]
for left,low,high,grid in [(71,0,3.25,[0,1,2,3]),(342,-2,1.35,[-2,-1,0,1])]:
    sy=lambda value:365-(value-low)/(high-low)*122
    for z in grid:
        line(left,sy(z),left+200,sy(z),'#93ADBD' if z==0 else linecol)
        txt(left-7,sy(z)+3,str(z),8.7,slate,False,1)
    for i,j in enumerate([3,4,5]):
        if left==71:
            arr=[val(d,j,50) for d in [30,50,70]]
            for k in range(3):
                dot(left+100*k,sy(arr[k]),cols[i])
                if k: line(left+100*(k-1),sy(arr[k-1]),left+100*k,sy(arr[k]),cols[i],1.55)
            lab=f'{j} A/dm²'
        else:
            d=[30,50,70][i]
            with (R/'profiles.csv').open(encoding='utf-8-sig') as f:
                arr=[(float(a['local_rate_over_mean'])-1)*100 for a in csv.DictReader(f) if a['case']==f'D{d}_J5_P50']
            assert len(arr)==201
            for k in range(1,201):line(left+k-1,sy(arr[k-1]),left+k,sy(arr[k]),cols[i],1.65)
            lab=f'{d} μm'
        line(left-15+i*74,410,left-4+i*74,410,cols[i],2)
        txt(left+i*74,413,lab,8.7,slate)
    for k,sym in enumerate(['30','50','70'] if left==71 else ['中心','0.5','边缘']):
        txt(left+k*100,380,sym,8.8,slate,False,.5)
    txt(left+100,395,'开口直径（μm）' if left==71 else '归一化半径 r/R',8.7,slate,False,.5)
txt(39,440,'不均匀度取周期平均沉积速率的径向极差除以面积均值。数值越小，单个铜柱顶面各处的沉积速率越接近。',9.5,slate)
sec(471,'降低占空比会改变什么')
txt(39,495,'固定开口直径 50 μm 和平均电流密度 5 A/dm²，缩短通电时间需相应提高峰值电流密度。',10)
rows=[['供电方式','峰值电流密度','最低表面铜离子浓度','速率不均匀度']]
for p,label in [(100,'直流'),(50,'50% 占空比'),(25,'25% 占空比')]:
    rows.append([label,f'{500/p:g} A/dm²',f'{val(50,5,p,"min_C_mol_m3"):.1f} mol/m³',f'{val(50,5,p):.3f}%'])
table(508,[39,148,264,438,555],rows)
txt(39,619,'占空比从 50% 降到 25% 后，最低表面浓度下降约 10.4 mol/m³，不均匀度仅变化约 0.017 个百分点。',9.8)
txt(39,637,'该差值与网格加密带来的变化接近，仅凭这组结果，无法推荐哪种脉冲条件更利于柱顶平整。',9.8)
sec(671,'固定开口尺寸后，优先验证平均电流密度')
desc(696,'对比条件','固定 70 μm 开口与 50% 占空比，平均电流密度由 5 降至 3 A/dm²，不均匀度由 2.97% 降至 1.64%。')
desc(718,'工艺取舍','按相同电流效率计算，平均速率也降低 40%。试镀时应以相同单位面积电量比较，并记录耗时。')
desc(740,'验证方式','用轮廓仪测同一根铜柱中心和边缘的高度差，配合截面 SEM 验证。另行统计片内不同位置的柱高。')
c.showPage()
top(2,'浓度场与数值验证','基准工况采用 50 μm 圆形开口、5 A/dm² 周期平均电流密度、20 ms 周期和 50% 占空比。')
sec(134,'断电后，镀液中的铜离子向电极表面补充')
palette=np.array([[25,50,100],[19,100,143],[13,143,154],[93,183,164],[186,221,163],[253,240,179]])
def rgb(z):
    z=np.clip((z-440)/160,0,1)
    return np.stack([np.interp(z,np.linspace(0,1,len(palette)),palette[:,i]) for i in range(3)],-1).astype('uint8')
for k,left in enumerate((65,320)):
    txt(left,162,['通电末段   110.6 ms','断电恢复   120.0 ms'][k],10.4,teal,True)
    z=C[k][::-1]
    a=rgb(np.nan_to_num(z,nan=440))
    a[np.isnan(z)]=[230,235,240]
    pic=Image.fromarray(a)
    c.drawImage(ImageReader(pic),left,H-340,198,165)
    for v0 in (0,10,30,50):
        txt(left-6,340-3.3*v0+3,str(v0),8.2,slate,False,1)
    for v0 in (0,25,60):
        txt(left+3.3*v0,354,str(v0),8.2,slate,False,.5)
    line(left,340,left+82.5,340,orange,2.6)
    txt(left+143,328,'光刻胶',9,slate,True,.5)
    txt(left+99,371,f'电极中心  {C[k,0,0]:.1f} mol/m³',9.4,ink,True,.5)
for i in range(240):
    rect(97+i,389,1.1,8,'#%02x%02x%02x'%tuple(rgb(440+i*160/239)))
txt(90,397,'440',8.7,slate,False,1)
txt(344,397,'600 mol/m³',8.7,slate)
line(442,393,457,393,orange,2.6)
txt(464,397,'铜柱顶面',9,slate)
txt(39,419,'图示轴对称模型的右半截面，横轴为半径，纵轴为距电极的高度，单位均为 μm。两图使用相同色标。',9.25,slate)
sec(448,'模型假设与解读范围')
desc(473,'计算域','计算半径 60 μm，胶口上方镀液厚度 40 μm。上边界保持 600 mol/m³，侧壁和光刻胶绝缘、无通量。')
desc(493,'表面通量','以局部铜离子浓度占表面均值的比例分配电流。按二电子还原和 100% 电流效率换算沉积速率。')
desc(513,'时间窗口','从直流稳态切换至脉冲，计算 6 个周期，取末周期平均。全程固定几何，不外推整段镀铜厚度。')
desc(533,'适用范围','忽略流动、电迁移、添加剂吸附和界面移动。模型仅比较单个开口的传质效应，未经试镀校准。')
sec(563,'网格、时间步与解析解检查')
rows=[['基准工况变更','三角单元数','输出间隔','不均匀度','与基准差值']]
for name,label in [('D50_J5_P50','基准'),('fine_mesh','网格加密'),('fine_time','时间步减半'),('long','计算 12 周期')]:
    o=v[name]
    rows.append([label,str(int(o['ne'])),f'{o["dt_ms"]:.1f} ms',f'{o["range_pct"]:.5f}%',f'{o["range_pct"]-v["D50_J5_P50"]["range_pct"]:+.5f} 个百分点' if name!='D50_J5_P50' else '基准值'])
table(582,[39,164,251,334,423,555],rows,20)
txt(39,703,'将开口扩至整个计算域宽度，直流表面浓度的解析值与有限元结果均为 400.687 mol/m³。对 27 组工况',9.6)
txt(39,720,'分别做独立面积和时间积分，得到的平均电流与目标值的最大相对偏差小于 0.00003%。',9.6)
txt(39,748,'试验背景参考',8.8,slate,True)
txt(108,748,'Materials 2024, 17(22), 5405',8.8,teal)
c.linkURL('https://doi.org/10.3390/ma17225405',(106,H-752,242,H-737),relative=0)
txt(250,748,'开口尺寸、扩散系数和波形为本次计算设定。',8.8,slate)
c.showPage()
c.save()
with fitz.open(dest) as d:
    assert len(d)==2
    for page, name, crop in [(0,'radial-rates',(29,188,566,453)),(1,'copper-concentration',(29,112,566,430))]:
        d[page].get_pixmap(matrix=fitz.Matrix(2.25,2.25),clip=fitz.Rect(*crop)).save(P/'figures'/f'{name}.png')
print('OK',C[:,0,0])
