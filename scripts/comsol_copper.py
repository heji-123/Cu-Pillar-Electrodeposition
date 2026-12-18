"""COMSOL 6.3 axisymmetric Cu deposition in one cylindrical mask opening.
Run from the project root with the Python environment containing MPh and jpype.
"""
from pathlib import Path
from time import perf_counter
import sys
import numpy as np
import mph
from jpype import JInt, JArray, JString, JDouble

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/"results"
MOD=ROOT/"models"
for path in (RES, MOD):
    path.mkdir(exist_ok=True)
def strings(values): return JArray(JString)(values)

def create(cl,diam=50,mesh_size=1.5,gap=10):
    m=cl.create("CuPillar")
    j=m.java
    j.label('Copper pillar - diffusion under current control')
    pars=[
        ('dia',f'{diam}[um]','Opening diameter'),('gap',f'{gap}[um]','Remaining depth of mask'),
        ('Rcell','60[um]','Outer no-flux radius'),('Hbath','40[um]','Bulk plane above mask'),
        ('Dcu','6.5e-10[m^2/s]','Effective diffusivity of copper ions'),('cb','600[mol/m^3]','Bulk copper ion concentration'),
        ('Fcu','96485.33212[C/mol]','Faraday constant'),('Mcu','0.063546[kg/mol]','Cu molar mass'),
        ('rhocu','8960[kg/m^3]','Cu density'),('Japp','500[A/m^2]','Mean current density over opening'),
        ('duty','0.5','On fraction, 1 = DC'),('Tp','20[ms]','Pulse period'),('smoothT','0.4[ms]','Half width of smooth switching'),
        ('t','-1[s]','Steady solution marker, overridden by transient solver'),
    ]
    for k,x,description in pars: j.param().set(k,x,description)
    c=j.component().create('comp1',True)
    g=c.geom().create('geom1',2)
    g.axisymmetric(True)
    g.lengthUnit('um')
    for tag,size,pos in [('well',['dia/2','gap'],['0','0']),('bath',['Rcell','Hbath'],['0','gap'])]:
        g.create(tag,'Rectangle').set('size',strings(size)).set('pos',strings(pos))
    g.run()
    for name,prop,value in [('cu','ymax','0.01[um]'),('bulk','ymin','gap+Hbath-0.01[um]')]:
        sel=c.selection().create(name,'Box')
        sel.set('entitydim',JInt(1)).set(prop,value).set('condition','inside')
        print(name,list(sel.entities()),flush=True)
        assert len(sel.entities())==1
    a=c.cpl().create('cuavg','Average')
    a.selection().named('cu')
    a.set('axisym',True)
    a.set('opname','cuavg')
    v=c.variable().create('vars')
    for k,x in [
        ('wave','if(t<0[s] || duty>0.9999,1,(flc2hs(mod(t,Tp)-1[ms],smoothT)-flc2hs(mod(t,Tp)-1[ms]-duty*Tp,smoothT))/duty)'),
        ('ratioCu','u/cuavg(u)'),('jloc','Japp*wave*ratioCu'),
        ('rateCu','jloc*Mcu/(2*Fcu*rhocu)'),
        ('cCu','u*cb')]:
        v.set(k,x)
    p=c.physics().create('pde','CoefficientFormPDE','geom1')
    p.label('Cu2+ diffusion, normalized concentration u')
    p.feature('cfeq1').set('c','Dcu').set('da','1').set('f','0').set('a','0')
    p.feature('init1').set('u','1')
    bc=p.create('top','DirichletBoundary',1)
    bc.selection().named('bulk')
    bc.set('r','1')
    bc=p.create('cuFlux','FluxBoundary',1)
    bc.selection().named('cu')
    bc.set('g','-jloc/(2*Fcu*cb)')
    mesh=c.mesh().create('mesh1')
    mesh.create('tri','FreeTri')
    sz=mesh.feature('tri').create('size1','Size')
    sz.set('custom','on').set('hmaxactive',True).set('hmax',f'{2*mesh_size}[um]')
    sz2=mesh.feature('tri').create('size2','Size')
    sz2.selection().geom('geom1',1).named('cu')
    sz2.set('custom','on').set('hmaxactive',True).set('hmax',f'{mesh_size}[um]')
    mesh.run()
    print('Elements',mesh.getNumElem(),flush=True)
    j.study().create('dc').create('stat','Stationary')
    j.study('dc').label('1 - DC initial state')
    st=j.study().create('pulse').create('time','Transient')
    j.study('pulse').label('2 - Switch DC to pulsed current')
    st.set('useinitsol','on').set('initmethod','sol').set('initstudy','dc').set('solnum','last')
    return m

def bottom(m,dset,diam,nt=201):
    j=m.java
    tag='botinterp'
    n=j.result().numerical().create(tag,'Interp')
    n.set('data',dset)
    n.set('expr',strings(['u','wave','ratioCu','cuavg(u)','cuavg(r^2)/(dia/2)^2','t/1[s]']))
    coords=np.vstack([np.linspace(0,diam/2,nt),np.zeros(nt)])
    n.setInterpolationCoordinates(JArray(JDouble,2)(coords.tolist()))
    a=np.asarray(n.getData())
    j.result().numerical().remove(tag)
    return a

def solve(m,diam=50,J=5,du=.5,ncycles=3,step=.2):
    j=m.java
    j.param().set('Japp',f'{J*100}[A/m^2]')
    j.param().set('duty',str(du))
    t0=perf_counter()
    j.study('dc').run()
    dc=bottom(m,'dset1',diam)
    print('DC',dc.shape,dc[:,0,0],dc[:,0,-1],perf_counter()-t0,flush=True)
    if du==1: return dc,dc
    study=j.study('pulse')
    st=study.feature('time')
    st.set('tlist',f'range(0,{step/1000},{ncycles*.02})').set('usertol',True).set('rtol','1e-5')
    study.createAutoSequences('all')
    sol=j.sol('sol2')
    tt=sol.feature('t1')
    tt.set('tstepsbdf','strict')
    tt.set('maxorder',JInt(2))
    sol.runAll()
    data=bottom(m,'dset2',diam)
    print('Pulse',data.shape,data[:,0,0],data[:,-1,0],data[:,-1,-1],data[1,:,0].mean(),perf_counter()-t0,flush=True)
    return dc,data

if __name__=='__main__':
    cl=mph.start(cores=2)
    mod=create(cl)
    dc,data=solve(mod)
    mod.save(ROOT/'work'/'quick.mph')
