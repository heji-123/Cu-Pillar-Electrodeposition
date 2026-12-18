"""Solve 27 current-controlled cases and extra convergence / limit checks."""
import argparse
import itertools
from pathlib import Path
from time import perf_counter
import numpy as np
import mph
from jpype import JInt
from comsol_copper import create,solve,MOD,RES,ROOT

RAW=RES/'raw'
RAW.mkdir(exist_ok=True)
DIMS=(30,50,70)
CURRENTS=(3,4,5)
DUTIES=(1.,.5,.25)
def label(d,j,f):
    return f'D{d}_J{j}_P{round(100*f)}'

def plots(m):
    j=m.java
    for tag,ttl,expr in [('pgcu','Cu ion concentration (mol/m3)','cCu/(1[mol/m^3])'),
                         ('pgu','Relative Cu concentration','u')]:
        p=j.result().create(tag,'PlotGroup2D')
        p.set('data','dset2')
        p.label(ttl)
        s=p.create('field','Surface')
        s.set('expr',expr)
        s.set('coloring','colortable')
    p=j.result().create('pgr','PlotGroup1D')
    p.set('data','dset1')
    p.label('DC deposition rate / area mean')
    s=p.create('radial','LineGraph')
    s.selection().named('cu')
    s.set('expr','ratioCu')
    s.set('xdata','expr')
    s.set('xdataexpr','2*r/dia')
    s.set('xdataunit','1')
    p.run()
    j.result('pgcu').run()

def run(cl,d,J,duty,name,mesh=1.5,step=.2,ncy=6,gap=10,outer=60,keep=False):
    print('BEGIN',name,flush=True)
    t0=perf_counter()
    m=create(cl,d,mesh,gap)
    if outer!=60:
        m.java.param().set('Rcell',str(outer)+'[um]')
        m.java.component('comp1').geom('geom1').run()
        m.java.component('comp1').mesh('mesh1').run()
    dc,pulse=solve(m,d,J,duty,ncy,step)
    assert np.isclose(dc[4,0,0],.5,atol=1e-5)
    assert np.isfinite(pulse).all() and 0<pulse[0].min()<=1.001
    if duty!=1.:
        assert np.max(abs(pulse[0,0]-dc[0,0]))<.0005
        assert abs(pulse[1,:-1,0].mean()-1.)<.0001
    el=m.java.component('comp1').mesh('mesh1').getNumElem()
    np.savez_compressed(RAW/(name+'.npz'),diam=d,J=J,duty=duty,h=mesh,step=step,
                        ncy=ncy,gap=gap,outer=outer,ne=int(el),dc=dc,u=pulse[0],ratio=pulse[2],
                        wave=pulse[1,:,0],t=pulse[5,:,0],uavg=pulse[3,:,0])
    if keep:
        try:
            plots(m)
        except Exception as err:
            print('Plot setup:',err,flush=True)
        m.save(MOD/'CuPillar_D50_J5_P50.mph')
    print('END',name,'elapsed',round(perf_counter()-t0,1),flush=True)
    cl.remove(m)

def jobs():
    yield (50,5,.5,label(50,5,.5)),dict(keep=True)
    for d,j,f in itertools.product(DIMS,CURRENTS,DUTIES):
        if (d,j,f)==(50,5,.5): continue
        yield (d,j,f,label(d,j,f)),{}
    for name,options in [('fine_mesh',dict(mesh=.75)),('fine_time',dict(step=.1)),
                         ('long',dict(ncy=12)),('both_fine',dict(mesh=.75,step=.1)),
                         ('flat_limit',dict(outer=25))]:
        yield (50,5,.5,name),options
    for d in (30,70):
        yield (d,5,.5,f'D{d}_fine'),dict(mesh=.75)
    for duty in (1.,.25):
        yield (50,5,duty,f'D50_P{int(100*duty)}_fine'),dict(mesh=.75)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--only',nargs='*')
    arg.add_argument('--force',action='store_true')
    opts=arg.parse_args()
    cl=None
    for args,kwargs in jobs():
        name=args[3]
        if opts.only and name not in opts.only: continue
        if not opts.force and (RAW/(name+'.npz')).exists() and (not kwargs.get('keep') or (MOD/'CuPillar_D50_J5_P50.mph').exists()): continue
        if cl is None: cl=mph.start(cores=3)
        run(cl,*args,**kwargs)
    print('COMPLETED')
