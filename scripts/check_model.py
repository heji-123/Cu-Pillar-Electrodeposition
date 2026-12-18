"""Reopen the native model, rerun it and export concentration on two cuts."""
import numpy as np
import mph
from jpype import JArray,JDouble,JInt
from comsol_copper import MOD,RES,bottom,strings
from pathlib import Path
cl=mph.start(cores=2)
m=cl.load(MOD/'CuPillar_D50_J5_P50.mph')
j=m.java
print('datasets',m.datasets(),'studies',m.studies(),'defined plots',list(j.result().tags()))
base=np.load(RES/'raw/D50_J5_P50.npz')
u=bottom(m,'dset2',50)
print('Reload max difference',np.max(abs(u[0]-base['u'])))
assert np.max(abs(u[0]-base['u']))<1e-7
j.study('dc').run()
j.study('pulse').run()
out=bottom(m,'dset2',50)
delta=np.max(abs(out[0]-base['u']))
print('Re-solve max difference',delta,'time samples',len(out[0]))
assert delta<2e-4
r,z=np.meshgrid(np.arange(0,60.01,.25),np.arange(0,50.01,.25))
mask=(r<=25)|(z>=10)
xy=np.vstack((r[mask],z[mask]))
n=j.result().numerical().create('probe2d','Interp')
n.set('data','dset2')
n.set('expr',strings(['u']))
n.setInterpolationCoordinates(JArray(JDouble,2)(xy.tolist()))
idx=[np.argmin(abs(out[5,:,0]-s)) for s in [.1106,.12]]
n.set('solnum',JArray(JInt)([int(x+1) for x in idx]))
a=np.asarray(n.getData())[0]
if a.shape[0]!=2: a=a[idx]
fields=np.full((2,)+mask.shape,np.nan)
fields[:,mask]=a*600
print('Field sample times (s)',out[5,idx,0],np.nanmin(fields),np.nanmax(fields),int(np.isnan(a).sum()))
assert np.isfinite(a).all()
np.savez_compressed(RES/'field.npz',r=r,z=z,C=fields,t_s=out[5,idx,0],error=delta)
for tag in ['pgcu','pgr']:
    j.result(tag).run()
cl.remove(m)
print('PASS')
