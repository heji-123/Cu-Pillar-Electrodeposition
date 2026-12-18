"""Reproduce every reported comparison from COMSOL boundary samples. NumPy only."""
import csv
import itertools
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
RAW=RES/'raw'
T=.02
F=96485.33212
CB=600
D=6.5e-10
def scalar(a,k): return a[k].item()
def colstats(a,tag):
    d,j,f=(float(a[k]) for k in ('diam','J','duty'))
    r=np.linspace(0,1,a['u'].shape[1])
    if f==1:
        time=np.array([0.,T])
        w=np.ones(2)
        z=np.repeat(a['ratio'],2,axis=0)
        u=np.repeat(a['u'],2,axis=0)
        avg=np.repeat(a['uavg'],2)
    else:
        time,w,z,u,avg=(a[k] for k in ('t','wave','ratio','u','uavg'))
    assert np.min(u)>0 and np.all(np.isfinite(z)) and np.max(u)<=1.001
    assert np.isclose(a['dc'][4,0,0],.5,atol=1.e-5)
    n=int(round(T/(time[1]-time[0])))
    sl=slice(-n-1,None)
    def rel(s):
        x=time[s]
        return np.trapezoid(w[s,None]*z[s],x,axis=0)/(x[-1]-x[0])
    profile=rel(sl)
    exc=np.trapezoid(2*r*profile,r)
    norm=profile/exc
    q=np.trapezoid(w[sl],time[sl])/T
    assert abs(q-1)<1e-4 and abs(exc-1)<3e-4, (tag, q, exc)
    previous=rel(slice(-2*n-1,-n)) if f<1 else profile
    rate=j*100*0.063546/(2*F*8960)*60e6
    table=dict(case=tag,diam_um=d,J_Adm2=j,duty_pct=f*100,peak_Adm2=j/f,period_ms=20 if f<1 else 0,
        ne=int(a['ne']),gap_um=float(a['gap']),outer_um=float(a['outer']),dt_ms=float(a['step']) if f<1 else 0,
        cycles=int(a['ncy']) if f<1 else 0,edge_over_center=profile[-1]/profile[0],
        range_pct=100*np.ptp(norm),center_norm=norm[0],edge_norm=norm[-1],
        min_C_mol_m3=CB*u[sl].min(),cathode_min_area_mean=CB*avg[sl].min(),
        current_error_pct=100*abs(exc-1),wave_error_pct=100*abs(q-1),max_profile_change_pp=100*np.max(abs(profile-previous)),
        avg_um_min_at_eta1=rate,cycle_nm_at_eta1=rate*1000*T/60)
    radial=zip([tag]*len(r),r,r*d/2,norm,rate*profile)
    times=zip([tag]*len(time),time*1000,w*j,u[:,0]*CB,u[:,-1]*CB,avg*CB)
    return table,radial,times
def csvout(file,header,rows):
    with (RES/file).open('w',encoding='utf-8-sig',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(header)
        for row in rows:
            writer.writerow([format(x,'.10g') if isinstance(x,(float,np.floating)) else x for x in row])
def run():
    allrows=[]
    extra=[]
    radial=[]
    history=[]
    names=['D%d_J%d_P%d'%x for x in itertools.product((30,50,70),(3,4,5),(100,50,25))]
    for file in sorted(RAW.glob('*.npz')):
        with np.load(file) as a:
            row,x,y=colstats(a,file.stem)
            if file.stem in names:
                allrows.append(row)
                radial.extend(x)
                history.extend(y)
            else:
                extra.append(row)
    assert len(allrows)==27,len(allrows)
    by_case={a['case']:a for a in allrows}
    assert set(by_case)==set(names)
    slow,fast=(by_case[key] for key in ('D70_J3_P50','D70_J5_P50'))
    assert round(slow['range_pct'],2)==1.64 and round(fast['range_pct'],2)==2.97
    assert np.isclose(slow['avg_um_min_at_eta1']/fast['avg_um_min_at_eta1'],.6)
    assert max(a['current_error_pct'] for a in allrows)<3e-5
    assert all(a['edge_norm']>a['center_norm'] for a in allrows)
    csvout('sweep.csv',allrows[0].keys(),(r.values() for r in allrows))
    csvout('profiles.csv',['case','r_over_R','r_um','local_rate_over_mean','um_min_at_eta1'],radial)
    csvout('transients.csv',['case','time_ms','J_Adm2','center_C_mol_m3','edge_C_mol_m3','mean_C_mol_m3'],history)
    base=next(s for s in allrows if s['case']=='D50_J5_P50')
    csvout('verification.csv',base.keys(),(r.values() for r in [base]+extra))
    for r in allrows+extra:
        print('%-16s %.5f%%   Cmin %6.2f  dProfile %.5f pp  charge %.6f%%'%
            tuple(r[k] for k in ('case','range_pct','min_C_mol_m3','max_profile_change_pp','current_error_pct')))
    check=RAW/'flat_limit.npz'
    if check.exists():
        with np.load(check) as a:
            val=1-500*50e-6/(2*F*D*CB)
            err=np.max(abs(a['dc'][0]-val))
            assert err<1e-5,err
            print('1D analytical C (mol/m3)',val*CB,'max absolute error',err*CB)
    print('Max Q error, %',max(r['current_error_pct'] for r in allrows))
    print('Max consecutive-cycle profile change, pp',max(r['max_profile_change_pp'] for r in allrows))
if __name__=='__main__':
    run()
