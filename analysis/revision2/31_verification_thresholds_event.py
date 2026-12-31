import sys, json, numpy as np
from netCDF4 import Dataset
from scipy.ndimage import uniform_filter
R=sys.argv[1]; P=R+'/data/processed/'
g=Dataset(P+'IMERG_LateRun_V07B_hourly_D02grid.nc'); G=np.asarray(g['precip'][24:120]).astype(float); g.close()
runs=['MP6','MP8','MP9','MP10','MP28']
H={}
for r in runs:
    d=Dataset(P+f'hourly/wrf_d02_hourly_{r}.nc'); H[r]=np.asarray(d['PRECIP_1H'][:]).astype(float)
    LAT=np.asarray(d['XLAT'][:]); LON=np.asarray(d['XLONG'][:]); d.close()
clat=np.round(np.arange(41.55,42.2,0.1),2); clon=np.round(np.arange(33.05,35.5,0.1),2)
iy=np.floor((LAT-(clat[0]-0.05))/0.1).astype(int); ix=np.floor((LON-(clon[0]-0.05))/0.1).astype(int)
ok=(iy>=0)&(iy<clat.size)&(ix>=0)&(ix<clon.size); cell=iy*clon.size+ix
cnt=np.bincount(cell[ok],minlength=clat.size*clon.size)
def cells(f):
    out=np.empty((f.shape[0],clat.size,clon.size))
    for k in range(f.shape[0]):
        s=np.bincount(cell[ok],weights=f[k][ok],minlength=clat.size*clon.size); out[k]=(s/np.maximum(cnt,1)).reshape(clat.size,clon.size)
    return out
valid=(cnt>=80).reshape(clat.size,clon.size); print('valid cells',valid.sum())
GI=cells(G)
def sc(fm,fo,thr):
    W=(fm>=thr)&valid; O=(fo>=thr)&valid; V=np.broadcast_to(valid,W.shape)
    a=int((W&O).sum()); b=int((W&~O).sum()); c=int((~W&O&V).sum()); d=int((~W&~O&V).sum())
    pod=a/(a+c) if a+c else np.nan; far=b/(a+b) if a+b else np.nan; pofd=b/(b+d); fbi=(a+b)/(a+c) if a+c else np.nan
    return dict(a=a,b=b,c=c,d=d,POD=pod,FAR=far,POFD=pofd,FBI=fbi,TSS=pod-pofd,CSI=a/(a+b+c) if a+b+c else np.nan)
def acc(x,n): m=x.shape[0]//n; return x[:m*n].reshape(m,n,*x.shape[1:]).sum(1)
res={}
ev=slice(36,72)  # 10 Aug 12 - 12 Aug 00 (labels 36..71)
for r in runs:
    MC=cells(H[r]); res[r]={}
    res[r]['all_1h1']=sc(MC,GI,1.0)
    for thr in (1,5,10): res[r][f'ev_1h{thr}']=sc(MC[ev],GI[ev],thr)
    for nh,ths in {3:[5,20],6:[5,20,50]}.items():
        for thr in ths: res[r][f'all_{nh}h{thr}']=sc(acc(MC,nh),acc(GI,nh),thr)
print(json.dumps({r:{k:{kk:(round(vv,3) if isinstance(vv,float) else vv) for kk,vv in v.items()} for k,v in res[r].items() if k=='all_1h1'} for r in runs}))
json.dump(res,open('revision2_verif.json','w'),indent=1,default=float)
