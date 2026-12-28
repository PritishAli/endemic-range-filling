# Full record of the analysis, cell by cell, in the order in which it ran (28 December 2026).
# This is a log and not a program to run from top to bottom: "separate Python" lines mark where memory was emptied,
# five cells failed and were redone later, and early cells test questions that the paper does not use.
# README.md says which cells belong to the paper. Set the variable WORK_DIR to an empty folder before you run a cell,
# and put the source files listed in README.md under downloads/.

# ── cell 1 · succeeded ─────────────────────────────────────────────

import pandas as pd, numpy as np, os
D='downloads/' if os.path.exists('downloads/') else os.path.expanduser('~/work/dl/')
print(D, os.environ.get('WORK_DIR'))
os.makedirs(os.environ['WORK_DIR']+'/.cache',exist_ok=True)
n=pd.read_csv(D+'wcvp/wcvp_names.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','taxon_rank','taxon_status','family','genus','genus_hybrid','species_hybrid','taxon_name','taxon_authors','lifeform_description','climate_description','first_published','accepted_plant_name_id'])
d=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str)
sp=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')&n.genus_hybrid.isna()&n.species_hybrid.isna()].copy()
print('accepted species',len(sp))
d=d[d.plant_name_id.isin(sp.plant_name_id)&d.area_code_l3.notna()]
print(d[['introduced','extinct','location_doubtful']].apply(lambda s:s.value_counts()).T)
ok=d[d.location_doubtful=='0']
nat=ok[ok.introduced=='0'].groupby('plant_name_id').area_code_l3.agg(['nunique','first'])
intr=ok[(ok.introduced=='1')&(ok.extinct=='0')].groupby('plant_name_id').area_code_l3.nunique()
s=sp.set_index('plant_name_id').join(nat.rename(columns={'nunique':'n_nat','first':'nat1'})).join(intr.rename('n_int'))
s.n_int=s.n_int.fillna(0)
s=s[s.n_nat>0]
s['cls']=pd.cut(s.n_nat,[0,1,3,10,30,400],labels=['1','2-3','4-10','11-30','>30'])
print(s.groupby('cls',observed=True).agg(species=('n_int','size'),introduced=('n_int',lambda x:(x>0).sum()),share=('n_int',lambda x:(x>0).mean())))
e=s[(s.n_nat==1)&(s.n_int>0)]
print(e.nat1.value_counts().head(25)); print('India endemics',((s.n_nat==1)&(s.nat1=='IND')).sum(), (e.nat1=='IND').sum())
s.to_pickle(os.environ['WORK_DIR']+'/.cache/species.pkl')

# ── cell 2 · succeeded ─────────────────────────────────────────────

import duckdb,time
c=duckdb.connect(); 
for q in ["INSTALL httpfs","LOAD httpfs","SET s3_region='us-east-1'"]:
    try: c.execute(q)
    except Exception as ex: print(q,ex)
u='https://gbif-open-data-us-east-1.s3.amazonaws.com/occurrence/2026-12-01/occurrence.parquet/000001'
t=time.time()
try:
    print(c.execute(f"describe select * from read_parquet('{u}')").df()[['column_name','column_type']].to_string()); 
    print(c.execute(f"select kingdom,count(*) from read_parquet('{u}') group by 1").df(), time.time()-t)
except Exception as ex: print(ex)

# ── cell 3 · succeeded ─────────────────────────────────────────────

import requests,re,time,io,pyarrow.parquet as pq, pyarrow.fs as pafs, pyarrow as pa
S=requests.Session(); base='https://gbif-open-data-us-east-1.s3.amazonaws.com/'
keys=[];tok=None
while True:
    r=S.get(base,params={'list-type':2,'prefix':'occurrence/2026-12-01/','max-keys':1000,**({'continuation-token':tok} if tok else {})}).text
    keys+= [(k,int(z)) for k,z in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',r)]
    m=re.search(r'<NextContinuationToken>([^<]+)',r)
    if not m: break
    tok=m.group(1)
fk=[k for k in keys if 'parquet/' in k[0]]
print(len(fk),sum(z for _,z in fk)/1e9)
class H(io.RawIOBase):
    def __init__(s,k,size): s.k=k;s.n=size;s.p=0;s.b=0
    def seekable(s):return True
    def readable(s):return True
    def tell(s):return s.p
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def read(s,n=-1):
        if n<0:n=s.n-s.p
        if n==0:return b''
        for a in range(6):
            try:
                r=requests.get(base+s.k,headers={'Range':f'bytes={s.p}-{s.p+n-1}'},timeout=120)
                if r.status_code==206 and len(r.content)==min(n,s.n-s.p): break
            except Exception as ex: pass
            time.sleep(2**a)
        else: raise IOError(s.k)
        s.p+=len(r.content); s.b+=len(r.content); return r.content
k,z=fk[100]; t=time.time(); h=H(k,z); f=pq.ParquetFile(pa.PythonFile(h,mode='r'))
print(z/1e6,f.metadata.num_rows,f.metadata.num_row_groups)
print(f.schema_arrow)
rg=f.metadata.row_group(0)
tot=sum(rg.column(i).total_compressed_size for i in range(rg.num_columns))
for i in range(rg.num_columns):
    c_=rg.column(i)
    print(c_.path_in_schema, round(c_.total_compressed_size/tot,3), end='; ')

# ── cell 4 · succeeded ─────────────────────────────────────────────

import os,json,subprocess,sys
W=os.environ['WORK_DIR']+'/.cache/'; os.makedirs(W+'gbif',exist_ok=True)
json.dump(fk,open(W+'keys.json','w'))
open(W+'extract.py','w').write(r'''
import json,sys,io,time,os,requests,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
from multiprocessing import Pool
from concurrent.futures import ThreadPoolExecutor
W=sys.argv[1]; fk=json.load(open(W+'keys.json')); base='https://gbif-open-data-us-east-1.s3.amazonaws.com/'
import threading; loc=threading.local()
def sess():
    if not hasattr(loc,'s'): loc.s=requests.Session()
    return loc.s
class H(io.RawIOBase):
    def __init__(s,k,size): s.k=k;s.n=size;s.p=0
    def seekable(s):return True
    def readable(s):return True
    def tell(s):return s.p
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def read(s,n=-1):
        if n<0:n=s.n-s.p
        if n==0:return b''
        for a in range(7):
            try:
                r=sess().get(base+s.k,headers={'Range':f'bytes={s.p}-{s.p+n-1}'},timeout=120)
                if len(r.content)==min(n,s.n-s.p): break
            except Exception: pass
            time.sleep(2**a)
        else: raise IOError(s.k)
        s.p+=len(r.content); return r.content
INAT='50c9509d-22c7-4a22-a47d-8c48425ef4a7'
def one(a):
    k,z=a
    try:
        f=pq.ParquetFile(pa.PythonFile(H(k,z),mode='r'),pre_buffer=True)
        kg=f.read(['kingdom']).column(0)
        if not pc.any(pc.equal(kg,'Plantae')).as_py(): return k,0,None
        t=f.read(['kingdom','species','decimallatitude','decimallongitude','coordinateuncertaintyinmeters','basisofrecord','occurrencestatus','establishmentmeans','datasetkey','year'])
        t=t.filter(pc.field('kingdom')=='Plantae'); nr=t.num_rows
        d=t.drop_columns(['kingdom']).to_pandas()
        d=d[d.species.notna()&d.decimallatitude.notna()&d.decimallongitude.notna()&(d.occurrencestatus!='ABSENT')&~(d.coordinateuncertaintyinmeters>10000)&(d.basisofrecord!='FOSSIL_SPECIMEN')]
        la,lo=d.decimallatitude.values,d.decimallongitude.values
        bad=((la==0)&(lo==0))|((la==np.round(la))&(lo==np.round(lo)))
        d=d[~bad]; la,lo=la[~bad],lo[~bad]
        r=np.clip(np.floor((90-la)*12),0,2159).astype('int32'); c=np.clip(np.floor((lo+180)*12),0,4319).astype('int32')
        em=d.establishmentmeans.fillna('').str.upper()
        typ=np.where(d.basisofrecord=='LIVING_SPECIMEN',2,np.where(em.str.contains('MANAGED|CULTIV|UNCERTAIN')&(em!=''),3,np.where(d.datasetkey==INAT,4,np.where(d.basisofrecord=='HUMAN_OBSERVATION',1,0))))
        o=pd.DataFrame({'species':d.species.values,'cell':r*4320+c,'typ':typ.astype('int8'),'yr':d.year.fillna(0).values.astype('int32')})
        return k,nr,o.groupby(['species','cell','typ'],sort=False).agg(n=('yr','size'),ymax=('yr','max')).reset_index()
    except Exception as ex: return k,-1,repr(ex)
def chunk(i):
    out=f'{W}gbif/{i:04d}.parquet'
    if os.path.exists(out): return i,0,[]
    with ThreadPoolExecutor(6) as ex: R=list(ex.map(one,fk[i*50:(i+1)*50]))
    bad=[(r[0],r[2]) for r in R if r[1]<0]; F=[r[2] for r in R if r[1]>0]
    n=sum(max(r[1],0) for r in R)
    d=pd.concat(F).groupby(['species','cell','typ'],sort=False).agg(n=('n','sum'),ymax=('ymax','max')).reset_index() if F else pd.DataFrame({'species':[],'cell':[],'typ':[],'n':[],'ymax':[]})
    if not bad: d.to_parquet(out)
    return i,n,bad
if __name__=='__main__':
    t=time.time(); T=0
    with Pool(4) as p:
        for j,(i,n,bad) in enumerate(p.imap_unordered(chunk,range((len(fk)+49)//50))):
            T+=n; print(j,i,T,round(time.time()-t),bad[:1],flush=True)
    print('DONE',T)
''')
log=open(W+'extract.log','w')
P=subprocess.Popen([sys.executable,W+'extract.py',W],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
import time; time.sleep(75); print(open(W+'extract.log').read()[-1500:])

# ── cell 5 · succeeded ─────────────────────────────────────────────

import rasterio, geopandas as gpd, numpy as np, pandas as pd, os, glob
from rasterio.features import rasterize
from rasterio.transform import from_origin
from scipy import ndimage as ndi
W=os.environ['WORK_DIR']+'/.cache/'; D='downloads/'
g=gpd.read_file(D+'wgsrpd3.geojson'); print(g.columns.tolist(),len(g))
codes=sorted(g.LEVEL3_COD.unique()); cid={c:i+1 for i,c in enumerate(codes)}
T=from_origin(-180,90,1/12,1/12)
R=rasterize([(geom,cid[c]) for geom,c in zip(g.geometry,g.LEVEL3_COD)],out_shape=(2160,4320),transform=T,fill=0,dtype='int32')
R2=rasterize([(geom,cid[c]) for geom,c in zip(g.geometry,g.LEVEL3_COD)],out_shape=(2160,4320),transform=T,fill=0,dtype='int32',all_touched=True)
R=np.where(R>0,R,R2)
dist,idx=ndi.distance_transform_edt(R==0,return_indices=True)
R=np.where((R==0)&(dist<=2),R[tuple(idx)],R)
def rd(f,b=1):
    a=rasterio.open(f).read(b).astype('float32'); a[(a<-1000)|(a>1e5)]=np.nan
    m=np.isnan(a); ds,ix=ndi.distance_transform_edt(m,return_indices=True)
    return np.where(m&(ds<=2),a[tuple(ix)],a)
clim={}
for v in [1,5,6,12,14,17]:
    clim[f'b{v}']=rd(D+f'clim/bio/wc2.1_5m_bio_{v}.tif')
clim['elev']=rd(D+'clim/bio/wc2.1_5m_elev.tif')
print({k:(float(np.nanmin(a)),float(np.nanmax(a))) for k,a in clim.items()})
fut={}
for s in ['ssp245','ssp585']:
    fs=sorted(glob.glob(D+f'clim/fut/*{s}*')); print(s,len(fs))
    for v in (1,5): fut[f'{s}_b{v}']=np.nanmedian(np.stack([rd(f,v) for f in fs]),0).astype('float32')
np.savez(W+'grids.npz',R=R,codes=np.array(codes),**clim,**fut)
land=~np.isnan(clim['b1'])
print('median warming',{k:float(np.nanmedian((fut[k]-clim[k.split('_')[1]])[land])) for k in fut})
print(open(W+'extract.log').read()[-200:])

# ── cell 6 · succeeded ─────────────────────────────────────────────

nm=pd.read_csv(D+'wcvp/wcvp_names.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id'])
S_=pd.read_pickle(W+'species.pkl')
b=nm[(nm.taxon_rank=='Species')&nm.accepted_plant_name_id.isin(S_.index)]
acc=b[b.taxon_status=='Accepted'].drop_duplicates('taxon_name').set_index('taxon_name').accepted_plant_name_id
syn=b[(b.taxon_status!='Accepted')&~b.taxon_name.isin(acc.index)]
u=syn.groupby('taxon_name').accepted_plant_name_id.nunique(); syn=syn[syn.taxon_name.isin(u[u==1].index)].drop_duplicates('taxon_name').set_index('taxon_name').accepted_plant_name_id
name2id=pd.concat([acc,syn]); print(len(acc),len(syn))
print(open(W+'extract.log').read()[-300:])

# ── cell 7 · succeeded ─────────────────────────────────────────────

import pyarrow.parquet as pq, glob, gc, time
t0=time.time()
Rf=R.ravel().astype('int16'); 
sid={p:i for i,p in enumerate(S_.index)}
n2i=name2id.map(sid)
x=ok[ok.extinct=='0'].copy(); x['s']=x.plant_name_id.map(sid); x=x[x.s.notna()]; x['a']=x.area_code_l3.map(cid); print('unmapped areas',x.a.isna().sum()); x=x[x.a.notna()]
x['key']=x.s.astype('int64')*1000+x.a.astype('int64')
kn=np.unique(x.key[x.introduced=='0'].values); ki=np.setdiff1d(np.unique(x.key[x.introduced=='1'].values),kn)
isin=lambda v,k:k[np.clip(np.searchsorted(k,v),0,len(k)-1)]==v
P=[];tot=mt=0
fs=sorted(glob.glob(W+'gbif/*.parquet'))
for i,f in enumerate(fs):
    d_=pq.read_table(f,read_dictionary=['species']).to_pandas()
    if len(d_)==0: continue
    c=d_.species.astype('category'); s_=pd.Series(c.cat.categories).map(n2i).fillna(-1).values.astype('int32')[c.cat.codes.values]
    tot+=d_.n.sum(); m=s_>=0; mt+=d_.n[m].sum()
    typ=d_.typ.values; m&=(typ==0)|(typ==1)|(typ==4)
    s_=s_[m]; ce=d_.cell.values[m].astype('int32'); a=Rf[ce]; key=s_.astype('int64')*1000+a
    st=np.where(isin(key,kn),1,np.where(isin(key,ki),2,0)).astype('int8')
    P.append(pd.DataFrame({'s':s_,'cell':ce,'st':st,'typ':typ[m],'n':d_.n.values[m].astype('int32')})[(a>0)])
print('chunks',time.time()-t0,'rows',sum(map(len,P)),'records usable',tot,'matched',mt)
A=pd.concat(P,ignore_index=True); del P; gc.collect()
A['fl']=np.where(A.typ==4,4,np.where(A.typ==1,2,1)).astype('int8')
print(A.groupby('st').n.agg(['size','sum']))
A=A[A.st>0]
k=A.s.values.astype('int64')*9331200+A.cell.values
o=np.argsort(k,kind='stable'); k=k[o]; st=A.st.values[o]; fl=A.fl.values[o]
uix=np.flatnonzero(np.r_[True,k[1:]!=k[:-1]])
occ=pd.DataFrame({'s':(k[uix]//9331200).astype('int32'),'cell':(k[uix]%9331200).astype('int32'),'st':st[uix],'fl':np.bitwise_or.reduceat(fl,uix)})
occ=occ[~np.isnan(clim['b1'].ravel()[occ.cell.values])]
occ.to_parquet(W+'occ.parquet'); del A; gc.collect()
print(occ.st.value_counts(), occ[occ.st==2].s.nunique(), time.time()-t0)

# ── cell 8 · succeeded ─────────────────────────────────────────────

import warnings; warnings.filterwarnings('ignore')
t0=time.time()
T1=clim['b1'].ravel(); NC=9331200
nn=S_.n_nat.values; cls=np.array(pd.cut(nn,[0,1,3,10,30,400],labels=['1','2-3','4-10','11-30','>30']).astype(str))
CL=['1','2-3','4-10','11-30','>30']
nat=occ[occ.st==1]; ino=occ[occ.st==2]
def lims(df,V,q=(.025,.975),minn=10):
    v=V[df.cell.values]; s=df.s.values; o=np.lexsort((v,s)); s=s[o]; v=v[o]
    u,i,c=np.unique(s,return_index=True,return_counts=True)
    lo=v[i+np.round(q[0]*(c-1)).astype(int)]; hi=v[i+np.round(q[1]*(c-1)).astype(int)]
    L=pd.DataFrame({'lo':lo,'hi':hi,'n':c,'mx':v[i+c-1],'mn':v[i]},index=u); return L[L.n>=minn]
def effort(df,V):
    w=np.bincount(df.cell.values,minlength=NC); ce=np.flatnonzero(w); a=Rf[ce]; v=V[ce]; w=w[ce]
    o=np.lexsort((v,a)); a,v,w=a[o],v[o],w[o]; E={}
    u,i=np.unique(a,return_index=True)
    for aa,s,e in zip(u,i,np.r_[i[1:],len(a)]): E[aa]=(v[s:e],np.r_[0,np.cumsum(w[s:e])].astype(float))
    return E
edges=np.array([0,1,2,3,4,6,20.])
def curve(df,L,E,V,side='hi',minc=5):
    """per species observed and expected share by distance beyond limit; col0 = inside native limits"""
    d_=df[df.s.isin(L.index)]; v=V[d_.cell.values]; s=d_.s.values; a=Rf[d_.cell.values]
    lo=L.lo.reindex(s).values; hi=L.hi.reindex(s).values
    dl=(v-hi) if side=='hi' else (lo-v)
    inside=(v>=lo)&(v<=hi)
    b=np.where(inside,0,np.where(dl>0,np.digitize(dl,edges[1:-1])+1,-1))
    g=pd.DataFrame({'s':s,'a':a,'b':b}); cnt=g.groupby(['s','a']).size().rename('n').reset_index()
    O=g[g.b>=0].groupby(['s','b']).size().unstack(fill_value=0).reindex(columns=range(len(edges)),fill_value=0)
    EX=np.zeros((len(cnt),len(edges)))
    lo_=L.lo.reindex(cnt.s).values; hi_=L.hi.reindex(cnt.s).values
    for aa,ix in cnt.groupby('a').indices.items():
        if aa not in E: continue
        vv,cw=E[aa]; f=lambda x,side_: cw[np.searchsorted(vv,x,side_)]/cw[-1]
        n_=cnt.n.values[ix]
        EX[ix,0]=n_*(f(hi_[ix],'right')-f(lo_[ix],'left'))
        for j in range(len(edges)-1):
            if side=='hi': EX[ix,j+1]=n_*(f(hi_[ix]+edges[j+1],'right')-f(hi_[ix]+edges[j],'right'))
            else: EX[ix,j+1]=n_*(f(lo_[ix]-edges[j],'left')-f(lo_[ix]-edges[j+1],'left'))
    X=pd.DataFrame(EX,index=cnt.s.values).groupby(level=0).sum()
    N=cnt.groupby('s').n.sum(); k_=N.index[N>=minc]
    return O.reindex(k_,fill_value=0).div(N[k_],axis=0), X.reindex(k_).div(N[k_],axis=0), N[k_]
def rr(O,X,idx=None,B=400,seed=1):
    O=O.values; X=X.values
    if idx is not None: O,X=O[idx],X[idx]
    f=lambda o,x:(o.sum(0)/x.sum(0))/(o[:,0].sum()/x[:,0].sum())
    r=np.random.default_rng(seed); n=len(O)
    bs=np.array([f(O[j],X[j]) for j in (r.integers(0,n,n) for _ in range(B))])
    return f(O,X),np.nanpercentile(bs,[2.5,97.5],0),n
Lt=lims(nat,T1); Ei=effort(ino,T1); En=effort(nat,T1)
print('species with native limits',len(Lt),time.time()-t0)
RES={}
for side in ['hi','lo']:
    O,X,N=curve(ino,Lt,Ei,T1,side)
    for c in CL:
        ix=np.flatnonzero(cls[O.index]==c); f,ci,n_=rr(O,X,ix); RES[side,'intro',c]=(f,ci,n_)
        print(side,'introduced',c,n_,np.round(f,2),np.round(ci[0],2),np.round(ci[1],2))
# native cross-check: limits from half the 1-degree blocks, tested on the other half
blk=(nat.cell.values//4320//12)*360+(nat.cell.values%4320)//12
h=np.random.default_rng(7).random(180*360)<.5
A1=nat[h[blk]]; A2=nat[~h[blk]]
sel=set(ino.s.unique()); A1=A1[A1.s.isin(sel)]; A2=A2[A2.s.isin(sel)]
Lh=lims(A1,T1)
for side in ['hi','lo']:
    O,X,N=curve(A2,Lh,En,T1,side)
    for c in CL:
        ix=np.flatnonzero(cls[O.index]==c); f,ci,n_=rr(O,X,ix); RES[side,'native',c]=(f,ci,n_)
        print(side,'native held-out',c,n_,np.round(f,2),np.round(ci[0],2),np.round(ci[1],2))
print(time.time()-t0)

# ── cell 9 · succeeded ─────────────────────────────────────────────

t0=time.time()
E1=S_.index[(S_.n_nat==1)]; end=set(np.flatnonzero(S_.n_nat.values==1))
ie=ino[ino.s.isin(end)]; ne=nat[nat.s.isin(end)]
nat1=S_.nat1.values; fam=S_.family.values
lab='1-2C beyond | >=2C beyond'
def pooled(O,X,ix=None):
    o,x=(O.values,X.values) if ix is None else (O.values[ix],X.values[ix])
    # cols: inside, 0-1, 1-2, >=2, any >0
    g=lambda m:np.c_[m[:,0],m[:,1],m[:,2],m[:,3:].sum(1),m[:,1:].sum(1)]
    return pd.DataFrame(g(o)),pd.DataFrame(g(x))
def show(tag,O,X,ix=None,cl=None):
    o,x=pooled(O,X,ix); f,ci,n_=rr(o,x)
    if cl is not None: # cluster bootstrap
        k=cl if ix is None else cl[ix]; u,inv=np.unique(k.astype(str),return_inverse=True)
        oo=np.zeros((len(u),5)); xx=oo.copy(); np.add.at(oo,inv,o.values); np.add.at(xx,inv,x.values)
        r=np.random.default_rng(3); bs=[]
        for _ in range(1000):
            j=r.integers(0,len(u),len(u)); a,b=oo[j].sum(0),xx[j].sum(0); bs.append((a/b)/(a[0]/b[0]))
        ci=np.nanpercentile(bs,[2.5,97.5],0)
    print(f'{tag:46s} n={n_:4d} '+'  '.join(f'{l}:{f[i]:.2f}({ci[0][i]:.2f}-{ci[1][i]:.2f})' for i,l in [(1,'0-1'),(2,'1-2'),(3,'>2'),(4,'all')])); return f,ci,n_
ROB={}
O,X,N=curve(ie,Lt,Ei,T1); ROB['base']=show('introduced, base',O,X)
ROB['cl']=show(' cluster by native country',O,X,cl=nat1[O.index]); show(' cluster by family',O,X,cl=fam[O.index])
On,Xn,_=curve(A2[A2.s.isin(end)],Lh,En,T1)
Oh,Xh,_=curve(ie,Lh,Ei,T1)
c_=O.index.intersection(On.index).intersection(Oh.index)
ROB['pair_nat']=show('PAIRED native held-out',On.loc[c_],Xn.loc[c_]); ROB['pair_int']=show('PAIRED introduced, same half-data limits',Oh.loc[c_],Xh.loc[c_])
show('without Cape',O,X,np.flatnonzero(nat1[O.index]!='CPP')); show('Cape only',O,X,np.flatnonzero(nat1[O.index]=='CPP'))
for t,b_ in [('specimens only',1),('human observations',2),('iNaturalist research-grade',4)]:
    q=ie[(ie.fl&b_)>0]; Oq,Xq,_=curve(q,Lt,effort(ino[(ino.fl&b_)>0],T1),T1); ROB[t]=show(t,Oq,Xq)
for t,L_ in [('limits=max, n>=10',lims(ne,T1,(0,1))),('limits 97.5%, n>=50',lims(ne,T1,minn=50)),('limits=max, n>=50',lims(ne,T1,(0,1),50)),('limits 95%',lims(ne,T1,(.05,.95)))]:
    a,b,_=curve(ie,L_,Ei,T1); ROB[t]=show(t,a,b)
# placebo: each endemic gets the limits of another endemic
pl=[]
base_ids=O.index.values; rg=np.random.default_rng(5)
for i in range(200):
    L_=Lt.loc[base_ids].copy(); L_[:]=L_.values[rg.permutation(len(L_))]
    if i==0: pass
    a,b,_=curve(ie,L_,Ei,T1); a,b=pooled(a,b); f=(a.sum()/b.sum()).values; pl.append(f/f[0])
    if time.time()-t0>70: break
pl=np.array(pl); print('placebo limits',len(pl),'mean',np.round(pl.mean(0),2),'2.5-97.5',np.round(np.percentile(pl,[2.5,97.5],0),2))
for v,scale in [('b5','warmest-month max'),]:
    V=clim[v].ravel(); a,b,_=curve(ie,lims(ne,V),effort(ino,V),V); ROB[v]=show(scale,a,b)
    a,b,_=curve(A2[A2.s.isin(end)],lims(A1,V),effort(nat,V),V); show(scale+' native held-out',a,b)
print(time.time()-t0)

# ── cell 10 · succeeded ────────────────────────────────────────────

t0=time.time()
# warmest land within ~300 km of each native cell (0.5 degree grid)
B=np.nanmax(np.where(np.isnan(clim['b1']),-999,clim['b1']).reshape(360,6,720,6),axis=(1,3))
def reach(km):
    H=np.full_like(B,-999); dy=int(round(km/55.6))
    for r_ in range(360):
        lat=90-(r_+.5)/2
        for d_ in range(-dy,dy+1):
            q=r_+d_
            if 0<=q<360:
                rem=np.sqrt(max(km**2-(d_*55.6)**2,0)); dx=int(rem/(55.6*max(np.cos(np.radians(lat)),.05))); dx=min(dx,359)
                H[r_]=np.maximum(H[r_],ndi.maximum_filter1d(B[q],2*dx+1,mode='wrap'))
    return H
H3=reach(300)
c=ne.cell.values; hd=pd.Series(H3[c//4320//6,c%4320//6]).groupby(ne.s.values).median()
head=(hd-Lt.hi).reindex(O.index); print('headroom quantiles',head.quantile([.1,.25,.5,.75,.9]).round(2).to_dict())
for a_,b_,t in [(-99,1,'truncated: <1C warmer land within 300 km'),(1,3,'1-3C'),(3,99,'open: >3C warmer land nearby')]:
    ROB[t]=show(t,O,X,np.flatnonzero((head.values>a_)&(head.values<=b_)))
isl=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['area_code_l3','area']).drop_duplicates('area_code_l3').set_index('area_code_l3').area
# forecast exposure
ids=O.index.values; q=ne[ne.s.isin(ids)]
wi=T1[ie.cell.values]; W2=pd.Series(wi).groupby(ie.s.values)
hi_int=W2.quantile(.975).reindex(ids); hin=Lt.hi.reindex(ids); mx3=W2.apply(lambda z:np.sort(z)[-3] if len(z)>=3 else np.nan).reindex(ids)
print('species living >=1C, >=2C, >=3C beyond native warm limit (97.5% vs 97.5%)',[(hi_int-hin>=k).mean().round(3) for k in (1,2,3)],'with >=3 introduced cells beyond',[(mx3-hin>=k).mean().round(3) for k in (1,2,3)])
L3max=pd.Series({cid[c_]:np.nanmax(np.where(R==cid[c_],clim['b1'],np.nan)) for c_ in set(nat1[ids])})
nm_=np.array([L3max[cid[z]] for z in nat1[ids]]); print('>=3 cells warmer than ANY land in native country',(mx3.values>nm_).mean().round(3),(mx3.values>nm_).sum())
FO={}
for s_ in ['ssp245','ssp585']:
    fv=fut[s_+'_b1'].ravel()[q.cell.values]
    comb=np.maximum(hin,mx3)
    e1=pd.Series(fv>hin.reindex(q.s).values).groupby(q.s.values).mean(); e2=pd.Series(fv>comb.reindex(q.s).values).groupby(q.s.values).mean()
    FO[s_]=(e1,e2); r_=np.random.default_rng(2)
    bt=lambda z:np.percentile([z.values[r_.integers(0,len(z),len(z))].mean() for _ in range(1000)],[2.5,97.5]).round(3)
    print(s_,'mean share of native cells beyond native limit',e1.mean().round(3),bt(e1),'beyond demonstrated limit',e2.mean().round(3),bt(e2),'species losing >90%:',(e1>.9).mean().round(3),(e2>.9).mean().round(3))
# selection: introduced vs other endemics
al=Lt[Lt.index.isin(end)]; z=al.assign(w=al.hi-al.lo,i=al.index.isin(ids)); print(z.groupby('i')[['w','n','hi']].median(), len(z))
print('India endemics tested:',[S_.taxon_name.values[i] for i in ids if nat1[i]=='IND'])
print('top native areas',pd.Series(nat1[ids]).map(isl).value_counts().head(12).to_dict()); print(pd.Series(fam[ids]).value_counts().head(8).to_dict())
print(time.time()-t0)

# ── cell 11 · succeeded ────────────────────────────────────────────

from scipy.spatial import cKDTree
t0=time.time()
def xyz(c):
    la=np.radians(90-(c//4320+.5)/12); lo=np.radians((c%4320+.5)/12-180); return 6371*np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]
wn=np.bincount(nat.cell.values,minlength=NC); by={a:np.flatnonzero((Rf==a)&(wn>0)) for a in {cid[nat1[i]] for i in c_}}
A1g=A1[A1.s.isin(set(c_))].groupby('s').cell.apply(np.array); A2g=A2[A2.s.isin(set(c_))].groupby('s').cell.apply(np.array)
def near(km):
    o=np.full((len(c_),5),np.nan); x=o.copy()
    for k_,i in enumerate(c_):
        ce=by[cid[nat1[i]]]; dd,_=cKDTree(xyz(A1g[i])).query(xyz(ce),distance_upper_bound=km); ce=ce[np.isfinite(dd)]
        tst=np.intersect1d(A2g[i],ce)
        if len(tst)<5: continue
        lo,hi=Lh.lo[i],Lh.hi[i]
        def bins(v,w): return np.array([w[(v>=lo)&(v<=hi)].sum(),w[(v>hi)&(v<=hi+1)].sum(),w[(v>hi+1)&(v<=hi+2)].sum(),w[v>hi+2].sum(),w[v>hi].sum()],float)
        o[k_]=bins(T1[tst],np.ones(len(tst)))/len(tst); x[k_]=bins(T1[ce],wn[ce].astype(float))/wn[ce].sum()
    return o,x
def f5(o,x): a=o.sum(0)/x.sum(0); return a/a[0]
def bootpair(a,b,B=1000):
    r=np.random.default_rng(4); n=len(a[0]); F=[]
    for _ in range(B):
        j=r.integers(0,n,n); F.append(np.r_[f5(a[0][j],a[1][j]),f5(b[0][j],b[1][j])])
    F=np.array(F); return F
oi,xi=[z.values for z in pooled(Oh.loc[c_],Xh.loc[c_])]; on,xn=[z.values for z in pooled(On.loc[c_],Xn.loc[c_])]
def contrast(tag,home,away):
    ok_=np.isfinite(home[0][:,0]); h_=(home[0][ok_],home[1][ok_]); a_=(away[0][ok_],away[1][ok_]); F=bootpair(h_,a_)
    p=np.r_[f5(*h_),f5(*a_)]; q=np.percentile(F,[2.5,97.5],0); R_=F[:,5:]/F[:,:5]; qr=np.percentile(R_,[2.5,97.5],0)
    print(tag,'n',ok_.sum()); rows=[]
    for j,l in [(1,'0-1'),(2,'1-2'),(3,'>2'),(4,'all')]:
        print(f'   {l}: home {p[j]:.2f} ({q[0][j]:.2f}-{q[1][j]:.2f}) away {p[5+j]:.2f} ({q[0][5+j]:.2f}-{q[1][5+j]:.2f}) away/home {p[5+j]/p[j]:.1f} ({qr[0][j]:.1f}-{qr[1][j]:.1f})')
        rows.append([tag,ok_.sum(),l,p[j],q[0][j],q[1][j],p[5+j],q[0][5+j],q[1][5+j],p[5+j]/p[j],qr[0][j],qr[1][j]])
    return rows
rows=contrast('whole native country',(on,xn),(oi,xi))
for km in (200,100,50): rows+=contrast(f'home within {km} km of known populations',near(km),(oi,xi))
CT=pd.DataFrame(rows,columns=['home_test','n_species','degC_beyond_limit','home','home_lo','home_hi','away','away_lo','away_hi','ratio','ratio_lo','ratio_hi'])
nint=S_.n_int.values
for m in (30,10): show(f'introduced to <= {m} regions (drops major crops)',O,X,np.flatnonzero(nint[O.index]<=m))
hot=pd.DataFrame({'species':S_.taxon_name.values[ids],'family':fam[ids],'native_country':[isl[nat1[i]] for i in ids],'introduced_regions':nint[ids].astype(int),'native_cells':Lt.n.reindex(ids).values,'native_warm_limit_C':hin.values.round(2),'warmest_native_country_cell_C':nm_.round(2),'third_warmest_introduced_cell_C':mx3.values.round(2),'introduced_cells':N.values,
 'native_share_beyond_native_limit_ssp245':FO['ssp245'][0].reindex(ids).values.round(3),'native_share_beyond_demonstrated_limit_ssp245':FO['ssp245'][1].reindex(ids).values.round(3),'native_share_beyond_native_limit_ssp585':FO['ssp585'][0].reindex(ids).values.round(3),'native_share_beyond_demonstrated_limit_ssp585':FO['ssp585'][1].reindex(ids).values.round(3)})
sm=hot[hot.introduced_regions<=10]; print('non-crop subset',len(sm),'warmer than any native land',(sm.third_warmest_introduced_cell_C>sm.warmest_native_country_cell_C).sum()); print(sm[(sm.third_warmest_introduced_cell_C>sm.warmest_native_country_cell_C)].head(12)[['species','native_country','introduced_cells']])
hot.to_csv('endemic_species_table.csv',index=False); CT.round(3).to_csv('home_vs_away.csv',index=False)
print(time.time()-t0, os.getcwd())

# ── cell 12 · succeeded ────────────────────────────────────────────

import os, matplotlib.pyplot as plt
try:  # load plot style helpers
    exec(open('plot_style.py').read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
apply_figure_style(sizes=(9,8,7))
fig,ax=plt.subplots(1,2,figsize=(7.0,3.3),layout='constrained',gridspec_kw={'width_ratios':[1.35,1]})
q=CT[(CT.home_test=='home within 100 km of known populations')&(CT.degC_beyond_limit!='all')]
xx=np.arange(3); a=ax[0]
pm,plo,phi=pl.mean(0),*np.percentile(pl,[2.5,97.5],0)
for i in range(3): a.fill_between([i-.36,i+.36],plo[i+1],phi[i+1],color='#D9D9D9',lw=0,label='Limits shuffled among species (95% range)' if i==0 else None)
for off,k,col,mk,l in [(-.12,'home','#B5532A','o','Home, within 100 km of known populations'),(.12,'away','#1F6E8C','s','Away, where introduced')]:
    a.errorbar(xx+off,q[k],yerr=[q[k]-q[k+'_lo'],q[k+'_hi']-q[k]],fmt=mk,color=col,ms=5.5,lw=1.4,capsize=0,label=l)
a.axhline(1,color='#6B6B6B',lw=.8,ls='--',zorder=0)
a.set_xticks(xx,['0–1','1–2','>2']); a.set_xlim(-.5,2.5); a.set_ylim(0,1.3); a.set_yticks([0,.25,.5,.75,1,1.25])
a.set_xlabel('Degrees C warmer than native warm limit'); a.set_ylabel('Occupancy relative to inside limits')
b=ax[1]
for i,s_ in enumerate(['ssp245','ssp585']):
    for off,z,col,mk,l in [(-.12,FO[s_][0],'#B5532A','o','Native records only'),(.12,FO[s_][1],'#1F6E8C','s','Native + introduced records')]:
        r_=np.random.default_rng(2); v=z.values*100; ci=np.percentile([v[r_.integers(0,len(v),len(v))].mean() for _ in range(1000)],[2.5,97.5])
        b.errorbar(i+off,v.mean(),yerr=[[v.mean()-ci[0]],[ci[1]-v.mean()]],fmt=mk,color=col,ms=5.5,lw=1.4,label=l if i==0 else None)
b.set_xticks([0,1],['SSP2-4.5','SSP5-8.5']); b.set_xlim(-.5,1.5); b.set_ylim(0,100); b.set_yticks(range(0,101,20)); b.set_xlabel('Emission scenario, 2081–2100'); b.set_ylabel('Native range beyond warm limit (%)')
panel_letter(a,'a'); panel_letter(b,'b')
a.legend(loc='upper center',bbox_to_anchor=(.5,-.2),ncols=1); b.legend(loc='upper center',bbox_to_anchor=(.5,-.2),ncols=1)
# Shows: Endemic plants past their native warm limit: dot plot, degrees beyond limit across, occupancy up, home and away. At 1–2 C beyond, occupancy is 0.31 at home and 0.69 away.
# Methods:
# 1. Took wild plant records from GBIF and native or introduced status from the Kew checklist.
# 2. Set each species' warm limit at the 97.5th percentile of mean annual temperature over its native cells (in a, over half of them).
# 3. In a, compared records beyond the limit with the number of other plants recorded there, for the same species at home and away.
# 4. In a, shuffled full-data limits among species to show what a limit with no meaning would give.
# 5. In b, counted native cells whose 2081-2100 temperature (median of four climate models) passes the limit, before and after adding introduced records.
# 6. Bars show 95% bootstrap intervals over species.
fig.savefig('endemic_first_results.png'); check_figure(fig,'endemic_first_results.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 13 · succeeded ────────────────────────────────────────────

b.set_ylabel('Native cells past limit (%)'); b.set_title('')
# Shows: Endemic plants past their native warm limit: dot plot, degrees beyond limit across, occupancy up, home and away. At 1–2 C beyond, occupancy is 0.31 at home and 0.69 away.
# Changed: shorter label on the right-hand axis.
# Methods:
# 1. Took wild plant records from GBIF and native or introduced status from the Kew checklist.
# 2. Set each species' warm limit at the 97.5th percentile of mean annual temperature over its native cells (in a, over half of them).
# 3. In a, compared records beyond the limit with the number of other plants recorded there, for the same species at home and away.
# 4. In a, shuffled full-data limits among species to show what a limit with no meaning would give.
# 5. In b, counted native cells whose 2081-2100 temperature (median of four climate models) passes the limit, before and after adding introduced records.
# 6. Bars show 95% bootstrap intervals over species.
fig.savefig('endemic_first_results.png'); check_figure(fig,'endemic_first_results.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 14 · succeeded ────────────────────────────────────────────

t0=time.time()
V4={v:clim[v].ravel() for v in ('b12','b17','b6')}
wi_=np.bincount(ino.cell.values,minlength=NC)
hb=np.random.default_rng(11).random(180*360)<.5
bk=lambda c:(c//4320//12)*360+(c%4320)//12
nat_g=ne[ne.s.isin(set(ids))].groupby('s').cell.apply(np.array); int_g=ie[ie.s.isin(set(ids))].groupby('s').cell.apply(np.array)
cells_n={a:np.flatnonzero((Rf==a)&(wn>0)) for a in {cid[nat1[i]] for i in ids}}
ar=np.unique(Rf[ie.cell.values]); cells_i={a:np.flatnonzero((Rf==a)&(wi_>0)) for a in ar}
def side_(pop,cells,w,L4,km,flip,match):
    """pop: species cells on this side. half the blocks define known populations, the other half is tested"""
    m=hb[bk(pop)]^flip; tr,te=pop[m],pop[~m]
    if len(tr)<3 or len(te)<3: return None
    ce=np.concatenate([cells[a] for a in np.unique(Rf[pop]) if a in cells]); ce=ce[~(hb[bk(ce)]^flip)]
    if km: 
        dd,_=cKDTree(xyz(tr)).query(xyz(ce),distance_upper_bound=km); ce=ce[np.isfinite(dd)]
    if match:
        k=np.ones(len(ce),bool)
        for v,(lo,hi) in L4.items():
            x_=V4[v][ce]; k&=(x_>=lo)&((x_<=hi) if v!='b6' else True)
        ce=ce[k]
    if len(ce)==0: return None
    te=np.intersect1d(te,ce)
    if len(te)<3: return None
    return te,ce,w[ce].astype(float)
def run(km,match,use=ids):
    H=[];Aw=[];sp_=[]
    for i in use:
        npop=nat_g[i]; 
        for flip in (False,True):
            tr=npop[hb[bk(npop)]^flip]
            if len(tr)<10: continue
            q=lambda x:np.quantile(x,[.025,.975]); lo,hi=q(T1[tr]); L4={v:q(V4[v][tr]) for v in V4}
            h_=side_(npop,cells_n,wn,L4,km,flip,match); a_=side_(int_g[i],cells_i,wi_,L4,km,flip,match)
            if h_ is None or a_ is None: continue
            def bn(z):
                te,ce,w=z
                g=lambda t,ww:np.array([ww[(t>=lo)&(t<=hi)].sum(),ww[(t>hi)&(t<=hi+1)].sum(),ww[(t>hi+1)&(t<=hi+2)].sum(),ww[t>hi+2].sum(),ww[t>hi].sum()])
                return np.r_[g(T1[te],np.ones(len(te)))/len(te),g(T1[ce],w)/w.sum()]
            H.append(bn(h_)); Aw.append(bn(a_)); sp_.append(i)
    H,Aw,sp_=np.array(H),np.array(Aw),np.array(sp_); u,inv=np.unique(sp_,return_inverse=True)
    S1=np.zeros((len(u),10)); S2=S1.copy(); np.add.at(S1,inv,H); np.add.at(S2,inv,Aw); return u,S1,S2
MR=[]
for km,match in [(None,False),(100,False),(None,True),(100,True)]:
    u,h_,a_=run(km,match); MR+=contrast(f'dist={km} climate-matched={match}',(h_[:,:5],h_[:,5:]),(a_[:,:5],a_[:,5:]))
    if km==100 and match: 
        nc=nat1[u]!='CPP'; MR+=contrast('   same, without Cape',(h_[nc][:,:5],h_[nc][:,5:]),(a_[nc][:,:5],a_[nc][:,5:]))
    print(round(time.time()-t0,1),'s')
pd.DataFrame(MR,columns=CT.columns).round(3).to_csv('matched_home_vs_away.csv',index=False)

# ── cell 15 · succeeded ────────────────────────────────────────────

_old=side_
def side_(pop,cells,w,L4,km,flip,match):
    m=hb[bk(pop)]^flip; tr,te=pop[m],pop[~m]
    if km: tr=tr[T1[tr]<=CUR[0]]
    if len(tr)<3 or len(te)<3: return None
    ce=np.concatenate([cells[a] for a in np.unique(Rf[pop]) if a in cells]); ce=ce[~(hb[bk(ce)]^flip)]
    if km:
        dd,_=cKDTree(xyz(tr)).query(xyz(ce),distance_upper_bound=km); ce=ce[np.isfinite(dd)]
    if match:
        k=np.ones(len(ce),bool)
        for v,(lo,hi) in L4.items(): x_=V4[v][ce]; k&=(x_>=lo)&((x_<=hi) if v!='b6' else True)
        ce=ce[k]
    te=np.intersect1d(te,ce)
    return None if len(te)<3 else (te,ce,w[ce].astype(float))
CUR=[None]; _q=np.quantile
class _NG(dict): pass
_orig=nat_g
def run2(km,match):
    H=[];Aw=[];sp_=[]
    for i in ids:
        npop=nat_g[i]
        for flip in (False,True):
            tr=npop[hb[bk(npop)]^flip]
            if len(tr)<10: continue
            q=lambda x:np.quantile(x,[.025,.975]); lo,hi=q(T1[tr]); CUR[0]=hi; L4={v:q(V4[v][tr]) for v in V4}
            h_=side_(npop,cells_n,wn,L4,km,flip,match); a_=side_(int_g[i],cells_i,wi_,L4,km,flip,match)
            if h_ is None or a_ is None: continue
            def bn(z):
                te,ce,w=z; g=lambda t,ww:np.array([ww[(t>=lo)&(t<=hi)].sum(),ww[(t>hi)&(t<=hi+1)].sum(),ww[(t>hi+1)&(t<=hi+2)].sum(),ww[t>hi+2].sum(),ww[t>hi].sum()])
                return np.r_[g(T1[te],np.ones(len(te)))/len(te),g(T1[ce],w)/w.sum()]
            H.append(bn(h_)); Aw.append(bn(a_)); sp_.append(i)
    H,Aw=np.array(H),np.array(Aw); u,inv=np.unique(sp_,return_inverse=True)
    S1=np.zeros((len(u),10)); S2=S1.copy(); np.add.at(S1,inv,H); np.add.at(S2,inv,Aw); return u,S1,S2
for km in (100,200):
    u,h_,a_=run2(km,True); MR+=contrast(f'dist={km} from populations inside limit, climate-matched',(h_[:,:5],h_[:,5:]),(a_[:,:5],a_[:,5:]))
pd.DataFrame(MR,columns=CT.columns).round(3).to_csv('matched_home_vs_away.csv',index=False)

# ── cell 16 · succeeded ────────────────────────────────────────────

O_='export/data/'
os.remove(O_+'occ.parquet'); os.remove(O_+'species.pkl')
z=pd.concat([ne[ne.s.isin(set(ids))],ie[ie.s.isin(set(ids))]]); z=z.assign(species=S_.taxon_name.values[z.s.values],status=np.where(z.st==1,'native','introduced'))
z[['species','cell','status']].to_parquet(O_+'endemic_cells.parquet'); np.savez_compressed(O_+'survey_effort.npz',native=wn.astype('int32'),introduced=wi_.astype('int32'))
print(len(z),[(f,os.path.getsize(O_+f)/1e6) for f in os.listdir(O_)])

# ── cell 17 · succeeded ────────────────────────────────────────────

idset=set(S_.index[ids]); names=name2id[name2id.isin(idset)]
names.to_json(W+'names421.json'); 
s=open(W+'extract.py').read()
a_=s.index("def one(a):"); b_=s.index("if __name__")
new=r'''
NM=pa.array(sorted(json.load(open(W+'names421.json')).keys()))
def one(a):
    k,z=a
    try:
        f=pq.ParquetFile(pa.PythonFile(H(k,z),mode='r'),pre_buffer=True)
        sp=f.read(['species']).column(0); m=pc.is_in(sp,value_set=NM)
        if not pc.any(m).as_py(): return k,0,None
        t=f.read(['species','decimallatitude','decimallongitude','coordinateuncertaintyinmeters','basisofrecord','occurrencestatus','establishmentmeans','datasetkey','year']).filter(m)
        return k,t.num_rows,t.to_pandas()
    except Exception as ex: return k,-1,repr(ex)
def chunk(i):
    out=f'{W}yr/{i:04d}.parquet'
    if os.path.exists(out): return i,0,[]
    with ThreadPoolExecutor(8) as ex: R=list(ex.map(one,fk[i*50:(i+1)*50]))
    bad=[(r[0],r[2]) for r in R if r[1]<0]; F=[r[2] for r in R if r[1]>0]
    if F and not bad: pd.concat(F).to_parquet(out)
    return i,sum(len(f) for f in F),bad
'''
os.makedirs(W+'yr',exist_ok=True); open(W+'extract_yr.py','w').write(s[:a_]+new+s[b_:].replace('Pool(4)','Pool(6)'))
P2=subprocess.Popen([sys.executable,W+'extract_yr.py',W],stdout=open(W+'yr.log','w'),stderr=subprocess.STDOUT,start_new_session=True)
print(len(names))

# ── cell 18 · succeeded ────────────────────────────────────────────

from rasterio.enums import Resampling
def rs(f):
    with rasterio.open(D+'soil/'+f) as r:
        h=int(round(r.height/10)); w=int(round(r.width/10)); a=r.read(1,out_shape=(h,w),resampling=Resampling.average,masked=True).astype('float32').filled(np.nan)
        top=int(round((90-r.bounds.top)*12)); left=int(round((r.bounds.left+180)*12)); o=np.full((2160,4320),np.nan,'float32')
        y=min(h,2160-top); x=min(w,4320-left); o[top:top+y,left:left+x]=a[:y,:x]; return o
from concurrent.futures import ThreadPoolExecutor
nmz={'ph':'phh2o_5-15cm_mean_30s.tif','sand':'sand_5-15cm_mean_30s.tif','soc':'soc_5-15cm_mean_30s.tif','built':'WorldCover_built_30s.tif','crop':'WorldCover_cropland_30s.tif','tree':'WorldCover_trees_30s.tif'}
with ThreadPoolExecutor(4) as ex: LY=dict(zip(nmz,ex.map(rs,nmz.values())))
for k,a in LY.items(): 
    m=np.isnan(a); d_s,ix=ndi.distance_transform_edt(m,return_indices=True); LY[k]=np.where(m&(d_s<=2),a[tuple(ix)],a).ravel()
    print(k,np.nanpercentile(LY[k],[1,50,99]).round(3), 'coverage of introduced cells',np.isfinite(LY[k][np.unique(ie.cell.values)]).mean().round(3))
np.savez(W+'soil.npz',**LY)

# ── cell 19 · succeeded ────────────────────────────────────────────

t0=time.time()
wn_=wn; Bk=hb[bk(np.arange(NC))]
def envok(ce,L4,mode,bmax):
    k=np.ones(len(ce),bool)
    for v in ('b12','b17','b6'):
        x_=V4[v][ce]; k&=(x_>=L4[v][0])&((x_<=L4[v][1]) if v!='b6' else True)
    if 'soil' in mode:
        for v in ('ph','sand','soc'): x_=LY[v][ce]; k&=(x_>=L4[v][0])&(x_<=L4[v][1])
    if 'city' in mode: k&=LY['built'][ce]<=bmax
    if 'use' in mode:
        for v in ('crop','tree'): x_=LY[v][ce]; k&=(x_>=L4[v][0])&(x_<=L4[v][1])
    return k
def run3(km,mode,bmax=.10,intro=int_g,minte=3):
    H=[];Aw=[];sp_=[]
    q=lambda x:np.nanquantile(x,[.025,.975])
    for i in ids:
        if i not in intro.index: continue
        for flip in (False,True):
            npop=nat_g[i]; mm=Bk[npop]^flip; tr=npop[mm]
            if len(tr)<10: continue
            lo,hi=q(T1[tr]); L4={v:q(V4[v][tr]) for v in V4}; L4.update({v:q(LY[v][tr]) for v in LY})
            out=[]
            for pop,cells,w in ((npop,cells_n,wn),(intro[i],cells_i,wi_)):
                m=Bk[pop]^flip; a_,te=pop[m],pop[~m]; a_=a_[T1[a_]<=hi]
                if len(te)<minte or (km and len(a_)<minte): break
                ce=np.concatenate([cells[a] for a in np.unique(Rf[pop]) if a in cells]); ce=ce[~(Bk[ce]^flip)]
                ce=ce[envok(ce,L4,mode,bmax)]
                if km and len(ce): dd,_=cKDTree(xyz(a_)).query(xyz(ce),distance_upper_bound=km); ce=ce[np.isfinite(dd)]
                te=np.intersect1d(te,ce)
                if len(te)<minte: break
                g=lambda t,ww:np.array([ww[(t>=lo)&(t<=hi)].sum(),ww[(t>hi)&(t<=hi+1)].sum(),ww[(t>hi+1)&(t<=hi+2)].sum(),ww[t>hi+2].sum(),ww[t>hi].sum()])
                ww=w[ce].astype(float); out.append(np.r_[g(T1[te],np.ones(len(te)))/len(te),g(T1[ce],ww)/ww.sum()])
            if len(out)==2: H.append(out[0]); Aw.append(out[1]); sp_.append(i)
    H,Aw=np.array(H),np.array(Aw); u,inv=np.unique(sp_,return_inverse=True)
    S1=np.zeros((len(u),10)); S2=S1.copy(); np.add.at(S1,inv,H); np.add.at(S2,inv,Aw); return u,S1,S2
FR=[]
def go(tag,*a,**k):
    u,h_,a_=run3(*a,**k); FR.extend(contrast(tag,(h_[:,:5],h_[:,5:]),(a_[:,:5],a_[:,5:]))); return u,h_,a_
for km in (100,None):
    for mode in ('clim','soil','city','use','soil+city+use'):
        r_all=go(f'{"100 km" if km else "no distance rule"}, climate + {mode}',km,mode)
        if mode=='soil+city+use': KEEP=dict(globals().get('KEEP',{}),**{str(km):r_all})
    print(round(time.time()-t0),'s')
go('no distance rule, all, built <=2%',None,'soil+city+use',bmax=.02)
for k,(u,h_,a_) in KEEP.items():
    # cluster by native country
    cl=nat1[u]; U=np.unique(cl); G=[np.flatnonzero(cl==c) for c in U]; r_=np.random.default_rng(9); R_=[]
    for _ in range(2000):
        j=np.concatenate([G[z] for z in r_.integers(0,len(G),len(G))]); R_.append(f5(a_[j][:,:5],a_[j][:,5:])/f5(h_[j][:,:5],h_[j][:,5:]))
    print('all matched, resampling native countries',k,len(U),'ratio 1-2, all:',np.nanpercentile(np.array(R_)[:,[2,4]],[2.5,97.5],0).round(2).T.tolist(), 'non-Cape n',(cl!='CPP').sum())
print(open(W+'yr.log').read()[-120:])

# ── cell 20 · failed — kept as far as the statement that failed, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:

    t0=time.time()
    assert 'DONE' in open(W+'yr.log').read(), open(W+'yr.log').read()[-200:]
except Exception:
    __import__("builtins").print("cell 20 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 21 · succeeded ────────────────────────────────────────────

import json
_c=[''.join(c['source']) for c in json.load(open(os.environ['WORK_DIR']+'/notebook.ipynb'))['cells'] if c['cell_type']=='code']
_s=[c for c in _c if 'persist(PI,' in c and '_c=[' not in c][-1]
_s=_s[_s.index('t0=time.time()'):]
q=ne[ne.s.isin(ids)]  # native cells of the tested species, for the forecast
exec(_s)

# ── cell 22 · succeeded ────────────────────────────────────────────

t0=time.time()
crop={'Crocus sativus','Curcuma longa','Elettaria cardamomum','Artocarpus heterophyllus','Cinchona officinalis','Prunus persica','Prunus amygdalus','Prunus cerasus','Eriobotrya japonica','Brassica napus','Acorus calamus'}
wild=np.array([i for i in ids if nint[i]<=10 and S_.taxon_name.values[i] not in crop]); print('species kept',len(wild),'of',len(ids))
ws=set(wild); ids_all=ids; FR0=list(FR); FR=[]
sel_=np.flatnonzero(np.isin(O.index,wild)); show('away, effort-corrected, no crops',O,X,sel_)
ids=wild
for km in (None,100):
    for mode in ('clim','soil+city+use'): go(f'no crops, dist {km}, {mode}',km,mode)
go('no crops, persistent >=10 y, no distance rule, climate',None,'clim',intro=gi,minte=2)
persist(PI[PI.s.isin(ws)],'no crops, introduced'); persist(PN[PN.s.isin(ws)],'no crops, native')
Pm=per[per.s.isin(ws)]; pw2=Pm.groupby('s').z.apply(lambda v:(v=='>1 past').sum()); print('persisting >=10 y >1C past: species',(pw2>=1).sum(),'>=3 cells',(pw2>=3).sum(), 'of',Pm.s.nunique())
print([(S_.taxon_name.values[i],nat1[i],int(v)) for i,v in pw2.sort_values(ascending=False).head(12).items()])
qq=ne[ne.s.isin(ws)]
for s_ in ['ssp245','ssp585']:
    fv=fut[s_+'_b1'].ravel()[qq.cell.values]
    for t,lim in [('native',hin),('all introduced',np.fmax(hin,mx3)),('persistent',np.fmax(hin,m3))]:
        e=pd.Series(fv>lim.reindex(qq.s).values).groupby(qq.s.values).mean(); r_=np.random.default_rng(2); bb=np.percentile([e.values[r_.integers(0,len(e),len(e))].mean() for _ in range(1000)],[2.5,97.5]).round(3); print(s_,t,round(e.mean(),3),bb,'>90%',round((e>.9).mean(),3))
FR=FR0+FR; ids=ids_all
pd.DataFrame(FR,columns=CT.columns).round(3).to_csv('soil_landuse_city_persistence_tests.csv',index=False); print(round(time.time()-t0),'s')

# ── cell 23 · succeeded ────────────────────────────────────────────

apply_figure_style(sizes=(9,8,7))
F_=pd.DataFrame(FR,columns=CT.columns); q1=F_[(F_.home_test=='no crops, dist None, clim')&(F_.degC_beyond_limit!='all')]
def pr(P,z_):
    Q=P[P.s.isin(ws)&(P.y0<=2010)]; Q=Q.assign(re=Q.span>=10); p=Q.groupby(['s','z']).re.agg(['mean','size']).unstack(); p=p[p['size'].get(z_).notna()&p['size']['inside'].notna()]
    n1,n0=p['size'][z_].values,p['size']['inside'].values; w_=n1*n0/(n1+n0); m1,m0=p['mean'][z_].values,p['mean']['inside'].values; f=lambda j:(w_[j]*m1[j]).sum()/(w_[j]*m0[j]).sum(); r_=np.random.default_rng(3)
    return f(np.arange(len(w_))),*np.nanpercentile([f(r_.integers(0,len(w_),len(w_))) for _ in range(2000)],[2.5,97.5])
fig,ax=plt.subplots(1,3,figsize=(7.0,3.2),layout='constrained')
st_={'home':('#B5532A','o',-.12,'Home'),'away':('#1F6E8C','s',.12,'Away, where introduced')}
a=ax[0]
for k,(c1,mk,off,l) in st_.items(): a.errorbar(np.arange(3)+off,q1[k],yerr=[q1[k]-q1[k+'_lo'],q1[k+'_hi']-q1[k]],fmt=mk,color=c1,ms=5,lw=1.4,label=l)
a.set_xticks(range(3),['0–1','1–2','>2']); a.set_xlim(-.5,2.5); a.set_ylim(0,1.6); a.set_ylabel('Occupancy relative to inside limit'); a.set_xlabel('°C past native warm limit')
b=ax[1]
for k,P in (('home',PN),('away',PI)):
    c1,mk,off,l=st_[k]; v=np.array([pr(P,z_) for z_ in ('0-1 past','>1 past')]); print(k,v.round(2)); b.errorbar(np.arange(2)+off,v[:,0],yerr=[v[:,0]-v[:,1],v[:,2]-v[:,0]],fmt=mk,color=c1,ms=5,lw=1.4)
b.set_xticks([0,1],['0–1','>1']); b.set_xlim(-.5,1.5); b.set_ylim(0,1.6); b.set_ylabel('Re-recording relative to inside limit'); b.set_xlabel('°C past native warm limit')
for z in (a,b): z.axhline(1,color='#6B6B6B',lw=.8,ls='--',zorder=0); z.set_yticks([0,.5,1,1.5])
c=ax[2]
for t,lim,c1,mk,off in [('Native records only',hin,'#333333','D',-.2),('+ long-lasting introduced',np.fmax(hin,m3),'#1F6E8C','s',0),('+ all introduced',np.fmax(hin,mx3),'#7FB2C6','^',.2)]:
    for i,s_ in enumerate(['ssp245','ssp585']):
        fv=fut[s_+'_b1'].ravel()[qq.cell.values]; e=pd.Series(fv>lim.reindex(qq.s).values).groupby(qq.s.values).mean().values*100; r_=np.random.default_rng(2); ci=np.percentile([e[r_.integers(0,len(e),len(e))].mean() for _ in range(1000)],[2.5,97.5])
        c.errorbar(i+off,e.mean(),yerr=[[e.mean()-ci[0]],[ci[1]-e.mean()]],fmt=mk,color=c1,ms=5,lw=1.4,label=t if i==0 else None)
c.set_xticks([0,1],['SSP2-4.5','SSP5-8.5']); c.set_xlim(-.5,1.5); c.set_ylim(0,100); c.set_yticks(range(0,101,25)); c.set_ylabel('Native cells past limit, 2081–2100 (%)'); c.set_xlabel('Emission scenario')
for l,z in zip('abc',ax): panel_letter(z,l,dx=-.3)
ax[0].legend(loc='upper left',bbox_to_anchor=(-.1,-.24)); ax[2].legend(loc='upper left',bbox_to_anchor=(-.35,-.24))
# Shows: Endemics past their warm limit, crops excluded: three dot plots by degrees past limit or scenario, home and away. Past 1 C, away sites are re-recorded 0.55 times as often as sites inside the limit.
# Methods:
# 1. Left out crops and species introduced to more than ten regions.
# 2. Panel a compares records past the limit with other plants recorded there, on land matched for rainfall and winter cold.
# 3. Panel b takes cells first recorded by 2010 and asks how often the species was recorded there again at least ten years later, relative to cells inside the limit for the same species.
# 4. Panel c counts native cells whose 2081-2100 temperature passes the limit (median of four climate models), with the limit widened by introduced records.
# 5. Bars show 95% bootstrap intervals over species.
fig.savefig('endemic_checked_results.png'); check_figure(fig,'endemic_checked_results.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 24 · succeeded ────────────────────────────────────────────

ax[0].set_ylabel('Occupancy vs inside limit'); ax[1].set_ylabel('Re-recording vs inside limit'); ax[2].set_ylabel('Native cells past limit (%)'); ax[2].set_xlabel('Scenario, 2081–2100')
# Shows: Endemics past their warm limit, crops excluded: three dot plots by degrees past limit or scenario, home and away. Past 1 C, away sites are re-recorded 0.55 times as often as sites inside the limit.
# Changed: shorter axis labels.
# Methods:
# 1. Left out crops and species introduced to more than ten regions.
# 2. Panel a compares records past the limit with other plants recorded there, on land matched for rainfall and winter cold.
# 3. Panel b takes cells first recorded by 2010 and asks how often the species was recorded there again at least ten years later, relative to cells inside the limit for the same species.
# 4. Panel c counts native cells whose 2081-2100 temperature passes the limit (median of four climate models), with the limit widened by introduced records.
# 5. Bars show 95% bootstrap intervals over species.
fig.savefig('endemic_checked_results.png'); check_figure(fig,'endemic_checked_results.png',final_width_in=7.2,min_pt=7); plt.close(fig)
import shutil; r_=os.environ['WORK_DIR']+'/'; o_='export/'
for f in ['endemic_checked_results.png','soil_landuse_city_persistence_tests.csv','endemic_analysis.py']: shutil.copyfile((f if os.path.exists(f) else r_+f),o_+f)
yy=pd.read_csv('introduced_cells_with_years.csv'); yy.to_csv(o_+'data/introduced_cells_with_years.csv.gz',index=False); print(os.listdir(o_))

# ── added later, not run at the time ──
# These cells ran in separate Python sessions. Each __variables__ call simulates a session switch by saving, clearing or restoring variables (keep and back are cell numbers).
# If you re-run this file, the working directory, global random seeds, open figures and library settings will still carry over between cells.
def __variables__(keep, names, back, saved={}):
    now = __import__("sys")._getframe(1).f_locals
    if keep:
        saved[keep] = {**now}
    for n in names.split():
        now.pop(n, None)
    now.update({**saved.pop(back, {}), **now})

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A B D G R Rf S_ W X _ a a_ al b c ci cid cls codes d dist e e3 effort end ex f g h i ie ix j k km l la lab land m n n_ nat nc ne near nn o occ q q_ r r_ rg rows s sid side sm st_ t t0 top u v x xi xyz z", back=0)

# ── cell 25 · succeeded ────────────────────────────────────────────

import os,numpy as np,pandas as pd,time
t0=time.time(); W=os.environ['WORK_DIR']+'/.cache/'; print(sorted(os.listdir(W))[:30], os.path.exists('downloads/wcvp'))
G=np.load(W+'grids.npz'); R=G['R']; codes=G['codes']; cid={c:i+1 for i,c in enumerate(codes)}; Rf=R.ravel()
S_=pd.read_pickle(W+'species.pkl'); occ=pd.read_parquet(W+'occ.parquet'); print(len(occ),time.time()-t0)
end=np.flatnonzero(S_.n_nat.values==1); ne=occ[(occ.st==1)&occ.s.isin(end)]; ie=occ[(occ.st==2)&occ.s.isin(end)]; print(len(ne),ne.s.nunique(),len(ie),ie.s.nunique())
# landmasses: connected land at 5', 8-neighbour
from scipy import ndimage as ndi
land=np.isfinite(G['b1'])&(R>0); LM,nl=ndi.label(land,structure=np.ones((3,3)))
# join across the date line
for r in range(2160):
    a,b=LM[r,0],LM[r,-1]
    if a and b and a!=b: LM[LM==b]=a
u,c=np.unique(LM[LM>0],return_counts=True); print('landmasses',len(u),'largest',np.sort(c)[::-1][:8],time.time()-t0)

# ── cell 26 · succeeded ────────────────────────────────────────────

from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
t0=time.time(); VV=['b1','b6','b5','b12','b17']
rr_,cc_=np.meshgrid(np.arange(0,1800,2),np.arange(0,4320,2),indexing='ij'); cg=(rr_*4320+cc_).ravel(); ok_=(LM.ravel()[cg]>0)&np.all([np.isfinite(G[v].ravel()[cg]) for v in VV],0); cg=cg[ok_]
CG=np.stack([G[v].ravel()[cg] for v in VV]).astype('float32'); lm=LM.ravel()[cg]; rg=Rf[cg].astype('int32'); lat=90-(cg//4320+.5)/12; area=(2*9.266)**2*np.cos(np.radians(lat))
def xyz(c): la=np.radians(90-(c//4320+.5)/12); lo=np.radians((c%4320+.5)/12-180); return (6371*np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]).astype('float32')
XG=xyz(cg); print('grid cells',len(cg),'land area Mkm2',area.sum()/1e6)
ne_=ne.sort_values('s'); sv=ne_.s.values; cv=ne_.cell.values; us,st_,ct=np.unique(sv,return_index=True,return_counts=True); keep=ct>=10; us,st_,ct=us[keep],st_[keep],ct[keep]
NV=np.stack([G[v].ravel()[cv] for v in VV]).astype('float32'); LMr=LM.ravel(); home=np.array([cid[x] for x in S_.nat1.values[us]])
nR=len(codes)+1; regA=np.bincount(rg,weights=area,minlength=nR)
def onesp(k):
    a,b=st_[k],st_[k]+ct[k]; q=np.nanquantile(NV[:,a:b],[.025,.975],axis=1); m=np.ones(len(cg),bool)
    for j in range(5): m&=(CG[j]>=q[0,j])&(CG[j]<=q[1,j])
    ix=np.flatnonzero(m); h=rg[ix]==home[k]; Ah=area[ix[h]].sum(); o=ix[~h]
    if len(o)==0: return Ah,0,0,0,0,np.zeros(nR,'float32')
    lms=np.unique(LMr[cv[a:b]]); same=np.isin(lm[o],lms); nc=cv[a:b]; 
    if len(nc)>200: nc=nc[np.linspace(0,len(nc)-1,200).astype(int)]
    d,_=cKDTree(xyz(nc)).query(XG[o]); A=area[o]; near=d<=1000
    return Ah,A[same&near].sum(),A[same&~near].sum(),A[~same&near].sum(),A[~same&~near].sum(),np.bincount(rg[o],weights=A,minlength=nR).astype('float32')
import os as _o
res=[];
with ThreadPoolExecutor(4) as ex:
    for i,r_ in enumerate(ex.map(onesp,range(len(us)),chunksize=200)): res.append(r_)
CLS=pd.DataFrame([r_[:5] for r_ in res],columns=['home','land_near','land_far','sea_near','sea_far']); CLS['s']=us; CLS['n']=ct; SR=np.stack([r_[5] for r_ in res]); 
np.save(W+'suit_region.npy',SR); CLS.to_parquet(W+'cls.parquet'); print(len(CLS),round(time.time()-t0)); print(CLS.describe(percentiles=[.1,.25,.5,.75,.9]).round(0).to_string())

# ── cell 27 · succeeded ────────────────────────────────────────────

t0=time.time()
D='downloads/'; d=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str); L1=d.drop_duplicates('area_code_l3').set_index('area_code_l3').continent; Lname=d.drop_duplicates('area_code_l3').set_index('area_code_l3').area
sid={p:i for i,p in enumerate(S_.index)}
CLS=CLS.drop(columns=[c for c in CLS if c in('cls','nat','cont')]); CLS['nat']=S_.nat1.values[CLS.s]; CLS['cont']=CLS.nat.map(L1).values
def klass(C,thr=1e4,rel=0):
    T_=np.maximum(thr,rel*C.home); sea=C.sea_near+C.sea_far
    return np.select([C.land_near>=T_,sea>=T_,C.land_far>=T_],['open land near','across sea','far land only'],'climate-bound')
CLS['cls']=klass(CLS)
order=['climate-bound','across sea','far land only','open land near']
for n_,thr,rel in [(10,1e4,0),(30,1e4,0),(50,1e4,0),(10,1e3,0),(10,1e5,0),(10,1e3,.25),(30,1e3,.25)]:
    C=CLS[CLS.n>=n_]; print(f'n>={n_} thr={thr:g} rel={rel}',len(C),pd.Series(klass(C,thr,rel)).value_counts(normalize=True).reindex(order).round(3).to_dict())
print(pd.crosstab(CLS.cont,CLS.cls,normalize='index').reindex(columns=order).round(2).assign(n=CLS.cont.value_counts()))
top=CLS.nat.value_counts().head(25).index; t_=pd.crosstab(CLS.nat,CLS.cls,normalize='index').reindex(columns=order).fillna(0).round(2); t_['n']=CLS.nat.value_counts(); t_['name']=t_.index.map(Lname); print(t_.loc[top].to_string())
print('INDIA etc',t_.reindex(['IND','EHM','WHM','ASS','SRL','AND']).to_string())
# --- check against introductions
pos={s:i for i,s in enumerate(CLS.s.values)}
I=d[(d.introduced=='1')&(d.extinct=='0')&(d.location_doubtful=='0')&d.area_code_l3.notna()&d.plant_name_id.isin(S_.index[S_.n_int>0])]
I=I.assign(s=I.plant_name_id.map(sid),a=I.area_code_l3.map(cid)); I=I[I.a.notna()]; I['a']=I.a.astype(int)
eff=np.bincount(I.drop_duplicates(['s','a']).a,minlength=nR).astype(float)
ev=I[I.s.isin(pos)].drop_duplicates(['s','a']); crops={'Prunus persica','Prunus amygdalus','Prunus cerasus','Eriobotrya japonica','Brassica napus','Acorus calamus','Crocus sativus','Curcuma longa','Elettaria cardamomum','Artocarpus heterophyllus','Cinchona officinalis'}
fr=SR/np.maximum(regA,1); r0=np.random.default_rng(1)
def enrich(ev,tag):
    rows=[]
    for s,g in ev.groupby('s'):
        i=pos[s]; h=cid[CLS.nat.values[i]]; w=eff.copy(); w[h]=0; w[regA==0]=0; w/=w.sum(); a=g.a.values; a=a[(a!=h)&(regA[a]>0)]
        if len(a)==0: continue
        su=SR[i]>=1000; rows.append([su[a].mean(),(w*su).sum(),fr[i][a].mean(),(w*fr[i]).sum(),len(a)])
    X=np.array(rows); b=np.array([X[r0.integers(0,len(X),len(X))][:,:4].mean(0) for _ in range(1000)]); m=X.mean(0)
    print(tag,'species',len(X),'introductions',int(X[:,4].sum()),f'suitable region: observed {m[0]:.2f} expected {m[1]:.2f} ratio {m[0]/m[1]:.2f}',np.percentile(b[:,0]/b[:,1],[2.5,97.5]).round(2)); return X
enrich(ev,'all'); keep_=set(np.flatnonzero((S_.n_int.values<=10)&~S_.taxon_name.isin(crops).values)); ev2=ev[ev.s.isin(keep_)]; enrich(ev2,'no crops')
for c in order: 
    e_=ev2[ev2.s.isin(set(CLS.s[CLS.cls==c]))]
    if e_.s.nunique()>15: enrich(e_,'  '+c)
# rate of being introduced and naturalised by class
CLS['intro']=S_.n_int.values[CLS.s]>0; print(CLS.groupby('cls').intro.agg(['mean','size']).round(4)); print(round(time.time()-t0,1))

# ── cell 28 · succeeded ────────────────────────────────────────────

t0=time.time()
# region-to-region distance and land connection
main=np.zeros(nR,int); trees={}; pts={}
for a in range(1,nR):
    ix=np.flatnonzero(rg==a)
    if len(ix)==0: continue
    lab,cn=np.unique(lm[ix],return_counts=True); main[a]=lab[cn.argmax()]
    p=XG[ix]; p=p[np.linspace(0,len(p)-1,min(len(p),1500)).astype(int)]; pts[a]=p; trees[a]=cKDTree(p)
RD=np.full((nR,nR),np.inf,'float32')
for a in pts:
    for b in pts:
        if b>a: RD[a,b]=RD[b,a]=trees[b].query(pts[a])[0].min() if len(pts[a])<=len(pts[b]) else trees[a].query(pts[b])[0].min()
conn=(main[:,None]==main[None,:])&(main[:,None]>0); print('region matrix',round(time.time()-t0,1))
# species sample: 1..10 native regions, richest region as source, >=20 cells there
al=occ[(occ.st==1)]; nn=S_.n_nat.values; al=al[nn[al.s.values]<=10]
al=al.assign(a=Rf[al.cell.values]); cnt=al.groupby(['s','a']).size().rename('n').reset_index().sort_values('n',ascending=False).drop_duplicates('s'); cnt=cnt[cnt.n>=20]
r1=np.random.default_rng(4); smp=np.sort(r1.choice(cnt.s.values,9000,replace=False)); src=cnt.set_index('s').a
al=al[al.s.isin(smp)]; al=al[al.a.values==src.reindex(al.s).values].sort_values('s'); u2,s2,c2=np.unique(al.s.values,return_index=True,return_counts=True); ce2=al.cell.values
N2=np.stack([G[v].ravel()[ce2] for v in VV]).astype('float32')
def suit2(k):
    q=np.nanquantile(N2[:,s2[k]:s2[k]+c2[k]],[.025,.975],axis=1); m=np.ones(len(cg),bool)
    for j in range(5): m&=(CG[j]>=q[0,j])&(CG[j]<=q[1,j])
    return np.bincount(rg[m],weights=area[m],minlength=nR)
with ThreadPoolExecutor(4) as ex: SU=np.stack(list(ex.map(suit2,range(len(u2)),chunksize=100)))
print('suitability',len(u2),round(time.time()-t0,1))
good=d[(d.location_doubtful=='0')&d.area_code_l3.notna()&(d.extinct=='0')]; good=good.assign(s=good.plant_name_id.map(sid)); good=good[good.s.isin(u2)]; good['a']=good.area_code_l3.map(cid); good=good[good.a.notna()]
p2={s:i for i,s in enumerate(u2)}; NAT=np.zeros((len(u2),nR),bool); INT=NAT.copy()
i_=good.s.map(p2).astype(int).values; a_=good.a.astype(int).values; f_=(good.introduced=='1').values; NAT[i_[~f_],a_[~f_]]=True; INT[i_[f_],a_[f_]]=True; INT&=~NAT
so=src.reindex(u2).values; F2=SU/np.maximum(regA,1); ok2=(SU>=1000); dist=RD[so]; con=conn[so]
rows=[]
for lo,hi in [(0,100),(100,500),(500,1000),(1000,3000),(3000,20000)]:
    for sea in (0,1):
        for su in (1,0):
            m=(dist>=lo)&(dist<hi)&(con!=bool(sea))&(ok2 if su else (SU==0)); m[np.arange(len(u2)),so]=False
            m2=m&~NAT; rows.append([f'{lo}-{hi}','sea' if sea else 'land','suitable' if su else 'unsuitable',m.sum(),NAT[m].mean(),INT[m2].mean()])
BT=pd.DataFrame(rows,columns=['km','barrier','climate','pairs','p_native','p_introduced']); print(BT.round(4).to_string())
import statsmodels.api as sm
m=(dist<5000)&ok2; m[np.arange(len(u2)),so]=False; ii,aa=np.nonzero(m); dd_=np.log(np.maximum(dist[ii,aa],10)); X_=np.c_[np.ones(len(ii)),(~con[ii,aa]).astype(float),dd_-np.log(500),np.log(F2[ii,aa].clip(1e-4)),np.log(regA[aa])]
eff_=np.log(eff[aa]+1)
def fit(y,X,g):
    f=sm.GLM(y.astype(float),X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':g}); return f
f1=fit(NAT[ii,aa],X_,so[ii]); k=~NAT[ii,aa]; f2=fit(INT[ii,aa][k],np.c_[X_,eff_][k],so[ii][k])
for t,f in (('natural spread',f1),('human introduction (effort-adjusted)',f2)):
    b,ci=np.exp(f.params[1]),np.exp(f.conf_int()[1]); print(t,'odds ratio sea vs land',round(b,3),np.round(ci,3),'distance coef',round(f.params[2],2),np.round(f.conf_int()[2],2))
# soil in the envelope
Z=np.load(W+'soil.npz'); SG=np.stack([Z[v][cg] for v in ('ph','sand','soc')]).astype('float32'); pick=r1.choice(len(us),4000,replace=False)
def soilsp(k):
    a,b=st_[k],st_[k]+ct[k]; q=np.nanquantile(NV[:,a:b],[.025,.975],axis=1); m=np.ones(len(cg),bool)
    for j in range(5): m&=(CG[j]>=q[0,j])&(CG[j]<=q[1,j])
    for j,v in enumerate(('ph','sand','soc')): l,h=np.nanquantile(Z_[v][cv[a:b]],[.025,.975]); m&=(SG[j]>=l)&(SG[j]<=h)
    ix=np.flatnonzero(m); h=rg[ix]==home[k]; o=ix[~h]; Ah=area[ix[h]].sum()
    if len(o)==0: return Ah,0,0,0,0
    lms=np.unique(LMr[cv[a:b]]); same=np.isin(lm[o],lms); nc=cv[a:b][:200]; dd,_=cKDTree(xyz(nc)).query(XG[o]); A=area[o]; near=dd<=1000
    return Ah,A[same&near].sum(),A[same&~near].sum(),A[~same&near].sum(),A[~same&~near].sum()
Z_={v:Z[v] for v in ('ph','sand','soc')}
with ThreadPoolExecutor(4) as ex: q_=pd.DataFrame(list(ex.map(soilsp,pick,chunksize=50)),columns=['home','land_near','land_far','sea_near','sea_far'])
b0=CLS.iloc[pick]; print('climate only (same 4,000)',pd.Series(klass(b0)).value_counts(normalize=True).reindex(order).round(3).to_dict()); 
for th in (1e4,1e3): print('climate+soil thr',th,pd.Series(klass(q_,th)).value_counts(normalize=True).reindex(order).round(3).to_dict())
print(round(time.time()-t0,1))

# ── cell 29 · succeeded ────────────────────────────────────────────

C=CLS[CLS.n>=10]; r2=np.random.default_rng(0)
# uncertainty of the main shares, resampling native regions
g_={k:v.cls.value_counts().reindex(order).fillna(0).values for k,v in C.groupby('nat')}; K=list(g_); M=np.stack([g_[k] for k in K]); B=np.array([(lambda z:z/z.sum())(M[r2.integers(0,len(K),len(K))].sum(0)) for _ in range(2000)]); print(dict(zip(order,np.percentile(B,[2.5,97.5],0).T.round(3).tolist())))
xi=C[C.nat=='IND']; la=ne[ne.s.isin(xi.s)].assign(la=lambda z:90-(z.cell//4320+.5)/12,lo=lambda z:(z.cell%4320+.5)/12-180).groupby('s')[['la','lo']].median(); wg=(la.la<21)&(la.lo<77.8); q=xi.set_index('s').cls.reindex(la.index); print('Western Ghats side',wg.sum(),q[wg].value_counts().to_dict(),'other India',(~wg).sum(),q[~wg].value_counts().to_dict())
rI=[pos[s] for s in xi.s]; top_=(SR[rI]>=1e4); w_=pd.Series(top_.mean(0)[1:],index=[Lname.get(c,c) for c in codes]).sort_values(ascending=False).head(12); print(w_.round(2).to_dict())
w3=pd.Series((SR>=1e4).mean(0)[1:],index=[Lname.get(c,c) for c in codes]).sort_values(ascending=False).head(8); print(w3.round(3).to_dict())

# ── cell 30 · failed — left out: it did not succeed, so a re-run skips it ──

# ── Python restarted. Earlier variables are gone ──
__variables__(keep=0, names="A A1 A2 B C CG D FO G H I INT L1 LM Lname M N N2 NAT On P P2 R R2 RD RES Rf SU S_ T T1 VV W X XG Y Z _ a a_ aa acc al apply_figure_style ar area ax b b_ base blk by c c2 c_ cc_ cg check_figure cid cl cls cn cnt codes col con conn crops d d_ dist e e1 e2 e3 e_ eff effort end ev ex f f_ fam fig fit fr g g_ gi goodness_arrow h hb hi home i i_ ids ii ix j k keep key kk km l la lab land lat lm lo lo_ log m main mk n nR n_ names nat near nl nm nn o o_ occ off oi ok ok2 on order p p2 p_ panel_crops panel_letter per pick pooled pos pr pts q q1 q_ r r0 rasterio rd regA render_check res rg rows rr rr_ rs run s s2 s_ sea sel set_frame show sid sm smp so sp src st su suit2 syn t t0 thr top trees u u2 us v x xx xyz yy z", back=0)

# ── cell 31 · succeeded ────────────────────────────────────────────

import os,numpy as np,pandas as pd,time
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
t0=time.time(); W=os.environ['WORK_DIR']+'/.cache/'; VV=['b1','b6','b5','b12','b17']; order=['climate-bound','across sea','far land only','open land near']
G=np.load(W+'grids.npz'); R=G['R']; codes=G['codes']; cid={c:i+1 for i,c in enumerate(codes)}; nR=len(codes)+1; Rf=R.ravel(); GV={v:G[v].ravel() for v in VV}
S_=pd.read_pickle(W+'species.pkl'); nn=S_.n_nat.values
land=np.isfinite(G['b1'])&(R>0); LM,_=ndi.label(land,structure=np.ones((3,3)))
for r in range(2160):
    a,b=LM[r,0],LM[r,-1]
    if a and b and a!=b: LM[LM==b]=a
rr_,cc_=np.meshgrid(np.arange(0,1800,2),np.arange(0,4320,2),indexing='ij'); cg=(rr_*4320+cc_).ravel(); cg=cg[(LM.ravel()[cg]>0)&np.all([np.isfinite(GV[v][cg]) for v in VV],0)]
CG=np.stack([GV[v][cg] for v in VV]).astype('float32'); lm=LM.ravel()[cg]; rg=Rf[cg].astype('int32'); lat=90-(cg//4320+.5)/12; area=(2*9.266)**2*np.cos(np.radians(lat)); regA=np.bincount(rg,weights=area,minlength=nR)
la=np.radians(lat); lo=np.radians((cg%4320+.5)/12-180); XG=(6371*np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]).astype('float32')
import pyarrow.parquet as pq
al=pq.read_table(W+'occ.parquet',columns=['s','cell'],filters=[('st','==',1)]).to_pandas(); al=al[nn[al.s.values]<=10]; al['a']=Rf[al.cell.values].astype('int16')
cnt=al.groupby(['s','a']).size().rename('n').reset_index().sort_values('n',ascending=False).drop_duplicates('s'); cnt=cnt[cnt.n>=20]
smp=np.sort(np.random.default_rng(4).choice(cnt.s.values,9000,replace=False)); src=cnt.set_index('s').a
al=al[al.s.isin(smp)]; al=al[al.a.values==src.reindex(al.s).values].sort_values('s'); u2,s2,c2=np.unique(al.s.values,return_index=True,return_counts=True); N2=np.stack([GV[v][al.cell.values] for v in VV]).astype('float32'); so=src.reindex(u2).values.astype(int)
def suit2(k):
    q=np.nanquantile(N2[:,s2[k]:s2[k]+c2[k]],[.025,.975],axis=1); m=np.ones(len(cg),bool)
    for j in range(5): m&=(CG[j]>=q[0,j])&(CG[j]<=q[1,j])
    return np.bincount(rg[m],weights=area[m],minlength=nR).astype('float32')
with ThreadPoolExecutor(4) as ex: SU=np.stack(list(ex.map(suit2,range(len(u2)),chunksize=100)))
main=np.zeros(nR,int); pts={}
for a in range(1,nR):
    ix=np.flatnonzero(rg==a)
    if len(ix): lab,cn=np.unique(lm[ix],return_counts=True); main[a]=lab[cn.argmax()]; p=XG[ix]; pts[a]=p[np.linspace(0,len(p)-1,min(len(p),1500)).astype(int)]
tr={a:cKDTree(p) for a,p in pts.items()}
def row(a): return a,[tr[a].query(pts[b])[0].min() if b in pts and b>a else np.inf for b in range(nR)]
RD=np.full((nR,nR),np.inf,'float32')
with ThreadPoolExecutor(4) as ex:
    for a,v in ex.map(row,pts): RD[a]=v
RD=np.minimum(RD,RD.T); conn=(main[:,None]==main[None,:])&(main[:,None]>0)
np.savez_compressed(W+'barrier.npz',u2=u2,c2=c2,so=so,SU=SU,RD=RD,conn=conn,regA=regA); del al,G,LM,land,R; print(len(u2),round(time.time()-t0))

# ── cell 32 · succeeded ────────────────────────────────────────────

t0=time.time(); import statsmodels.api as sm
D='downloads/'; d=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','continent','area_code_l3','area','introduced','extinct','location_doubtful']); z_=d.drop_duplicates('area_code_l3').set_index('area_code_l3'); L1=z_.continent; Lname=z_.area
sid={p:i for i,p in enumerate(S_.index)}; g_=d[(d.location_doubtful=='0')&d.area_code_l3.notna()&(d.extinct=='0')]; g_=g_.assign(s=g_.plant_name_id.map(sid),a=g_.area_code_l3.map(cid)).dropna(subset=['s','a']); del d
ef=g_[(g_.introduced=='1')&(S_.n_int.values[g_.s.astype(int)]>0)].drop_duplicates(['s','a']); eff=np.bincount(ef.a.astype(int),minlength=nR).astype(float)
g_=g_[g_.s.isin(u2)]; p2={s:i for i,s in enumerate(u2)}; i_=g_.s.map(p2).values.astype(int); a_=g_.a.values.astype(int); f_=(g_.introduced=='1').values
NAT=np.zeros((len(u2),nR),bool); INT=NAT.copy(); NAT[i_[~f_],a_[~f_]]=True; INT[i_[f_],a_[f_]]=True; INT&=~NAT
dist=RD[so]; con=conn[so]; ok2=SU>=1000; amb=(SU>0)&~ok2
crops={'Prunus persica','Prunus amygdalus','Prunus cerasus','Eriobotrya japonica','Brassica napus','Acorus calamus','Crocus sativus','Curcuma longa','Elettaria cardamomum','Artocarpus heterophyllus','Cinchona officinalis'}
wild2=(S_.n_int.values[u2]<=10)&~S_.taxon_name.isin(crops).values[u2]
FT=[]
def model(tag,keep,mind=0,maxd=20000,onlysuit=False):
    m=(dist>=mind)&(dist<maxd)&(regA>0)[None,:]&keep[:,None]&~amb
    if onlysuit: m&=ok2
    m[np.arange(len(u2)),so]=False
    for t,Yy,base in (('natural',NAT,m),('introduced',INT,m&~NAT)):
        i1,a1=np.nonzero(base&Yy); i0,a0=np.nonzero(base&~Yy); f0=min(1,150000/len(i0)); q=np.random.default_rng(1).random(len(i0))<f0; i0,a0=i0[q],a0[q]
        ii=np.r_[i1,i0]; aa=np.r_[a1,a0]; y=np.r_[np.ones(len(i1)),np.zeros(len(i0))]; off=np.r_[np.zeros(len(i1)),np.zeros(len(i0))]-np.log(f0)
        cols=[np.ones(len(ii))]+([] if onlysuit else [ok2[ii,aa]])+[~con[ii,aa],np.log2(np.maximum(dist[ii,aa],50)/500),np.log(regA[aa])]+([np.log(eff[aa]+1)] if t=='introduced' else [])
        f=sm.GLM(y,np.c_[tuple(cols)].astype(float),family=sm.families.Binomial(),offset=off).fit(cov_type='cluster',cov_kwds={'groups':so[ii]}); e=np.exp(np.c_[f.params,f.conf_int()]); e=e if not onlysuit else np.insert(e,1,np.nan,0)
        FT.append([tag,t,len(i1),*e[1],*e[2],*e[3]]); print(f'{tag:30s} {t:10s} events {len(i1):5d} climate {e[1][0]:.1f} ({e[1][1]:.1f}-{e[1][2]:.1f}) sea {e[2][0]:.2f} ({e[2][1]:.2f}-{e[2][2]:.2f}) per distance doubling {e[3][0]:.2f} ({e[3][1]:.2f}-{e[3][2]:.2f})')
model('all',np.ones(len(u2),bool)); model('no crops',wild2); model('no crops, 100-10000 km',wild2,100,10000); model('no crops, native to <=3',wild2&(nn[u2]<=3)); model('no crops, >=50 cells',wild2&(c2>=50)); model('no crops, suitable only',wild2,onlysuit=True)
model('single-country endemics',wild2&(nn[u2]==1)) if False else None
FT=pd.DataFrame(FT,columns=['set','spread','events','climate_OR','climate_lo','climate_hi','sea_OR','sea_lo','sea_hi','distance_doubling_OR','distance_lo','distance_hi']); FT.round(3).to_csv('barrier_models.csv',index=False)
P=[]; r3=np.random.default_rng(6); gs=np.unique(so[wild2])
for lo,hi in [(0,100),(100,500),(500,1000),(1000,3000),(3000,20000)]:
    m=(dist>=lo)&(dist<hi)&ok2&wild2[:,None]; m[np.arange(len(u2)),so]=False; mi=m&~NAT; ew=mi*(eff/eff[eff>0].mean())[None,:]
    y=np.zeros((nR,4)); [np.add.at(y[:,j],so,v.sum(1)) for j,v in enumerate((NAT&m,m,INT&mi,ew))]; y=y[gs]
    f=lambda z:(z[:,0].sum()/z[:,1].sum(),z[:,2].sum()/z[:,3].sum()); b=np.array([f(y[r3.integers(0,len(y),len(y))]) for _ in range(500)]); P.append([lo,hi,*f(y),*np.percentile(b,[2.5,97.5],0).T.ravel()])
P=pd.DataFrame(P,columns=['km_from','km_to','natural','introduced_effort_adj','nat_lo','nat_hi','int_lo','int_hi']); print(P.round(4).to_string()); P.to_csv('occupancy_by_distance.csv',index=False)
C=pd.read_parquet(W+'cls.parquet'); C['nat']=S_.nat1.values[C.s]; T_=1e4; C['cls']=np.select([C.land_near>=T_,C.sea_near+C.sea_far>=T_,C.land_far>=T_],['open land near','across sea','far land only'],'climate-bound'); C['cont']=C.nat.map(L1).values
x_=pd.crosstab(C.nat,C.cls,normalize='index').reindex(columns=order).fillna(0).round(3); x_['well_recorded_endemics']=C.nat.value_counts(); x_['all_endemics']=S_[S_.n_nat==1].nat1.value_counts(); x_.insert(0,'country',x_.index.map(Lname)); x_.sort_values('well_recorded_endemics',ascending=False).to_csv('endemics_by_country.csv')
RT=C.groupby('cont').cls.value_counts(normalize=True).unstack().reindex(columns=order).fillna(0); print(RT.round(2).to_string()); print(round(time.time()-t0))

# ── cell 33 · succeeded ────────────────────────────────────────────

import os, matplotlib.pyplot as plt, shutil
try:  # load plot style helpers
    exec(open('plot_style.py').read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
apply_figure_style(sizes=(9,8,7))
fig,ax=plt.subplots(1,2,figsize=(7.0,3.7),layout='constrained',gridspec_kw={'width_ratios':[1.45,1]})
rows_=[('All endemics',C)]+[(n_,C[C.cont==k]) for n_,k in [('Pacific','PACIFIC'),('Africa','AFRICA'),('Tropical Asia','ASIA-TROPICAL'),('Australasia','AUSTRALASIA'),('Temperate Asia','ASIA-TEMPERATE'),('Northern America','NORTHERN AMERICA'),('Southern America','SOUTHERN AMERICA'),('Europe','EUROPE')]]+[('India',C[C.nat=='IND'])]
colr={'climate-bound':'#B5532A','far land only':'#C9B458','across sea':'#1F6E8C','open land near':'#A9CFD9'}; hat={'climate-bound':'','far land only':'///','across sea':'','open land near':'...'}
nm={'climate-bound':'Almost none outside','far land only':'Only on distant land','across sea':'Only across sea (or sea + distant land)','open land near':'On connected land within 1,000 km'}
a=ax[0]; yy=np.r_[0,np.arange(1.5,9.5),10]
for j,(l,q) in enumerate(rows_):
    left=0
    for k in ['climate-bound','far land only','across sea','open land near']:
        v=(q.cls==k).mean()*100; a.barh(yy[j],v,left=left,color=colr[k],hatch=hat[k],edgecolor='white',lw=.5,height=.78,label=nm[k] if j==0 else None); left+=v
a.set_yticks(yy,[f'{l} ({len(q):,})' for l,q in rows_]); a.invert_yaxis(); a.set_xlim(0,100); a.set_xlabel('Share of well-recorded endemics (%)')
a.legend(loc='upper center',bbox_to_anchor=(.3,-.16),ncols=1,title='Suitable climate outside native country')
b=ax[1]; xx=np.arange(5)
for k,lo_,hi_,c_,mk,l in [('natural','nat_lo','nat_hi','#B5532A','o','Natural spread'),('introduced_effort_adj','int_lo','int_hi','#1F6E8C','s','Carried by people')]:
    s=P[k][0]; b.errorbar(xx,P[k]/s,yerr=[(P[k]-P[lo_])/s,(P[hi_]-P[k])/s],fmt=mk+'-',color=c_,ms=5,lw=1.4,label=l)
b.set_yscale('log'); b.set_ylim(4e-4,3); b.set_yticks([.001,.01,.1,1],['0.001','0.01','0.1','1']); b.minorticks_off(); b.set_xticks(xx,['<0.1','0.1–0.5','0.5–1','1–3','>3']); b.set_xlim(-.3,4.3)
b.set_xlabel('Distance from source region (1,000 km)'); b.set_ylabel('Suitable regions occupied\n(relative to nearest)'); b.legend(loc='lower left')
panel_letter(a,'a',dx=-.42); panel_letter(b,'b',dx=-.3)
# Shows: What holds endemic plants: stacked bars of where suitable climate lies by region, and occupancy of suitable regions by distance. Natural occupancy falls to 0.001 of nearest beyond 3,000 km; introductions fall to 0.24.
# Methods:
# 1. Took 44,393 species native to one botanical country with at least ten recorded cells.
# 2. Set each species' climate range from annual, warmest and coldest temperature, yearly rain and dry-season rain.
# 3. Mapped where that climate occurs elsewhere and sorted species by whether 10,000 square km or more lies on connected land within 1,000 km, across sea, or only on distant land.
# 4. In b, used 9,000 species native to ten countries or fewer, without crops, and counted climatically suitable regions occupied naturally or by introduction.
# 5. Corrected introductions for how many introduced species each region has; bars are 95% intervals over source regions.
fig.savefig('biogeography_results.png'); check_figure(fig,'biogeography_results.png',final_width_in=7.2,min_pt=7); plt.close(fig); print((P.introduced_effort_adj/P.introduced_effort_adj[0]).round(3).tolist(),(P.natural/P.natural[0]).round(4).tolist())

# ── cell 34 · succeeded ────────────────────────────────────────────

import os,re,gzip,time,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
t0=time.time(); W=os.environ['WORK_DIR']+'/.cache/'; D='downloads/'; VV=['b1','b6','b5','b12','b17']
S_=pd.read_pickle(W+'species.pkl'); nn=S_.n_nat.values; sid=pd.Series(np.arange(len(S_)),index=S_.index)
N=pd.read_csv(D+'wcvp/wcvp_names.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id','lifeform_description','taxon_authors'])
N=N[N.taxon_rank=='Species']; N['s']=N.accepted_plant_name_id.map(sid); N['pr']=(N.taxon_status!='Accepted').astype(int); N=N.dropna(subset=['s'])
acc=N[N.pr==0].drop_duplicates('taxon_name').set_index('taxon_name').s; syn=N[(N.pr==1)&~N.taxon_name.isin(acc.index)]; syn=syn[syn.groupby('taxon_name').s.transform('nunique')==1].drop_duplicates('taxon_name').set_index('taxon_name').s
nm=pd.concat([acc,syn]).astype(int); life=N[N.pr==0].drop_duplicates('s').set_index('s').lifeform_description
# ages: terminal branch lengths of the tree tips that have sequence data
tr_=open(D+'tree/v0.1/GBMB.tre').read(); tips=pd.DataFrame(re.findall(r"[(,]([^(),:;]+):([0-9.eE+-]+)",tr_),columns=['tip','age']); tips['age']=tips.age.astype(float)
tips['bn']=tips.tip.str.replace("'","").str.split('_').str[:2].str.join(' '); tips['ntip']=tips.groupby('bn').tip.transform('size'); tips['s']=tips.bn.map(nm); print('tips',len(tips),'matched',tips.s.notna().sum(),'species',tips.s.nunique())
tips=tips.dropna(subset=['s']); tips['k']=tips.groupby('s').tip.transform('size'); T1=tips[(tips.k==1)].copy(); T1['s']=T1.s.astype(int); age=T1.set_index('s').age
gen=S_.taxon_name.str.split().str[0].values; Gs=pd.Series(gen).value_counts(); intree=pd.Series(gen[tips.s.astype(int).unique()]).value_counts(); samp=(intree/Gs).reindex(Gs.index).fillna(0)
A=pd.DataFrame({'s':np.arange(len(S_)),'fam':S_.family.values,'gen':gen}); A['age']=A.s.map(age); A['samp']=A.gen.map(samp).values; A['gsize']=A.gen.map(Gs).values; A['tree']=(life.reindex(A.s).fillna('').str.contains('tree').values)
# traits
u=pd.read_csv(D+'traits/aus.csv.gz',usecols=['taxon_name','trait_name','arithmetic_mean','value_mode','value'],dtype=str); u['s']=u.taxon_name.str.split().str[:2].str.join(' ').map(nm); u=u.dropna(subset=['s']); u['s']=u.s.astype(int)
sm_=u[u.trait_name=='seed_dry_mass'].assign(v=lambda d:pd.to_numeric(d.arithmetic_mean.fillna(d.value),errors='coerce')).groupby('s').v.mean(); fl_=u[(u.trait_name=='fruit_fleshiness')&u.value_mode.isin(['dry','fleshy'])].groupby('s').value_mode.agg(lambda x:(x=='fleshy').mean())
A['seed_mg']=A.s.map(sm_); A['fleshy_aus']=A.s.map(fl_)
ds=u[u.trait_name.isin(['dispersal_syndrome'])].groupby('s').value_mode.agg(lambda x:' '.join(map(str,x))); far=ds.str.contains(r'anemo|zoochory|hydro',regex=True)&~ds.str.replace('myrmecochory','').str.fullmatch(r'\s*(barochory|ballistic|ballochory|autochory|atelochory|\s)*'); A['far_aus']=A.s.map(far.astype(float))
e=pd.read_csv(D+'traits/eudis.csv',sep=';',encoding='utf-8-sig',dtype=str); e['s']=e.Species_POWO.str.split().str[:2].str.join(' ').map(nm); e=e.dropna(subset=['s']); cc=['Endozoochorous','Epizoochorous','Thalassochorous','Anemochorous','Vertebrate_hoarding']; e['far']=(e[cc].apply(pd.to_numeric,errors='coerce').fillna(0).max(axis=1)>0).astype(float); A['far_eur']=A.s.map(e.groupby(e.s.astype(int)).far.mean())
A['endo_eur']=A.s.map(e.assign(x=pd.to_numeric(e.Endozoochorous,errors='coerce')).groupby(e.s.astype(int)).x.mean())
end=nn==1; print('all endemics:',{c:int(A[c].notna()[end].sum()) for c in ['age','seed_mg','fleshy_aus','far_aus','far_eur']}); print(ds.value_counts().head(8).to_dict(),A.far_aus.mean(),A.far_eur.mean())
C=pd.read_parquet(W+'cls.parquet').set_index('s'); print('mapped endemics:',{c:int(A.loc[C.index,c].notna().sum()) for c in ['age','seed_mg','fleshy_aus','far_aus','far_eur']})
print(A.age.describe().round(2).to_dict()); A.to_parquet(W+'ages_traits.parquet'); print(round(time.time()-t0))

# ── cell 35 · failed — kept as far as the statement that failed, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:

    t0=time.time(); import statsmodels.api as sm, pyarrow.parquet as pq
    Z=np.load(W+'barrier.npz'); RD=Z['RD']; conn=Z['conn']; regA=Z['regA']; nR=len(regA)
    G=np.load(W+'grids.npz'); R=G['R']; codes=G['codes']; cid={c:i+1 for i,c in enumerate(codes)}; Rf=R.ravel(); GV={v:G[v].ravel() for v in VV}
    rr_,cc_=np.meshgrid(np.arange(0,1800,2),np.arange(0,4320,2),indexing='ij'); cg=(rr_*4320+cc_).ravel(); cg=cg[(Rf[cg]>0)&np.all([np.isfinite(GV[v][cg]) for v in VV],0)]
    CG=np.stack([GV[v][cg] for v in VV]).astype('float32'); rg=Rf[cg].astype('int32'); lat=90-(cg//4320+.5)/12; area=(2*9.266)**2*np.cos(np.radians(lat))
    crops={'Prunus persica','Prunus amygdalus','Prunus cerasus','Eriobotrya japonica','Brassica napus','Acorus calamus','Crocus sativus','Curcuma longa','Elettaria cardamomum','Artocarpus heterophyllus','Cinchona officinalis'}
    want=A.s[(A.age.notna()|A.fleshy_aus.notna()|A.far_eur.notna()|A.seed_mg.notna())&(nn<=10)&(S_.n_int.values<=10)&~S_.taxon_name.isin(crops).values].values
    wm=np.zeros(len(S_),bool); wm[want]=True
    al=pq.read_table(W+'occ.parquet',columns=['s','cell'],filters=[('st','==',1)]).to_pandas(); al=al[wm[al.s.values]]; al['a']=Rf[al.cell.values].astype('int16')
    cnt=al.groupby(['s','a']).size().rename('n').reset_index().sort_values('n',ascending=False).drop_duplicates('s'); cnt=cnt[(cnt.n>=20)&(cnt.a>0)]; src=cnt.set_index('s').a
    al=al[al.s.isin(src.index)]; al=al[al.a.values==src.reindex(al.s).values].sort_values('s'); us,s2,c2=np.unique(al.s.values,return_index=True,return_counts=True); N2=np.stack([GV[v][al.cell.values] for v in VV]).astype('float32'); so=src.reindex(us).values.astype(int); del al
    def suit2(k):
        q=np.nanquantile(N2[:,s2[k]:s2[k]+c2[k]],[.025,.975],axis=1); m=np.ones(len(cg),bool)
        for j in range(5): m&=(CG[j]>=q[0,j])&(CG[j]<=q[1,j])
        return np.bincount(rg[m],weights=area[m],minlength=nR).astype('float32')
    with ThreadPoolExecutor(4) as ex: SU=np.stack(list(ex.map(suit2,range(len(us)),chunksize=200)))
    d=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','continent','area_code_l3','introduced','extinct','location_doubtful']); L1=d.drop_duplicates('area_code_l3').set_index('area_code_l3').continent
    g_=d[(d.location_doubtful=='0')&d.area_code_l3.notna()&(d.extinct=='0')&(d.introduced=='0')]; g_=g_.assign(s=g_.plant_name_id.map(sid),a=g_.area_code_l3.map(cid)).dropna(subset=['s','a']); pos=pd.Series(np.arange(len(us)),index=us); g_['i']=g_.s.map(pos); g_=g_.dropna(subset=['i'])
    NAT=np.zeros((len(us),nR),bool); NAT[g_.i.astype(int),g_.a.astype(int)]=True; del d
    np.savez_compressed(W+'traitspread.npz',us=us,so=so,c2=c2,SU=SU,NAT=NAT)
    I=A.set_index('s').loc[us].reset_index(); I['src']=so; I['cont']=[L1.get(codes[a-1],'?') for a in so]; I['nat']=nn[us]; I['ncell']=c2
    def zc(x,k):  # value within family and continent, in SD
        g=pd.Series(x).groupby([I.fam,I.cont]); v=x-g.transform('mean'); v[g.transform('count')<5]=np.nan; return v/np.nanstd(v)
    def ev(x,ok,extra=[],hi=5000,lo=0,clus=None):
        i,a=np.nonzero((SU>=1000)&(RD[so]<hi)&(RD[so]>=lo)&(ok&np.isfinite(x))[:,None]&(np.arange(nR)!=so[:,None])); y=NAT[i,a].astype(float)
        ld=np.log2(np.maximum(RD[so[i],a],50)/500); X=np.c_[np.ones(len(i)),~conn[so[i],a],ld,np.log(regA[a]),x[i],x[i]*ld,*[e_[i] for e_ in extra]].astype(float)
        f=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':(so if clus is None else clus)[i]}); q=np.exp(np.c_[f.params,f.conf_int()]); return len(np.unique(i)),int(y.sum()),q[4],q[5]
    def show(t,r): print(f'{t:44s} spp {r[0]:6d} events {r[1]:6d}  per SD at 500 km {r[2][0]:.2f} ({r[2][1]:.2f}-{r[2][2]:.2f})  x distance doubling {r[3][0]:.3f} ({r[3][1]:.3f}-{r[3][2]:.3f})')
    la=np.log2(I.age.clip(lower=.05)).values; za=zc(la,0); al_=np.ones(len(I),bool); sp=np.nan_to_num(I.samp.values); lg=np.log(I.gsize.values)
    print('species mapped',len(I),'with age',np.isfinite(la).sum()); gc=pd.factorize(I.gen)[0]
    show('age, all',ev(za,al_,[sp,lg])); show('age, genus >=50% in tree',ev(za,sp>=.5,[sp,lg])); show('age, clustered by genus',ev(za,al_,[sp,lg],clus=gc))
except Exception:
    __import__("builtins").print("cell 35 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 36 · succeeded ────────────────────────────────────────────

t0=time.time(); zc0=zc; zc=lambda x,k:np.asarray(zc0(np.asarray(x,float),k),float)
za=zc(la,0); show('age, all',ev(za,al_,[sp,lg])); show('age, genus >=50% in tree',ev(za,sp>=.5,[sp,lg])); show('age, clustered by genus',ev(za,al_,[sp,lg],clus=gc)); show('age, home range size held',ev(za,al_,[sp,lg,np.log(c2)]))
sh=I.assign(z=za).groupby(['fam','cont']).z.transform(lambda v:np.random.default_rng(3).permutation(v.values)).values; show('age shuffled within family',ev(sh,al_,[sp,lg]))
aus=np.isin(I.cont,['AUSTRALASIA']); eur=np.isin(I.cont,['EUROPE'])
TR=[('fleshy fruit (Australia)','fleshy_aus',aus),('long-distance syndrome (Australia)','far_aus',aus),('seed mass log2 (Australia)','seed_mg',aus),('long-distance syndrome (Europe)','far_eur',eur),('animal-eaten fruit (Europe)','endo_eur',eur)]
for t,c,ok in TR:
    x=I[c].astype(float).values.copy(); x=np.log2(x) if c=='seed_mg' else x; show(t+', within family',ev(zc(np.where(ok,x,np.nan),0),ok)); show('   all families',ev(np.where(ok,(x-np.nanmean(x[ok]))/np.nanstd(x[ok]),np.nan),ok))
print('--- endemic to one country? (species with >=20 cells native to <=10; demeaned by family and by source country)')
def dm(v,gs,w):
    v=v.astype(float).copy()
    for _ in range(30):
        for g in gs: v-=(np.bincount(g,v)/np.maximum(np.bincount(g),1))[g]
    return v
def lpm(y,x,extra,ok,fam,home,t):
    ok=ok&np.isfinite(x); gs=[pd.factorize(fam[ok])[0],pd.factorize(home[ok])[0]]; X=np.c_[tuple(dm(v[ok],gs,0) for v in [x]+extra)]; f=sm.OLS(dm(y[ok].astype(float),gs,0),X).fit(cov_type='cluster',cov_kwds={'groups':gs[1]}); c=f.conf_int()[0]; print(f'{t:52s} n {ok.sum():6d} mean {y[ok].mean():.2f} change per SD {f.params[0]:+.3f} ({c[0]:+.3f} to {c[1]:+.3f})')
s1=lambda x:(x-np.nanmean(x))/np.nanstd(x)
fam=I.fam.values.astype(str); y1=(I.nat==1).values; lpm(y1,s1(la),[sp,lg],al_,fam,so,'endemic ~ age'); lpm(y1,s1(la),[sp,lg],sp>=.5,fam,so,'endemic ~ age, genus >=50% in tree')
for t,c,ok in TR: x=I[c].astype(float).values.copy(); x=np.log2(x) if c=='seed_mg' else x; lpm(y1,np.where(ok,(x-np.nanmean(x[ok]))/np.nanstd(x[ok]),np.nan),[],ok,fam,so,'endemic ~ '+t)
print('--- where suitable land lies, endemics only')
C=pd.read_parquet(W+'cls.parquet'); T_=1e4; J=A.set_index('s').loc[C.s]; cl=np.select([C.land_near>=T_,C.sea_near+C.sea_far>=T_,C.land_far>=T_],['near','sea','far'],'bound'); laC=np.log2(J.age.clip(lower=.05)).values; hc=S_.nat1.values[C.s.values].astype(str); fC=J.fam.values.astype(str); spC=np.nan_to_num(J.samp.values); lgC=np.log(J.gsize.values)
for k in ['bound','sea','near']:
    lpm(cl==k,s1(laC),[spC,lgC],np.ones(len(C),bool),fC,hc,k+' ~ age')
    for c in ['fleshy_aus','far_aus','seed_mg']: x=J[c].astype(float).values.copy(); x=np.log2(x) if c=='seed_mg' else x; lpm(cl==k,s1(x),[],np.ones(len(C),bool),fC,hc,k+' ~ '+c)
print(round(time.time()-t0))

# ── cell 37 · succeeded ────────────────────────────────────────────

tr=I.tree.values.astype(float)
sdm=np.log2(np.where(aus,I.seed_mg.astype(float),np.nan)); zs=zc(sdm,0); show('seed mass, tree habit held',ev(zs,aus,[tr])); show('seed mass, tree habit + home range held',ev(zs,aus,[tr,np.log(c2)])); show('seed mass, clustered by genus',ev(zs,aus,[tr],clus=gc)); show('seed mass, non-trees only',ev(zs,aus&(tr==0)))
show('seed mass, limit 1000 km',ev(zs,aus,[tr],hi=1000)); show('seed mass, limit 10000 km',ev(zs,aus,[tr],hi=10000))
show('age, limit 1000 km',ev(za,al_,[sp,lg],hi=1000)); show('age, native to <=3',ev(za,(I.nat<=3).values,[sp,lg])); show('age, 500-5000 km',ev(za,al_,[sp,lg],lo=500)); show('age, no tips under 0.1 My',ev(np.where(I.age>.1,za,np.nan),al_,[sp,lg]))
def dev(cols,ok,x):
    i,a=np.nonzero((SU>=1000)&(RD[so]<5000)&(ok&np.isfinite(x))[:,None]&(np.arange(nR)!=so[:,None])); y=NAT[i,a].astype(float); ld=np.log2(np.maximum(RD[so[i],a],50)/500); b={'dist':ld,'sea':(~conn[so[i],a]).astype(float),'area':np.log(regA[a]),'x':x[i]}
    f=sm.GLM(y,np.c_[tuple([np.ones(len(i))]+[b[c] for c in cols])],family=sm.families.Binomial()).fit(); return 1-f.deviance/f.null_deviance, b['dist'].std(), f.params
for t,x,ok in [('age',za,al_),('seed mass',zs,aus)]:
    a0=dev(['area','sea'],ok,x)[0]; a1,sdd,_=dev(['area','sea','dist'],ok,x); a2,_,p=dev(['area','sea','dist','x'],ok,x); print(t,'deviance explained: area+sea',round(a0,4),'+distance',round(a1,4),'+trait',round(a2,4),'| OR per SD distance',np.exp(p[3]*sdd).round(3),'per SD trait',np.exp(p[4]).round(3))
def filled(x,ok,q=4):
    ok=ok&np.isfinite(x); k=pd.qcut(pd.Series(x).where(ok),q,labels=False).values; m=(SU>=1000)&(RD[so]<1000)&(np.arange(nR)!=so[:,None]); n1=(m&NAT).sum(1); n0=m.sum(1); r=np.random.default_rng(1); out=[]
    for j in range(q):
        w=(k==j); a=np.bincount(so[w],n1[w],nR); b=np.bincount(so[w],n0[w],nR); g=np.flatnonzero(b); bs=[(lambda h:a[h].sum()/b[h].sum())(r.choice(g,len(g))) for _ in range(400)]; out.append([a.sum()/b.sum(),*np.percentile(bs,[2.5,97.5])])
    return np.round(out,3).tolist()
print('suitable regions <1000 km filled, by age quarter',filled(za,al_)); print('by seed mass quarter (Australia)',filled(zs,aus))
rows=[('Distance (per doubling)',None)]
RES=[]
for n_,x,ok,ex_ in [('Older species, worldwide',za,al_,[sp,lg]),('Lighter seeds, Australia',-zs,aus,[tr]),('Fleshy fruit, Australia',zc(np.where(aus,I.fleshy_aus.astype(float),np.nan),0),aus,[]),('Long-distance dispersal, Australia',zc(np.where(aus,I.far_aus.astype(float),np.nan),0),aus,[]),('Long-distance dispersal, Europe',zc(np.where(eur,I.far_eur.astype(float),np.nan),0),eur,[])]:
    r=ev(x,ok,ex_); RES.append([n_,r[0],r[1],*r[2]])
i,a=np.nonzero((SU>=1000)&(RD[so]<5000)&np.isfinite(za)[:,None]&(np.arange(nR)!=so[:,None])); y=NAT[i,a].astype(float); ld=np.log2(np.maximum(RD[so[i],a],50)/500); f=sm.GLM(y,np.c_[np.ones(len(i)),ld/ld.std(),~conn[so[i],a],np.log(regA[a])].astype(float),family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':so[i]}); q=np.exp(-np.r_[f.params[1],f.conf_int()[1][::-1]]); RES.insert(0,['Shorter distance, worldwide',len(np.unique(i)),int(y.sum()),*q])
RES=pd.DataFrame(RES,columns=['effect','species','events','odds_ratio_per_SD','lo','hi']); print(RES.round(3).to_string()); RES.round(4).to_csv('age_and_seed_effects.csv',index=False)

# ── cell 38 · succeeded ────────────────────────────────────────────

import importlib.util as iu; print({m:bool(iu.find_spec(m)) for m in ['rasterio','shapefile','geopandas','shapely','pyogrio']})
t0=time.time(); from scipy import ndimage as ndi
land=np.isfinite(G['b1'])&(R>0); LM,_=ndi.label(land,structure=np.ones((3,3)))
for r in range(2160):
    a,b=LM[r,0],LM[r,-1]
    if a and b and a!=b: LM[LM==b]=a
LMf=LM.ravel().astype('int32')
def xyz(c): la_=np.radians(90-(c//4320+.5)/12); lo_=np.radians((c%4320+.5)/12-180); return (6371*np.c_[np.cos(la_)*np.cos(lo_),np.cos(la_)*np.sin(lo_),np.sin(la_)]).astype('float32')
XG=xyz(cg); lmg=LMf[cg]
o=pq.read_table(W+'occ.parquet',columns=['s','cell'],filters=[('st','==',1)]); os_=o['s'].to_numpy(); oc=o['cell'].to_numpy(); del o
ok=land.ravel()[oc]&np.all([np.isfinite(GV[v][oc]) for v in VV],0); os_=os_[ok]; oc=oc[ok]; k=np.argsort(os_,kind='stable'); os_=os_[k]; oc=oc[k]
sp_u,sp_i,sp_n=np.unique(os_,return_index=True,return_counts=True); keep=(sp_n>=10); print('species >=10 native cells',keep.sum())
# range diameter: twice the distance from the most central cell that holds 95% of cells
def ext(j):
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; p=xyz(c if len(c)<400 else np.random.default_rng(0).choice(c,400,replace=False)); m=np.median(p,0); r=np.linalg.norm(p-p[np.argmin(((p-m)**2).sum(1))],axis=1); return np.quantile(r,.95)
jj=np.flatnonzero(keep)
with ThreadPoolExecutor(4) as ex: rad=np.array(list(ex.map(ext,jj,chunksize=500)))
nar=jj[rad<=500]; print('narrow (95% of cells within 500 km of centre)',len(nar),'within 250 km',(rad<=250).sum(),round(time.time()-t0)); radn=rad[rad<=500]
def cls1(j):
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; v=np.stack([GV[x][c] for x in VV]); q=np.quantile(v,[.025,.975],axis=1); m=np.ones(len(cg),bool)
    for h in range(5): m&=(CG[h]>=q[0,h])&(CG[h]<=q[1,h])
    g=np.flatnonzero(m); 
    b=np.unique(((c//4320)//6)*10000+(c%4320)//6,return_index=True)[1]; b=b if len(b)<=60 else np.random.default_rng(1).choice(b,60,replace=False); p=xyz(c[b])
    lab,n=np.unique(LMf[c],return_counts=True); hl=lab[n>=.05*n.sum()]
    d=np.sqrt(np.maximum(2*6371.**2-2*(XG[g]@p.T).max(1),0)); a_=area[g]; same=np.isin(lmg[g],hl); out=d>200
    return a_[~out].sum(),a_[out&same&(d<=1000)].sum(),a_[out&same&(d>1000)].sum(),a_[out&~same].sum()
with ThreadPoolExecutor(4) as ex: B=np.array(list(ex.map(cls1,nar,chunksize=100)))
B=pd.DataFrame(B,columns=['home','near','far','sea']); B['s']=sp_u[nar]; B['n']=sp_n[nar]; B['rad']=radn; B.to_parquet(W+'borderless.parquet')
def shares(B,T): return pd.Series(np.select([B.near>=T,B.sea>=T,B.far>=T],['near','sea','far'],'bound')).value_counts(normalize=True).reindex(['bound','sea','far','near']).fillna(0).round(3).to_dict()
print(len(B)); 
for T in (1e3,1e4,1e5): print(int(T),shares(B,T),'n>=50',shares(B[B.n>=50],T),'radius<=250',shares(B[B.rad<=250],T))
print(round(time.time()-t0))

# ── cell 39 · succeeded ────────────────────────────────────────────

t0=time.time(); import geopandas as gpd; from rasterio import features; from rasterio.transform import from_origin; from scipy.spatial import cKDTree
E=gpd.read_file(D+'eco/x/Ecoregions2017.shp',columns=['ECO_ID','ECO_NAME','BIOME_NAME','REALM'],engine='pyogrio'); E['id']=np.arange(1,len(E)+1); H=R.shape[0]; ER=features.rasterize(((g,i) for g,i in zip(E.geometry,E.id)),out_shape=(H,4320),transform=from_origin(-180,90,1/12,1/12),dtype='int32').ravel(); E=E.drop(columns='geometry'); print('ecoregions',len(E),H,round(time.time()-t0))
# effort: how many species-cell records fall in each 1-degree square
oa=pq.read_table(W+'occ.parquet',columns=['cell']); q1=oa['cell'].to_numpy(); sq=lambda c:((c//4320)//12)*360+(c%4320)//12; EFF=np.bincount(sq(q1),minlength=180*360); del oa,q1
effg=EFF[sq(cg)]; print('suitable-grid cells in squares with >=500 records',(effg>=500).mean().round(2))
eg=ER[cg]
def cls2(j,rule='dist',buf=200,surv=0):
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; v=np.stack([GV[x][c] for x in VV]); q=np.quantile(v,[.025,.975],axis=1); m=effg>=surv
    for h in range(5): m&=(CG[h]>=q[0,h])&(CG[h]<=q[1,h])
    g=np.flatnonzero(m); b=np.unique(((c//4320)//6)*10000+(c%4320)//6,return_index=True)[1]; b=b if len(b)<=60 else np.random.default_rng(1).choice(b,60,replace=False); p=xyz(c[b]); lab,n=np.unique(LMf[c],return_counts=True); hl=lab[n>=.05*n.sum()]
    d=np.sqrt(np.maximum(2*6371.**2-2*(XG[g]@p.T).max(1),0)); a_=area[g]; same=np.isin(lmg[g],hl); out=(d>buf) if rule=='dist' else (eg[g]!=np.bincount(ER[c]).argmax()); return a_[~out].sum(),a_[out&same&(d<=1000)].sum(),a_[out&same&(d>1000)].sum(),a_[out&~same].sum()
def run(js,**k):
    with ThreadPoolExecutor(4) as ex: return pd.DataFrame(np.array(list(ex.map(lambda j:cls2(j,**k),js,chunksize=100))),columns=['home','near','far','sea'])
r=np.random.default_rng(5); sj=r.choice(nar,6000,replace=False)
for nme,k in [('200 km',{}),('100 km',dict(buf=100)),('500 km',dict(buf=500)),('200 km, surveyed land only',dict(surv=500)),('500 km, surveyed land only',dict(buf=500,surv=500))]: print('6,000 narrow species, empty land counted beyond',nme,shares(run(sj,**k),1e4))
def ecofrac(j): x=np.bincount(ER[oc[sp_i[j]:sp_i[j]+sp_n[j]]]); a=x.argmax(); return a,x[a]/x.sum()
ef_=np.array([ecofrac(j) for j in jj]); ee=jj[(ef_[:,1]>=.95)&(ef_[:,0]>0)]; print('species >=95% in one ecoregion',len(ee)); ej=ee if len(ee)<=8000 else r.choice(ee,8000,replace=False); BE=run(ej,rule='eco')
for T in (1e3,1e4,1e5): print('ecoregion endemics',int(T),shares(BE,T))
S1=set(np.flatnonzero(nn==1)); both=B[B.s.isin(S1)]; print('narrow AND single-country',len(both),shares(both,1e4)); print('narrow, in 2+ countries',shares(B[~B.s.isin(S1)],1e4)); C_=pd.read_parquet(W+'cls.parquet'); Cb=C_[C_.s.isin(both.s)]; print('  same species by country borders',pd.Series(np.select([Cb.land_near>=1e4,Cb.sea_near+Cb.sea_far>=1e4,Cb.land_far>=1e4],['near','sea','far'],'bound')).value_counts(normalize=True).round(3).to_dict())
hb=np.array([np.bincount(Rf[oc[sp_i[j]:sp_i[j]+sp_n[j]]]).argmax() for j in nar]); B['home_r']=hb; B['eco']=[np.bincount(ER[oc[sp_i[j]:sp_i[j]+sp_n[j]]]).argmax() for j in nar]; B.to_parquet(W+'borderless.parquet')
cls=np.select([B.near>=1e4,B.sea>=1e4,B.far>=1e4],['near','sea','far'],'bound'); g_=pd.factorize(B.eco)[0]; Q=[]
for _ in range(400): w=np.bincount(r.integers(0,g_.max()+1,g_.max()+1),minlength=g_.max()+1)[g_]; Q.append([w[cls==k].sum()/w.sum() for k in ['bound','sea','far','near']])
print('95% by resampling ecoregions',np.percentile(Q,[2.5,97.5],0).round(3).tolist()); ind=B.home_r==cid['IND']; print('India narrow',ind.sum(),shares(B[ind],1e4),'single-country',shares(B[ind&B.s.isin(S1)],1e4),(ind&B.s.isin(S1)).sum())
B['cont']=[L1.get(codes[a-1],'?') if a else '?' for a in hb]; print(pd.crosstab(B.cont,cls,normalize='index').round(2).to_string()); print(round(time.time()-t0))

# ── cell 40 · succeeded ────────────────────────────────────────────

t0=time.time()
def blk(c,km=500):
    la_=90-(c//4320+.5)/12; lo_=(c%4320+.5)/12; dl=km/111.2; b=((90-la_)//dl).astype(int); mid=90-(b+.5)*dl; nl=np.maximum(1,np.round(360*np.cos(np.radians(mid))/dl)).astype(int); return b*1000+(lo_*nl/360).astype(int)
def build(km,nsp=9000,seed=4):
    bg=blk(cg,km)*1; lk=lmg.astype('int64')
    # split a block at the sea: one unit per block and connected landmass, at least 2,000 sq km
    key=bg.astype('int64')*10**6+lk; uk,inv=np.unique(key,return_inverse=True); ar=np.bincount(inv,weights=area); okb=ar>=2000; nB=len(uk); unit=np.where(okb[inv],inv,-1)
    P={b:None for b in np.flatnonzero(okb)}; so_=np.argsort(inv,kind='stable'); st=np.searchsorted(inv[so_],np.arange(nB+1))
    P={b:XG[so_[st[b]:st[b+1]][np.linspace(0,st[b+1]-st[b]-1,min(st[b+1]-st[b],80)).astype(int)]] for b in P}
    D_=np.full((nB,nB),np.inf,'float32'); allp=np.concatenate(list(P.values())); lb=np.repeat(list(P),[len(v) for v in P.values()]); cut=np.r_[0,np.flatnonzero(np.diff(lb))+1]; bs=lb[cut]
    for b in P: d=cKDTree(P[b]).query(allp)[0]; D_[b,bs]=np.minimum.reduceat(d,cut)
    lmU=uk%10**6; con_=(lmU[:,None]==lmU[None,:])
    kc=lambda c: np.where(LMf[c]>0,blk(c,km).astype('int64')*10**6+LMf[c],-1)
    def unitof(c): k=kc(c); p=np.clip(np.searchsorted(uk,k),0,nB-1); return np.where((uk[p]==k)&okb[p],p,-1)
    return dict(unit=unit,ar=ar,ok=okb,nB=nB,D=D_,con=con_,of=unitof)
oi=pq.read_table(W+'occ.parquet',columns=['s','cell'],filters=[('st','==',2)]); is_=oi['s'].to_numpy(); ic=oi['cell'].to_numpy(); del oi
def fit(km,native_max=10,nsp=9000,note=''):
    M=build(km); un=M['of'](oc); ui=M['of'](ic); nB=M['nB']; e1=np.log(np.bincount(un[un>=0],minlength=nB)+1); e2=np.log(np.bincount(ui[ui>=0],minlength=nB)+1)
    pr=np.unique(os_[un>=0].astype('int64')*nB+un[un>=0]); ps=pr//nB; pb=pr%nB; nb=np.bincount(ps,minlength=len(S_)); cand=sp_u[(sp_n>=20)]; cand=cand[(nb[cand]>=1)&(nb[cand]<=native_max)&wildall[cand]]; sel=np.sort(np.random.default_rng(4).choice(cand,min(nsp,len(cand)),replace=False)); ix=pd.Series(np.arange(len(sel)),index=sel)
    NA=np.zeros((len(sel),nB),bool); m=np.isin(ps,sel); NA[ix.loc[ps[m]].values,pb[m]]=True
    IN=np.zeros_like(NA); m=(ui>=0)&np.isin(is_,sel); IN[ix.loc[is_[m]].values,ui[m]]=True; IN&=~NA
    jp=np.searchsorted(sp_u,sel); src_=np.array([np.bincount(u_[u_>=0]).argmax() for u_ in (un[sp_i[j]:sp_i[j]+sp_n[j]] for j in jp)])
    un_=M['unit']; g0=un_>=0
    def su(jk):
        j,sb=jk; c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; c=c[un[sp_i[j]:sp_i[j]+sp_n[j]]==sb] if False else c; v=np.stack([GV[x][c] for x in VV]); q=np.quantile(v,[.025,.975],axis=1); m=g0.copy()
        for h in range(5): m&=(CG[h]>=q[0,h])&(CG[h]<=q[1,h])
        return np.bincount(un_[m],weights=area[m],minlength=nB).astype('float32')
    with ThreadPoolExecutor(4) as ex: SB=np.stack(list(ex.map(su,zip(jp,src_),chunksize=100)))
    return M,NA,IN,SB,src_,e1,e2
wildall=(S_.n_int.values<=10)&~S_.taxon_name.isin(crops).values
def mod(X,note,mind=0,maxd=20000):
    M,NA,IN,SB,sr,e1,e2=X; D_=M['D'][sr]; cn=M['con'][sr]; ok2=SB>=1000; m=(D_>=mind)&(D_<maxd)&M['ok'][None,:]&~((SB>0)&~ok2); m[np.arange(len(sr)),sr]=False; res=[]
    for t,Yy,base,e in (('natural',NA,m,e1),('introduced',IN,m&~NA,e2)):
        i1,a1=np.nonzero(base&Yy); i0,a0=np.nonzero(base&~Yy); f0=min(1,150000/len(i0)); q=np.random.default_rng(1).random(len(i0))<f0; i0,a0=i0[q],a0[q]; ii=np.r_[i1,i0]; aa=np.r_[a1,a0]; y=np.r_[np.ones(len(i1)),np.zeros(len(i0))]
        f=sm.GLM(y,np.c_[np.ones(len(ii)),ok2[ii,aa],~cn[ii,aa],np.log2(np.maximum(D_[ii,aa],50)/500),np.log(M['ar'][aa]),e[aa]].astype(float),family=sm.families.Binomial(),offset=np.full(len(ii),-np.log(f0))).fit(cov_type='cluster',cov_kwds={'groups':sr[ii]}); z=np.exp(np.c_[f.params,f.conf_int()]); res.append([note,t,len(i1),*z[1],*z[2],*z[3]])
        print(f'{note:28s} {t:10s} events {len(i1):6d} climate {z[1][0]:.1f} ({z[1][1]:.1f}-{z[1][2]:.1f}) sea {z[2][0]:.2f} ({z[2][1]:.2f}-{z[2][2]:.2f}) per doubling {z[3][0]:.2f} ({z[3][1]:.2f}-{z[3][2]:.2f})')
    return res
RB=[]; X5=fit(500); print('units',X5[0]['ok'].sum(),'species',len(X5[4])); RB+=mod(X5,'500 km blocks'); RB+=mod(X5,'500 km blocks, 100-10000 km',100,10000)
M,NA,IN,SB,sr,e1,e2=X5; w=np.exp(e2); 
for lo,hi in [(0,100),(100,500),(500,1000),(1000,3000),(3000,20000)]:
    m=(M['D'][sr]>=lo)&(M['D'][sr]<hi)&(SB>=1000)&M['ok'][None,:]; m[np.arange(len(sr)),sr]=False; mi=m&~NA; print(lo,hi,'natural',round((NA&m).sum()/m.sum(),4),'introduced/effort',round((IN&mi).sum()/(mi*w[None,:]/w.mean()).sum(),5))
del X5,NA,IN,SB; X=fit(300,20); RB+=mod(X,'300 km blocks'); del X; X=fit(1000,6); RB+=mod(X,'1,000 km blocks'); X=None
pd.DataFrame(RB,columns=['units','spread','events','climate_OR','climate_lo','climate_hi','sea_OR','sea_lo','sea_hi','distance_doubling_OR','distance_lo','distance_hi']).round(3).to_csv('barrier_models_blocks.csv',index=False); print(round(time.time()-t0))

# ── cell 41 · succeeded ────────────────────────────────────────────

t0=time.time(); print(pd.DataFrame(RB).iloc[-2:].round(2).to_string()); import rasterio
LG='downloads/lgm/'; bio=[1,6,5,12,17]
def rd(p):
    with rasterio.open(p) as f: x=f.read(1).astype('float32'); nd=f.nodata; h=f.height; top=f.bounds.top
    x[(x==(nd if nd is not None else -9999))|(x<-9000)]=np.nan; r0=int(round((90-top)*6)); o=np.full((1080,2160),np.nan,'float32'); hh=min(h,1080-r0); o[r0:r0+hh]=x[:hh,:2160]; return o
CU=np.stack([rd(f'{LG}cur/bio{b}.bil') for b in bio]); LGM=[np.stack([rd(f'{LG}{m}lgmbi_10m/{m}lgmbi{b}.tif') for b in bio]) for m in ['cc','mr','me']]
print('land share now',np.isfinite(CU[0]).mean().round(3),'ice age',[np.isfinite(x[0]).mean().round(3) for x in LGM],'mean annual temp now',np.nanmean(CU[0])/10,[float(np.nanmean(np.where(np.isfinite(CU[0]),x[0],np.nan))/10) for x in LGM])
def lab(m):
    L,_=ndi.label(m,structure=np.ones((3,3)))
    for r in range(m.shape[0]):
        a,b=L[r,0],L[r,-1]
        if a and b and a!=b: L[L==b]=a
    return L.ravel()
Lnow=lab(np.isfinite(CU[0])); Llgm=lab(np.isfinite(LGM[0][0])); to10=lambda c:((c//4320)//2)*2160+(c%4320)//2
M=build(500); nB=M['nB']; un=M['of'](oc); ui=M['of'](ic); g10=to10(cg); okc=np.isfinite(CU.reshape(5,-1)[:,g10]).all(0)&(M['unit']>=0); u10=M['unit'][okc]; g10=g10[okc]; ar10=area[okc]; CC=CU.reshape(5,-1)[:,g10]; LC=[x.reshape(5,-1)[:,g10] for x in LGM]
def dom(L): df=pd.DataFrame({'u':u10,'l':L[g10]}); df=df[df.l>0]; return df.groupby('u').l.agg(lambda v:np.bincount(v).argmax()).reindex(range(nB)).fillna(-1).astype(int).values
ln=dom(Lnow); ll=dom(Llgm); cnow=ln[:,None]==ln[None,:]; clgm=(ll[:,None]==ll[None,:])&(ll[:,None]>0)
e1=np.log(np.bincount(un[un>=0],minlength=nB)+1); e2=np.log(np.bincount(ui[ui>=0],minlength=nB)+1)
wd=np.flatnonzero((sp_n>=20)&wildall[sp_u]); src_=[]; kk=[]
for j in wd:
    x=un[sp_i[j]:sp_i[j]+sp_n[j]]; x=x[x>=0]
    if len(x): b=np.bincount(x); a=b.argmax(); 
    if len(x) and b[a]>=20 and (b>0).sum()<=10: kk.append(j); src_.append(a)
r=np.random.default_rng(8); pick=np.sort(r.choice(len(kk),min(15000,len(kk)),replace=False)); jp=np.array(kk)[pick]; sr=np.array(src_)[pick]; print('eligible',len(kk),'used',len(jp))
SDc=np.nanstd(CC,1)
def one(k):
    j=jp[k]; c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; c=c[un[sp_i[j]:sp_i[j]+sp_n[j]]==sr[k]]; v=CU.reshape(5,-1)[:,to10(c)]; q=np.nanquantile(v,[.025,.975],axis=1); mid=(q[0]+q[1])/2; hw=np.maximum((q[1]-q[0])/2,1e-3)
    m=np.ones(len(g10),bool); dev_=np.zeros(len(g10),'float32')
    for h in range(5): m&=(CC[h]>=q[0,h])&(CC[h]<=q[1,h]); dev_=np.maximum(dev_,np.abs(CC[h]-mid[h])/hw[h])
    s=np.bincount(u10[m],weights=ar10[m],minlength=nB); cd=np.bincount(u10[m],weights=ar10[m]*dev_[m],minlength=nB)/np.maximum(s,1); vote=np.zeros(len(g10),'int8')
    for x in LC:
        z=np.ones(len(g10),bool)
        for h in range(5): z&=(x[h]>=q[0,h])&(x[h]<=q[1,h])
        vote+=z
    return s.astype('float32'),cd.astype('float32'),np.bincount(u10[vote>=2],weights=ar10[vote>=2],minlength=nB).astype('float32')
with ThreadPoolExecutor(4) as ex: Rz=list(ex.map(one,range(len(jp)),chunksize=100))
SN=np.stack([x[0] for x in Rz]); CD=np.stack([x[1] for x in Rz]); SL=np.stack([x[2] for x in Rz]); del Rz
ids=sp_u[jp]; ix=pd.Series(np.arange(len(ids)),index=ids); NA=np.zeros((len(ids),nB),bool); IN=NA.copy(); m=(un>=0)&np.isin(os_,ids); NA[ix.loc[os_[m]].values,un[m]]=True; m=(ui>=0)&np.isin(is_,ids); IN[ix.loc[is_[m]].values,ui[m]]=True; IN&=~NA
np.savez_compressed(W+'iceage.npz',ids=ids,sr=sr,SN=SN,CD=CD,SL=SL,NA=NA,IN=IN,D=M['D'],cnow=cnow,clgm=clgm,ar=M['ar'],e1=e1,e2=e2); print('built',round(time.time()-t0))
DS=M['D'][sr]; cn=cnow[sr]; cl_=clgm[sr]
def ice(note,sel=None,hi=5000,lo=0,thr=1000):
    out=[]
    for t,Y,base,e in (('natural',NA,1,e1),('introduced',IN,~NA,e2)):
        m=(SN>=1000)&(DS<hi)&(DS>=lo)&M['ok'][None,:]&(base==1 if t=='natural' else base); m[np.arange(len(sr)),sr]=False
        if sel is not None: m&=sel[:,None]
        i,a=np.nonzero(m); y=Y[i,a].astype(float); X=np.c_[np.ones(len(i)),SL[i,a]>=thr,~cn[i,a]&cl_[i,a],~cn[i,a]&~cl_[i,a],np.log2(np.maximum(DS[i,a],50)/500),np.log(SN[i,a]),CD[i,a],np.log(M['ar'][a]),e[a]].astype(float)
        f=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':sr[i]}); z=np.exp(np.c_[f.params,f.conf_int()]); out.append([note,t,int(y.sum()),*z[1],*z[2],*z[3],*z[4]])
        print(f'{note:26s} {t:10s} events {int(y.sum()):6d} iceage-suitable {z[1][0]:.2f} ({z[1][1]:.2f}-{z[1][2]:.2f}) [share {X[:,1].mean():.2f}] old land bridge {z[2][0]:.2f} ({z[2][1]:.2f}-{z[2][2]:.2f}) [pairs {int(X[:,2].sum())}] always sea {z[3][0]:.2f} ({z[3][1]:.2f}-{z[3][2]:.2f}) per doubling {z[4][0]:.2f}')
    return out
IR=ice('main'); IR+=ice('over 500 km',lo=500); IR+=ice('narrow range (<=3 blocks)',sel=NA.sum(1)<=3); print(round(time.time()-t0))

# ── cell 42 · succeeded ────────────────────────────────────────────

t0=time.time()
# mirror climate: today's climate shifted by the same amount in the opposite direction to the ice age (negative control)
def one_m(k):
    j=jp[k]; c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; c=c[un[sp_i[j]:sp_i[j]+sp_n[j]]==sr[k]]; v=CU.reshape(5,-1)[:,to10(c)]; q=np.nanquantile(v,[.025,.975],axis=1); vote=np.zeros(len(g10),'int8')
    for x in MI:
        z=np.ones(len(g10),bool)
        for h in range(5): z&=(x[h]>=q[0,h])&(x[h]<=q[1,h])
        vote+=z
    return np.bincount(u10[vote>=2],weights=ar10[vote>=2],minlength=nB).astype('float32')
MI=[np.stack([2*CC[h]-x[h] if h<3 else CC[h]*np.clip((CC[h]+10)/(x[h]+10),.2,5) for h in range(5)]) for x in LC]
with ThreadPoolExecutor(4) as ex: SM=np.stack(list(ex.map(one_m,range(len(jp)),chunksize=100)))
# exact gaps between units that are not connected today
unit=M['unit']; oo=np.argsort(unit,kind='stable'); us_=unit[oo]; st=np.searchsorted(us_,np.arange(nB+1)); DX=M['D'].copy(); A1,B1=np.nonzero(np.triu(~cnow&(M['D']<1500),1)&M['ok'][:,None]&M['ok'][None,:]); trees={}
for a,b in zip(A1,B1):
    if a not in trees: trees[a]=cKDTree(XG[oo[st[a]:st[a+1]]])
    DX[a,b]=DX[b,a]=trees[a].query(XG[oo[st[b]:st[b+1]]])[0].min()
print('exact gaps for',len(A1),'pairs',round(time.time()-t0)); DE=DX[sr]
def g2(note,t,extra,mask,names,clus=None):
    Y=NA if t=='natural' else IN; m=(SN>=1000)&M['ok'][None,:]&mask; m=m&~NA if t!='natural' else m; m[np.arange(len(sr)),sr]=False; i,a=np.nonzero(m); y=Y[i,a].astype(float); e=e1 if t=='natural' else e2; d=np.maximum(DE[i,a],15); ld=np.log2(d/200)
    X=np.c_[tuple([x[i,a] for x in extra]+[np.ones(len(i)),ld,ld**2,np.log(SN[i,a]),CD[i,a],np.log(M['ar'][a]),e[a]])].astype(float); f=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':sr[i] if clus is None else clus[a]}); z=np.exp(np.c_[f.params,f.conf_int()]); print(f'{note:46s} {t:10s} ev {int(y.sum()):6d}',' '.join(f'{n} {z[h][0]:.2f} ({z[h][1]:.2f}-{z[h][2]:.2f})' for h,n in enumerate(names))); return z
con=[~cn&cl_,~cn&~cl_]
near=DE<5000
for t in ('natural','introduced'): g2('ice-age and mirror climate together',t,[SL>=1000,SM>=1000]+con,near,['iceage','mirror','bridge','sea'])
g2('  over 500 km','natural',[SL>=1000,SM>=1000]+con,near&(DE>=500),['iceage','mirror','bridge','sea'])
NE=(90-(cg//4320+.5)/12); ulat=np.bincount(np.where(unit>=0,unit,0),weights=np.where(unit>=0,NE,0),minlength=nB)/np.maximum(np.bincount(np.where(unit>=0,unit,0),weights=(unit>=0)*1.,minlength=nB),1); hi=np.abs(ulat)[sr]
g2('  source beyond 30 degrees latitude','natural',[SL>=1000,SM>=1000]+con,near&(hi>=30)[:,None],['iceage','mirror','bridge','sea']); g2('  source within 30 degrees','natural',[SL>=1000,SM>=1000]+con,near&(hi<30)[:,None],['iceage','mirror','bridge','sea'])
print('--- blocks now cut off by sea: old land bridge versus never joined, same gap')
for lo,hi_ in [(15,1000),(15,100),(100,300),(300,1000)]:
    mk=~cn&(DE>=lo)&(DE<hi_); mm=mk&(SN>=1000); print(lo,hi_,'pairs bridged',int((mm&cl_).sum()),'never',int((mm&~cl_).sum()),'raw natural',(NA&mm&cl_).sum()/(mm&cl_).sum(),(NA&mm&~cl_).sum()/(mm&~cl_).sum())
    for t in ('natural','introduced'):
        try: g2(f'  bridge vs never, gap {lo}-{hi_} km',t,[cl_],mk,['bridge'])
        except Exception as x: print(t,type(x).__name__)
g2('  same, clustered by target block','natural',[cl_],~cn&(DE<1000),['bridge'],clus=np.arange(nB))
ulon=np.bincount(np.where(unit>=0,unit,0),weights=np.where(unit>=0,(cg%4320+.5)/12-180,0),minlength=nB)/np.maximum(np.bincount(np.where(unit>=0,unit,0),weights=(unit>=0)*1.,minlength=nB),1)
rgn=np.select([ulon<-30,(ulon<60)&(ulat>30),(ulon<60),(ulat>20)],['Americas','Europe-W Asia','Africa','E Asia'],'Indo-Pacific'); 
for g in np.unique(rgn): g2(f'  without {g}','natural',[cl_],~cn&(DE<1000)&(rgn[sr]!=g)[:,None],['bridge']); 
for g in np.unique(rgn):
    mm=~cn&(DE<1000)&(rgn[sr]==g)[:,None]&(SN>=1000); print(g,'bridged pairs',int((mm&cl_).sum()),'events',int((mm&cl_&NA).sum()),'never',int((mm&~cl_).sum()),int((mm&~cl_&NA).sum()))
print(round(time.time()-t0))

# ── cell 43 · succeeded ────────────────────────────────────────────

r=np.random.default_rng(6); gs=np.unique(sr); P2=[]; w=np.exp(e2); w=w/w[M['ok']].mean()
for lo,hi in [(0,100),(100,500),(500,1000),(1000,3000),(3000,20000)]:
    m=(DE>=lo)&(DE<hi)&(SN>=1000)&M['ok'][None,:]; m[np.arange(len(sr)),sr]=False; mi=m&~NA; y=np.zeros((nB,4)); [np.add.at(y[:,j],sr,v) for j,v in enumerate(((NA&m).sum(1),m.sum(1),(IN&mi).sum(1),(mi*w[None,:]).sum(1)))]; y=y[gs]; f=lambda z:(z[:,0].sum()/z[:,1].sum(),z[:,2].sum()/z[:,3].sum()); b=np.array([f(y[r.integers(0,len(y),len(y))]) for _ in range(500)]); P2.append([lo,hi,*f(y),*np.percentile(b,[2.5,97.5],0).T.ravel(),int(y[:,0].sum()),int(y[:,2].sum())])
P2=pd.DataFrame(P2,columns=['km_from','km_to','natural','introduced_effort_adj','nat_lo','nat_hi','int_lo','int_hi','natural_events','introduced_events']); print(P2.round(5).to_string()); print((P2.natural/P2.natural[0]).round(4).tolist(),(P2.introduced_effort_adj/P2.introduced_effort_adj[0]).round(3).tolist()); P2.to_csv('occupancy_by_distance_blocks.csv',index=False)
B['cls']=cls; T=pd.crosstab(B.home_r,B.cls,normalize='index').reindex(columns=['bound','sea','far','near']).fillna(0).round(3); T.columns=['almost_none_outside','only_across_sea','only_distant_land','connected_land_within_1000km']; T['narrow_species']=B.home_r.value_counts(); T=T[T.index>0]; T.insert(0,'home',[Lname.get(codes[a-1],codes[a-1]) for a in T.index]); T.sort_values('narrow_species',ascending=False).to_csv('narrow_species_no_borders.csv',index=False); print(len(T))

# ── cell 44 · succeeded ────────────────────────────────────────────

exec(open('plot_style.py').read())
import matplotlib.pyplot as plt
apply_figure_style(sizes=(9,8,7))
fig,ax=plt.subplots(1,2,figsize=(6.6,3.7),layout='constrained',gridspec_kw={'width_ratios':[1.45,1]})
rows_=[('All species',B)]+[(n_,B[B.cont==k]) for n_,k in [('Pacific','PACIFIC'),('Australasia','AUSTRALASIA'),('Africa','AFRICA'),('Temperate Asia','ASIA-TEMPERATE'),('Tropical Asia','ASIA-TROPICAL'),('Northern America','NORTHERN AMERICA'),('Southern America','SOUTHERN AMERICA'),('Europe','EUROPE')]]+[('India',B[B.home_r==cid['IND']])]
colr={'bound':'#B5532A','far':'#C9B458','sea':'#1F6E8C','near':'#A9CFD9'}; hat={'bound':'','far':'///','sea':'','near':'...'}; nm={'bound':'Almost none outside','far':'Only on distant land','sea':'Only across sea (or sea + distant land)','near':'On connected land within 1,000 km'}
a=ax[0]; yy=np.r_[0,np.arange(1.5,9.5),10]
for j,(l,q) in enumerate(rows_):
    left=0
    for k in ['bound','far','sea','near']:
        v=(q.cls==k).mean()*100; a.barh(yy[j],v,left=left,color=colr[k],hatch=hat[k],edgecolor='white',lw=.5,height=.78,label=nm[k] if j==0 else None); left+=v
a.set_yticks(yy,[f'{l} ({len(q):,})' for l,q in rows_]); a.invert_yaxis(); a.set_xlim(0,100); a.set_xlabel('Share of narrow-range species (%)'); a.legend(loc='upper center',bbox_to_anchor=(.3,-.16),ncols=1,title='Suitable climate beyond the species\u2019 own area')
b=ax[1]; xx=np.arange(5)
for k,lo_,hi_,c_,mk,l,dx in [('natural','nat_lo','nat_hi','#B5532A','o','Natural spread',-.05),('introduced_effort_adj','int_lo','int_hi','#1F6E8C','s','Carried by people',.05)]:
    s=P2[k][0]; b.errorbar(xx+dx,P2[k]/s,yerr=[(P2[k]-P2[lo_])/s,(P2[hi_]-P2[k])/s],fmt=mk+'-',color=c_,ms=5,lw=1.4,label=l)
b.set_yscale('log'); b.set_ylim(1e-4,12); b.set_yticks([1e-4,.001,.01,.1,1,10],['0.0001','0.001','0.01','0.1','1','10']); b.minorticks_off(); b.set_xticks(xx,['<0.1','0.1–0.5','0.5–1','1–3','>3']); b.set_xlim(-.35,4.35); b.set_xlabel('Distance (1,000 km)'); b.set_ylabel('Suitable blocks occupied\n(relative to nearest)'); b.legend(loc='lower left')
panel_letter(a,'a',dx=-.42); panel_letter(b,'b',dx=-.3)
# Shows: What holds narrow-range plants, without country borders: stacked bars of where suitable climate lies by region, and share of suitable 500 km blocks occupied by distance, natural and introduced.
# Methods:
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range centre, whatever countries they cross.
# 2. Set each climate range from five temperature and rainfall variables and mapped it worldwide.
# 3. Counted suitable land more than 200 km from any native record, and sorted species by where 10,000 square km or more of it lies.
# 4. In b, cut land into 500 km blocks and used 15,000 species, without crops, with climate ranges set from the main home block only.
# 5. Counted suitable blocks reached naturally or by introduction, the latter corrected for recording effort; bars are 95% intervals over home blocks.
fig.savefig('biogeography_results_no_borders.png'); check_figure(fig,'biogeography_results_no_borders.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 45 · succeeded ────────────────────────────────────────────

b.set_ylim(8e-6,12); b.set_yticks([1e-5,1e-4,.001,.01,.1,1,10],['0.00001','0.0001','0.001','0.01','0.1','1','10']); b.minorticks_off()
# Shows: What holds narrow-range plants, without country borders: stacked bars of where suitable climate lies by region, and share of suitable 500 km blocks occupied by distance. Natural share falls to 0.0001 of nearest beyond 3,000 km; introduced to 1.156.
# Changed: lower limit of the right panel widened so that the farthest point is not cut.
# Methods:
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range centre, whatever countries they cross.
# 2. Set each climate range from five temperature and rainfall variables and mapped it worldwide.
# 3. Counted suitable land more than 200 km from any native record, and sorted species by where 10,000 square km or more of it lies.
# 4. In b, cut land into 500 km blocks and used 15,000 species, without crops, with climate ranges set from the main home block only.
# 5. Counted suitable blocks reached naturally or by introduction, the latter corrected for recording effort; bars are 95% intervals over home blocks.
fig.savefig('biogeography_results_no_borders.png'); check_figure(fig,'biogeography_results_no_borders.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 46 · succeeded ────────────────────────────────────────────

t0=time.time(); F0=pd.read_csv('downloads/fossil/pbdb.csv',dtype=str,keep_default_na=False,low_memory=False); F=F0.copy()
for c in ['lng','lat','max_ma','min_ma']: F[c]=pd.to_numeric(F[c],errors='coerce')
F['mid']=(F.max_ma+F.min_ma)/2; F=F[(F.max_ma-F.min_ma<=12)|(F.max_ma<=23.1)]; F=F.dropna(subset=['lng','lat'])
gfam=S_.assign(g=gen).drop_duplicates('g').set_index('g').family; F['g']=F.genus.where(F.genus!='',F.primary_name); F['sure']=(F.primary_reso=='')
F['live']=F.g.isin(gfam.index); fw=F.g.map(gfam).fillna(''); oldf={'Leguminosae':'Fabaceae','Compositae':'Asteraceae','Gramineae':'Poaceae','Palmae':'Arecaceae'}; ok=lambda a,b:(a==b)|(a=='')|(a.str.startswith('NO_')); syn_=F.family.replace(oldf); F['famok']=ok(syn_,fw.replace(oldf))
print('records',len(F),'living genus',F.live.mean().round(2),'genera',F[F.live].g.nunique(),'family disagrees',(~F.famok&F.live).sum()); print(F[~F.famok&F.live].groupby(['g','family']).size().sort_values(ascending=False).head(15).to_dict())
row=((90-F.lat)*12).astype(int).clip(0,2159); col=((F.lng+180)*12).astype(int).clip(0,4319); rr=R[row,col]; miss=rr==0
ctree=cKDTree(xyz(cg)); la_=np.radians(F.lat.values); lo_=np.radians(F.lng.values); p=6371*np.c_[np.cos(la_)*np.cos(lo_),np.cos(la_)*np.sin(lo_),np.sin(la_)]; d_,ix_=ctree.query(p); F['r']=np.where(miss&(d_<50),Rf[cg[ix_]],rr); F=F[F.r>0]
F['cont']=[L1.get(codes[a-1],'?') for a in F.r]; F['ep']=np.select([F.mid>5.333,F.mid>2.58],['Miocene','Pliocene'],'Quaternary'); print(pd.crosstab(F.cont,F.ep)); print('regions with >=5 collections',(F.groupby('r').collection_no.nunique()>=5).sum(),'>=20',(F.groupby('r').collection_no.nunique()>=20).sum()); print(F.collection_type.value_counts().head(5).to_dict()); print(F.groupby('r').collection_no.nunique().sort_values(ascending=False).head(20).rename(lambda a:Lname.get(codes[a-1])).to_dict())
F.to_pickle(W+'fossils.pkl'); print(round(time.time()-t0))

# ── cell 47 · succeeded ────────────────────────────────────────────

t0=time.time(); assert 'cls2' in globals()
# families that differ only by older classification are kept; true homonyms are checked by class
FL=F[F.live&F.sure].copy(); bad=FL[~FL.famok].groupby(['g','family']).size(); hom=FL.assign(cl=FL['class']).groupby('g')['class'].agg(lambda v:v.mode()[0] if len(v) else ''); print(FL['class'].value_counts().head(10).to_dict()); print('less certain identifications dropped',(F.live&~F.sure).sum())
Gn=np.array(sorted(FL.g.unique())); gi=pd.Series(np.arange(len(Gn)),index=Gn); print('living genera with fossils',len(Gn))
sg=pd.Series(gen).map(gi).values; js=np.flatnonzero(keep&~np.isnan(sg[sp_u].astype(float))); print('species to map',len(js))
def reg(j):
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; v=np.stack([GV[x][c] for x in VV]); q=np.quantile(v,[.025,.975],axis=1); m=np.ones(len(cg),bool)
    for h in range(5): m&=(CG[h]>=q[0,h])&(CG[h]<=q[1,h])
    return np.bincount(rg[m],weights=area[m],minlength=nR).astype('float32')
with ThreadPoolExecutor(4) as ex: SR2=np.stack(list(ex.map(reg,js,chunksize=100)))
sjs=sp_u[js]; gj=sg[sjs].astype(int); GS=np.zeros((len(Gn),nR),'int32'); np.add.at(GS,gj,(SR2>=1e4).astype('int32'))   # species of the genus that find 10,000 sq km or more in the region
d=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','area_code_l3','introduced','location_doubtful']); d=d[(d.introduced=='0')&(d.location_doubtful=='0')]; ss=d.plant_name_id.map(sid); aa=d.area_code_l3.map(cid); k_=ss.notna()&aa.notna(); ss=ss[k_].astype(int).values; aa=aa[k_].astype(int).values
GN=np.zeros((len(Gn),nR),bool); g1=sg[ss]; z=~np.isnan(g1.astype(float)); GN[g1[z].astype(int),aa[z]]=True
NS=pd.Series(np.arange(len(S_))); allnar=set(sp_u[nar]); 
fg=FL.g.map(gi).values; fr=FL.r.values.astype(int); GF=np.zeros((len(Gn),nR),bool); GF[fg,fr]=True
np.savez_compressed(W+'fossilgen.npz',Gn=Gn,GS=GS,GN=GN,GF=GF,sjs=sjs,SR2=SR2); ncol=F.groupby('r').collection_no.nunique().reindex(range(nR)).fillna(0).values; ngf=GF.sum(0)
RG=np.flatnonzero(ncol>=5); print('regions',len(RG)); gdist=np.array([np.where(GN[g].any(),RD[:,GN[g]].min(1) if GN[g].any() else np.inf,np.inf) for g in range(len(Gn))]); gdist[GN]=0
cl_g=np.where(GN,'alive',np.where(GS>0,'suitable, gone/absent','unsuitable, absent'))
for nme,rs in [('>=5 collections',RG),('>=20 collections',np.flatnonzero(ncol>=20))]:
    print(nme); 
    for k in np.unique(cl_g): m=cl_g[:,rs]==k; print(f'  {k:24s} genus-region pairs {m.sum():6d} with fossil {(GF[:,rs]&m).sum():5d} share {(GF[:,rs]&m).sum()/m.sum():.4f}')
narj=np.isin(sjs,list(allnar)); hasnar=np.zeros(len(Gn),bool); hasnar[np.unique(gj[narj])]=True; print('genera with narrow-range species',hasnar.sum(),'narrow species',narj.sum())
print(round(time.time()-t0))

# ── cell 48 · failed — kept as far as the statement that failed, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:

    t0=time.time()
    def est(GFx,RGx,narrow=True,train=None,verbose=''):
        al_=GN[:,RGx]; fo=GFx[:,RGx]; tr=al_ if train is None else (al_&train[:,RGx]); use=(fo&tr).any(1)&(hasnar if narrow else True)
        # expected detections: region rate x genus rate, genus rate shrunk to the mean (gamma-Poisson)
        A0=tr[use].astype(float); Y=(fo&tr)[use].astype(float); gr=np.ones(use.sum()); 
        for _ in range(200): rr=Y.sum(0)/np.maximum((A0*gr[:,None]).sum(0),1e-9); e=(A0*rr).sum(1); gr=(Y.sum(1)+2)/(e+2); gr/=np.average(gr,weights=e+1e-9)
        lam=np.outer(gr,rr); p=1-np.exp(-lam); return use,p
    rb=np.random.default_rng(11)
    def summ(GFx,RGx,nme,**k):
        use,p=est(GFx,RGx,**k); S1_=(GS[use][:,RGx]>0); a=GN[use][:,RGx]; f=GFx[use][:,RGx]; out=[]
        for lab_,m in [('suitable, absent',~a&S1_),('unsuitable, absent',~a&~S1_)]:
            o=(f&m).sum(0).astype(float); ex=(p*m).sum(0); bs=[(lambda h:o[h].sum()/ex[h].sum())(rb.integers(0,len(o),len(o))) for _ in range(1000)]; out.append((lab_,int(m.sum()),int(o.sum()),round(ex.sum(),1),round(o.sum()/ex.sum(),3),np.percentile(bs,[2.5,97.5]).round(3).tolist()))
        print(f'{nme:44s} genera {use.sum()}',out); return use,p
    # check of the method: hide half the living genus-region pairs, predict their fossils
    tr=np.random.default_rng(2).random(GN.shape)<.5; use,p=est(GF,RG,train=tr); hold=(GN&~tr)[use][:,RG]; print('check on held-out living pairs: observed',int((GF[use][:,RG]&hold).sum()),'expected',round((p*hold).sum(),1))
    use,p=summ(GF,RG,'main, >=5 collections'); summ(GF,np.flatnonzero(ncol>=20),'>=20 collections'); summ(GF,RG,'all living genera with fossils',narrow=False)
    def mk(q): X=np.zeros_like(GF); X[FL.g.map(gi).values[q],FL.r.values.astype(int)[q]]=True; return X
    summ(mk((FL.max_ma<=5.4).values),RG,'last 5.3 My only'); summ(mk((FL.min_ma>=5.3).values),RG,'Miocene only'); summ(mk(FL.famok.values),RG,'family name agrees')
    n2=FL.groupby(['g','r']).collection_no.nunique(); X=np.zeros_like(GF); q=n2[n2>=2].reset_index(); X[q.g.map(gi).values,q.r.astype(int).values]=True; summ(X,RG,'seen in 2+ collections')
    cR=np.array([L1.get(codes[a-1],'?') for a in RG])
    for c in np.unique(cR):
        m=cR==c
        if m.sum()>=3: ab=(~GN[use][:,RG]&(GS[use][:,RG]>0)); print(f'{c:18s} regions {m.sum()} observed {int((GF[use][:,RG]&ab)[:,m].sum())} expected {(p*ab)[:,m].sum():.0f} ratio {(GF[use][:,RG]&ab)[:,m].sum()/(p*ab)[:,m].sum():.2f}')
    # does present suitability or distance tell where a genus was lost?
    i,a=np.nonzero(~GN[use][:,RG]); ui_=np.flatnonzero(use); y=GF[ui_[i],RG[a]].astype(float); dd=np.log2(np.maximum(gdist[ui_[i],RG[a]],50)/500); f=sm.GLM(y,np.c_[np.ones(len(i)),GS[ui_[i],RG[a]]>0,dd].astype(float),family=sm.families.Binomial(),offset=np.log(p[i,a])).fit(cov_type='cluster',cov_kwds={'groups':a}); print('lost pairs: suitable OR, per distance doubling OR',np.exp(np.c_[f.params,f.conf_int()])[1:].round(2).tolist())
    # what empty suitable land means for each narrow-range species
except Exception:
    __import__("builtins").print("cell 48 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 49 · succeeded ────────────────────────────────────────────

t0=time.time(); ui_=np.flatnonzero(use); Pc=np.clip(p,1e-6,None)
i,a=np.nonzero(~GN[use][:,RG]&(p>1e-6)&np.isfinite(gdist[use][:,RG])); y=GF[ui_[i],RG[a]].astype(float); dd=np.log2(np.maximum(gdist[ui_[i],RG[a]],50)/500); f=sm.GLM(y,np.c_[np.ones(len(i)),GS[ui_[i],RG[a]]>0,dd].astype(float),family=sm.families.Binomial(),offset=np.log(Pc[i,a])).fit(cov_type='cluster',cov_kwds={'groups':a}); print('absent pairs',len(i),'suitable OR; per doubling of distance to living range OR',np.exp(np.c_[f.params,f.conf_int()])[1:].round(2).tolist())
nj=np.flatnonzero(narj&use[gj]); s_=sjs[nj]; g__=gj[nj]; src_s=np.zeros((len(nj),nR),bool); posn=pd.Series(np.arange(len(nj)),index=s_); z=np.isin(ss,s_); src_s[posn.loc[ss[z]].values,aa[z]]=True
E_=((SR2[nj]>=1e4)&~src_s)[:,RG]; liv=GN[g__][:,RG]; fos=GF[g__][:,RG]; n_=E_.sum(1); w=n_>0; gp=np.full(len(Gn),-1); gp[ui_]=np.arange(len(ui_)); pe=p[gp[g__]]
A1=(E_&liv).sum(1)[w]/n_[w]; ug=np.unique(g__[w]); dfb=pd.DataFrame({'g':g__,'l':(E_&liv).sum(1)/np.maximum(n_,1),'o':(E_&~liv&fos).sum(1),'e':(pe*(E_&~liv)).sum(1),'w':w,'any':(E_&~liv&fos).any(1)}); dfb=dfb[dfb.w]; gsum=dfb.groupby('g').agg(l=('l','sum'),n=('l','size'),o=('o','sum'),e=('e','sum')).values; bx=[]
for _ in range(1000): t=gsum[rb.integers(0,len(gsum),len(gsum))].sum(0); bx.append([t[0]/t[1],t[2]/t[3]])
print('narrow species',w.sum(),'of',len(s_),'genera',len(ug),'| empty suitable regions where a relative lives today',A1.mean().round(3),'| where none does: once held one (corrected)',(dfb.o.sum()/dfb.e.sum()).round(3),'95% over genera',np.percentile(bx,[2.5,97.5],0).round(3).tolist(),'| species with a relative known there only as fossil',dfb['any'].mean().round(3))
R1=A1.mean(); R2=(1-R1)*dfb.o.sum()/dfb.e.sum(); print('split: relative there now',round(R1,3),'relative there before',round(R2,3),'no sign',round(1-R1-R2,3))
ab=np.zeros((len(ui_),nR),bool); ab[:,RG]=(~GN[use]&(GS[use]>0)&GF[use])[:,RG]; x0,x1=np.nonzero(ab); q=pd.DataFrame({'genus':Gn[ui_[x0]],'family':[gfam[Gn[ui_[k]]] for k in x0],'region':[Lname.get(codes[k-1]) for k in x1],'continent':[L1.get(codes[k-1]) for k in x1],'fossil_collections':[int(n2.get((Gn[ui_[k]],h),0)) for k,h in zip(x0,x1)],'youngest_fossil_My':[FL[(FL.g==Gn[ui_[k]])&(FL.r==h)].min_ma.min() for k,h in zip(x0,x1)],'nearest_living_range_km':[round(float(gdist[ui_[k],h])) for k,h in zip(x0,x1)],'species_that_would_find_climate':[int(GS[ui_[k],h]) for k,h in zip(x0,x1)],'regions_native_today':GN[ui_[x0]].sum(1)}); q.to_csv('genera_lost_from_suitable_regions.csv',index=False)
t=q.groupby('genus').agg(n=('region','size'),where=('region',lambda v:', '.join(v[:4])),today=('regions_native_today','first'),young=('youngest_fossil_My','min')).sort_values('n',ascending=False); print(len(q),'pairs',q.genus.nunique(),'genera'); print(t.head(25).to_string()); print(q[q.region.isin(['India','Assam','West Himalaya','East Himalaya'])][['genus','region','fossil_collections','youngest_fossil_My','nearest_living_range_km']].to_string())
# regional share for the figure
rows=[]
cR=np.array([L1.get(codes[a-1],'?') for a in RG]); INR=np.array([Lname.get(codes[a-1]) in ('India','Assam','West Himalaya','East Himalaya') for a in RG]); print('Indian regions',[Lname.get(codes[a-1]) for a in RG[INR]])
SA=~GN[use][:,RG]&(GS[use][:,RG]>0); FO=GF[use][:,RG]
for nme,m in [('All regions',np.ones(len(RG),bool)),('Tropical Asia',cR=='ASIA-TROPICAL'),('Europe',cR=='EUROPE'),('Northern America',cR=='NORTHERN AMERICA'),('Temperate Asia',cR=='ASIA-TEMPERATE'),('Southern America',cR=='SOUTHERN AMERICA'),('Africa',cR=='AFRICA'),('Australasia',cR=='AUSTRALASIA'),('India',INR)]:
    o=(FO&SA)[:,m].sum(1); e=(p*SA)[:,m].sum(1); bs=[(lambda h:o[h].sum()/e[h].sum())(rb.integers(0,len(o),len(o))) for _ in range(1000)]; rows.append([nme,m.sum(),int(o.sum()),e.sum(),o.sum()/e.sum(),*np.percentile(bs,[2.5,97.5])])
RW=pd.DataFrame(rows,columns=['area','regions','fossil_pairs','expected_if_always_there','share_once_occupied','lo','hi']).round(3); print(RW.to_string()); RW.to_csv('share_once_occupied.csv',index=False); print(round(time.time()-t0))

# ── cell 50 · succeeded ────────────────────────────────────────────

t0=time.time()
if 'GN0' not in globals(): GN0=GN.copy(); FL0=FL.copy()
N2_=pd.read_csv(D+'wcvp/wcvp_names.csv',sep='|',quoting=3,dtype=str,usecols=['taxon_status','genus','accepted_plant_name_id']); N2_=N2_[(N2_.taxon_status!='Accepted')&N2_.genus.isin(gi.index)]; N2_['s']=N2_.accepted_plant_name_id.map(sid); N2_=N2_.dropna(subset=['s']); sy=N2_[['genus','s']].drop_duplicates(); sy['s']=sy.s.astype(int)
nat_=pd.DataFrame({'s':ss,'a':aa}); m_=sy.merge(nat_,on='s'); GN=GN0.copy(); GN[m_.genus.map(gi).values,m_.a.values]=True; print('living genus-region pairs under current names',GN0.sum(),'allowing older names',GN.sum(),'Acacia',GN0[gi['Acacia']].sum(),GN[gi['Acacia']].sum())
FL=FL0[FL0.max_ma>0.0118].copy(); GF=mk(np.ones(len(FL),bool)); n2=FL.groupby(['g','r']).collection_no.nunique()
Fd=F[F.max_ma>0.0118]; ncol=Fd.groupby('r').collection_no.nunique().reindex(range(nR)).fillna(0).values; RG=np.flatnonzero(ncol>=5); gdist=np.array([RD[:,GN[g]].min(1) if GN[g].any() else np.full(nR,np.inf) for g in range(len(Gn))]); gdist[GN]=0
tr=np.random.default_rng(2).random(GN.shape)<.5; u_,p_=est(GF,RG,train=tr); hold=(GN&~tr)[u_][:,RG]; print('held-out check: observed',int((GF[u_][:,RG]&hold).sum()),'expected',round((p_*hold).sum(),1))
use,p=summ(GF,RG,'main'); summ(GF,np.flatnonzero(ncol>=20),'>=20 collections'); summ(mk((FL.max_ma<=5.4).values),RG,'last 5.3 My only'); summ(mk((FL.min_ma>=5.3).values),RG,'Miocene only'); summ(mk(FL.famok.values),RG,'family name agrees')
X=np.zeros_like(GF); q_=n2[n2>=2].reset_index(); X[q_.g.map(gi).values,q_.r.astype(int).values]=True; summ(X,RG,'seen in 2+ collections')
ui_=np.flatnonzero(use); G2=gdist[use][:,RG]; SA=~GN[use][:,RG]&(GS[use][:,RG]>0); FO=GF[use][:,RG]
for lo,hi in [(0,200),(200,1000),(1000,3000),(3000,1e6)]: m=SA&(G2>=lo)&(G2<hi); print('nearest living range',lo,hi,'pairs',m.sum(),'fossil',(m&FO).sum(),'share',((m&FO).sum()/(p*m).sum()).round(3))
Pc=np.clip(p,1e-6,None); i,a=np.nonzero(~GN[use][:,RG]&(p>1e-6)&np.isfinite(G2)); f=sm.GLM(FO[i,a].astype(float),np.c_[np.ones(len(i)),GS[ui_[i],RG[a]]>0,np.log2(np.maximum(G2[i,a],50)/500)].astype(float),family=sm.families.Binomial(),offset=np.log(Pc[i,a])).fit(cov_type='cluster',cov_kwds={'groups':a}); print('suitable OR; per doubling OR',np.exp(np.c_[f.params,f.conf_int()])[1:].round(2).tolist())
nj=np.flatnonzero(narj&use[gj]); s_=sjs[nj]; g__=gj[nj]; src_s=np.zeros((len(nj),nR),bool); posn=pd.Series(np.arange(len(nj)),index=s_); z=np.isin(ss,s_); src_s[posn.loc[ss[z]].values,aa[z]]=True
E_=((SR2[nj]>=1e4)&~src_s)[:,RG]; liv=GN[g__][:,RG]; fos=GF[g__][:,RG]; n_=E_.sum(1); w=n_>0; gp=np.full(len(Gn),-1); gp[ui_]=np.arange(len(ui_)); pe=p[gp[g__]]
dfb=pd.DataFrame({'g':g__,'l':(E_&liv).sum(1)/np.maximum(n_,1),'o':(E_&~liv&fos).sum(1),'e':(pe*(E_&~liv)).sum(1),'w':w,'any':(E_&~liv&fos).any(1)}); dfb=dfb[dfb.w]; gsum=dfb.groupby('g').agg(l=('l','sum'),n=('l','size'),o=('o','sum'),e=('e','sum')).values
def spl(t): R1=t[0]/t[1]; r=t[2]/t[3]; return R1,r,(1-R1)*r,(1-R1)*(1-r)
bx=[spl(gsum[rb.integers(0,len(gsum),len(gsum))].sum(0)) for _ in range(1000)]; print('narrow species',len(dfb),'genera',len(gsum),'[relative there now, share of the rest once occupied, relative there before, no sign]',np.round(spl(gsum.sum(0)),3).tolist(),np.percentile(bx,[2.5,97.5],0).round(3).tolist())
rows=[]; cR=np.array([L1.get(codes[a-1],'?') for a in RG]); INR=np.array([Lname.get(codes[a-1]) in ('India','Assam','West Himalaya','East Himalaya') for a in RG])
for nme,m in [('All regions',np.ones(len(RG),bool)),('Europe',cR=='EUROPE'),('Northern America',cR=='NORTHERN AMERICA'),('Tropical Asia',cR=='ASIA-TROPICAL'),('Temperate Asia',cR=='ASIA-TEMPERATE'),('Southern America',cR=='SOUTHERN AMERICA'),('Africa',cR=='AFRICA'),('Australasia',cR=='AUSTRALASIA'),('India and Himalaya',INR)]:
    o=(FO&SA)[:,m].sum(1); e=(p*SA)[:,m].sum(1); bs=[(lambda h:o[h].sum()/e[h].sum())(rb.integers(0,len(o),len(o))) for _ in range(1000)]; rows.append([nme,m.sum(),int(o.sum()),e.sum(),o.sum()/e.sum(),*np.percentile(bs,[2.5,97.5])])
RW=pd.DataFrame(rows,columns=['area','regions','fossil_pairs','expected_if_always_there','share_once_occupied','lo','hi']).round(3); print(RW.to_string()); RW.to_csv('share_once_occupied.csv',index=False)
ab=np.zeros((len(ui_),nR),bool); ab[:,RG]=SA&FO; x0,x1=np.nonzero(ab); q=pd.DataFrame({'genus':Gn[ui_[x0]],'family':[gfam[Gn[ui_[k]]] for k in x0],'region':[Lname.get(codes[k-1]) for k in x1],'continent':[L1.get(codes[k-1]) for k in x1],'fossil_collections':[int(n2.get((Gn[ui_[k]],h),0)) for k,h in zip(x0,x1)],'youngest_fossil_My':[FL[(FL.g==Gn[ui_[k]])&(FL.r==h)].min_ma.min() for k,h in zip(x0,x1)],'nearest_living_range_km':[round(float(gdist[ui_[k],h])) for k,h in zip(x0,x1)],'species_that_would_find_climate':[int(GS[ui_[k],h]) for k,h in zip(x0,x1)],'regions_native_today':GN0[ui_[x0]].sum(1)}); q.to_csv('genera_lost_from_suitable_regions.csv',index=False); print(len(q),'pairs',q.genus.nunique(),'genera')
print(q.groupby('genus').agg(n=('region','size'),where=('region',lambda v:', '.join(v[:5])),today=('regions_native_today','first')).sort_values('n',ascending=False).head(22).to_string()); print(q[q.region.isin(['India','Assam','West Himalaya','East Himalaya'])][['genus','region','fossil_collections','youngest_fossil_My','nearest_living_range_km']].to_string()); print(round(time.time()-t0))

# ── cell 51 · succeeded ────────────────────────────────────────────

NEV=(~src_s)[:,RG]&~E_&(SR2[nj][:,RG]<=0); hm=np.array([np.bincount(Rf[oc[sp_i[j]:sp_i[j]+sp_n[j]]]).argmax() for j in js[nj]]); Dh=RD[hm][:,RG]
for lo,hi in [(0,1000),(1000,3000),(3000,1e6)]:
    b_=(Dh>=lo)&(Dh<hi); print('distance',lo,hi,'relative present: suitable',(liv&E_&b_).sum()/(E_&b_).sum(),'unsuitable',(liv&NEV&b_).sum()/(NEV&b_).sum())
sz=pd.Series(gen).value_counts()[Gn[g__]].values; 
for lo,hi in [(1,20),(20,100),(100,5000)]: m=w&(sz>=lo)&(sz<hi); print('genus size',lo,hi,'species',m.sum(),'relative there',dfb.l[m[w]].mean().round(3))
far=G2>=200; o=(FO&SA&far).sum(0); e=(p*(SA&far)).sum(0); bs=[(lambda h:o[h].sum()/e[h].sum())(rb.integers(0,len(o),len(o))) for _ in range(1000)]; print('living range at least 200 km away',(o.sum()/e.sum()).round(3),np.percentile(bs,[2.5,97.5]).round(3))
exec(open('plot_style.py').read())
apply_figure_style(sizes=(9,8,7)); fig,a=plt.subplots(figsize=(4.8,3.1),layout='constrained')
o_=RW.iloc[1:8].sort_values('share_once_occupied',ascending=False); T=pd.concat([RW.iloc[[0]],o_,RW.iloc[[8]]]); yy=np.r_[0,np.arange(1.5,8.5),9]
a.errorbar(T.share_once_occupied*100,yy,xerr=[(T.share_once_occupied-T.lo)*100,(T.hi-T.share_once_occupied)*100],fmt='o',color='#1F6E8C',ms=5,lw=1.4); a.set_yticks(yy,[f'{r.area} ({r.fossil_pairs})' for r in T.itertuples()]); a.invert_yaxis(); a.set_xlim(-1,50); a.set_xticks([0,10,20,30,40,50]); a.grid(axis='x',lw=.4,color='#dddddd'); a.set_axisbelow(True)
a.set_xlabel('Suitable but empty places that once held the genus\n(%, estimated from fossils)')
# Shows: Places once occupied: dot plot, estimated share of suitable but empty genus-region pairs that once held the genus, by continent. All regions 17.7%; from 1.3% in Africa to 26.6% in Europe.
# Methods:
# 1. Took plant fossils of the last 23 million years from the Paleobiology Database, matched to living genera that hold narrow-range species.
# 2. Used regions with at least five fossil collections, and left out remains younger than about 11,700 years.
# 3. Counted a genus as living in a region under its current or any older name, so renamed genera are not taken as lost.
# 4. Listed regions where species of the genus would find suitable climate today but none is native.
# 5. Compared fossil finds there with the number expected if the genus had always been there, from find rates where it still lives.
# 6. Bars are 95% intervals from resampling genera; numbers in brackets are the genus-region pairs with fossils.
fig.savefig('fossil_once_occupied.png'); check_figure(fig,'fossil_once_occupied.png',final_width_in=4.8,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D DS E F FO G GV INT J L1 L_ Lname N2 NAT Q R RD RG Rf S_ T T_ VV W X XG _ a age apply_figure_style area ax b base bb by c cc ce cg check_figure ci cid cl codes d d_ dd dist dx e e_ ex f f2 fam fig fl fs g g_ gen gi gs h hi hm home i i_ ix j k k_ key km l la lab lat left len lg life lo log m m_ main mm n nR n_ nat nc ncol near nm o oc occ ok_ on order p panel_letter per pl pooled pw q r r_ range rb reg rel res s samp sel set_frame sg sid sm sp st st_ su t t0 top tr typ ug ui un v w x xyz y yy z", back=0)

# ── cell 52 · succeeded ────────────────────────────────────────────

import pandas as pd,numpy as np,os,time,pyarrow.parquet as pq
from scipy.spatial import cKDTree
import statsmodels.api as sm
t0=time.time(); D='downloads/'; W=os.environ['WORK_DIR']+'/.cache/'
G=np.load(W+'grids.npz'); R=G['R']; codes=G['codes']; cid={c:i+1 for i,c in enumerate(codes)}; nR=len(codes)+1; Rf=R.ravel()
VV=['b1','b5','b6','b12','b14']; VV=[v for v in ['b1','b5','b6','b12','b17'] if v in G.files]; print(VV,G.files); GV=np.stack([G[v].ravel() for v in VV])
S_=pd.read_pickle(W+'species.pkl'); gen=S_.genus.values; sid={p:i for i,p in enumerate(S_.index)}
dd=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','area_code_l3','introduced','extinct','location_doubtful','continent','area']); Lname=dd.dropna().drop_duplicates('area_code_l3').set_index('area_code_l3').area.to_dict(); L1=dd.dropna().drop_duplicates('area_code_l3').set_index('area_code_l3').continent.to_dict()
dd=dd[dd.location_doubtful=='0']; dd['s']=dd.plant_name_id.map(sid); dd['a']=dd.area_code_l3.map(cid); dd=dd.dropna(subset=['s','a']); dd['s']=dd.s.astype(int); dd['a']=dd.a.astype(int)
Ga=np.array(sorted(set(gen))); ga=pd.Series(np.arange(len(Ga)),index=Ga); sg=ga[gen].values
NAT=np.zeros((len(Ga),nR),bool); INT=NAT.copy(); n_=dd[dd.introduced=='0']; NAT[sg[n_.s],n_.a]=True; i_=dd[(dd.introduced=='1')&(dd.extinct=='0')]; INT[sg[i_.s],i_.a]=True; INT&=~NAT
N2=pd.read_csv(D+'wcvp/wcvp_names.csv',sep='|',quoting=3,dtype=str,usecols=['taxon_status','genus','accepted_plant_name_id']); N2=N2[(N2.taxon_status!='Accepted')&N2.genus.isin(ga.index)]; N2['s']=N2.accepted_plant_name_id.map(sid); N2=N2.dropna(subset=['s'])[['genus','s']].drop_duplicates(); N2['s']=N2.s.astype(int)
m_=N2.merge(n_[['s','a']],on='s'); NATB=NAT.copy(); NATB[ga[m_.genus].values,m_.a]=True   # native under current or older names
nsp=pd.Series(gen).value_counts().reindex(Ga).values; nreg=NAT.sum(1); nregb=NATB.sum(1)
# fossils, 66 million years to ~11,700 years
F=pd.concat([pd.read_csv(D+f'fossil/{f}.csv',dtype=str,keep_default_na=False,low_memory=False) for f in ('pbdb','pbdb_pg')]).drop_duplicates('occurrence_no')
for c in ['lng','lat','max_ma','min_ma']: F[c]=pd.to_numeric(F[c],errors='coerce')
F=F[(F.max_ma<=66.1)&(F.max_ma>.0118)&((F.max_ma-F.min_ma<=12)|(F.max_ma<=23.1))].dropna(subset=['lng','lat']); F['g']=F.genus.where(F.genus!='',F.primary_name)
fam=pd.Series(S_.family.values,index=gen); fam=fam[~fam.index.duplicated()]; old={'Leguminosae':'Fabaceae','Compositae':'Asteraceae'}
lg=np.isfinite(GV).all(0)&(Rf>0); cg=np.flatnonzero(lg)
def xyz(la,lo): la=np.radians(la);lo=np.radians(lo); return 6371*np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]
clat=lambda c:90-(c//4320+.5)/12; clon=lambda c:(c%4320+.5)/12-180
XG=xyz(clat(cg),clon(cg)); T_=cKDTree(XG); d_,ix=T_.query(xyz(F.lat.values,F.lng.values)); F['cell']=cg[ix]; F=F[d_<50].copy(); F['r']=Rf[F.cell]
AF=F.copy(); F=F[F.g.isin(ga.index)&(F.primary_reso=='')].copy(); F['gi']=ga[F.g].values; F['famok']=(F.family=='')|F.family.str.startswith('NO_')|(F.family.replace(old)==F.g.map(fam).replace(old).values)
print('records',len(AF),'secure living-genus records',len(F),'genera',F.g.nunique())
# region to region distance to living native range, from fossil cell
cen={}; rgc=Rf[cg]; rng=np.random.default_rng(0); order=np.argsort(rgc,kind='stable'); st_=np.searchsorted(rgc[order],np.arange(nR+1)); samp=[XG[order[a:b]][rng.permutation(b-a)[:1500]] for a,b in zip(st_[:-1],st_[1:])]
xf=xyz(clat(F.cell.values),clon(F.cell.values)); dist=np.full(len(F),np.nan); gv=F.gi.values
for g in np.unique(gv):
    a=np.flatnonzero(NATB[g]); 
    if len(a)==0: continue
    k=gv==g; dist[k]=cKDTree(np.vstack([samp[x] for x in a if len(samp[x])] or [np.zeros((1,3))])).query(xf[k])[0]
F['dliv']=dist
# genus climate envelopes from native cells of all its species (each species' central 95%, taken together)
o=pq.read_table(W+'occ.parquet',columns=['s','cell','st']).to_pandas(); og=sg[o.s.values]; keepg=np.isin(og,np.unique(gv)); o=o[keepg]; og=og[keepg]
o['g']=og; O1=o[o.st==1].sort_values('g'); O2=o[o.st==2]; print('native cells',len(O1),'introduced',len(O2)); st=O1.g.values; ug,ui,un=np.unique(st,return_index=True,return_counts=True); oc=O1.cell.values; env={}
for g,i,n in zip(ug,ui,un):
    c=np.unique(oc[i:i+n]); 
    if len(c)>=5: env[g]=np.nanquantile(GV[:,c],[.025,.975],axis=1)
fc=GV[:,F.cell.values].T; F['suit']=[bool(((v>=env[g][0])&(v<=env[g][1])).all()) if g in env else None for v,g in zip(fc,gv)]
F['nreg']=nreg[gv]; F['nregb']=nregb[gv]; F['nsp']=nsp[gv]
CONT={'ASIA-TEMPERATE':'Asia','ASIA-TROPICAL':'Asia'}; cont=np.array(['']+[CONT.get(L1.get(c,''),L1.get(c,'')) for c in codes]); ncont=np.array([len(set(cont[NATB[g]])) for g in range(len(Ga))])
F['ncont']=ncont[gv]; F['cont']=cont[F.r]; F['out']=F.dliv>500; F['outc']=[cont[r] not in set(cont[NATB[g]]) for r,g in zip(F.r,gv)]
F.to_pickle(W+'fossils66.pkl')
E=F[(F.nregb<=10)&(F.nregb>0)]; print('range-restricted genera (<=10 regions) with fossils',E.g.nunique(),'of',((nregb<=10)&(nregb>0)).sum())
gt=E.groupby('g').agg(nsp=('nsp','first'),nreg=('nregb','first'),coll=('collection_no','nunique'),out=('out','sum'),outc=('outc','sum'),young=('min_ma','min'),maxd=('dliv','max'),fam=('famok','mean')); print('with fossils >500 km outside',(gt.out>0).sum(),'on another continent',(gt.outc>0).sum()); print(gt.sort_values('coll',ascending=False).head(60).round(2).to_string())
for g in ['Davidia','Ancistrocladus']: print(g,'species',nsp[ga[g]],'native',[Lname.get(codes[a-1]) for a in np.flatnonzero(NAT[ga[g]])],'introduced',[Lname.get(codes[a-1]) for a in np.flatnonzero(INT[ga[g]])]); print(F[F.g==g][['identified_name','cc','state','max_ma','min_ma','lat','lng','dliv','suit']].to_string())
print(round(time.time()-t0))

# ── cell 53 · succeeded ────────────────────────────────────────────

t0=time.time(); print(AF[AF.g=='Ancistrocladus'].T.to_string()); print(AF[AF.identified_name.str.contains('Davidia')][['identified_name','primary_reso','cc','max_ma','lat','lng']].to_string())
rb=np.random.default_rng(5)
# 1. relict share, with sensitivities (unit: genus)
def rel(X,lab,nmax=10,km=500):
    e=X[(X.nregb<=nmax)&(X.nregb>0)]; g=e.groupby('gi').agg(o=('dliv',lambda v:(v>km).any()),c=('outc','any')); n=len(g); b=[(g.o.values[h].mean(),g.c.values[h].mean()) for h in (rb.integers(0,n,n) for _ in range(2000))]; lo,hi=np.percentile(b,[2.5,97.5],0); print(f'{lab:46s} genera {n:4d} beyond {km} km {g.o.sum()} = {g.o.mean():.2f} ({lo[0]:.2f}-{hi[0]:.2f}); another continent {g.c.sum()} = {g.c.mean():.2f} ({lo[1]:.2f}-{hi[1]:.2f})')
fam_ok=F[F.famok]; nc=F.groupby(['gi','r']).collection_no.nunique()
rel(F,'all, 66 My'); rel(F[F.max_ma<=23.1],'last 23 My'); rel(F[F.max_ma<=5.4],'last 5.3 My'); rel(F[F.min_ma>=23],'before 23 My'); rel(fam_ok,'family agrees'); rel(F,'<=5 regions',5); rel(F,'<=3 regions',3); rel(F,'1000 km',10,1000); rel(F,'11-30 regions* incl. smaller',30)
z=F.set_index(['gi','r']).index.map(nc)>=2; rel(F[z],'genus in 2+ collections in the region'); rel(F[F.nsp<=3],'genera of 1-3 species')
e=F[(F.nregb<=10)&(F.nregb>0)]; gc_=e.groupby('gi').agg(n=('collection_no','nunique'),o=('out','any'),reg=('r','nunique'),nsp=('nsp','first')); print('by number of collections',gc_.groupby(pd.cut(gc_.n,[0,1,3,10,1000])).o.agg(['size','mean']).round(2).to_dict('index'))
# by where the genus lives today
home=pd.Series({g:max(set(cont[NATB[g]]),key=list(cont[NATB[g]]).count) for g in gc_.index}); print(gc_.assign(h=home).groupby('h').o.agg(['size','sum','mean']).round(2))
# 2. climate at places of loss
L=e[e.out].copy(); L['suit']=L.suit.map({True:1.,False:0.}); s=L.groupby(['gi','cell']).agg(suit=('suit','first'),mx=('max_ma','min'),r=('r','first')).reset_index(); g_=s.groupby('gi').suit.mean(); print('lost sites',len(s),'genera',len(g_),'suitable now per genus mean',g_.mean().round(3),np.percentile([g_.sample(len(g_),replace=True,random_state=i).mean() for i in range(1000)],[2.5,97.5]).round(2),'genera with any suitable lost site',(g_>0).sum(),'pooled',s.suit.mean().round(3))
# suitable area per region, genus envelope
sampc=cg; area=np.cos(np.radians(clat(cg)))*(6371*np.pi/180/12)**2; RA=np.bincount(Rf[cg],weights=area,minlength=nR); gl=np.array(sorted(env)); SUIT=np.zeros((len(Ga),nR),'float32'); CGV=GV[:,cg]; rg_=Rf[cg]
for g in gl:
    q=env[g]; m=((CGV>=q[0][:,None])&(CGV<=q[1][:,None])).all(0); SUIT[g]=np.bincount(rg_[m],weights=area[m],minlength=nR)
FO=np.zeros((len(Ga),nR),bool); FO[F.gi,F.r]=True; ncol=AF.groupby('r').collection_no.nunique().reindex(range(nR)).fillna(0).values; RG=np.flatnonzero(ncol>=5)
lost=[(g,r) for g in gc_.index for r in np.flatnonzero(FO[g]&~NATB[g])]; print('lost regions',len(lost),'with >=1,000 km2 suitable',np.mean([SUIT[g,r]>=1000 for g,r in lost]).round(3),'>=10,000',np.mean([SUIT[g,r]>=1e4 for g,r in lost]).round(3))
# 3. do genera re-establish where they once lived?
def reest(mask,lab,extra=None):
    gs=np.flatnonzero(mask&(FO[:,RG]&~NATB[:,RG]).any(1)&(INT[:,RG]).any(1)&np.isin(np.arange(len(Ga)),gl)); i,a=np.nonzero(~NATB[gs][:,RG]); g=gs[i]; r=RG[a]; y=INT[g,r].astype(float); f=FO[g,r].astype(float); su=np.log1p(SUIT[g,r]/1000); near=np.log2(np.maximum(RDm[g,r],50)/500)
    d=pd.DataFrame({'y':y,'f':f,'su':su,'nd':near,'g':g,'r':r}); d['p1']=(d.su>0); print(lab,'genera',len(gs),'pairs',len(d),'events',int(y.sum()),'fossil pairs',int(f.sum()),'| introduced where once present',d[d.f==1].y.mean().round(3),'elsewhere',d[d.f==0].y.mean().round(3))
    for k in range(30):  # drop genera/regions without variation
        n0=len(d); d=d[d.groupby('g').y.transform('nunique')==2]; d=d[d.groupby('r').y.transform('nunique')==2]
        if len(d)==n0: break
    for cols in (['f'],['f','su'],['f','su','nd']):
        X=pd.concat([d[cols].astype(float),pd.get_dummies(d.g,drop_first=True,dtype=float).add_prefix('g'),pd.get_dummies(d.r,drop_first=True,dtype=float).add_prefix('r')],axis=1); X.insert(0,'c',1.); 
        m=sm.GLM(d.y.values,X.values,family=sm.families.Binomial()).fit_regularized(alpha=1e-6,L1_wt=0,maxiter=200) if False else sm.GLM(d.y.values,X.values,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':d.g.values},maxiter=60); print('   ',cols,'pairs',len(d),{c:np.exp([m.params[j+1],*m.conf_int()[j+1]]).round(2).tolist() for j,c in enumerate(cols)})
RDm=np.full((len(Ga),nR),np.inf)
from scipy.spatial.distance import cdist
RD=np.full((nR,nR),np.inf); 
tr=[cKDTree(x) if len(x) else None for x in samp]
for a in range(1,nR):
    if tr[a] is None: continue
    for b in range(1,nR):
        if tr[b] is not None: RD[a,b]=tr[a].query(samp[b][:300])[0].min()
for g in np.unique(F.gi): RDm[g]=RD[:,NATB[g]].min(1) if NATB[g].any() else np.inf
np.savez_compressed(W+'relict.npz',SUIT=SUIT[np.unique(F.gi)],gi=np.unique(F.gi),RD=RD)
fin=np.isfinite(RDm).any(1)
reest(fin,'all genera with fossils'); reest(fin&(nregb<=30),'<=30 regions'); reest(fin&(nregb<=10),'<=10 regions'); FOa=FO.copy()
FO=np.zeros_like(FO); k=F[F.max_ma<=23.1]; FO[k.gi,k.r]=True; reest(fin,'fossils of last 23 My'); FO=FOa
print(round(time.time()-t0))

# ── cell 54 · succeeded ────────────────────────────────────────────

t0=time.time(); import warnings; warnings.filterwarnings('ignore'); from concurrent.futures import ThreadPoolExecutor
hasn=np.unique(F.gi); life=S_.lifeform_description.fillna('').str.lower(); wood=pd.Series(life.str.contains('tree|shrub|liana|nanophan|phan').values,index=gen).groupby(level=0).mean().reindex(Ga).fillna(0).values
rc=np.full((nR,5),np.nan); 
for a in range(1,nR):
    if len(samp[a]): rc[a]=np.nanmean(CGV[:,rg_==a],1)
sd=np.nanstd(rc,0); gm=np.full((len(Ga),5),np.nan)
for g,i,n in zip(ug,ui,un): gm[g]=GV[:,oc[i:i+n]].mean(1)
def base(FX,sel=None,mind=0,regs=RG):
    gs=np.flatnonzero((FX[:,regs]&~NATB[:,regs]).any(1)&INT[:,regs].any(1)&np.isin(np.arange(len(Ga)),gl)&(np.ones(len(Ga),bool) if sel is None else sel)); i,a=np.nonzero(~NATB[gs][:,regs]); g=gs[i]; r=regs[a]
    d=pd.DataFrame({'y':INT[g,r].astype(float),'f':FX[g,r].astype(float),'su':np.log1p(SUIT[g,r]/1000),'nd':np.log2(np.maximum(RDm[g,r],50)/500),'cd':np.sqrt(np.nansum(((rc[r]-gm[g])/sd)**2,1)),'g':g,'r':r}); return d[RDm[g,r]>=mind]
def fe(d,cols=('f','su','nd','cd'),cl='g'):
    cols=list(cols); 
    for k in range(30):
        n0=len(d); d=d[d.groupby('g').y.transform('nunique')==2]; d=d[d.groupby('r').y.transform('nunique')==2]
        if len(d)==n0: break
    X=pd.concat([d[cols].astype(float),pd.get_dummies(d.g,drop_first=True,dtype=float).add_prefix('g'),pd.get_dummies(d.r,drop_first=True,dtype=float).add_prefix('r')],axis=1); X.insert(0,'c',1.); m=sm.GLM(d.y.values,X.values,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':d[cl].values},maxiter=50); ci=m.conf_int()
    return d.g.nunique(),len(d),int(d.f.sum()),{c:np.exp([m.params[j+1],*ci[j+1]]).round(2).tolist() for j,c in enumerate(cols)}
def mkF(k): X=np.zeros_like(FOa); X[k.gi,k.r]=True; return X
N23=mkF(F[F.max_ma<=23.1]); Fall=FOa; z=F.set_index(['gi','r']).index.map(nc)>=2; eu=np.array([cont[r]=='EUROPE' for r in RG])
J={'last 23 My, main':(base(N23),),'last 23 My, clustered by region':(base(N23),('f','su','nd','cd'),'r'),'66 My':(base(Fall),),'only older than 23 My':(base(Fall&~N23).query('f>=0'),),'last 5.3 My':(base(mkF(F[F.max_ma<=5.4])),),'without Europe':(base(N23,regs=RG[~eu]),),'Europe only':(base(N23,regs=RG[eu]),),'>=500 km from living range':(base(N23,mind=500),),'>=1000 km':(base(N23,mind=1000),),'2+ collections':(base(mkF(F[z&(F.max_ma<=23.1)])),),'family agrees':(base(mkF(F[F.famok&(F.max_ma<=23.1)])),),'woody genera':(base(N23,wood>=.8),),'other genera':(base(N23,wood<.8),),'suitable area >=1000 km2':(base(N23).query('su>=0.6931'),),'unsuitable':(base(N23).query('su<0.6931'),),'regions with >=20 collections':(base(N23,regs=np.flatnonzero(ncol>=20)),)}
with ThreadPoolExecutor(4) as ex: res=dict(zip(J,ex.map(lambda k:fe(*J[k]),J)))
for k,v in res.items(): print(f'{k:36s}',v)
# placebo: same number of fossil regions, drawn within genus from non-native regions weighted by climate suitability and collections
d=base(N23); rg3=np.random.default_rng(8); pw=(ncol[d.r]*(1+d.su.values)); out=[]
def plc(s):
    r_=np.random.default_rng(s); q=d.copy(); q['k']=np.log(r_.random(len(q)))/pw; q['rk']=q.groupby('g').k.rank(ascending=False); q['f']=(q.rk<=q.groupby('g').f.transform('sum')).astype(float); return fe(q,('f','su','nd','cd'))[3]['f'][0]
with ThreadPoolExecutor(4) as ex: out=list(ex.map(plc,range(40)))
print('placebo OR median, 95% range',np.median(out).round(2),np.percentile(out,[2.5,97.5]).round(2),'max',max(out))
print(round(time.time()-t0))

# ── cell 55 · failed — kept as far as the statement that failed, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:

    t0=time.time(); import glob
    def rdg(f):
        t=pq.read_table(f,filters=[('species','in',['Davidia involucrata'])],columns=['species','cell','typ','n']); return t.to_pandas()
    fs=sorted(glob.glob(W+'gbif/*.parquet'))
    with ThreadPoolExecutor(4) as ex: DV=pd.concat(list(ex.map(rdg,fs))).groupby(['cell','typ']).n.sum().reset_index()
    DV['r']=Rf[DV.cell]; DV=DV[lg[DV.cell]]; gD,gA=ga['Davidia'],ga['Ancistrocladus']; DV['nat']=NATB[gD][DV.r]
    print('Davidia cells native',DV[DV.nat].cell.nunique(),'elsewhere',DV[~DV.nat].cell.nunique()); print(DV[~DV.nat].drop_duplicates('cell').r.map(lambda a:Lname.get(codes[a-1],codes[a-1])).value_counts().head(25).to_dict())
    for g,nm in [(gD,'Davidia'),(gA,'Ancistrocladus')]:
        k=list(ug).index(g); c=np.unique(oc[ui[k]:ui[k]+un[k]]); print(nm,'native cells',len(c),'envelope',dict(zip(VV,env[g].T.round(1).tolist())))
except Exception:
    __import__("builtins").print("cell 55 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 56 · failed — kept as far as the statement that failed, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:

    t0=time.time(); dn=np.unique(DV[DV.nat].cell); env[gD]=np.nanquantile(GV[:,dn],[.025,.975],axis=1); k=list(ug).index(gA); an=np.unique(oc[ui[k]:ui[k]+un[k]])
    for nm,g,c in (('Davidia',gD,dn),('Ancistrocladus',gA,an)): print(nm,'native cells',len(c),'envelope',dict(zip(VV,env[g].T.round(1).tolist())))
    gur=int((90-27.523)*12)*4320+int((72.523+180)*12); print('Gurha today',dict(zip(VV,GV[:,gur].round(1))),Lname.get(codes[Rf[gur]-1]))
    q=env[gD]; e_=np.unique(DV[~DV.nat].cell); v=GV[:,e_]; ins=(v>=q[0][:,None])&(v<=q[1][:,None]); print('non-native Davidia cells inside native envelope',ins.all(0).mean().round(3),'per variable',dict(zip(VV,ins.mean(1).round(2))),'medians',np.median(v,1).round(1),'5-95%',np.percentile(v,[5,95],axis=1).round(1).tolist())
    suitm={g:((CGV>=env[g][0][:,None])&(CGV<=env[g][1][:,None])).all(0) for g in (gD,gA)}
    for g,nm in ((gD,'Davidia'),(gA,'Ancistrocladus')): x=np.bincount(rg_[suitm[g]],weights=area[suitm[g]],minlength=nR); print(nm,'suitable km2 native',int(x[NATB[g]].sum()),'non-native',int(x[~NATB[g]].sum()),sorted([(int(x[a]),Lname.get(codes[a-1])) for a in range(1,nR) if x[a]>1000 and not NATB[g][a]],reverse=True)[:16])
    sites=[('Gurha, Rajasthan','D. indica','early Eocene',27.523,72.523),('Drumheller, Alberta','Davidia sp.','Late Cretaceous',51.46,-112.71),('SE Montana','D. antiqua','Paleocene',45.8,-106.0),('Almont, North Dakota','D. antiqua','Paleocene',46.73,-101.50),('Black Buttes, Wyoming','D. antiqua','Paleocene',41.55,-108.70),('Amur region, Russia','D. antiqua','Paleocene',49.4,130.0),('Republic, Washington','Tsukada davidiifolia','early Eocene',48.65,-118.74),('Post, Oregon','Davidia sp.','late Eocene',44.16,-120.49),('Nezhino, Primorye','D. nezhinoensis','Miocene',43.5,131.8),('Gunma, Honshu','D. kabutoiwana','Pliocene',36.25,138.75),('Gifu, Honshu','D. involucrata','Pleistocene',35.35,137.1),('Niigata, Honshu','Davidia sp.','Plio-Pleistocene',37.2,138.8)]
    DS=pd.DataFrame(sites,columns=['locality','taxon','age','lat','lon']); ce=cg[T_.query(xyz(DS.lat.values,DS.lon.values))[1]]; q2=np.quantile(GV[:,np.unique(DV.cell)],[.025,.975],axis=1)
    inn=lambda c,Q:((GV[:,c]>=Q[0][:,None])&(GV[:,c]<=Q[1][:,None])).all(0)
    DS['inside_native_climate']=inn(ce,q); DS['inside_native_plus_planted_climate']=inn(ce,q2); DS['nearest_modern_nonnative_record_km']=cKDTree(xyz(clat(e_),clon(e_))).query(xyz(DS.lat.values,DS.lon.values))[0].round(0)
    for j,vv in enumerate(['annual_temp_C','warmest_month_C','coldest_month_C','annual_rain_mm','driest_quarter_mm']): DS[vv]=GV[j,ce].round(1)
    print(DS.to_string()); DS.to_csv('davidia_fossil_sites_climate.csv',index=False)
    e=F[(F.nregb<=10)&(F.nregb>0)]; tb=e.groupby('g').agg(family=('family',lambda v:v[v!=''].mode().iloc[0] if (v!='').any() else ''),living_species=('nsp','first'),living_regions=('nregb','first'),fossil_collections=('collection_no','nunique'),beyond_500km=('out','any'),another_continent=('outc','any'),youngest_beyond_My=('min_ma',lambda v:v[e.loc[v.index,'out']].min()),farthest_km=('dliv','max'),fossil_continents=('cont',lambda v:', '.join(sorted(set(v))))).reset_index(); tb['living_home']=[max(sorted(set(cont[NATB[ga[g]]])),key=list(cont[NATB[ga[g]]]).count) for g in tb.g]; tb['lost_sites_suitable_now']=tb.g.map(s.assign(g=Ga[s.gi]).groupby('g').suit.mean()).round(2); tb.round(2).sort_values('fossil_collections',ascending=False).to_csv('restricted_genera_past_ranges.csv',index=False); print(tb[tb.lost_sites_suitable_now>0][['g','lost_sites_suitable_now','youngest_beyond_My']].to_string()); hh=tb.groupby('living_home')[['beyond_500km','another_continent']].agg(['size','sum']); print(hh.to_string())
except Exception:
    __import__("builtins").print("cell 56 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 57 · succeeded ────────────────────────────────────────────

F=F.reset_index(drop=True); e=F[(F.nregb<=10)&(F.nregb>0)]; yo=e[e.out].groupby('g').min_ma.min()
tb=e.groupby('g').agg(family=('family',lambda v:v[v!=''].mode().iloc[0] if (v!='').any() else ''),living_species=('nsp','first'),living_regions=('nregb','first'),fossil_collections=('collection_no','nunique'),beyond_500km=('out','any'),another_continent=('outc','any'),farthest_km=('dliv','max'),fossil_continents=('cont',lambda v:', '.join(sorted(set(v))))).reset_index(); tb['youngest_beyond_My']=tb.g.map(yo)
def hm(g): x=list(cont[NATB[ga[g]]]); return max(sorted(set(x)),key=x.count)
tb['living_home']=tb.g.map(hm); tb['lost_sites_suitable_now']=tb.g.map(s.assign(g=Ga[s.gi]).groupby('g').suit.mean()).round(2)
tb.rename(columns={'g':'genus'}).round(2).sort_values('fossil_collections',ascending=False).to_csv('restricted_genera_past_ranges.csv',index=False); print(tb[tb.lost_sites_suitable_now>0][['g','lost_sites_suitable_now','youngest_beyond_My']].to_string()); print(tb.groupby('living_home')[['beyond_500km','another_continent']].agg(['size','sum']).to_string())
bb=tb[tb.beyond_500km]; print(bb.youngest_beyond_My.describe().round(1).to_dict(),'after 5.33',(bb.youngest_beyond_My<5.33).sum()); print('Asian',sorted(bb[bb.living_home=='Asia'].g),'last fossil beyond, Asian median',bb[bb.living_home=='Asia'].youngest_beyond_My.median())
le=e[e.out]; X=GV[:,le.cell.values].T; ok_=[g in env for g in le.gi]; le=le[ok_]; X=X[ok_]; fl=np.stack([np.r_[x<env[g][0],x>env[g][1]] for x,g in zip(X,le.gi)]); d=pd.DataFrame(fl,columns=[f'{v} {w}' for w in ('below','above') for v in VV]); d['gi']=le.gi.values; print('share of lost records outside, genus mean',d.groupby('gi').mean().mean().round(2).to_dict())
# do home continents differ because of sampling? logistic with log collections
import statsmodels.api as sm
X=np.c_[np.ones(len(tb)),(tb.living_home=='Asia'),np.log2(tb.fossil_collections)].astype(float); m=sm.GLM(tb.beyond_500km.astype(float).values,X,family=sm.families.Binomial()).fit(cov_type='HC1'); print('Asia vs rest OR, per doubling of collections OR',np.exp(np.c_[m.params,m.conf_int()])[1:].round(2).tolist())
import itertools
def ci(k,n): from scipy.stats import beta; return (0 if k==0 else beta.ppf(.025,k,n-k+1)),(1 if k==n else beta.ppf(.975,k+1,n-k))
HH=tb.groupby('living_home').agg(n=('g','size'),k=('beyond_500km','sum'),c=('another_continent','sum')); HH.loc['ALL']=HH.sum(); print({h:(int(r.n),int(r.k),np.round(ci(int(r.k),int(r.n)),2).tolist(),int(r.c),np.round(ci(int(r.c),int(r.n)),2).tolist()) for h,r in HH.iterrows()})
pd.DataFrame([dict(test=k,genera=v[0],pairs=v[1],fossil_pairs=v[2],odds_ratio=v[3]['f'][0],lo=v[3]['f'][1],hi=v[3]['f'][2]) for k,v in res.items()]).to_csv('reestablishment_tests.csv',index=False)
yy=pd.read_csv('narrow_species_no_borders.csv'); print(yy.head(3).to_string(),len(yy))

# ── cell 58 · succeeded ────────────────────────────────────────────

def hm2(g): x=list(cont[NAT[ga[g]]]) or list(cont[NATB[ga[g]]]); return max(sorted(set(x)),key=x.count)
tb['living_home']=tb.g.map(hm2); X=np.c_[np.ones(len(tb)),(tb.living_home=='Asia'),np.log2(tb.fossil_collections)].astype(float); m=sm.GLM(tb.beyond_500km.astype(float).values,X,family=sm.families.Binomial()).fit(cov_type='HC1'); print('Asia vs rest OR, doubling OR',np.exp(np.c_[m.params,m.conf_int()])[1:].round(2).tolist())
from scipy.stats import beta
HH=tb.groupby('living_home').agg(n=('g','size'),k=('beyond_500km','sum'),c=('another_continent','sum')); HH.loc['ALL']=HH.sum(); print({h:(int(r.n),int(r.k),np.round(ci(int(r.k),int(r.n)),2).tolist(),int(r.c)) for h,r in HH.iterrows()}); print(tb[(tb.living_home=='Asia')&tb.beyond_500km].g.tolist(), 'median last',tb[(tb.living_home=='Asia')&tb.beyond_500km].youngest_beyond_My.median())
tb.rename(columns={'g':'genus'}).round(2).sort_values('fossil_collections',ascending=False).to_csv('restricted_genera_past_ranges.csv',index=False)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D; from matplotlib.patches import Patch
exec(open('plot_style.py').read())
apply_figure_style(sizes=(9,8,7)); ext_=[-180,180,-90,90]; land2=(R>0)[::4,::4]
def ras(m): a=np.zeros(2160*4320,'uint8'); a[cg[m]]=1; a=a.reshape(2160,4320); b=a.reshape(540,4,1080,4).max((1,3)); return b
fig,ax=plt.subplots(2,1,figsize=(7.2,6.6)); fig.subplots_adjust(left=.02,right=.98,top=.95,bottom=.09,hspace=.24)
from matplotlib.colors import ListedColormap
for a,g,nm in ((ax[0],gD,'Davidia'),(ax[1],gA,'Ancistrocladus')):
    a.imshow(np.where(land2,1,np.nan),extent=ext_,cmap=ListedColormap(['#E9E9E6']),interpolation='nearest',aspect='auto'); mm=ras(suitm[g]).astype(float); mm[mm==0]=np.nan; a.imshow(mm,extent=ext_,cmap=ListedColormap(['#F0C36D']),interpolation='nearest',aspect='auto')
    c=dn if g==gD else an; a.scatter(clon(c),clat(c),s=5,color='#1B6E53',lw=0,zorder=3)
    if g==gD: a.scatter(clon(e_),clat(e_),s=9,facecolor='none',edgecolor='#5B3E96',lw=.6,marker='s',zorder=3)
    fs_=DS if g==gD else pd.DataFrame({'lat':[27.523,27.777],'lon':[72.523,82.817]}); a.scatter(fs_.lon,fs_.lat,s=48,marker='^',color='#C2331F',edgecolor='white',lw=.6,zorder=5)
    a.set_ylim(-58,78); a.set_xlim(-170,180); a.set_xticks([]); a.set_yticks([]); set_frame(a,'none')
    a.annotate('Gurha',(72.5,27.5),(56,8 if g==gD else 40),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=4),zorder=6)
ax[1].annotate('Surai Khola',(82.8,27.8),(98,47),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=4),zorder=6)
ax[0].set_title('Davidia',style='italic'); ax[1].set_title('Ancistrocladus',style='italic'); panel_letter(ax[0],'a',dx=0,dy=1.02); panel_letter(ax[1],'b',dx=0,dy=1.02); [a.title.set_position((.04,1)) for a in ax]
[a.set_title(t,loc='left',style='italic',x=.035) or a.set_title('') for a,t in ()]
fig.legend(handles=[Line2D([],[],marker='^',ls='',color='#C2331F',ms=7,label='Fossil site'),Line2D([],[],marker='o',ls='',color='#1B6E53',ms=4,label='Native today'),Line2D([],[],marker='s',ls='',mfc='none',color='#5B3E96',ms=5,label='Recorded outside native range (Davidia)'),Patch(color='#F0C36D',label='Climate like the native range')],loc='lower center',ncols=4,frameon=False)
# Shows: Past, present and suitable areas: two world maps, Davidia and Ancistrocladus. Neither fossil locality in Rajasthan has a climate today like that of the living native range.
# Methods:
# 1. Native cells are open occurrence records of about 9 km cells inside each genus's native regions.
# 2. Records of Davidia outside its native regions are shown apart; most are likely to be planted trees.
# 3. Suitable cells fall within the middle 95% of native values for five temperature and rainfall variables.
# 4. Fossil sites come from the group's two papers, with one Nepal leaf record from the Paleobiology Database; places other than Gurha are approximate for Davidia.
# 5. Cells are enlarged for display.
fig.savefig('davidia_ancistrocladus_maps.png'); check_figure(fig,'davidia_ancistrocladus_maps.png',final_width_in=7.2,min_pt=7); plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.5),gridspec_kw={'width_ratios':[1,1.05]},layout='constrained')
lab={'ALL':'All','Asia':'Asia','SOUTHERN AMERICA':'Southern America','PACIFIC':'Pacific islands','NORTHERN AMERICA':'Northern America','AUSTRALASIA':'Australasia'}; order_=['ALL']+[h for h in HH.drop('ALL').assign(p=lambda d:d.k/d.n).sort_values('p',ascending=False).index if h in lab]; a=ax[0]
for i,h in enumerate(order_):
    r=HH.loc[h]; lo,hi=ci(int(r.k),int(r.n)); a.plot([lo*100,hi*100],[i,i],color='#1F6E8C',lw=1.4); a.plot(r.k/r.n*100,i,'o',color='#1F6E8C',ms=6)
a.set_yticks(range(len(order_)),[f'{lab[h]} ({int(HH.loc[h].k)}/{int(HH.loc[h].n)})' for h in order_]); a.invert_yaxis(); a.set_xlim(0,100); a.set_xlabel('Genera with fossils >500 km beyond\ntheir living range (%)'); a.grid(axis='x',lw=.4,color='#ddd'); a.set_axisbelow(True)
b=ax[1]; T=[('last 23 My, main','Fossils of last 23 My'),('without Europe','  without Europe'),('regions with >=20 collections','  well-sampled regions'),('2+ collections','  2+ collections'),('>=500 km from living range','  >500 km from living range'),('last 5.3 My','Fossils of last 5.3 My'),('only older than 23 My','Fossils older than 23 My only')]
for i,(k_,l) in enumerate(T): v=res[k_][3]['f']; b.plot(v[1:],[i,i],color='#A0522D',lw=1.4); b.plot(v[0],i,'o',color='#A0522D',ms=6)
b.axvline(1,color='#888',lw=.8,ls='--',zorder=0); pl=np.percentile(out,[2.5,97.5]); b.plot(pl,[len(T)]*2,color='#8a8a8a',lw=1.4); b.plot(np.median(out),len(T),'s',color='#8a8a8a',ms=5)
b.set_yticks(range(len(T)+1),[l.strip() for _,l in T]+['Random regions (control)']); b.invert_yaxis(); b.set_xscale('log'); b.set_xticks([.5,1,2,4],['0.5','1','2','4']); b.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); b.set_xlabel('Odds of being naturalised where the genus\nonce lived, relative to elsewhere'); panel_letter(ax[0],'a',dx=-.62); panel_letter(ax[1],'b',dx=-.62)
# Shows: Past ranges: two dot plots. Of 126 genera confined to small areas, 58 have fossils over 500 km away. Genera are more often naturalised where they lived in the last 23 million years (odds ratio 2.02).
# Methods:
# 1. Took secure genus records of the last 66 million years from the Paleobiology Database.
# 2. Left panel uses genera native today to ten or fewer botanical regions; bars are exact 95% binomial intervals.
# 3. Africa, with two genera and no fossils beyond 500 km, is counted in All but not drawn.
# 4. Right panel compares regions within each genus, allowing for the region, suitable area, climate difference and distance to the living range.
# 5. Bars at right are 95% intervals clustered by genus; the control redraws fossil regions at random 40 times, favouring suitable, well-sampled regions.
fig.savefig('past_ranges_and_return.png'); check_figure(fig,'past_ranges_and_return.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 59 · succeeded ────────────────────────────────────────────

fig.set_size_inches(6.75,3.4)
# Shows: Past ranges: two dot plots. Of 126 genera confined to small areas, 58 have fossils over 500 km away. Genera are more often naturalised where they lived in the last 23 million years (odds ratio 2.02).
# Changed: slightly narrower, so that the text is large enough at page width.
# Methods:
# 1. Took secure genus records of the last 66 million years from the Paleobiology Database.
# 2. Left panel uses genera native today to ten or fewer botanical regions; bars are exact 95% binomial intervals.
# 3. Africa, with one genus and no fossils beyond 500 km, is counted in All but not drawn.
# 4. Right panel compares regions within each genus, allowing for the region, suitable area, climate difference and distance to the living range.
# 5. Bars at right are 95% intervals clustered by genus; the control redraws fossil regions at random 40 times, favouring suitable, well-sampled regions.
fig.savefig('past_ranges_and_return.png'); check_figure(fig,'past_ranges_and_return.png',final_width_in=7.2,min_pt=7); plt.close(fig)
f2,ax=plt.subplots(2,1,figsize=(7.1,6.4)); f2.subplots_adjust(left=.01,right=.99,top=.95,bottom=.08,hspace=.14)
for a,g,nm,L_ in ((ax[0],gD,'Davidia','a'),(ax[1],gA,'Ancistrocladus','b')):
    a.imshow(np.where(land2,1,np.nan),extent=ext_,cmap=ListedColormap(['#E9E9E6']),interpolation='nearest',aspect='auto'); mm=ras(suitm[g]).astype(float); mm[mm==0]=np.nan; a.imshow(mm,extent=ext_,cmap=ListedColormap(['#F0C36D']),interpolation='nearest',aspect='auto')
    c=dn if g==gD else an; a.scatter(clon(c),clat(c),s=5,color='#1B6E53',lw=0,zorder=3)
    if g==gD: a.scatter(clon(e_),clat(e_),s=9,facecolor='none',edgecolor='#5B3E96',lw=.6,marker='s',zorder=3)
    fs_=DS if g==gD else pd.DataFrame({'lat':[27.523,27.777],'lon':[72.523,82.817]}); a.scatter(fs_.lon,fs_.lat,s=48,marker='^',color='#C2331F',edgecolor='white',lw=.6,zorder=5)
    a.set_ylim(-58,78); a.set_xlim(-172,182); a.set_xticks([]); a.set_yticks([]); set_frame(a,'none'); a.text(.035,1.03,nm,style='italic',fontsize=9,transform=a.transAxes); a.text(0,1.03,L_,weight='bold',fontsize=10,transform=a.transAxes)
    a.annotate('Gurha',(72.5,27.5),(56,8 if g==gD else 40),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=4),zorder=6)
ax[1].annotate('Surai Khola',(82.8,27.8),(98,47),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=4),zorder=6)
f2.legend(handles=[Line2D([],[],marker='^',ls='',color='#C2331F',ms=7,label='Fossil site'),Line2D([],[],marker='o',ls='',color='#1B6E53',ms=4,label='Native today'),Line2D([],[],marker='s',ls='',mfc='none',color='#5B3E96',ms=5,label='Recorded elsewhere (Davidia)'),Patch(color='#F0C36D',label='Climate like the native range')],loc='lower center',ncols=4,frameon=False)
# Shows: Past, present and suitable areas: two world maps, Davidia and Ancistrocladus. The Rajasthan fossil site, Gurha, has a climate today unlike the living native range of either genus.
# Changed: titles no longer overlap the panel letters.
# Methods:
# 1. Native cells are open occurrence records of about 9 km cells inside each genus's native regions.
# 2. Records of Davidia outside its native regions are shown apart; many are likely to be planted trees.
# 3. Suitable cells fall within the middle 95% of native values for five temperature and rainfall variables.
# 4. Fossil sites come from the group's two papers, with one Nepal record from the Paleobiology Database; places other than Gurha are approximate for Davidia.
# 5. Cells are enlarged for display.
f2.savefig('davidia_ancistrocladus_maps.png'); check_figure(f2,'davidia_ancistrocladus_maps.png',final_width_in=7.2,min_pt=7); plt.close(f2)
v=GV[:,gur]; print('Gurha in Ancistrocladus envelope',[(VV[j],bool(env[gA][0][j]<=v[j]<=env[gA][1][j])) for j in range(5)],'Davidia',[(VV[j],bool(env[gD][0][j]<=v[j]<=env[gD][1][j])) for j in range(5)])
sk=int((90-27.777)*12)*4320+int((82.817+180)*12); print('Surai Khola',GV[:,sk].round(1),Lname.get(codes[Rf[sk]-1]),NATB[gA][Rf[sk]])
print('cells in Oregon/Washington/BC/Japan', DV[(~DV.nat)].groupby(DV.r.map(lambda a:Lname.get(codes[a-1]))).cell.nunique().reindex(['Oregon','Washington','British Columbia','Japan']).to_dict())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A B CG D DV EFF F G GV Ga H L1 LM LMf Lname M N N2 None P Q R Rf S_ T V VV W X XG Z _ a a1 a2 aa an ar area b bs bx by c c1 c_ cc cc_ cg cid cl clat cls cn codes con cont d dd dn e e_ effg enumerate ex f f_ far fig g g_ gen h hc hi hi_ home i i_ idx ins ix j k k_ keepg kk la_ lab land len lm lmg lo lo_ m main match mm n nar near nme o o_ oa oc occ ok on one os_ out p pw q q_ r range rb rdg reg rows rr rr_ s s2 s_ sea sh sj sp_i sp_n sp_u sq st t t0 t_ th top tr typ u us v w w_ x xyz z", back=0)

# ── cell 60 · succeeded ────────────────────────────────────────────

import pandas as pd,numpy as np,os,time
W=os.environ['WORK_DIR']+'/.cache/'; D='downloads/'
t0=time.time()
B=pd.read_parquet(W+'borderless.parquet'); print(B.head().to_string(),len(B),B.columns.tolist())
F=pd.read_pickle(W+'fossils66.pkl'); print(F.columns.tolist())
for f in ['relict.npz','iceage.npz','fossilgen.npz','barrier.npz']:
    z=np.load(W+f,allow_pickle=True); print(f,{k:z[k].shape for k in z.files})
G=np.load(W+'grids.npz'); print({k:G[k].shape for k in G.files})
import pyarrow.parquet as pq; print(pq.read_schema(W+'occ.parquet'))
S_=pd.read_pickle(W+'species.pkl'); print(S_.columns.tolist(),len(S_)); print(time.time()-t0)

# ── cell 61 · succeeded ────────────────────────────────────────────

from concurrent.futures import ThreadPoolExecutor
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
t0=time.time(); R=G['R']; Rf=R.ravel(); codes=G['codes']; VV=['b1','b5','b6','b12','b17']; GVd={v:G[v].ravel() for v in VV}; GV=np.stack([GVd[v] for v in VV])
land=np.isfinite(GV).all(0).reshape(2160,4320)&(R>0); LM,_=ndi.label(land,structure=np.ones((3,3)))
for r in range(2160):
    a,b=LM[r,0],LM[r,-1]
    if a and b and a!=b: LM[LM==b]=a
LMf=LM.ravel().astype('int32'); cg=np.flatnonzero(land.ravel()); CG=GV[:,cg].astype('float32')
def xyz(c): la_=np.radians(90-(c//4320+.5)/12); lo_=np.radians((c%4320+.5)/12-180); return (6371*np.c_[np.cos(la_)*np.cos(lo_),np.cos(la_)*np.sin(lo_),np.sin(la_)]).astype('float32')
XG=xyz(cg); lmg=LMf[cg]; clat=lambda c:90-(c//4320+.5)/12; area=(np.cos(np.radians(clat(cg)))*(6371*np.pi/180/12)**2).astype('float32')
o=pq.read_table(W+'occ.parquet',columns=['s','cell'],filters=[('st','==',1)]); os_=o['s'].to_numpy(); oc=o['cell'].to_numpy(); del o
ok=land.ravel()[oc]; os_=os_[ok]; oc=oc[ok]; k=np.argsort(os_,kind='stable'); os_=os_[k]; oc=oc[k]
sp_u,sp_i,sp_n=np.unique(os_,return_index=True,return_counts=True); nar=np.searchsorted(sp_u,B.s.values); print('match',(sp_u[nar]==B.s.values).all(),(sp_n[nar]==B.n.values).mean(),round(time.time()-t0))
oa=pq.read_table(W+'occ.parquet',columns=['cell'])['cell'].to_numpy(); sq=lambda c:((c//4320)//12)*360+(c%4320)//12; EFF=np.bincount(sq(oa),minlength=180*360); del oa; effg=EFF[sq(cg)]
def one(j,lo=.025,hi=.975,surv=0,mah=False,sub=None,ret=False):
    X,CGx,cgx,ar,lm=sub if sub else (XG,CG,cg,area,lmg)
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; v=GV[:,c]; q=np.quantile(v,[lo,hi],axis=1); m=np.ones(len(cgx),bool) if not surv else effg>=surv
    for h in range(5): m&=(CGx[h]>=q[0,h])&(CGx[h]<=q[1,h])
    g=np.flatnonzero(m)
    if mah and len(g):
        # also inside the ellipsoid that holds 95% of native cells, so that unusual combinations are excluded
        t=lambda z:np.stack([z[0],z[1],z[2],np.log1p(np.maximum(z[3],0)),np.log1p(np.maximum(z[4],0))]); V=t(v); mu=V.mean(1); P=np.linalg.pinv(np.cov(V)+np.diag([.01,.01,.01,1e-4,1e-4])); dd=lambda Z:np.einsum('ij,ik,kj->j',Z-mu[:,None],P,Z-mu[:,None]); g=g[dd(t(CGx[:,g]))<=np.quantile(dd(V),.95)]
    b=np.unique(((c//4320)//6)*10000+(c%4320)//6,return_index=True)[1]; b=b if len(b)<=60 else np.random.default_rng(1).choice(b,60,replace=False); p=xyz(c[b]); lab,n=np.unique(LMf[c],return_counts=True); hl=lab[n>=.05*n.sum()]
    d=np.sqrt(np.maximum(2*6371.**2-2*(X[g]@p.T).max(1),0)) if len(g) else np.zeros(0); out=d>200; same=np.isin(lm[g],hl); A=ar[g]
    if ret: return g[out]
    return A[out&same&(d<=1000)].sum(),A[out&same&(d>1000)].sum(),A[out&~same].sum()
def cl(M,T=1e4): return np.select([M[:,0]>=T,M[:,2]>=T,M[:,1]>=T],['near','sea','far'],'bound')
def sh(x): return pd.Series(x).value_counts(normalize=True).reindex(['bound','sea','far','near']).fillna(0).round(3).to_dict()
r=np.random.default_rng(5); sj=r.choice(nar,4000,replace=False); ST={}
for nme,kw in [('main',{}),('middle 90%',dict(lo=.05,hi=.95)),('full range',dict(lo=0,hi=1)),('box + ellipsoid',dict(mah=True)),('surveyed land only',dict(surv=500))]:
    with ThreadPoolExecutor(4) as ex: M=np.array(list(ex.map(lambda j:one(j,**kw),sj,chunksize=50)))
    ST[nme]=M; print(nme,sh(cl(M)),round(time.time()-t0),flush=True)
np.savez(W+'sens.npz',sj=sj,**{k.replace(' ','_'):v for k,v in ST.items()})
B['cls']=cl(B[['near','far','sea']].values)
for lo_,hi_ in [(10,20),(20,50),(50,1e9)]: q=B[(B.n>=lo_)&(B.n<hi_)]; print('cells',lo_,hi_,len(q),sh(q.cls))
# counts on a 10-minute grid: species whose climate occurs there, more than 200 km from any native record
s2=np.flatnonzero(((cg//4320)%2==0)&((cg%4320)%2==0)); sub=(XG[s2],CG[:,s2],cg[s2],area[s2],lmg[s2]); from threading import get_ident; ACC={}
def add(j):
    g=one(j,sub=sub,ret=True); a=ACC.setdefault(get_ident(),np.zeros(len(s2),'int32')); a[g]+=1
with ThreadPoolExecutor(4) as ex: list(ex.map(add,nar,chunksize=100))
unf=sum(ACC.values()); np.savez(W+'unfilled.npz',cell=cg[s2],n=unf); print('unfilled quantiles',np.quantile(unf,[.05,.5,.9,.99,1]),round(time.time()-t0))

# ── cell 62 · succeeded ────────────────────────────────────────────

t0=time.time()
# inside counts, for the companion map
ACC2={}
def add2(j):
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; q=np.quantile(GV[:,c],[.025,.975],axis=1); X,CGx,cgx,ar,lm=sub; b=np.unique(((c//4320)//6)*10000+(c%4320)//6,return_index=True)[1]; b=b if len(b)<=60 else np.random.default_rng(1).choice(b,60,replace=False); p=xyz(c[b]); m=np.ones(len(cgx),bool)
    for h in range(5): m&=(CGx[h]>=q[0,h])&(CGx[h]<=q[1,h])
    g=np.flatnonzero(m); 
    if len(g): d2=2*6371.**2-2*(X[g]@p.T).max(1); ACC2.setdefault(get_ident(),np.zeros(len(s2),'int32'))[g[d2<=200.**2]]+=1
with ThreadPoolExecutor(4) as ex: list(ex.map(add2,nar,chunksize=100))
ins=sum(ACC2.values()); np.savez(W+'inside.npz',cell=cg[s2],n=ins); print('inside quantiles',np.quantile(ins,[.05,.5,.9,.99,1]),round(time.time()-t0),flush=True)
# null: same number and spacing of cells, new place on the same continent
dd=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['area_code_l3','continent','area']).dropna().drop_duplicates('area_code_l3').set_index('area_code_l3'); L1=dd.continent.to_dict(); Lname=dd.area.to_dict()
conts=np.array(['']+[L1.get(c,'') for c in codes]); cc=conts[Rf[cg]]; T=cKDTree(XG); idx={c:np.flatnonzero(cc==c) for c in np.unique(cc) if c}; pw={c:area[i]/area[i].sum() for c,i in idx.items()}
hc=pd.Series(conts[B.home_r.values],index=B.s.values)
def frame(u): e=np.cross([0,0,1.],u); e/=np.linalg.norm(e)+1e-12; return np.stack([e,np.cross(u,e),u])
def null(a):
    j,seed=a; rr=np.random.default_rng(seed); c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; p=xyz(c).astype(float)/6371; m=np.median(p,0); m=p[np.argmin(((p-m)**2).sum(1))]; loc=p@frame(m).T; k=hc.get(sp_u[j],'')
    if k not in idx: return None
    for _ in range(30):
        x=XG[rr.choice(idx[k],p=pw[k])].astype(float)/6371; th=rr.uniform(0,2*np.pi); Q=np.array([[np.cos(th),-np.sin(th),0],[np.sin(th),np.cos(th),0],[0,0,1]]); q=(loc@Q.T)@frame(x)*6371; d,i=T.query(q)
        if (d<=30).mean()>=.8: break
    else: return None
    cn=np.unique(cg[i[d<=30]]); v=GV[:,cn]; ql=np.quantile(v,[.025,.975],axis=1); mm=np.ones(len(cg),bool)
    for h in range(5): mm&=(CG[h]>=ql[0,h])&(CG[h]<=ql[1,h])
    g=np.flatnonzero(mm); b=np.unique(((cn//4320)//6)*10000+(cn%4320)//6,return_index=True)[1]; b=b if len(b)<=60 else rr.choice(b,60,replace=False); pp=xyz(cn[b]); lab,n=np.unique(LMf[cn],return_counts=True); hl=lab[n>=.05*n.sum()]; d=np.sqrt(np.maximum(2*6371.**2-2*(XG[g]@pp.T).max(1),0)); o_=d>200; s_=np.isin(lmg[g],hl); A=area[g]
    return [A[o_&s_&(d<=1000)].sum(),A[o_&s_&(d>1000)].sum(),A[o_&~s_].sum(),len(cn),*(ql[1]-ql[0])]
with ThreadPoolExecutor(4) as ex: N=list(ex.map(null,[(j,1000+i) for i,j in enumerate(sj)],chunksize=50))
okn=np.array([x is not None for x in N]); NM=np.array([x for x in N if x is not None]); obs=ST['main'][okn]; con=hc.reindex(sp_u[sj]).values[okn]; brd=np.array([np.subtract(*np.quantile(GV[:,oc[sp_i[j]:sp_i[j]+sp_n[j]]],[.975,.025],axis=1)) for j in sj])[okn]
np.savez(W+'null.npz',okn=okn,NM=NM,obs=obs,con=con.astype(str),brd=brd); print('placed',okn.sum(),'observed',sh(cl(obs)),'null',sh(cl(NM)))
eo=B.set_index('s').eco.reindex(sp_u[sj]).values[okn]; g_=pd.factorize(eo)[0]; a1=cl(obs)=='bound'; a2=cl(NM)=='bound'; rb=np.random.default_rng(3); bs=[]
for _ in range(1000): w=np.bincount(rb.integers(0,g_.max()+1,g_.max()+1),minlength=g_.max()+1)[g_]; bs.append((w*a1).sum()/w.sum()-(w*a2).sum()/w.sum())
print('difference bound obs-null',(a1.mean()-a2.mean()).round(3),np.percentile(bs,[2.5,97.5]).round(3)); print('climate breadth obs/null, median ratio',np.median(brd/np.maximum(NM[:,4:],1e-6),0).round(2),'suitable area outside, median km2 obs',np.median(obs.sum(1)),'null',np.median(NM[:,:3].sum(1)))
print(pd.DataFrame({'c':con,'o':a1,'n':a2}).groupby('c').agg(['mean','size']).round(3).to_string(),round(time.time()-t0))

# ── cell 63 · succeeded ────────────────────────────────────────────

import glob; t0=time.time()
def rdg(f): return pq.read_table(f,filters=[('species','in',['Davidia involucrata'])],columns=['species','cell','typ','n']).to_pandas()
with ThreadPoolExecutor(4) as ex: DV=pd.concat(list(ex.map(rdg,sorted(glob.glob(W+'gbif/*.parquet'))))).groupby('cell').n.sum().reset_index()
DV=DV[land.ravel()[DV.cell.values]]; DV['reg']=[Lname.get(codes[a-1],'') for a in Rf[DV.cell]]; nD=DV.reg.isin(['China South-Central','China Southeast']); print(DV.reg.value_counts().head(8).to_dict()); dn=np.unique(DV[nD].cell); e_=np.unique(DV[~nD].cell); print('Davidia native, other',len(dn),len(e_))
ai=np.flatnonzero((S_.genus=='Ancistrocladus').values); an=np.unique(oc[np.isin(os_,ai)]); print('Ancistrocladus',len(an))
envD=np.quantile(GV[:,dn],[.025,.975],axis=1); envA=np.quantile(GV[:,an],[.025,.975],axis=1); print(envD.round(1).tolist(),envA.round(1).tolist())
suitD=((CG>=envD[0][:,None])&(CG<=envD[1][:,None])).all(0); suitA=((CG>=envA[0][:,None])&(CG<=envA[1][:,None])).all(0); print(area[suitD].sum(),area[suitA].sum())
F=pd.read_pickle(W+'fossils66.pkl'); gen=S_.genus.values; Ga=np.array(sorted(set(gen))); Rg=F[(F.nregb<=10)&(F.nregb>0)]; print('restricted genera',Rg.g.nunique(),'beyond',Rg[Rg.out].g.nunique())
fo=Rg[Rg.out].copy(); ctr={}
dn2=pd.read_csv(D+'wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','area_code_l3','introduced','location_doubtful']); dn2=dn2[(dn2.introduced=='0')&(dn2.location_doubtful=='0')]; dn2['g']=dn2.plant_name_id.map(S_.genus); cid={c:i+1 for i,c in enumerate(codes)}
# centre of the living range: middle of native cells of the genus, on the sphere, taken on the most used landmass region
sgen=pd.Series(gen); keepg=set(fo.g); ix=np.flatnonzero(sgen.isin(keepg).values); m=np.isin(os_,ix); gg=sgen.values[os_[m]]; cc_=oc[m]
for g_ in np.unique(gg):
    c=np.unique(cc_[gg==g_]); rr_=Rf[c]; top=np.bincount(rr_).argmax(); p=xyz(c[rr_==top]).astype(float); u=p.mean(0); u/=np.linalg.norm(u); ctr[g_]=(np.degrees(np.arcsin(u[2])),np.degrees(np.arctan2(u[1],u[0])))
print('living centres',len(ctr),'of',len(keepg),[g for g in keepg if g not in ctr]); fo.to_pickle(W+'fo.pkl'); import pickle; pickle.dump(dict(dn=dn,e_=e_,an=an,envD=envD,envA=envA,ctr=ctr),open(W+'fig.pkl','wb')); print(round(time.time()-t0))

# ── cell 64 · succeeded ────────────────────────────────────────────

t0=time.time(); tf=lambda z:np.stack([z[0],z[1],z[2],np.log1p(np.maximum(z[3],0)),np.log1p(np.maximum(z[4],0))]); RD_=np.diag([.01,.01,.01,1e-4,1e-4])
def ell(v): V=tf(v); mu=V.mean(1)[:,None]; P=np.linalg.pinv(np.cov(V)+RD_); f=lambda Z:np.einsum('ij,ik,kj->j',tf(Z)-mu,P,tf(Z)-mu); return f,np.quantile(f(v),.95)
MS=np.load(W+'sens.npz')['box_+_ellipsoid'] if 'box_+_ellipsoid' in np.load(W+'sens.npz').files else ST['box + ellipsoid']
nn_=sp_n[sj]
for lo_,hi_ in [(10,20),(20,50),(50,200),(200,1e9)]: q=(nn_>=lo_)&(nn_<hi_); print('cells',lo_,hi_,q.sum(),'box bound',(cl(ST['main'])[q]=='bound').mean().round(3),'strict bound',(cl(MS)[q]=='bound').mean().round(3))
# held-back native records: fit on half of the cells (split by 1-degree squares), test on the rest
H=[]; rh=np.random.default_rng(9)
for j in sj[nn_>=20]:
    c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; s_=sq(c); us=np.unique(s_); 
    if len(us)<4: continue
    tr=np.isin(s_,rh.permutation(us)[:len(us)//2]); 
    if tr.sum()<10 or (~tr).sum()<5: continue
    v=GV[:,c[tr]]; w_=GV[:,c[~tr]]; ql=np.quantile(v,[.025,.975],axis=1); bx=((w_>=ql[0][:,None])&(w_<=ql[1][:,None])).all(0); f,t_=ell(v); H.append([tr.sum(),bx.mean(),(bx&(f(w_)<=t_)).mean(),(f(w_)<=t_).mean(),((w_>=v.min(1)[:,None])&(w_<=v.max(1)[:,None])).all(0).mean()])
H=np.array(H); print('held-back native cells kept: species',len(H),'box',H[:,1].mean().round(3),'box+ellipsoid',H[:,2].mean().round(3),'ellipsoid',H[:,3].mean().round(3),'full range',H[:,4].mean().round(3)); q=H[:,0]>=50; print('  trained on 50+ cells',q.sum(),H[q,1:].mean(0).round(3))
np.save(W+'holdout.npy',H)
def null2(a):
    # same placements as the first test (same seeds), strict definition
    j,seed=a; rr=np.random.default_rng(seed); c=oc[sp_i[j]:sp_i[j]+sp_n[j]]; p=xyz(c).astype(float)/6371; m=np.median(p,0); m=p[np.argmin(((p-m)**2).sum(1))]; loc=p@frame(m).T; k=hc.get(sp_u[j],'')
    if k not in idx: return None
    for _ in range(30):
        x=XG[rr.choice(idx[k],p=pw[k])].astype(float)/6371; th=rr.uniform(0,2*np.pi); Q=np.array([[np.cos(th),-np.sin(th),0],[np.sin(th),np.cos(th),0],[0,0,1]]); q=(loc@Q.T)@frame(x)*6371; d,i=T.query(q)
        if (d<=30).mean()>=.8: break
    else: return None
    cn=np.unique(cg[i[d<=30]]); 
    if len(cn)<8: return [np.nan]*3
    v=GV[:,cn]; ql=np.quantile(v,[.025,.975],axis=1); mm=np.ones(len(cg),bool)
    for h in range(5): mm&=(CG[h]>=ql[0,h])&(CG[h]<=ql[1,h])
    g=np.flatnonzero(mm); f,t_=ell(v); g=g[f(CG[:,g])<=t_] if len(g) else g; b=np.unique(((cn//4320)//6)*10000+(cn%4320)//6,return_index=True)[1]; b=b if len(b)<=60 else rr.choice(b,60,replace=False); pp=xyz(cn[b]); lab,n=np.unique(LMf[cn],return_counts=True); hl=lab[n>=.05*n.sum()]; d=np.sqrt(np.maximum(2*6371.**2-2*(XG[g]@pp.T).max(1),0)) if len(g) else np.zeros(0); o_=d>200; s_=np.isin(lmg[g],hl); A=area[g]
    return [A[o_&s_&(d<=1000)].sum(),A[o_&s_&(d>1000)].sum(),A[o_&~s_].sum()]
with ThreadPoolExecutor(4) as ex: N2=list(ex.map(null2,[(j,1000+i) for i,j in enumerate(sj)],chunksize=50))
NM2=np.array([x if x is not None else [np.nan]*3 for x in N2]); k2=np.isfinite(NM2[:,0])&okn; print('strict: observed',sh(cl(MS[k2])),'random',sh(cl(NM2[k2])),k2.sum()); np.savez(W+'null2.npz',NM2=NM2,k2=k2,MS=MS)
eo2=B.set_index('s').eco.reindex(sp_u[sj]).values
def dif(a1,a2,g):
    g_=pd.factorize(g)[0]; rb=np.random.default_rng(3); bs=[]
    for _ in range(1000): w=np.bincount(rb.integers(0,g_.max()+1,g_.max()+1),minlength=g_.max()+1)[g_]; bs.append([(w*a1).sum()/w.sum(),(w*a2).sum()/w.sum(),(w*a1).sum()/w.sum()-(w*a2).sum()/w.sum()])
    return np.r_[a1.mean(),a2.mean(),a1.mean()-a2.mean()].round(3),np.percentile(bs,[2.5,97.5],0).round(3).tolist()
full=np.full((len(sj),3),np.nan); full[okn]=NM[:,:3]
for nme,ob,nu,kk in [('box',ST['main'],full,okn),('strict',MS,NM2,k2)]:
    for c_ in ['bound','sea','near']: print(nme,c_,dif(cl(ob[kk])==c_,cl(nu[kk])==c_,eo2[kk]))
print(round(time.time()-t0))

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=64, names="A A1 A2 C G None R W _ al apply_figure_style ax ee fig frame g i l la land lat len lo n nm o off ok one r range rb s src t u w x x1 y y1 z", back=0)

# ── cell 65 · succeeded ────────────────────────────────────────────

import os
W=os.environ['WORK_DIR']+'/.cache/'
src='''
# Shared helpers for the paper's figures: Equal Earth maps (Savric et al. formula) and one palette
import os,json,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm,LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,PathPatch
from scipy import ndimage as ndi
W=os.environ['WORK_DIR']+'/.cache/'
A1,A2,A3,A4=1.340264,-0.081106,0.000893,0.003796; M_=np.sqrt(3)/2; LON0=11.
def ee(lon,lat):
    lon=(np.asarray(lon,float)-LON0+180)%360-180; t=np.arcsin(M_*np.sin(np.radians(lat))); t2=t*t; t6=t2**3
    return np.radians(lon)*np.cos(t)/(M_*(A1+3*A2*t2+t6*(7*A3+9*A4*t2))), t*(A1+A2*t2+t6*(A3+A4*t2))
YMIN,YMAX=ee(0,-56.5)[1],ee(0,80)[1]; XMAX=ee(LON0+179.999,0)[0]
def _inv(px):
    ny=int(px*(YMAX-YMIN)/(2*XMAX)); x,y=np.meshgrid((np.arange(px)+.5)/px*2*XMAX-XMAX,YMAX-(np.arange(ny)+.5)/ny*(YMAX-YMIN)); t=y/A1
    for _ in range(12):
        t2=t*t; t6=t2**3; t=t-(t*(A1+A2*t2+t6*(A3+A4*t2))-y)/(A1+3*A2*t2+t6*(7*A3+9*A4*t2))
    t2=t*t; t6=t2**3; lon=np.degrees(M_*x*(A1+3*A2*t2+t6*(7*A3+9*A4*t2))/np.cos(t)); lat=np.degrees(np.arcsin(np.clip(np.sin(t)/M_,-1,1))); ok=np.abs(lon)<=180
    lon=(lon+LON0+180)%360-180; return np.clip(((90-lat)*12).astype(int),0,2159),np.clip(((lon+180)*12).astype(int),0,4319),ok
PX=3000; RI,CI,OKP=_inv(PX)
def warp(r,fill=np.nan):
    o=r[RI,CI].astype(float); o[~OKP]=fill; return o
def draw(ax,arr,cmap,norm=None,z=1): return ax.imshow(arr,extent=(-XMAX,XMAX,YMIN,YMAX),cmap=cmap,norm=norm,interpolation='nearest',zorder=z)
def frame(ax,grat=True):
    la=np.linspace(-56.5,80,150)
    if grat:
        for lo in range(-150,180,30): ax.plot(*ee(np.full(150,lo),la),color='#DADFE3',lw=.35,zorder=.5)
        for l in (-30,30,60): ax.plot(*ee(np.linspace(LON0-179.9,LON0+179.9,300),np.full(300,l)),color='#DADFE3',lw=.35,zorder=.5)
        for l in (-23.44,0,23.44): ax.plot(*ee(np.linspace(LON0-179.9,LON0+179.9,300),np.full(300,l)),color='#C5CCD2',lw=.45,ls=(0,(4,3)) if l else '-',zorder=.5)
    x1,y1=ee(np.full(150,LON0-179.999),la); x2,y2=ee(np.full(150,LON0+179.999),la[::-1]); ax.plot(np.r_[x1,x2,x1[0]],np.r_[y1,y2,y1[0]],color='#9AA5AE',lw=.6,zorder=9)
    ax.set_xlim(-XMAX*1.003,XMAX*1.003); ax.set_ylim(YMIN*1.004,YMAX*1.004); ax.set_aspect('equal'); ax.axis('off')
def landmask():
    G=np.load(W+'grids.npz'); return (G['R']>0)&np.isfinite(G['b1'])
def grid10(cell,n,land):
    r=np.full((1080,2160),np.nan); r[(cell//4320)//2,(cell%4320)//2]=n
    i=ndi.distance_transform_edt(np.isnan(r),return_distances=False,return_indices=True); return np.where(land,np.kron(r[tuple(i)],np.ones((2,2))),np.nan)
INK='#22303A'; TEAL='#1F6E8C'; RUST='#B5532A'; GOLD='#D9A531'; PALE='#A9CFD9'; PLUM='#5B3E96'; LAND='#E6E7E3'
SEQ=LinearSegmentedColormap.from_list('seq',['#F1EFE2','#CFE3CF','#93CBBF','#4FA8B0','#26799C','#234B85','#1C2459'])
exec(open('plot_style.py').read()); apply_figure_style(sizes=(9,8,7))
'''
open(W+'figure_helpers.py','w').write(src); exec(src)
land=landmask(); u=np.load(W+'unfilled.npz'); g=grid10(u['cell'],u['n'],land); print(np.nanmax(g),np.nanquantile(g,[.1,.25,.5,.75,.9]))
bn=[0,1,10,30,100,300,1000,2000,3000,4000,6000]; 
cm=ListedColormap(SEQ(np.linspace(0,1,len(bn)-1))); nm=BoundaryNorm(bn,len(bn)-1)
fig=plt.figure(figsize=(7.1,3.3)); ax=fig.add_axes([0,.1,1,.9]); frame(ax); draw(ax,warp(g),cm,nm)
fig.savefig(W+'try1.png'); plt.close(fig); print(ax.get_position())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D E I M N P T W a b by c check_figure dx e eff f fig hi j k km lab left len lo log m main mk n o p panel_letter r r0 range s t xx y yy", back=0)

# ── cell 66 · succeeded ────────────────────────────────────────────

import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; M=pd.read_csv(D+'barrier_models_blocks.csv'); P=pd.read_csv(D+'occupancy_by_distance_blocks.csv'); print(M.to_string()); print(P.to_string())
print(pd.read_csv(D+'reestablishment_tests.csv').to_string()); print(pd.read_csv(D+'share_once_occupied.csv').to_string()); print(pd.read_csv(D+'davidia_fossil_sites_climate.csv').to_string())
fig=plt.figure(figsize=(7.0,3.35)); a=fig.add_axes([.105,.16,.40,.74]); b=fig.add_axes([.645,.16,.345,.74]); xx=np.arange(5)
for k,lo,hi,c,mk in [('natural','nat_lo','nat_hi',RUST,'o'),('introduced_effort_adj','int_lo','int_hi',TEAL,'s')]:
    s=P[k][0]; a.fill_between(xx,P[lo]/s,P[hi]/s,color=c,alpha=.18,lw=0); a.plot(xx,P[k]/s,mk+'-',color=c,ms=5,lw=1.6)
a.set_yscale('log'); a.set_ylim(8e-6,20); a.set_yticks([1e-5,1e-4,.001,.01,.1,1,10],['0.00001','0.0001','0.001','0.01','0.1','1','10']); a.minorticks_off(); a.set_xticks(xx,['<100','100–\n500','500–\n1,000','1,000–\n3,000','>3,000']); a.set_xlim(-.2,4.25); a.set_xlabel('Distance from the main part of the range (km)'); a.set_ylabel('Share of suitable blocks occupied\n(nearest blocks = 1)')
a.text(2.35,3.2,'Carried by people',color='#17566E',fontsize=9); a.text(1.25,.0045,'Natural spread',color='#94401D',fontsize=9)
N=M[M.spread=='natural'].reset_index(drop=True); I=M[M.spread=='introduced'].reset_index(drop=True); y=0; yt=[]; yl=[]
for eff,lab,sets in [('distance_doubling_OR','Each doubling\nof distance',[N,I]),('sea_OR','Sea in\nbetween',[N,I]),('climate_OR','Suitable\nclimate',[I])]:
    p=eff.replace('_doubling_OR','').replace('_OR',''); y0=y
    for T,c,mk in [(t,RUST if t is N else TEAL,'o' if t is N else 's') for t in sets]:
        for j,r in T.iterrows():
            m=j==0; yy=y+(0 if m else .13+.13*j); b.plot([r[p+'_lo'],r[p+'_hi']],[yy]*2,color=c,lw=1.8 if m else .8,alpha=1 if m else .55,solid_capstyle='butt'); b.plot(r[eff],yy,mk,color=c if m else 'white',mec=c,mew=.8,ms=6 if m else 3.2,zorder=3)
        if len(sets)==2 or 1: b.text(r0 if False else T[eff][0],y-.17,f'{T[eff][0]:.2f}' if T[eff][0]<1 else f'{T[eff][0]:.1f}',ha='center',va='bottom',fontsize=7,color=INK)
        y+=1.05
    yt.append((y0+y-1.05)/2+.2); yl.append(lab); y+=.35
b.axvline(1,color='#8A949C',lw=.8,ls=(0,(4,3)),zorder=0); b.set_xscale('log'); b.set_xlim(.14,14); b.set_xticks([.2,.5,1,2,5,10],['0.2','0.5','1','2','5','10']); b.minorticks_off(); b.set_ylim(y-.3,-.55); b.set_yticks(yt,yl); b.tick_params(axis='y',length=0); b.spines['left'].set_visible(False); b.set_xlabel('Odds ratio for a block being occupied')
b.legend(handles=[Line2D([],[],marker='o',color=RUST,ms=5,label='Natural spread'),Line2D([],[],marker='s',color=TEAL,ms=5,label='Carried by people'),Line2D([],[],marker='o',color='#777777',mfc='white',ms=3.2,lw=.8,label='Other block sizes')],loc='lower left',bbox_to_anchor=(-.36,-.02),fontsize=7)
panel_letter(a,'a',dx=-.2); panel_letter(b,'b',dx=-.32)
fig.savefig(W+'try2.png'); check_figure(fig,W+'try2.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D E I M N P S T _ a area b both by c check_figure dx e eff f fig hi i j k km l lab left lo log m main mk n o p panel_letter r range rows s sets v x xx y y0 yl yt yy zip", back=0)

# ── cell 67 · succeeded ────────────────────────────────────────────

import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; M=pd.read_csv(D+'barrier_models_blocks.csv'); P=pd.read_csv(D+'occupancy_by_distance_blocks.csv'); print(open(D+'barrier_models_blocks.csv').read().splitlines()[2])
fig=plt.figure(figsize=(6.95,3.35)); a=fig.add_axes([.105,.17,.40,.74]); b=fig.add_axes([.635,.17,.355,.74]); xx=np.arange(5)
for k,lo,hi,c,mk in [('natural','nat_lo','nat_hi',RUST,'o'),('introduced_effort_adj','int_lo','int_hi',TEAL,'s')]:
    s=P[k][0]; a.fill_between(xx,P[lo]/s,P[hi]/s,color=c,alpha=.18,lw=0); a.plot(xx,P[k]/s,mk+'-',color=c,ms=5,lw=1.6)
a.set_yscale('log'); a.set_ylim(8e-6,30); a.set_yticks([1e-5,1e-4,.001,.01,.1,1,10],['0.00001','0.0001','0.001','0.01','0.1','1','10']); a.minorticks_off(); a.set_xticks(xx,['<100','100–\n500','500–\n1,000','1,000–\n3,000','>3,000']); a.set_xlim(-.2,4.25); a.set_xlabel('Distance from the main part of the range (km)'); a.set_ylabel('Share of suitable blocks occupied\n(nearest blocks = 1)')
a.text(2.1,6.5,'Carried by people',color='#17566E',fontsize=9); a.text(1.15,.006,'Natural spread',color='#94401D',fontsize=9)
N=M[M.spread=='natural'].reset_index(drop=True); I=M[M.spread=='introduced'].reset_index(drop=True); y=0; yt=[]; yl=[]
for eff,lab,sets in [('distance_doubling_OR','Each doubling\nof distance',[N,I]),('sea_OR','Sea in\nbetween',[N,I]),('climate_OR','Suitable\nclimate',[I])]:
    p=eff.replace('_doubling_OR','').replace('_OR',''); y0=y
    for T in sets:
        c,mk=(RUST,'o') if T is N else (TEAL,'s')
        for j,r in T.iterrows():
            m=j==0; yy=y+(0 if m else .13+.13*j); b.plot([r[p+'_lo'],r[p+'_hi']],[yy]*2,color=c,lw=1.8 if m else .8,alpha=1 if m else .55,solid_capstyle='butt'); b.plot(r[eff],yy,mk,color=c if m else 'white',mec=c,mew=.8,ms=6 if m else 3.2,zorder=3)
        v=T[eff][0]; b.text(v,y-.17,{True:f'{v:.2f}',False:f'{v:.1f}'}[v<1] if abs(v-.885)>.0006 else '0.88',ha='center',va='bottom',fontsize=7,color=INK); y+=1.05
    yt.append((y0+y-1.05)/2+.2); yl.append(lab); y+=.35
b.axvline(1,color='#8A949C',lw=.8,ls=(0,(4,3)),zorder=0); b.set_xscale('log'); b.set_xlim(.14,14); b.set_xticks([.2,.5,1,2,5,10],['0.2','0.5','1','2','5','10']); b.minorticks_off(); b.set_ylim(y-.3,-.55); b.set_yticks(yt,yl); b.tick_params(axis='y',length=0); b.spines['left'].set_visible(False); b.set_xlabel('Odds ratio for a block being occupied')
b.legend(handles=[Line2D([],[],marker='o',color=RUST,ms=5,label='Natural spread'),Line2D([],[],marker='s',color=TEAL,ms=5,label='Carried by people'),Line2D([],[],marker='o',color='#777777',mfc='white',ms=3.2,lw=.8,label='Other settings')],loc='upper right',bbox_to_anchor=(1.03,1.02),fontsize=7,handlelength=1.6)
panel_letter(a,'a',dx=-.2); panel_letter(b,'b',dx=-.3)
# Shows: Fig3_distance.png: Distance limits natural spread: share of suitable blocks occupied by distance, and odds ratios, for natural spread and plants carried by people. Each doubling of distance cuts the odds to 0.25 naturally and 0.83 with people.
# Methods: Fig3_distance.png
# 1. Cut land into equal-area blocks about 500 km wide, split where the sea divides them.
# 2. In a, used 15,000 species without crops, with climate ranges set from the main home block only; shading is the 95% interval.
# 3. Corrected values for plants carried by people for recording effort, and scaled both lines to the nearest blocks.
# 4. In b, fitted logistic models with climate, sea, distance, block area and recording effort; bars are 95% intervals clustered by home block.
# 5. Small open marks repeat the model for blocks 100 to 10,000 km away only, and for blocks 300 and 1,000 km wide.
fig.savefig('Fig3_distance.png'); check_figure(fig,'Fig3_distance.png',final_width_in=7.2,min_pt=7); plt.close(fig)
S=pd.read_csv(D+'share_once_occupied.csv'); T=pd.read_csv(D+'reestablishment_tests.csv').set_index('test')
fig=plt.figure(figsize=(6.95,3.2)); a=fig.add_axes([.205,.19,.255,.72]); b=fig.add_axes([.735,.19,.255,.72])
o=pd.concat([S.iloc[[0]],S.iloc[1:8].sort_values('share_once_occupied',ascending=False),S.iloc[[8]]]); yy=np.r_[0,np.arange(1.4,8.4),9.4]
a.plot([12,24],[0,0],color=PLUM,lw=.9)
for y,r in zip(yy,o.itertuples()):
    c=PLUM if y==0 else ('#8C7AB8' if y<9 else GOLD); a.plot([r.lo*100,r.hi*100],[y,y],color=c,lw=2.4,solid_capstyle='butt'); a.plot(r.share_once_occupied*100,y,'o',color=c,ms=6.5 if y==0 else 5,zorder=3)
a.set_yticks(yy,[f'{r.area} ({r.fossil_pairs})' for r in o.itertuples()]); a.set_ylim(10,-.7); a.set_xlim(-1.5,40); a.set_xticks([0,10,20,30,40]); a.grid(axis='x',lw=.4,color='#E3E6E8'); a.set_axisbelow(True); a.set_xlabel('Suitable but empty places\nthat once held the genus (%)'); a.tick_params(axis='y',length=0)
rows=[('last 23 My, main','Fossils of the past 23 Myr',1),('without Europe','Without Europe',0),('>=500 km from living range','At least 500 km from living range',0),('2+ collections','Two or more collections',0),('family agrees','Same family name in both sources',0),('woody genera','Woody genera only',0),('suitable area >=1000 km2','At least 1,000 km² suitable',0),('only older than 23 My','Only fossils older than 23 Myr',0)]
yb=[0]+[1.4+i for i in range(7)]
for y,(k,l,m) in zip(yb,rows):
    r=T.loc[k]; c=TEAL if m else '#6FA3B7'; b.plot([r.lo,r.hi],[y,y],color=c,lw=2.4,solid_capstyle='butt'); b.plot(r.odds_ratio,y,'o',color=c,ms=6.5 if m else 5,zorder=3)
b.axvline(1,color='#8A949C',lw=.8,ls=(0,(4,3)),zorder=0); b.set_yticks(yb,[l for _,l,_ in rows]); b.set_ylim(9,-.7); b.set_xscale('log'); b.set_xlim(.45,5.2); b.set_xticks([.5,1,2,4],['0.5','1','2','4']); b.minorticks_off(); b.tick_params(axis='y',length=0); b.set_xlabel('Odds of being naturalized where the\ngenus once lived (odds ratio)')
panel_letter(a,'a',dx=-.78); panel_letter(b,'b',dx=-1.0)
fig.savefig('Fig6_lost_places.png'); check_figure(fig,'Fig6_lost_places.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D S T _ a area b c check_figure dx f fig i k km l log m main o panel_letter r range rows x y yb yy zip", back=0)

# ── cell 68 · succeeded ────────────────────────────────────────────

import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; S=pd.read_csv(D+'share_once_occupied.csv'); T=pd.read_csv(D+'reestablishment_tests.csv').set_index('test')
fig=plt.figure(figsize=(6.85,3.45)); a=fig.add_axes([.205,.18,.255,.73]); b=fig.add_axes([.735,.18,.255,.73])
o=pd.concat([S.iloc[[0]],S.iloc[1:8].sort_values('share_once_occupied',ascending=False),S.iloc[[8]]]); yy=np.r_[0,np.arange(1.4,8.4),8.8]
a.plot([12,24],[0,0],color=PLUM,lw=.9)
for y,r in zip(yy,o.itertuples()):
    c=PLUM if y==0 else ('#8C7AB8' if y<8.5 else '#B8841A'); a.plot([r.lo*100,r.hi*100],[y,y],color=c,lw=2.4,solid_capstyle='butt'); a.plot(r.share_once_occupied*100,y,'o' if y<8.5 else 'D',color=c,ms=6.5 if y==0 else 5,zorder=3)
a.set_yticks(yy,[f'{r.area} ({r.fossil_pairs})' for r in o.itertuples()]); a.set_ylim(9.5,-.7); a.set_xlim(-1.5,40); a.set_xticks([0,10,20,30,40]); a.grid(axis='x',lw=.4,color='#E3E6E8'); a.set_axisbelow(True); a.set_xlabel('Suitable but empty places\nthat once held the genus (%)'); a.tick_params(axis='y',length=0)
rows=[('last 23 My, main','Fossils of the past 23 Myr'),('without Europe','Without Europe'),('>=500 km from living range','At least 500 km from living range'),('2+ collections','Two or more collections'),('woody genera','Woody genera only'),('suitable area >=1000 km2','At least 1,000 km² suitable'),('last 5.3 My','Only the past 5.3 Myr'),('only older than 23 My','Only older than 23 Myr')]
yb=[0]+[1.4+i for i in range(7)]
for y,(k,l) in zip(yb,rows):
    r=T.loc[k]; m=y==0; c=TEAL if m else '#6FA3B7'; b.plot([r.lo,r.hi],[y,y],color=c,lw=2.4,solid_capstyle='butt'); b.plot(r.odds_ratio,y,'o',color=c,ms=6.5 if m else 5,zorder=3)
b.plot([.67,1.39],[8.8]*2,color='#7B858D',lw=2.4,solid_capstyle='butt'); b.plot(.96,8.8,'D',color='#7B858D',ms=5)
b.axvline(1,color='#8A949C',lw=.8,ls=(0,(4,3)),zorder=0); b.set_yticks(yb+[8.8],[l for _,l in rows]+['Random regions (control)']); b.set_ylim(9.5,-.7); b.set_xscale('log'); b.set_xlim(.45,5.2); b.set_xticks([.5,1,2,4],['0.5','1','2','4']); b.minorticks_off(); b.tick_params(axis='y',length=0); b.set_xlabel('Odds of being naturalized where\nthe genus once lived (odds ratio)')
panel_letter(a,'a',dx=-.78); panel_letter(b,'b',dx=-1.0)
# Shows: Fig6_lost_places.png: Places once lived in: two dot plots. Fossils suggest 18% of suitable but empty places once held the genus. Genera were naturalized more often where they lived in the past 23 million years, odds ratio 2.02, control 0.96.
# Changed: control row and the 5.3-million-year row added.
# Methods: Fig6_lost_places.png
# 1. Took plant fossils of the past 23 million years from the Paleobiology Database, matched to living genera under current and older names.
# 2. In a, compared fossil finds in suitable but empty regions with the number expected had the genus always been there.
# 3. Bars in a are 95% intervals from resampling genera; the thin line for all regions comes from resampling regions.
# 4. In b, compared regions within each genus, allowing for region, suitable area, climate difference and distance.
# 5. Bars in b are 95% intervals clustered by genus; each lower row changes one setting.
# 6. The control redraws the fossil regions at random 40 times; its bar is the 95% spread of those draws.
fig.savefig('Fig6_lost_places.png'); check_figure(fig,'Fig6_lost_places.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="H R S W Z a area ax b bn c cb check_figure cm codes d dd df enumerate fig frame i ins k km l land len n nm r range t tot u un w", back=0)

# ── cell 69 · succeeded ────────────────────────────────────────────

import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
land=landmask(); u=np.load(W+'unfilled.npz'); n=np.load(W+'inside.npz'); assert (u['cell']==n['cell']).all()
Z=np.load(W+'grids.npz'); R=Z['R'].ravel()[u['cell']]; codes=Z['codes']; w=np.cos(np.radians(90-(u['cell']//4320+.5)/12)); km=w*(6371*np.pi/180/6)**2
dd=pd.read_csv('downloads/wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['area_code_l3','area','continent']).dropna().drop_duplicates('area_code_l3').set_index('area_code_l3')
df=pd.DataFrame({'r':codes[R-1],'u':u['n']*km,'i':n['n']*km,'km':km}).groupby('r').sum(); df['un']=df.u/df.km; df['ins']=df.i/df.km; df=df.join(dd); print(df[df.km>5e4].sort_values('un',ascending=False)[['area','km','un','ins']].round(0).head(16).to_string()); print(df[df.km>5e4].sort_values('ins',ascending=False)[['area','un','ins']].round(0).head(8).to_string()); print(df[df.area.str.contains('India|Assam|Himal|Nepal|Sri|China S')][['area','un','ins']].round(0).to_string())
c=df.groupby('continent')[['u','i','km']].sum(); print((c.u/c.km).round(0).to_dict(),(c.i/c.km).round(0).to_dict())
tot=km.sum(); print('mean unfilled',(u['n']*km).sum()/tot,'mean inside',(n['n']*km).sum()/tot,'share land with >=100 / >=1000 unfilled',[round(km[u['n']>=k].sum()/tot,3) for k in (1,100,1000)],'inside',[round(km[n['n']>=k].sum()/tot,3) for k in (1,100,1000)]); print('spearman',pd.Series(u['n']).corr(pd.Series(n['n']),method='spearman'))
bn=[0,1,10,30,100,300,1000,2000,3000,4000,6000]; cm=ListedColormap(SEQ(np.linspace(0,1,len(bn)-1))); nm=BoundaryNorm(bn,len(bn)-1)
H=7.1*(YMAX-YMIN)/(2*XMAX); fig=plt.figure(figsize=(7.1,2*H+.95)); FH=2*H+.95
for k,(d,l,t) in enumerate([(n,'a','Climate used: species with native records within 200 km'),(u,'b','Climate not reached: species with suitable climate here but no native record within 200 km')]):
    ax=fig.add_axes([0,(.52+(1-k)*(H+.22))/FH,1,H/FH]); frame(ax); draw(ax,warp(grid10(d['cell'],d['n'],land)),cm,nm)
    fig.text(.012,(.52+(1-k)*(H+.22)+H+.03)/FH,l,weight='bold',fontsize=10,va='bottom'); fig.text(.04,(.52+(1-k)*(H+.22)+H+.035)/FH,t,fontsize=9,va='bottom')
cx=fig.add_axes([.25,.36/FH,.5,.09/FH]); cb=fig.colorbar(matplotlib.cm.ScalarMappable(nm,cm),cax=cx,orientation='horizontal',spacing='uniform'); cb.set_ticks(bn[:-1]); cb.set_ticklabels(['0','1','10','30','100','300','1,000','2,000','3,000','4,000']); cb.outline.set_linewidth(.4); cx.tick_params(length=2,width=.5); cb.set_label('Number of narrow-range species',labelpad=1)
# Shows: Fig1_world_maps.png: Used and unreached climate: two world maps of species counts, one color scale. Suitable climate that species have not reached is far richer than the climate they use, most of all in mountains and wet tropics.
# Methods: Fig1_world_maps.png
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range centre.
# 2. Set each species' climate range as the middle 95% of its native values for five temperature and rainfall variables.
# 3. In a, counted for each map cell the species whose climate occurs there and that have a native record within 200 km.
# 4. In b, counted the species whose climate occurs there but that have no native record within 200 km.
# 5. Counted on every second cell each way of a 5-minute grid; drawn on the Equal Earth projection, which keeps areas true.
fig.savefig('Fig1_world_maps.png'); check_figure(fig,'Fig1_world_maps.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A C D DS F FH G GV H L1 NM None O P W Z a a_ an ax b b0 c cc check_figure col ctr dn e e_ ee enumerate envA envD f fig fo frame g g_ gur h hi_ hm i k km l la land lat left len lo lo_ mm n nat nm o on p q r range rb s t top u v x y z", back=0)

# ── cell 70 · succeeded ────────────────────────────────────────────

import os,pickle
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; land=landmask(); Z=np.load(W+'grids.npz'); GV=np.stack([Z[k].ravel() for k in ['b1','b5','b6','b12','b17']]); f=pickle.load(open(W+'fig.pkl','rb')); DS=pd.read_csv(D+'davidia_fossil_sites_climate.csv')
la=lambda c:90-(c//4320+.5)/12; lo=lambda c:(c%4320+.5)/12-180
def suit(e): return ((GV>=e[0][:,None])&(GV<=e[1][:,None])).all(0).reshape(2160,4320)&land
GREEN='#12664F'; RED='#B3261E'; YEL='#F2C14E'; L1=ListedColormap([LAND]); L2=ListedColormap([YEL])
fig=plt.figure(figsize=(7.0,4.95)); FH=4.95; mw=4.85; H=mw*(YMAX-YMIN)/(2*XMAX); b0=[.55+H+.38,.55]
gur=int((90-27.523)*12)*4320+int((72.523+180)*12); print('Gurha today',GV[:,gur])
for k,(nm,nat,e,l) in enumerate([('Davidia',f['dn'],f['envD'],'a'),('Ancistrocladus',f['an'],f['envA'],'c')]):
    ax=fig.add_axes([0,b0[k]/FH,mw/7,H/FH]); frame(ax); draw(ax,warp(np.where(land,1.,np.nan)),L1); draw(ax,warp(np.where(suit(e),1.,np.nan)),L2,z=2)
    ax.scatter(*ee(lo(nat),la(nat)),s=4,color=GREEN,lw=0,zorder=4)
    if k==0: ax.scatter(*ee(lo(f['e_']),la(f['e_'])),s=7,facecolor='none',edgecolor=PLUM,lw=.5,marker='s',zorder=3)
    s=DS if k==0 else pd.DataFrame({'lat':[27.523,27.777],'lon':[72.523,82.817]}); x,y=ee(s.lon.values,s.lat.values); ax.scatter(x,y,s=34,marker='^',color=RED,edgecolor='white',lw=.5,zorder=6)
    gx,gy=ee(72.523,27.523); tx,ty=ee(62,2); ax.annotate('Gurha',(gx,gy),(tx,ty),fontsize=8,ha='center',va='top',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=3,shrinkA=1),zorder=8)
    if k: gx,gy=ee(82.817,27.777); tx,ty=ee(95,49); ax.annotate('Surai Khola',(gx,gy),(tx,ty),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=3,shrinkA=1),zorder=8)
    fig.text(.008,(b0[k]+H+.05)/FH,l,weight='bold',fontsize=10); fig.text(.036,(b0[k]+H+.05)/FH,nm,style='italic',fontsize=9)
    c=fig.add_axes([(mw+.62)/7,(b0[k]+.22)/FH,1.5/7,(H-.3)/FH]); c.add_patch(plt.Rectangle((e[0][0],e[0][3]/1000),e[1][0]-e[0][0],(e[1][3]-e[0][3])/1000,color=YEL,alpha=.45,lw=0,zorder=0))
    if k==0: c.plot(GV[0,f['e_']],GV[3,f['e_']]/1000,'s',mfc='none',mec=PLUM,mew=.5,ms=2.8,zorder=2)
    c.plot(GV[0,nat],GV[3,nat]/1000,'o',color=GREEN,ms=2.2,mew=0,zorder=3); c.axhline(1.815,color=RED,lw=1.2,ls=(0,(4,2)),zorder=1); c.plot(GV[0,gur],GV[3,gur]/1000,'^',color=RED,mec='white',mew=.5,ms=6.5,zorder=5)
    c.set_xlim(0,31); c.set_ylim(0,3.2 if k==0 else 5.4); c.set_yticks([0,1,2,3] if k==0 else [0,1,2,3,4,5]); c.set_xticks([0,10,20,30]); c.set_ylabel('Annual rain (1,000 mm)'); c.text(.8,1.87 if k==0 else 1.93,'Gurha, Eocene rain',color='#8F1D17',fontsize=7,va='bottom'); c.text(GV[0,gur]-1.6,GV[3,gur]/1000+(.02 if k==0 else .04),'Gurha now',color='#8F1D17',fontsize=7,ha='right',va='center')
    if k: c.set_xlabel('Mean annual temperature (°C)')
    c.text(-.38,1.07,'bd'[k],transform=c.transAxes,weight='bold',fontsize=10); print(nm,'cells above ylim',(GV[3,nat]>c.get_ylim()[1]*1000).sum(),(GV[3,f['e_']]>3200).sum())
fig.legend(handles=[Line2D([],[],marker='^',ls='',color=RED,ms=6,label='Fossil site'),Line2D([],[],marker='o',ls='',color=GREEN,ms=4,label='Native today'),Line2D([],[],marker='s',ls='',mfc='none',color=PLUM,ms=4,label='Recorded elsewhere'),Patch(color=YEL,label='Climate like the native range')],loc='lower left',bbox_to_anchor=(0,-.005),ncols=4,columnspacing=1.2,handletextpad=.4)
fig.savefig('Fig4_two_genera.png'); check_figure(fig,'Fig4_two_genera.png',final_width_in=7.2,min_pt=7); plt.close(fig)
# ---- fossil ranges
from scipy.stats import beta
fo=pd.read_pickle(W+'fo.pkl'); G=pd.read_csv(D+'restricted_genera_past_ranges.csv'); print(fo.columns.tolist(),len(fo)); hm=G.set_index('genus').living_home
fla=la(fo.cell.values); flo=lo(fo.cell.values); fo=fo.assign(la=fla,lo=flo); u=fo.assign(a=(fo.la//4),o=(fo.lo//4)).drop_duplicates(['g','a','o']); print('lines',len(u),u.g.nunique(),hm.reindex(u.g.unique()).value_counts().to_dict())
CO={'Asia':TEAL,'NORTHERN AMERICA':'#B8841A','SOUTHERN AMERICA':RUST,'AUSTRALASIA':PLUM,'PACIFIC':'#7A8B3A'}; NM={'Asia':'Asia','NORTHERN AMERICA':'Northern America','SOUTHERN AMERICA':'Southern America','AUSTRALASIA':'Australasia','PACIFIC':'Pacific islands'}; MK={'Asia':'o','NORTHERN AMERICA':'s','SOUTHERN AMERICA':'D','AUSTRALASIA':'v','PACIFIC':'P'}
H=6.95*(YMAX-YMIN)/(2*XMAX); FH=H+2.15; fig=plt.figure(figsize=(6.95,FH)); ax=fig.add_axes([0,1.93/FH,1,H/FH]); frame(ax); draw(ax,warp(np.where(land,1.,np.nan)),L1)
v3=lambda a,o:np.array([np.cos(np.radians(a))*np.cos(np.radians(o)),np.cos(np.radians(a))*np.sin(np.radians(o)),np.sin(np.radians(a))])
for r in u.itertuples():
    p=v3(*f['ctr'][r.g]); q=v3(r.la,r.lo); om=np.arccos(np.clip(p@q,-1,1)); t=np.linspace(0,1,90)[:,None]; z=(np.sin((1-t)*om)*p+np.sin(t*om)*q)/np.sin(om); A=np.degrees(np.arcsin(z[:,2])); O=np.degrees(np.arctan2(z[:,1],z[:,0])); x,y=ee(O,A); x=np.where(np.r_[False,np.abs(np.diff(x))>1],np.nan,x); y=np.where(A>80,np.nan,y); ax.plot(x,y,color=CO[hm[r.g]],lw=.45,alpha=.35,zorder=3)
ax.scatter(*ee(u.lo.values,u.la.values),s=7,marker='^',color=RED,lw=0,zorder=5)
for h in CO:
    g_=[g for g in f['ctr'] if hm[g]==h]; P=np.array([f['ctr'][g] for g in g_]); ax.scatter(*ee(P[:,1],P[:,0]),s=20,marker=MK[h],color=CO[h],edgecolor='white',lw=.5,zorder=6)
ax.legend(handles=[Line2D([],[],marker='^',ls='',color=RED,ms=4,label='Fossil site beyond the living range')]+[Line2D([],[],marker=MK[h],ls='',color=CO[h],mec='white',ms=5.5,label='Lives in '+NM[h]) for h in CO],loc='upper center',bbox_to_anchor=(.5,.0),ncols=3,columnspacing=1.4,handletextpad=.3)
b=fig.add_axes([.215,.42/FH,.32,1.02/FH]); c=fig.add_axes([.66,.42/FH,.32,1.02/FH]); od=['All','SOUTHERN AMERICA','PACIFIC','Asia','NORTHERN AMERICA','AUSTRALASIA']
for a_,col in ((b,'beyond_500km'),(c,'another_continent')):
    for i,h in enumerate(od):
        q=G if h=='All' else G[G.living_home==h]; n=len(q); k=int(q[col].sum()); lo_=0 if k==0 else beta.ppf(.025,k,n-k+1); hi_=1 if k==n else beta.ppf(.975,k+1,n-k); cc=INK if h=='All' else CO[h]; a_.plot([lo_*100,hi_*100],[i,i],color=cc,lw=2.2,solid_capstyle='butt'); a_.plot(k/n*100,i,'o' if h=='All' else MK[h],color=cc,ms=5.5,zorder=3); print(col,h,k,n,round(lo_,3),round(hi_,3))
    a_.set_yticks(range(6),[f"{'All' if h=='All' else NM[h]} ({int((G if h=='All' else G[G.living_home==h])[col].sum())}/{len(G if h=='All' else G[G.living_home==h])})" for h in od]); a_.set_ylim(5.5,-.5); a_.set_xlim(-2,102); a_.set_xticks([0,25,50,75,100]); a_.grid(axis='x',lw=.4,color='#E3E6E8'); a_.set_axisbelow(True); a_.tick_params(axis='y',length=0)
b.set_xlabel('Fossils >500 km beyond living range (%)',fontsize=8); c.set_xlabel('Fossils on another continent (%)',fontsize=8); fig.text(.012,(1.93+H-.02)/FH,'a',weight='bold',fontsize=10); fig.text(.0,1.45/FH,'b',weight='bold',fontsize=10); fig.text(.545,1.45/FH,'c',weight='bold',fontsize=10)
fig.savefig('Fig5_fossil_ranges.png'); check_figure(fig,'Fig5_fossil_ranges.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── Back in the earlier Python, with its variables as cell 64 left them ──
__variables__(keep=0, names="A ACC ACC2 B CG D DV EFF F G GV GVd Ga H L1 LM LMf Lname M MS N N2 NM NM2 None P Q R RD_ Rf Rg ST S_ T ThreadPoolExecutor V VV W X XG Z _ a a1 a2 aa add add2 ai an ar area b brd bs bx by c c1 cKDTree c_ cc cc_ cg cid cl clat cls cn codes con cont conts ctr d dd dif dn dn2 e e_ effg ell enumerate envA envD eo eo2 ex f f_ far fig fo frame full g g_ gen get_ident gg glob h hc hi hi_ home i i_ idx ins ix j k k2 k_ keepg kk kw la_ lab land len lm lmg lo lo_ m main match mm mu n nD nar ndi near nme nn_ np nu null null2 o o_ oa ob obs oc occ ok okn on one os os_ out p pd pickle pq pw q q_ ql r range rb rdg reg rh rows rr rr_ s s2 s_ sea sgen sh sj sp_i sp_n sp_u sq st sub suitA suitD t t0 t_ tf th time top tr typ u unf us v w w_ x xyz z", back=64)

# ── cell 71 · succeeded ────────────────────────────────────────────

G_=pd.read_csv('restricted_genera_past_ranges.csv').set_index('genus').living_home; aa=np.array(['']+[ {'ASIA-TEMPERATE':'Asia','ASIA-TROPICAL':'Asia'}.get(L1.get(c,''),L1.get(c,'')) for c in codes]); ctr2={}
for g_ in np.unique(gg):
    c=np.unique(cc_[gg==g_]); rr_=Rf[c]; k_=aa[rr_]==G_[g_]
    if not k_.any(): print('no cells in home',g_,G_[g_]); k_[:]=True
    c=c[k_]; rr_=rr_[k_]; top=np.bincount(rr_).argmax(); u=xyz(c[rr_==top]).astype(float).mean(0); u/=np.linalg.norm(u); ctr2[g_]=(np.degrees(np.arcsin(u[2])),np.degrees(np.arctan2(u[1],u[0]))); 
    if abs(ctr2[g_][0]-ctr[g_][0])>1: print(g_,ctr[g_],'->',ctr2[g_],Lname.get(codes[top-1]))
q_=pickle.load(open(W+'fig.pkl','rb')); q_['ctr']=ctr2; pickle.dump(q_,open(W+'fig.pkl','wb'))
rows=[]; rb=np.random.default_rng(4)
for lab,M in [('main',ST['main']),('strict',MS)]:
    x=(cl(M)=='bound').astype(float)
    for lo_,hi_ in [(10,20),(20,50),(50,200),(200,1e9)]:
        q=(nn_>=lo_)&(nn_<hi_); f_=pd.factorize(eo2[q])[0]; v=x[q]; bs=[]
        for _ in range(1000): w=np.bincount(rb.integers(0,f_.max()+1,f_.max()+1),minlength=f_.max()+1)[f_]; bs.append((w*v).sum()/max(w.sum(),1))
        rows.append((lab,lo_,q.sum(),v.mean(),*np.percentile(bs,[2.5,97.5])))
C1=pd.DataFrame(rows,columns=['definition','cells_from','species','climate_bound','lo','hi']); C1.to_csv('climate_bound_by_records.csv',index=False); print(C1.round(3).to_string())
rows=[]
for nme,ob,nu,kk in [('main',ST['main'],full,okn),('strict',MS,NM2,k2)]:
    for c_ in ['bound','sea','far','near']:
        m,ci_=dif(cl(ob[kk])==c_,cl(nu[kk])==c_,eo2[kk]); rows.append((nme,c_,int(kk.sum()),*m,*np.ravel(ci_)))
C2=pd.DataFrame(rows,columns=['definition','class','species','real','random','difference','real_lo','random_lo','difference_lo','real_hi','random_hi','difference_hi']); C2.to_csv('real_vs_random_ranges.csv',index=False); print(C2.to_string())
C3=pd.DataFrame([dict(definition=k,**sh(cl(v))) for k,v in {**ST,'box + ellipsoid':MS}.items()]); C3.to_csv('climate_definition_checks.csv',index=False); print(C3.to_string())
c1=pd.Series([L1.get(codes[h-1],'') for h in B.home_r],index=B.index); B['cont']=c1; t=B.groupby('cont').cls.value_counts(normalize=True).unstack().fillna(0); t['n']=B.cont.value_counts(); i_=B.home_r==(list(codes).index('IND')+1); t.loc['India']=[*(B[i_].cls.value_counts(normalize=True).reindex(t.columns[:-1]).fillna(0)),i_.sum()]; t.loc['All']=[*(B.cls.value_counts(normalize=True).reindex(t.columns[:-1])),len(B)]; t.to_csv('climate_classes_by_continent.csv'); print(t.round(3).to_string())
print('random gives breadth ratio by continent',pd.DataFrame({'c':con,'r':brd[:,0]/np.maximum(NM[:,4],1e-6)}).groupby('c').r.median().round(2).to_dict())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="C C1 C2 CL D DS F FH GREEN GV H L1 L2 None RED W YEL Z a an area ax b b0 bn c cb check_figure cl_ cm col cx d dn e e_ ee enumerate envA envD f far fig frame gur gx gy h k km l la lab land lat left len lo main mk mm mw n nat near nm nm_ o od q r range rb s sea suit t top tx ty u use v x y y0 yt yy z zip", back=0)

# ── cell 72 · succeeded ────────────────────────────────────────────

import os,pickle
hs=open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read(); exec(hs)
D=os.environ['WORK_DIR']+'/'; land=landmask()
# ---------- figure 2
t=pd.read_csv(D+'climate_classes_by_continent.csv',index_col=0); C1=pd.read_csv(D+'climate_bound_by_records.csv'); C2=pd.read_csv(D+'real_vs_random_ranges.csv')
fig=plt.figure(figsize=(7.0,4.3)); a=fig.add_axes([.2,.25,.36,.69]); b=fig.add_axes([.68,.63,.31,.31]); c=fig.add_axes([.68,.115,.31,.34])
od=[('All','All species'),('PACIFIC','Pacific'),('AUSTRALASIA','Australasia'),('AFRICA','Africa'),('ASIA-TEMPERATE','Temperate Asia'),('ASIA-TROPICAL','Tropical Asia'),('NORTHERN AMERICA','Northern America'),('SOUTHERN AMERICA','Southern America'),('EUROPE','Europe'),('India','India')]
CL=[('bound',RUST,'Almost none elsewhere',''),('far','#E3C567','Only distant connected land','////'),('sea',TEAL,'Across sea',''),('near','#BFDDE3','Connected land within 1,000 km','')]; yy=np.r_[0,np.arange(1.4,9.4),9.8]
for y,(k,l) in zip(yy,od):
    x=0
    for cl_,col,lab,h in CL: v=t.loc[k,cl_]*100; a.barh(y,v,left=x,color=col,hatch=h,edgecolor='white',lw=.6,height=.78,label=lab if y==0 else None); x+=v
x=0
for cl_,col,lab,h in CL:
    v=t.loc['All',cl_]*100
    if v>5: a.text(x+v/2,0,f'{v:.0f}',ha='center',va='center',fontsize=7,color='white' if cl_ in('bound','sea') else INK)
    x+=v
a.set_yticks(yy,[f'{l} ({int(t.loc[k,"n"]):,})' for k,l in od]); a.set_ylim(10.35,-.55); a.set_xlim(0,100); a.set_xlabel('Share of narrow-range species (%)'); a.tick_params(axis='y',length=0); a.legend(loc='upper left',bbox_to_anchor=(-.52,-.15),ncols=2,columnspacing=1,handlelength=1.2,title='Where suitable climate lies beyond the species’ own area',alignment='left')
for d,col,mk,l,dy in [('strict','#7A3B1E','s','Strict definition',0),('main',RUST,'o','Main definition',0)]:
    q=C1[C1.definition==d]; b.fill_between(range(4),q.lo*100,q.hi*100,color=col,alpha=.16,lw=0); b.plot(range(4),q.climate_bound*100,mk+'-',color=col,ms=4.5,lw=1.4,mfc='white' if d=='strict' else col)
b.text(1.05,38,'Strict definition',color='#7A3B1E',fontsize=8); b.text(.42,15.5,'Main definition',color='#94401D',fontsize=8,ha='left')
b.set_xticks(range(4),['10–19','20–49','50–199','200+']); b.set_ylim(0,60); b.set_yticks([0,20,40,60]); b.set_xlim(-.15,3.15); b.set_xlabel('Map cells with native records',fontsize=8); b.set_ylabel('Almost none\nelsewhere (%)',fontsize=8)
y=0; yt=[]; 
for d,l in [('main','Main'),('strict','Strict')]:
    for cl_,nm in [('bound','almost none elsewhere'),('sea','across sea'),('near','land within 1,000 km')]:
        r=C2[(C2.definition==d)&(C2['class']==cl_)].iloc[0]; col={'bound':RUST,'sea':TEAL,'near':'#6FA9B8'}[cl_]; c.plot([r.random*100,r.real*100],[y,y],color='#B9C0C5',lw=1.1,zorder=1); c.plot([r.random_lo*100,r.random_hi*100],[y,y],color='#7B858D',lw=2.2,alpha=.55,solid_capstyle='butt'); c.plot([r.real_lo*100,r.real_hi*100],[y,y],color=col,lw=2.2,alpha=.55,solid_capstyle='butt'); c.plot(r.random*100,y,'D',mfc='white',mec='#5F6970',ms=4,zorder=3); c.plot(r.real*100,y,'o',color=col,ms=5,zorder=4); yt.append((y,{'bound':'Almost none','sea':'Across sea','near':'Land <1,000 km'}[cl_])); y+=1
    y+=.7
c.set_yticks([q[0] for q in yt],[q[1] for q in yt]); c.set_ylim(6.4,-1.0); c.set_xlim(0,75); c.set_xticks([0,20,40,60]); c.tick_params(axis='y',length=0); c.set_xlabel('Share of species (%)',fontsize=8); c.text(74,-.55,'Main definition',ha='right',fontsize=7,color='#6B6B6B',va='center'); c.text(74,3.12,'Strict definition',ha='right',fontsize=7,color='#6B6B6B',va='center')
c.legend(handles=[Line2D([],[],marker='o',ls='',color=INK,ms=4.5,label='Real ranges'),Line2D([],[],marker='D',ls='',mfc='white',mec='#5F6970',ms=4,label='Randomly placed')],loc='lower left',bbox_to_anchor=(-.35,.98),ncols=2,columnspacing=1,handletextpad=.2)
for l,x,y_ in (('a',.0,.955),('b',.585,.955),('c',.585,.475)): fig.text(x,y_,l,weight='bold',fontsize=10)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: bars by continent, plus two checks. 9% of 59,759 species have almost none elsewhere. The share falls with more records, and real ranges have a lower share than randomly placed ones (9.5% against 22.4%).
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; shading and bars are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
fig.savefig('Fig2_climate_classes.png'); check_figure(fig,'Fig2_climate_classes.png',final_width_in=7.2,min_pt=7); plt.close(fig)
# ---------- figure 1 with more room between the maps
u=np.load(W+'unfilled.npz'); n=np.load(W+'inside.npz'); bn=[0,1,10,30,100,300,1000,2000,3000,4000,6000]; cm=ListedColormap(SEQ(np.linspace(0,1,len(bn)-1))); nm=BoundaryNorm(bn,len(bn)-1)
H=7.0*(YMAX-YMIN)/(2*XMAX); GAP=.36; FH=2*H+2*GAP-.1+.55; fig=plt.figure(figsize=(7.0,FH))
for k,(d,l,tt) in enumerate([(n,'a','Climate in use: species with a native record within 200 km'),(u,'b','Climate not reached: species whose climate occurs here but with no native record within 200 km')]):
    y0=.55+(1-k)*(H+GAP); ax=fig.add_axes([0,y0/FH,1,H/FH]); frame(ax); draw(ax,warp(grid10(d['cell'],d['n'],land)),cm,nm); fig.text(.012,(y0+H+.05)/FH,l,weight='bold',fontsize=10,va='bottom'); fig.text(.04,(y0+H+.055)/FH,tt,fontsize=9,va='bottom')
cx=fig.add_axes([.25,.38/FH,.5,.09/FH]); cb=fig.colorbar(matplotlib.cm.ScalarMappable(nm,cm),cax=cx,orientation='horizontal',spacing='uniform'); cb.set_ticks(bn[:-1]); cb.set_ticklabels(['0','1','10','30','100','300','1,000','2,000','3,000','4,000']); cb.outline.set_linewidth(.4); cx.tick_params(length=2,width=.5); cb.set_label('Number of narrow-range species',labelpad=1)
# Shows: Fig1_world_maps.png: Climate in use and not reached: two world maps of species counts, one color scale. An average land cell suits 389 narrow-range species that have not reached it, against 34 that live within 200 km.
# Changed: more space between the maps, shorter titles.
# Methods: Fig1_world_maps.png
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range centre.
# 2. Set each species' climate range as the middle 95% of its native values for five temperature and rainfall variables.
# 3. In a, counted for each map cell the species whose climate occurs there and that have a native record within 200 km.
# 4. In b, counted the species whose climate occurs there but that have no native record within 200 km.
# 5. Counted on every second cell each way of a 5-minute grid; drawn on the Equal Earth projection, which keeps areas true.
fig.savefig('Fig1_world_maps.png'); check_figure(fig,'Fig1_world_maps.png',final_width_in=7.2,min_pt=7); plt.close(fig)
# ---------- figure 4
Z=np.load(W+'grids.npz'); GV=np.stack([Z[k].ravel() for k in ['b1','b5','b6','b12','b17']]); f=pickle.load(open(W+'fig.pkl','rb')); DS=pd.read_csv(D+'davidia_fossil_sites_climate.csv')
la=lambda c:90-(c//4320+.5)/12; lo=lambda c:(c%4320+.5)/12-180
def suit(e): return ((GV>=e[0][:,None])&(GV<=e[1][:,None])).all(0).reshape(2160,4320)&land
GREEN='#12664F'; RED='#B3261E'; YEL='#F2C14E'; L1=ListedColormap([LAND]); L2=ListedColormap([YEL])
fig=plt.figure(figsize=(6.85,4.95)); FW=6.85; FH=4.95; mw=4.75; H=mw*(YMAX-YMIN)/(2*XMAX); b0=[.55+H+.38,.55]; gur=int((90-27.523)*12)*4320+int((72.523+180)*12)
for k,(nm_,nat,e,l) in enumerate([('Davidia',f['dn'],f['envD'],'a'),('Ancistrocladus',f['an'],f['envA'],'c')]):
    ax=fig.add_axes([0,b0[k]/FH,mw/FW,H/FH]); frame(ax); draw(ax,warp(np.where(land,1.,np.nan)),L1); draw(ax,warp(np.where(suit(e),1.,np.nan)),L2,z=2); ax.scatter(*ee(lo(nat),la(nat)),s=4,color=GREEN,lw=0,zorder=4)
    if k==0: ax.scatter(*ee(lo(f['e_']),la(f['e_'])),s=7,facecolor='none',edgecolor=PLUM,lw=.5,marker='s',zorder=3)
    s=DS if k==0 else pd.DataFrame({'lat':[27.523,27.777],'lon':[72.523,82.817]}); x,y=ee(s.lon.values,s.lat.values); ax.scatter(x,y,s=34,marker='^',color=RED,edgecolor='white',lw=.5,zorder=6)
    gx,gy=ee(72.523,27.523); tx,ty=ee(62,2); ax.annotate('Gurha',(gx,gy),(tx,ty),fontsize=8,ha='center',va='top',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=3,shrinkA=1),zorder=8)
    if k: gx,gy=ee(82.817,27.777); tx,ty=ee(95,49); ax.annotate('Surai Khola',(gx,gy),(tx,ty),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,shrinkB=3,shrinkA=1),zorder=8)
    fig.text(.008,(b0[k]+H+.05)/FH,l,weight='bold',fontsize=10); fig.text(.036,(b0[k]+H+.05)/FH,nm_,style='italic',fontsize=9)
    c=fig.add_axes([(mw+.62)/FW,(b0[k]+.22)/FH,1.45/FW,(H-.3)/FH]); c.add_patch(plt.Rectangle((e[0][0],e[0][3]/1000),e[1][0]-e[0][0],(e[1][3]-e[0][3])/1000,color=YEL,alpha=.45,lw=0,zorder=0))
    if k==0: c.plot(GV[0,f['e_']],GV[3,f['e_']]/1000,'s',mfc='none',mec=PLUM,mew=.5,ms=2.8,zorder=2)
    c.plot(GV[0,nat],GV[3,nat]/1000,'o',color=GREEN,ms=2.2,mew=0,zorder=3); c.axhline(1.815,color=RED,lw=1.2,ls=(0,(4,2)),zorder=1); c.plot(GV[0,gur],GV[3,gur]/1000,'^',color=RED,mec='white',mew=.5,ms=6.5,zorder=5)
    c.set_xlim(0,31); c.set_ylim(0,3.2 if k==0 else 5.4); c.set_yticks([0,1,2,3] if k==0 else [0,1,2,3,4,5]); c.set_xticks([0,10,20,30]); c.set_ylabel('Annual rain (1,000 mm)',fontsize=8)
    if k==0: c.text(30.8,1.88,'Gurha,\nearly Eocene',color='#8F1D17',fontsize=7,va='bottom',ha='right'); c.text(30.8,.42,'Gurha now',color='#8F1D17',fontsize=7,ha='right',va='bottom')
    else: c.text(.8,1.95,'Gurha,\nearly Eocene',color='#8F1D17',fontsize=7,va='bottom'); c.text(24.8,.24,'Gurha now',color='#8F1D17',fontsize=7,ha='right',va='center'); c.set_xlabel('Mean annual temperature (°C)',fontsize=8)
    c.text(-.38,1.07,'bd'[k],transform=c.transAxes,weight='bold',fontsize=10)
fig.legend(handles=[Line2D([],[],marker='^',ls='',color=RED,ms=6,label='Fossil site'),Line2D([],[],marker='o',ls='',color=GREEN,ms=4,label='Native today'),Line2D([],[],marker='s',ls='',mfc='none',color=PLUM,ms=4,label='Recorded elsewhere'),Patch(color=YEL,label='Climate like the native range')],loc='lower left',bbox_to_anchor=(0,-.005),ncols=4,columnspacing=1.2,handletextpad=.4)
# Shows: Fig4_two_genera.png: Davidia and Ancistrocladus: world maps and climate plots of rain against temperature. Gurha today, 26.6 degrees and 242 mm, lies outside the native climate of both; its early Eocene rain fits Ancistrocladus only.
# Changed: labels moved off the data points.
# Methods: Fig4_two_genera.png
# 1. Native cells are open occurrence records on a 9 km grid inside each genus's native regions; other records of Davidia are shown apart and are mostly planted trees.
# 2. Shaded climate is the middle 95% of native values; on the maps all five climate variables must match, in the plots two are shown.
# 3. Fossil sites come from the two published papers and one Nepal leaf record; Davidia sites other than Gurha are placed approximately.
# 4. The dashed line is the middle of the published early Eocene rainfall estimates for Gurha; temperature then is not shown.
fig.savefig('Fig4_two_genera.png'); check_figure(fig,'Fig4_two_genera.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A C1 C2 CL CO D FH G H MK NM None O P RED W a a_ area ax b c cc check_figure cl_ col ctr d ee enumerate f far fig fo frame g h hi_ hm hs i k km l la lab land left len lo lo_ main mk n near o od om on p q r range rb s sea t u v v3 x y y_ yt yy z zip", back=0)

# ── cell 73 · succeeded ────────────────────────────────────────────

import os,pickle
hs=open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read(); exec(hs.replace('LON0=11.','LON0=150.'))
D=os.environ['WORK_DIR']+'/'; land=landmask()
t=pd.read_csv(D+'climate_classes_by_continent.csv',index_col=0); C1=pd.read_csv(D+'climate_bound_by_records.csv'); C2=pd.read_csv(D+'real_vs_random_ranges.csv')
fig=plt.figure(figsize=(7.0,4.3)); a=fig.add_axes([.2,.25,.335,.69]); b=fig.add_axes([.7,.63,.29,.31]); c=fig.add_axes([.7,.115,.29,.33])
od=[('All','All species'),('PACIFIC','Pacific'),('AUSTRALASIA','Australasia'),('AFRICA','Africa'),('ASIA-TEMPERATE','Temperate Asia'),('ASIA-TROPICAL','Tropical Asia'),('NORTHERN AMERICA','Northern America'),('SOUTHERN AMERICA','Southern America'),('EUROPE','Europe'),('India','India')]
CL=[('bound',RUST,'Almost none elsewhere',''),('far','#E3C567','Only distant connected land','////'),('sea',TEAL,'Across sea',''),('near','#BFDDE3','Connected land within 1,000 km','')]; yy=np.r_[0,np.arange(1.4,9.4),9.8]
for y,(k,l) in zip(yy,od):
    x=0
    for cl_,col,lab,h in CL: v=t.loc[k,cl_]*100; a.barh(y,v,left=x,color=col,hatch=h,edgecolor='white',lw=.6,height=.78,label=lab if y==0 else None); x+=v
x=0
for cl_,col,lab,h in CL:
    v=t.loc['All',cl_]*100
    if v>5: a.text(x+v/2,0,f'{v:.0f}',ha='center',va='center',fontsize=7,color='white' if cl_ in('bound','sea') else INK)
    x+=v
a.set_yticks(yy,[f'{l} ({int(t.loc[k,"n"]):,})' for k,l in od]); a.set_ylim(10.35,-.55); a.set_xlim(0,100); a.set_xlabel('Share of narrow-range species (%)'); a.tick_params(axis='y',length=0); a.legend(loc='upper left',bbox_to_anchor=(-.56,-.15),ncols=2,columnspacing=1,handlelength=1.2,title='Where suitable climate lies beyond the species’ own area',alignment='left')
for d,col,mk in [('strict','#7A3B1E','s'),('main',RUST,'o')]:
    q=C1[C1.definition==d]; b.fill_between(range(4),q.lo*100,q.hi*100,color=col,alpha=.16,lw=0); b.plot(range(4),q.climate_bound*100,mk+'-',color=col,ms=4.5,lw=1.4,mfc='white' if d=='strict' else col)
b.text(1.2,39,'Strict definition',color='#7A3B1E',fontsize=8); b.text(.42,15.5,'Main definition',color='#94401D',fontsize=8,ha='left')
b.set_xticks(range(4),['10–19','20–49','50–199','200+']); b.set_ylim(0,60); b.set_yticks([0,20,40,60]); b.set_xlim(-.15,3.15); b.set_xlabel('Map cells with native records',fontsize=8); b.set_ylabel('Almost none\nelsewhere (%)',fontsize=8)
y=0; yt=[]
for d in ['main','strict']:
    for cl_ in ['bound','sea','near']:
        r=C2[(C2.definition==d)&(C2['class']==cl_)].iloc[0]; col={'bound':RUST,'sea':TEAL,'near':'#6FA9B8'}[cl_]; c.plot([r.random*100,r.real*100],[y,y],color='#B9C0C5',lw=1.1,zorder=1); c.plot([r.random_lo*100,r.random_hi*100],[y,y],color='#7B858D',lw=2.2,alpha=.55,solid_capstyle='butt'); c.plot([r.real_lo*100,r.real_hi*100],[y,y],color=col,lw=2.2,alpha=.55,solid_capstyle='butt'); c.plot(r.random*100,y,'D',mfc='white',mec='#5F6970',ms=4,zorder=3); c.plot(r.real*100,y,'o',color=col,ms=5,zorder=4); yt.append((y,{'bound':'Almost none','sea':'Across sea','near':'Nearby land'}[cl_])); y+=1
    y+=.7
c.set_yticks([q[0] for q in yt],[q[1] for q in yt]); c.set_ylim(6.4,-1.0); c.set_xlim(0,75); c.set_xticks([0,20,40,60]); c.tick_params(axis='y',length=0); c.set_xlabel('Share of species (%)',fontsize=8); c.text(74,-.55,'Main definition',ha='right',fontsize=7,color='#6B6B6B',va='center'); c.text(74,3.12,'Strict definition',ha='right',fontsize=7,color='#6B6B6B',va='center')
c.legend(handles=[Line2D([],[],marker='o',ls='',color=INK,ms=4.5,label='Real'),Line2D([],[],marker='D',ls='',mfc='white',mec='#5F6970',ms=4,label='Randomly placed')],loc='lower left',bbox_to_anchor=(-.05,.98),ncols=2,columnspacing=1,handletextpad=.2)
for l,x,y_ in (('a',.0,.955),('b',.585,.955),('c',.585,.475)): fig.text(x,y_,l,weight='bold',fontsize=10)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: bars by continent, plus two checks. 9% of 59,759 species have almost none elsewhere. The share falls with more records, and real ranges have a lower share than randomly placed ones (9.5% against 22.4%).
# Changed: labels in panel c no longer run into panel a.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; shading and bars are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
fig.savefig('Fig2_climate_classes.png'); check_figure(fig,'Fig2_climate_classes.png',final_width_in=7.2,min_pt=7); plt.close(fig)
# ---------- figure 5
from scipy.stats import beta
f=pickle.load(open(W+'fig.pkl','rb')); la=lambda c:90-(c//4320+.5)/12; lo=lambda c:(c%4320+.5)/12-180; RED='#B3261E'
fo=pd.read_pickle(W+'fo.pkl'); G=pd.read_csv(D+'restricted_genera_past_ranges.csv'); hm=G.set_index('genus').living_home; fo=fo.assign(la=la(fo.cell.values),lo=lo(fo.cell.values)); u=fo.assign(a=(fo.la//4),o=(fo.lo//4)).drop_duplicates(['g','a','o'])
CO={'Asia':TEAL,'NORTHERN AMERICA':'#B8841A','SOUTHERN AMERICA':RUST,'AUSTRALASIA':PLUM,'PACIFIC':'#5E7025'}; NM={'Asia':'Asia','NORTHERN AMERICA':'Northern America','SOUTHERN AMERICA':'Southern America','AUSTRALASIA':'Australasia','PACIFIC':'Pacific islands'}; MK={'Asia':'o','NORTHERN AMERICA':'s','SOUTHERN AMERICA':'D','AUSTRALASIA':'v','PACIFIC':'P'}
H=7.0*(YMAX-YMIN)/(2*XMAX); FH=H+2.2; fig=plt.figure(figsize=(7.0,FH)); ax=fig.add_axes([0,2.0/FH,1,H/FH]); frame(ax); draw(ax,warp(np.where(land,1.,np.nan)),ListedColormap([LAND]))
v3=lambda a,o:np.array([np.cos(np.radians(a))*np.cos(np.radians(o)),np.cos(np.radians(a))*np.sin(np.radians(o)),np.sin(np.radians(a))])
for r in u.itertuples():
    p=v3(*f['ctr'][r.g]); q=v3(r.la,r.lo); om=np.arccos(np.clip(p@q,-1,1)); s=np.linspace(0,1,120)[:,None]; z=(np.sin((1-s)*om)*p+np.sin(s*om)*q)/np.sin(om); A=np.degrees(np.arcsin(z[:,2])); O=np.degrees(np.arctan2(z[:,1],z[:,0])); x,y=ee(O,A); br=np.r_[False,np.abs(np.diff(x))>1]; x=np.where(br|(A>79.8)|(A<-56),np.nan,x); ax.plot(x,y,color=CO[hm[r.g]],lw=.5,alpha=.38,zorder=3)
ax.scatter(*ee(u.lo.values,u.la.values),s=9,marker='^',color=RED,edgecolor='white',lw=.2,zorder=5)
for h in CO:
    P=np.array([f['ctr'][g] for g in f['ctr'] if hm[g]==h]); ax.scatter(*ee(P[:,1],P[:,0]),s=22,marker=MK[h],color=CO[h],edgecolor='white',lw=.5,zorder=6)
frame(ax,False)
fig.legend(handles=[Line2D([],[],marker='^',ls='',color=RED,ms=4,label='Fossil site beyond the living range')]+[Line2D([],[],marker=MK[h],ls='',color=CO[h],mec='white',ms=6,label='Lives in '+NM[h]) for h in CO],loc='upper center',bbox_to_anchor=(.5,1.98/FH),ncols=3,columnspacing=1.4,handletextpad=.3)
b=fig.add_axes([.205,.42/FH,.37,1.05/FH]); c=fig.add_axes([.625,.42/FH,.365,1.05/FH]); od=['All','SOUTHERN AMERICA','PACIFIC','Asia','NORTHERN AMERICA','AUSTRALASIA']
for a_,col in ((b,'beyond_500km'),(c,'another_continent')):
    for i,h in enumerate(od):
        q=G if h=='All' else G[G.living_home==h]; n=len(q); k=int(q[col].sum()); lo_=0 if k==0 else beta.ppf(.025,k,n-k+1); hi_=1 if k==n else beta.ppf(.975,k+1,n-k); cc=INK if h=='All' else CO[h]; a_.plot([lo_*100,hi_*100],[i,i],color=cc,lw=2.2,alpha=.75,solid_capstyle='butt'); a_.plot(k/n*100,i,'o' if h=='All' else MK[h],color=cc,mec='white',mew=.4,ms=6.5,zorder=3); a_.text(118,i,f'{k}/{n}',ha='right',va='center',fontsize=7,color=INK)
    a_.set_ylim(5.5,-.6); a_.set_xlim(-2,119); a_.set_xticks([0,25,50,75,100]); a_.grid(axis='x',lw=.4,color='#E3E6E8'); a_.set_axisbelow(True); a_.tick_params(axis='y',length=0)
b.set_yticks(range(6),['All genera' if h=='All' else NM[h] for h in od]); c.set_yticks(range(6),['']*6); b.set_xlabel('Fossils >500 km beyond the living range (%)',fontsize=8); c.set_xlabel('Fossils on another continent (%)',fontsize=8)
for l,x,y in (('a',.012,2.0+H-.03),('b',.012,1.42),('c',.592,1.42)): fig.text(x,y/FH,l,weight='bold',fontsize=10)
# Shows: Fig5_fossil_ranges.png: Past ranges of restricted genera: map with lines from living centres to fossil sites, and shares by continent. 58 of 126 genera have fossils over 500 km beyond the living range, 38 on another continent.
# Changed: map centred on the Pacific so that lines between Asia and North America are unbroken; shared rows below.
# Methods: Fig5_fossil_ranges.png
# 1. Took genera native today to ten or fewer botanical regions that have securely named fossils of the past 66 million years.
# 2. Drew great-circle lines from the centre of each genus's most recorded living region to its fossil sites more than 500 km beyond the living range.
# 3. Drew one site per genus and 4-degree square; sites are at their present positions, not corrected for continental drift.
# 4. Bars are exact 95% binomial intervals; Africa, with one genus and none beyond 500 km, counts in All only.
fig.savefig('Fig5_fossil_ranges.png'); check_figure(fig,'Fig5_fossil_ranges.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="W a e f g k len z", back=0)

# ── cell 74 · succeeded ────────────────────────────────────────────
import os,numpy as np,pandas as pd
W=os.environ['WORK_DIR']+'/.cache/'
for f in ['fossilgen.npz','relict.npz','grids.npz']:
    z=np.load(W+f,allow_pickle=False)
    for k in z.files:
        try: a=z[k]; print(f,k,a.shape,a.dtype)
        except Exception as e: print(f,k,type(e).__name__)
g=pd.read_csv(os.environ['WORK_DIR']+'/genera_lost_from_suitable_regions.csv'); print(len(g)); print(g.groupby(['continent','region']).size().to_string())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D F Fd R RG T W Z a area c codes d g i j la lat len lo lost n nR ncol r range rows w x y", back=0)

# ── cell 75 · succeeded ────────────────────────────────────────────
import os,numpy as np,pandas as pd,json
W=os.environ['WORK_DIR']+'/.cache/'; D=os.environ['WORK_DIR']+'/'
F=pd.read_pickle(W+'fossils.pkl'); print(type(F),F.columns.tolist() if hasattr(F,'columns') else F.keys())
Z=np.load(W+'grids.npz'); codes=Z['codes']; nR=len(codes)+1
Fd=F[F.max_ma>0.0118]; ncol=Fd.groupby('r').collection_no.nunique().reindex(range(nR)).fillna(0).values; RG=np.flatnonzero(ncol>=5); print(len(RG),RG[:5])
d=pd.read_csv('downloads/wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['area_code_l3','continent','area']).dropna().drop_duplicates('area_code_l3').set_index('area_code_l3')
g=pd.read_csv(D+'genera_lost_from_suitable_regions.csv'); n=g.groupby('region').genus.nunique()
R=Z['R']; w=np.cos(np.radians(90-(np.arange(2160)+.5)/12))
rows=[]
for a in RG:
    c=codes[a-1]
    if a==0: print('region 0'); continue
    i,j=np.nonzero(R==a); la=90-(i+.5)/12; lo=(j+.5)/12-180; ww=np.cos(np.radians(la)); x=np.average(np.cos(np.radians(lo)),weights=ww); y=np.average(np.sin(np.radians(lo)),weights=ww)
    rows.append((a,c,d.area[c],d.continent[c],int(ncol[a]),int(n.get(d.area[c],0)),np.degrees(np.arctan2(y,x)),np.average(la,weights=ww)))
T=pd.DataFrame(rows,columns=['id','code','region','continent','collections','genera_lost','lon','lat']); print(T.to_string()); print(T.groupby('continent').agg(regions=('id','size'),lost=('genera_lost','sum'))); print(T.genera_lost.sum())
T.round(3).to_csv(W+'lost_regions.csv',index=False)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="C D H O R S T W X_ Z _ a area ax b by c cb check_figure codes d e ee enumerate fig frame g h hi hs i ins k km l land left len lo lost m main n names nm o ok q r range rows s sh sz top x y z zip", back=0)

# ── cell 76 · succeeded ────────────────────────────────────────────
import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; S=pd.read_csv(D+'share_once_occupied.csv').set_index('area'); O=pd.read_csv(D+'reestablishment_tests.csv').set_index('test'); T=pd.read_csv(W+'lost_regions.csv')
Z=np.load(W+'grids.npz'); R=Z['R']; land=landmask()
AR={'EUROPE':'Europe','NORTHERN AMERICA':'Northern America','ASIA-TEMPERATE':'Temperate Asia','ASIA-TROPICAL':'Tropical Asia','SOUTHERN AMERICA':'Southern America','AFRICA':'Africa','AUSTRALASIA':'Australasia'}
sh=LinearSegmentedColormap.from_list('sh',['#DCEBE6','#93CBBF','#4FA8B0','#26799C','#234B85']); nm=plt.Normalize(0,28)
lut=np.full(len(Z['codes'])+1,np.nan)
for r in T.itertuples(): lut[r.id]=S.share_once_occupied[AR[r.continent]]*100
g=np.where(land,lut[R],np.nan)
fig=plt.figure(figsize=(6.95,6.35)); H=6.95*(YMAX-YMIN)/(2*XMAX)/6.35
a=fig.add_axes([0,1-H-.025,1,H]); frame(a)
draw(a,warp(np.where(land,1.,np.nan)),ListedColormap([LAND]),z=1); draw(a,warp(g),sh,nm,z=2)
sz=lambda n:9*n+8
q=T[T.genera_lost>0].sort_values('genera_lost',ascending=False); x,y=ee(q.lon.values,q.lat.values)
a.scatter(x,y,s=sz(q.genera_lost.values),color='#E08A3C',alpha=.88,edgecolor='white',lw=.7,zorder=6)
for X_,Y_,n in zip(x,y,q.genera_lost):
    if n>=9: a.text(X_,Y_,str(n),ha='center',va='center_baseline',fontsize=7,color=INK,zorder=7)
# legends in the Pacific and below the map
yk=1-H-.052
cax=fig.add_axes([.10,yk-.004,.26,.013]); cb=fig.colorbar(plt.cm.ScalarMappable(nm,sh),cax=cax,orientation='horizontal'); cb.outline.set_visible(False); cb.set_ticks([0,10,20]); cb.ax.tick_params(length=2,labelsize=7,pad=1.5); cb.set_label('Suitable but empty places that once held the genus (%)',fontsize=7,labelpad=1.5)
hs=[plt.scatter([],[],s=sz(n),color='#E08A3C',edgecolor='white',lw=.7) for n in (1,10,30)]
fig.legend(hs+[Patch(color=LAND)],['1','10','30 genera lost','Too few fossils'],loc='center left',bbox_to_anchor=(.47,yk-.008),ncols=4,fontsize=7,columnspacing=1.2,handletextpad=.6)
# ridges: curve through estimate and 95% interval (each side its own width)
def ridge(ax,xs,c,m,lo,hi,y,h=.86,**k):
    s=np.where(xs<m,max(m-lo,1e-9)/1.96,(hi-m)/1.96); d=np.exp(-.5*((xs-m)/s)**2); ok=d>.004
    ax.fill_between(xs[ok],y,y-h*d[ok],color=c,alpha=.9,lw=0,zorder=2+y*.1); ax.plot(xs[ok],y-h*d[ok],color='white',lw=.8,zorder=2.05+y*.1); ins=(xs>=lo)&(xs<=hi)&ok
    ax.plot([lo,hi],[y,y],color=INK,lw=1.4,solid_capstyle='butt',zorder=2.08+y*.1); ax.plot(m,y,'o',color='white',mec=INK,mew=1,ms=4.6,zorder=3+y*.1)
by=.085; bh=yk-.075-by-.02
b=fig.add_axes([.175,by,.285,bh]); c=fig.add_axes([.70,by,.275,bh])
names=['All regions']+S.iloc[1:8].sort_values('share_once_occupied',ascending=False).index.tolist(); xs=np.linspace(0,42,1500)
for i,n in enumerate(names):
    r=S.loc[n]; lo,hi=(12,24) if i==0 else (r.lo*100,r.hi*100); ridge(b,xs,'#5B6B78' if i==0 else sh(nm(r.share_once_occupied*100)),r.share_once_occupied*100,lo,hi,i)
b.set_yticks(range(8),names); b.set_ylim(7.35,-1.05); b.set_xlim(-1,41); b.set_xticks([0,10,20,30,40]); b.set_xlabel('Suitable but empty places that\nonce held the genus (%)')
rows=[('last 23 My, main','Past 23 Myr (main test)'),('without Europe','Without Europe'),('woody genera','Woody genera only'),('>=500 km from living range','At least 500 km away'),('2+ collections','Two or more collections'),('last 5.3 My','Only past 5.3 Myr'),('only older than 23 My','Only older than 23 Myr')]
xs=np.linspace(np.log(.4),np.log(6.5),1500)
for i,(k,l) in enumerate(rows):
    r=O.loc[k]; ridge(c,xs,'#D97A2B' if i==0 else '#EBB27C',np.log(r.odds_ratio),np.log(r.lo),np.log(r.hi),i)
ridge(c,xs,'#B3BAC0',np.log(.96),np.log(.67),np.log(1.39),7)
c.axvline(0,color=INK,lw=.8,ls=(0,(4,3)),zorder=5); c.set_yticks(range(8),[l for _,l in rows]+['Random regions (control)']); c.set_ylim(7.35,-1.05); c.set_xlim(np.log(.45),np.log(6)); c.set_xticks(np.log([.5,1,2,4]),['0.5','1','2','4']); c.set_xlabel('Odds of being naturalized where\nthe genus once lived (odds ratio)')
for z in (b,c): z.tick_params(axis='y',length=0); z.spines['left'].set_visible(False); z.grid(axis='x',lw=.4,color='#E3E6E8'); z.set_axisbelow(True)
fig.text(.012,.985,'a',fontsize=10,fontweight='bold',va='top'); fig.text(.012,by+bh+.012,'b',fontsize=10,fontweight='bold'); fig.text(.485,by+bh+.012,'c',fontsize=10,fontweight='bold')
# Shows: Fig6_lost_places.png: Lost places and returns: world map of genera lost from regions that still suit them, with curves for the share of empty places once occupied (18% overall, 27% in Europe) and the odds of return (odds ratio 2.02, control 0.96).
# Changed: now a world map with circles for lost genera, and filled curves in place of the line-and-dot panels; the numbers are the same.
# Methods: Fig6_lost_places.png
# 1. Took plant fossils of the past 23 million years from the Paleobiology Database, matched to living genera under current and older names.
# 2. Tested the regions with at least five fossil collections; other land is gray.
# 3. In a, circles count genera with fossils in a region that still suits them but where they no longer live; land color is the estimate for the whole area from b.
# 4. In b, compared fossil finds in suitable but empty regions with the number expected had the genus always been there.
# 5. In c, compared regions within each genus, allowing for region, suitable area, climate difference and distance.
# 6. Bars under the curves are 95% intervals: from resampling genera in b (regions, for all regions) and clustered by genus in c; curves are normal shapes drawn from each estimate and its interval.
# 7. The control redraws the fossil regions at random 40 times; its bar is the 95% spread of those draws.
fig.savefig('Fig6_lost_places.png'); check_figure(fig,'Fig6_lost_places.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="AR C D H NEV O R S T W X_ Y_ Z _ a area ax b bh by c cax cb check_figure codes d dx dy e ee enumerate fig frame g h hi hs i k km l land lat left len lo lost lut m main n names nm o ok q r range ridge rows s sh sz top x xs y yk z zip", back=0)

# ── cell 77 · succeeded ────────────────────────────────────────────
import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; S=pd.read_csv(D+'share_once_occupied.csv').set_index('area'); O=pd.read_csv(D+'reestablishment_tests.csv').set_index('test'); T=pd.read_csv(W+'lost_regions.csv')
Z=np.load(W+'grids.npz'); R=Z['R']; land=landmask()
AR={'EUROPE':'Europe','NORTHERN AMERICA':'Northern America','ASIA-TEMPERATE':'Temperate Asia','ASIA-TROPICAL':'Tropical Asia','SOUTHERN AMERICA':'Southern America','AFRICA':'Africa','AUSTRALASIA':'Australasia'}
sh=LinearSegmentedColormap.from_list('sh',['#DCEBE6','#93CBBF','#4FA8B0','#26799C','#234B85']); nm=plt.Normalize(0,28)
lut=np.full(len(Z['codes'])+1,np.nan)
for r in T.itertuples(): lut[r.id]=S.share_once_occupied[AR[r.continent]]*100
g=np.where(land,lut[R],np.nan)
fig=plt.figure(figsize=(6.95,6.35)); H=6.95*(YMAX-YMIN)/(2*XMAX)/6.35
a=fig.add_axes([0,1-H-.025,1,H]); frame(a)
draw(a,warp(np.where(land,1.,np.nan)),ListedColormap([LAND]),z=1); draw(a,warp(g),sh,nm,z=2)
sz=lambda n:6*n+14
q=T[T.genera_lost>0].sort_values('genera_lost',ascending=False).copy()
# small shifts (degrees) so that circles in Europe and the western USA do not hide each other
for k,(dx,dy) in {'GER':(-.5,1.5),'POL':(6,2),'FRA':(-2.5,-1),'DEN':(1,4.5),'CZE':(4,-3.5),'HUN':(7,-3.5),'SWI':(.5,-2.5),'ITA':(3,-2.5),'GRB':(-1.5,1.5),'CAL':(-1.5,-1),'NEV':(4,1)}.items(): q.loc[q.code==k,['lon','lat']]+=[dx,dy]
x,y=ee(q.lon.values,q.lat.values)
a.scatter(x,y,s=sz(q.genera_lost.values),color='#E8944A',alpha=.95,edgecolor='white',lw=.7,zorder=6)
for X_,Y_,n in zip(x,y,q.genera_lost):
    if n>=9: a.text(X_,Y_,str(n),ha='center',va='center_baseline',fontsize=7,color='#1A242C',zorder=7)
yk=1-H-.052
cax=fig.add_axes([.10,yk-.004,.26,.013]); cb=fig.colorbar(plt.cm.ScalarMappable(nm,sh),cax=cax,orientation='horizontal'); cb.outline.set_visible(False); cb.set_ticks([0,10,20]); cb.ax.tick_params(length=2,labelsize=7,pad=1.5); cb.set_label('Suitable but empty places that once held the genus (%)',fontsize=7,labelpad=1.5)
hs=[plt.scatter([],[],s=sz(n),color='#E8944A',edgecolor='white',lw=.7) for n in (1,10,30)]
fig.legend(hs+[Patch(color=LAND)],['1','10','30 genera lost','Too few fossils'],loc='center left',bbox_to_anchor=(.47,yk-.008),ncols=4,fontsize=7,columnspacing=1.2,handletextpad=.6)
def ridge(ax,xs,c,m,lo,hi,y,h=.86):   # curve through the estimate and its 95% interval, each side with its own width
    s=np.where(xs<m,max(m-lo,1e-9)/1.96,(hi-m)/1.96); d=np.exp(-.5*((xs-m)/s)**2); ok=d>.004
    ax.fill_between(xs[ok],y,y-h*d[ok],color=c,alpha=.9,lw=0,zorder=2+y*.1)
    ax.plot([lo,hi],[y,y],color=INK,lw=1.4,solid_capstyle='butt',zorder=2.08+y*.1); ax.plot(m,y,'o',color='white',mec=INK,mew=1,ms=4.6,zorder=3+y*.1)
by=.085; bh=yk-.075-by-.02
b=fig.add_axes([.175,by,.285,bh]); c=fig.add_axes([.70,by,.275,bh])
names=['All regions']+S.iloc[1:8].sort_values('share_once_occupied',ascending=False).index.tolist(); xs=np.linspace(0,42,1500)
for i,n in enumerate(names):
    r=S.loc[n]; lo,hi=(12,24) if i==0 else (r.lo*100,r.hi*100); ridge(b,xs,'#5B6B78' if i==0 else sh(nm(r.share_once_occupied*100)),r.share_once_occupied*100,lo,hi,i)
b.set_yticks(range(8),names); b.set_ylim(7.35,-1.05); b.set_xlim(-1,41); b.set_xticks([0,10,20,30,40]); b.set_xlabel('Suitable but empty places\nthat once held the genus (%)',fontsize=8)
rows=[('last 23 My, main','Past 23 Myr (main test)'),('without Europe','Without Europe'),('woody genera','Woody genera only'),('>=500 km from living range','At least 500 km away'),('2+ collections','Two or more collections'),('last 5.3 My','Only past 5.3 Myr'),('only older than 23 My','Only older than 23 Myr')]
xs=np.linspace(np.log(.4),np.log(6.5),1500)
for i,(k,l) in enumerate(rows):
    r=O.loc[k]; ridge(c,xs,'#D97A2B' if i==0 else '#EBB27C',np.log(r.odds_ratio),np.log(r.lo),np.log(r.hi),i)
ridge(c,xs,'#B3BAC0',np.log(.96),np.log(.67),np.log(1.39),7)
c.axvline(0,color=INK,lw=.8,ls=(0,(4,3)),zorder=2.9); c.set_yticks(range(8),[l for _,l in rows]+['Random regions (control)']); c.set_ylim(7.35,-1.05); c.set_xlim(np.log(.4),np.log(6.3)); c.set_xticks(np.log([.5,1,2,4]),['0.5','1','2','4']); c.set_xlabel('Odds of being naturalized where\nthe genus once lived (odds ratio)',fontsize=8)
for z in (b,c): z.tick_params(axis='y',length=0); z.spines['left'].set_visible(False); z.grid(axis='x',lw=.4,color='#E3E6E8'); z.set_axisbelow(True)
fig.text(.012,.985,'a',fontsize=10,fontweight='bold',va='top'); fig.text(.012,by+bh+.012,'b',fontsize=10,fontweight='bold'); fig.text(.485,by+bh+.012,'c',fontsize=10,fontweight='bold')
# Shows: Fig6_lost_places.png: Lost places and returns: world map of genera lost from regions that still suit them, with curves for the share of empty places once occupied (18% overall, 27% in Europe) and the odds of return (odds ratio 2.02, control 0.96).
# Changed: circles are smaller and moved slightly apart in Europe and the western USA; axis titles are smaller.
# Methods: Fig6_lost_places.png
# 1. Took plant fossils of the past 23 million years from the Paleobiology Database, matched to living genera under current and older names.
# 2. Tested the regions with at least five fossil collections; other land is gray.
# 3. In a, circles count genera with fossils in a region that still suits them but where they no longer live; land color is the estimate for the whole area from b.
# 4. In b, compared fossil finds in suitable but empty regions with the number expected had the genus always been there.
# 5. In c, compared regions within each genus, allowing for region, suitable area, climate difference and distance.
# 6. Bars under the curves are 95% intervals: from resampling genera in b (regions, for all regions) and clustered by genus in c; curves are normal shapes drawn from each estimate and its interval.
# 7. The control redraws the fossil regions at random 40 times; its bar is the 95% spread of those draws.
fig.savefig('Fig6_lost_places.png'); check_figure(fig,'Fig6_lost_places.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D W c fo g", back=0)

# ── cell 78 · succeeded ────────────────────────────────────────────
import os,pandas as pd,numpy as np
W=os.environ['WORK_DIR']+'/.cache/'; D=os.environ['WORK_DIR']+'/'
g=pd.read_csv(D+'restricted_genera_past_ranges.csv'); print(g.shape); print(g.dtypes); print(g.head(5).to_string())
fo=pd.read_pickle(W+'fo.pkl'); print(type(fo)); print(fo.shape,fo.columns.tolist()); print(fo.head(3).T.to_string())
for c in g.columns:
    if g[c].nunique()<12: print(g[c].value_counts(dropna=False).to_string())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D G W c cont fo g h hm home k km len n q r s", back=0)

# ── cell 79 · succeeded ────────────────────────────────────────────
import os,pandas as pd,numpy as np
from scipy.stats import beta
W=os.environ['WORK_DIR']+'/.cache/'; D=os.environ['WORK_DIR']+'/'
G=pd.read_csv(D+'restricted_genera_past_ranges.csv'); fo=pd.read_pickle(W+'fo.pkl'); hm=G.set_index('genus').living_home
print('another continent but not >500 km:',int((G.another_continent&~G.beyond_500km).sum()),'fo genera',fo.g.nunique(),'outc genera',fo[fo.outc].g.nunique(), set(fo[fo.outc].g)==set(G[G.another_continent].genus))
print([c for c in fo.columns if fo[c].astype(str).isin(['EUROPE','Asia']).any()])
q=fo[fo.outc][['g','cont']].drop_duplicates(); q['home']=q.g.map(hm); print(pd.crosstab(q.home,q.cont).to_string()); print(len(q))
for h in ['All']+G.living_home.value_counts().index.tolist():
    s=G if h=='All' else G[G.living_home==h]; n=len(s); r=[h,n]
    for c in ('beyond_500km','another_continent'):
        k=int(s[c].sum()); r+=[k,round(100*k/n),round(100*(0 if k==0 else beta.ppf(.025,k,n-k+1))),round(100*(1 if k==n else beta.ppf(.975,k+1,n-k)))]
    print(r)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A B CO D FH G H L MK NM None O On P RED W X Y a ax b br c check_figure col cont ctr dx ee enumerate f fc fig fo frame full g gl h hm home hs i j k k2 km l la land left len lo mk n o off om p per pl pr q r range rb s sr t t_ top tot u un v v3 w wd x x_ y y0 y1 y_ z", back=0)

# ── cell 80 · succeeded ────────────────────────────────────────────
import os,pickle
hs=open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read(); exec(hs.replace('LON0=11.','LON0=150.'))
from scipy.stats import beta
from matplotlib.path import Path
D=os.environ['WORK_DIR']+'/'; land=landmask()
f=pickle.load(open(W+'fig.pkl','rb')); la=lambda c:90-(c//4320+.5)/12; lo=lambda c:(c%4320+.5)/12-180; RED='#B3261E'
fo=pd.read_pickle(W+'fo.pkl'); G=pd.read_csv(D+'restricted_genera_past_ranges.csv'); hm=G.set_index('genus').living_home; fo=fo.assign(la=la(fo.cell.values),lo=lo(fo.cell.values)); u=fo.assign(a=(fo.la//4),o=(fo.lo//4)).drop_duplicates(['g','a','o'])
CO={'Asia':TEAL,'NORTHERN AMERICA':'#B8841A','SOUTHERN AMERICA':RUST,'AUSTRALASIA':PLUM,'PACIFIC':'#5E7025'}; NM={'Asia':'Asia','NORTHERN AMERICA':'Northern America','SOUTHERN AMERICA':'Southern America','AUSTRALASIA':'Australasia','PACIFIC':'Pacific islands','AFRICA':'Africa','EUROPE':'Europe'}; MK={'Asia':'o','NORTHERN AMERICA':'s','SOUTHERN AMERICA':'D','AUSTRALASIA':'v','PACIFIC':'P'}
H=7.0*(YMAX-YMIN)/(2*XMAX); B=3.0; FH=H+B+.2; fig=plt.figure(figsize=(7.0,FH)); ax=fig.add_axes([0,B/FH,1,H/FH]); frame(ax); draw(ax,warp(np.where(land,1.,np.nan)),ListedColormap([LAND]))
v3=lambda a,o:np.array([np.cos(np.radians(a))*np.cos(np.radians(o)),np.cos(np.radians(a))*np.sin(np.radians(o)),np.sin(np.radians(a))])
for r in u.itertuples():
    p=v3(*f['ctr'][r.g]); q=v3(r.la,r.lo); om=np.arccos(np.clip(p@q,-1,1)); s=np.linspace(0,1,120)[:,None]; z=(np.sin((1-s)*om)*p+np.sin(s*om)*q)/np.sin(om); A=np.degrees(np.arcsin(z[:,2])); O=np.degrees(np.arctan2(z[:,1],z[:,0])); x,y=ee(O,A); br=np.r_[False,np.abs(np.diff(x))>1]; x=np.where(br|(A>79.8)|(A<-56),np.nan,x); ax.plot(x,y,color=CO[hm[r.g]],lw=.5,alpha=.38,zorder=3)
ax.scatter(*ee(u.lo.values,u.la.values),s=9,marker='^',color=RED,edgecolor='white',lw=.2,zorder=5)
for h in CO:
    P=np.array([f['ctr'][g] for g in f['ctr'] if hm[g]==h]); ax.scatter(*ee(P[:,1],P[:,0]),s=22,marker=MK[h],color=CO[h],edgecolor='white',lw=.5,zorder=6)
frame(ax,False)
fig.legend(handles=[Line2D([],[],marker='^',ls='',color=RED,ms=4,label='Fossil site beyond the living range')]+[Line2D([],[],marker=MK[h],ls='',color=CO[h],mec='white',ms=6,label='Lives in '+NM[h]) for h in CO],loc='upper center',bbox_to_anchor=(.5,(B-.02)/FH),ncols=3,columnspacing=1.4,handletextpad=.3)
# lower panels: axes in inches
YB=B-.5; b=fig.add_axes([0,0,4.35/7,YB/FH]); b.set_xlim(0,4.35); b.set_ylim(0,YB); b.axis('off'); c=fig.add_axes([4.35/7,0,2.65/7,YB/FH]); c.set_xlim(0,2.65); c.set_ylim(0,YB); c.axis('off')
CI=lambda k,n:f'{100*k/n:.0f}% ({100*(0 if k==0 else beta.ppf(.025,k,n-k+1)):.0f}–{100*(1 if k==n else beta.ppf(.975,k+1,n-k)):.0f})'
from matplotlib.colors import to_rgb
tint=lambda col,t:tuple(1-(1-v)*t for v in to_rgb(col))
y=YB-.17; b.text(1.18,y,'One mark per genus',fontsize=7,va='center',color='#55616B'); b.text(3.23,y+.05,'>500 km\nbeyond range',fontsize=7,ha='center',va='center',color='#55616B',linespacing=1); b.text(4.0,y+.05,'On another\ncontinent',fontsize=7,ha='center',va='center',color='#55616B',linespacing=1); y-=.27
dx=.088; PER=20
for h in ['Asia','AUSTRALASIA','SOUTHERN AMERICA','PACIFIC','NORTHERN AMERICA','AFRICA']:
    q=G[G.living_home==h]; n=len(q); k2=int(q.another_continent.sum()); k1=int(q.beyond_500km.sum()); nr=int(np.ceil(n/PER)); col=CO.get(h,'#7B858D'); mk=MK.get(h,'o'); yc=y-(nr-1)*dx/2
    for i in range(n):
        X=1.2+(i%PER)*dx; Y=y-(i//PER)*dx; fc=col if i<k2 else (tint(col,.42) if i<k1 else 'white'); b.plot(X,Y,mk,ms=5.1 if mk in 'ovP' else 4.4,mfc=fc,mec=col if i<k1 else '#B4BCC2',mew=.55)
    b.text(1.1,yc,f'{NM[h]} ({n})',ha='right',va='center',fontsize=8,color=INK); 
    if n>1: b.text(3.23,yc,CI(k1,n),ha='center',va='center',fontsize=7,color=INK); b.text(4.0,yc,CI(k2,n),ha='center',va='center',fontsize=7,color=INK)
    else: b.text(3.23,yc,'0 of 1',ha='center',va='center',fontsize=7,color=INK); b.text(4.0,yc,'0 of 1',ha='center',va='center',fontsize=7,color=INK)
    y-=(nr-1)*dx+.225
b.plot([.05,4.33],[y+.115]*2,color='#C5CCD2',lw=.6); n=len(G)
b.text(1.1,y,f'All genera ({n})',ha='right',va='center',fontsize=8,color=INK,fontweight='bold'); b.text(3.23,y,CI(int(G.beyond_500km.sum()),n),ha='center',va='center',fontsize=7,fontweight='bold',color=INK); b.text(4.0,y,CI(int(G.another_continent.sum()),n),ha='center',va='center',fontsize=7,fontweight='bold',color=INK)
y-=.27
for X,fc,mec,t in ((.42,INK,INK,'Another continent'),(1.62,tint(INK,.42),INK,'>500 km, same continent'),(3.13,'white','#B4BCC2','Near living range only')): b.plot(X,y,'o',ms=5.1,mfc=fc,mec=mec,mew=.55); b.text(X+.09,y,t,fontsize=7,va='center',color=INK)
# flows
q=fo[fo.outc][['g','cont']].drop_duplicates(); q['home']=q.g.map(hm); X=pd.crosstab(q.home,q.cont)
L=['Asia','SOUTHERN AMERICA','AUSTRALASIA','PACIFIC','NORTHERN AMERICA']; Rr=['NORTHERN AMERICA','EUROPE','SOUTHERN AMERICA','AUSTRALASIA']; X=X.reindex(index=L,columns=Rr,fill_value=0); tot=X.values.sum(); assert tot==len(q)
top=YB-.42; hgt=1.78; gl=.075; gr=.12; ul=(hgt-gl*(len(L)-1))/tot; ur=(hgt-gr*(len(Rr)-1))/tot; un=min(ul,ur); xl,xr,wd=.78,1.86,.07
def start(tots,gap): 
    full=sum(tots)*un+gap*(len(tots)-1); o=[]; y=top-(hgt-full)/2
    for t_ in tots: o.append(y); y-=t_*un+gap
    return o
sl=start(X.sum(1).tolist(),gl); sr=start(X.sum(0).tolist(),gr); pl=list(sl); pr=list(sr)
for i,h in enumerate(L):
    for j,k in enumerate(Rr):
        v=X.iloc[i,j]
        if v==0: continue
        w=v*un; y0,y1=pl[i],pr[j]; xm=(xl+wd+xr)/2; P_=Path([(xl+wd,y0),(xm,y0),(xm,y1),(xr,y1),(xr,y1-w),(xm,y1-w),(xm,y0-w),(xl+wd,y0-w),(xl+wd,y0)],[1,4,4,4,2,4,4,4,79]); c.add_patch(PathPatch(P_,fc=CO[h],alpha=.55,lw=0)); pl[i]-=w; pr[j]-=w
    t_=X.iloc[i].sum(); c.add_patch(plt.Rectangle((xl,sl[i]-t_*un),wd,t_*un,color=CO[h],lw=0)); c.text(xl-.05,sl[i]-t_*un/2,NM[h].replace(' ','\n'),ha='right',va='center',fontsize=7,color=INK,linespacing=.95)
for j,k in enumerate(Rr):
    t_=X.iloc[:,j].sum(); c.add_patch(plt.Rectangle((xr,sr[j]-t_*un),wd,t_*un,color='#55616B',lw=0)); c.text(xr+wd+.05,sr[j]-t_*un/2,f'{NM[k]}'.replace(' ','\n')+f' ({t_})',ha='left',va='center',fontsize=7,color=INK,linespacing=.95)
c.text(xl+wd,YB-.17,'Lives in',ha='right',va='center',fontsize=7,color='#55616B'); c.text(xr,YB-.17,'Fossils also in',ha='left',va='center',fontsize=7,color='#55616B')
for l,x_,y_ in (('a',.012,B+H-.03),('b',.012,YB-.2),('c',4.45/7,YB-.2)): fig.text(x_,y_/FH,l,weight='bold',fontsize=10)
# Shows: Fig5_fossil_ranges.png: Past ranges of restricted genera: map with lines from living centers to fossil sites, one mark per genus by continent, and flows to other continents. 58 of 126 genera have fossils over 500 km beyond the living range, 38 on another continent.
# Changed: the two dot-and-line panels are now one mark per genus and a flow diagram; the map is the same.
# Methods: Fig5_fossil_ranges.png
# 1. Took genera native today to ten or fewer botanical regions that have securely named fossils of the past 66 million years.
# 2. Drew great-circle lines from the center of each genus's most recorded living region to its fossil sites more than 500 km beyond the living range.
# 3. Drew one site per genus and 4-degree square; sites are at their present positions, not corrected for continental drift.
# 4. In b, drew one mark for each genus and gave shares with exact 95% binomial intervals.
# 5. In c, counted each genus once for every other continent where it has fossils more than 500 km beyond the living range.
fig.savefig('Fig5_fossil_ranges.png'); check_figure(fig,'Fig5_fossil_ranges.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="A B C1 C2 CI CO D FH G H L MK NM None O On P PER P_ RED Rr V W X Y YB a ax b br c check_figure col cont ctr dx ee enumerate f fc fig fo frame g gl gr h hgt hm home hs i j k k1 k2 km l la land left len lo mec mk n nr o off om p per pl pr q r range rb s sl sr start t t_ tint top tot u un v v3 w wd x x_ xl xm xr y y0 y1 y_ yc z", back=0)

# ── cell 81 · succeeded ────────────────────────────────────────────
import os,pickle
hs=open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read(); exec(hs.replace('LON0=11.','LON0=150.'))
from scipy.stats import beta
from matplotlib.path import Path
from matplotlib.colors import to_rgb
D=os.environ['WORK_DIR']+'/'; land=landmask()
f=pickle.load(open(W+'fig.pkl','rb')); la=lambda c:90-(c//4320+.5)/12; lo=lambda c:(c%4320+.5)/12-180; RED='#B3261E'
fo=pd.read_pickle(W+'fo.pkl'); G=pd.read_csv(D+'restricted_genera_past_ranges.csv'); hm=G.set_index('genus').living_home; fo=fo.assign(la=la(fo.cell.values),lo=lo(fo.cell.values)); u=fo.assign(a=(fo.la//4),o=(fo.lo//4)).drop_duplicates(['g','a','o'])
CO={'Asia':TEAL,'NORTHERN AMERICA':'#B8841A','SOUTHERN AMERICA':RUST,'AUSTRALASIA':PLUM,'PACIFIC':'#5E7025'}; NM={'Asia':'Asia','NORTHERN AMERICA':'Northern America','SOUTHERN AMERICA':'Southern America','AUSTRALASIA':'Australasia','PACIFIC':'Pacific islands','AFRICA':'Africa','EUROPE':'Europe'}; MK={'Asia':'o','NORTHERN AMERICA':'s','SOUTHERN AMERICA':'D','AUSTRALASIA':'v','PACIFIC':'P'}
H=7.0*(YMAX-YMIN)/(2*XMAX); B=3.0; FH=H+B+.2; fig=plt.figure(figsize=(7.0,FH)); ax=fig.add_axes([0,B/FH,1,H/FH]); frame(ax); draw(ax,warp(np.where(land,1.,np.nan)),ListedColormap([LAND]))
v3=lambda a,o:np.array([np.cos(np.radians(a))*np.cos(np.radians(o)),np.cos(np.radians(a))*np.sin(np.radians(o)),np.sin(np.radians(a))])
for r in u.itertuples():
    p=v3(*f['ctr'][r.g]); q=v3(r.la,r.lo); om=np.arccos(np.clip(p@q,-1,1)); s=np.linspace(0,1,120)[:,None]; z=(np.sin((1-s)*om)*p+np.sin(s*om)*q)/np.sin(om); A=np.degrees(np.arcsin(z[:,2])); O=np.degrees(np.arctan2(z[:,1],z[:,0])); x,y=ee(O,A); br=np.r_[False,np.abs(np.diff(x))>1]; x=np.where(br|(A>79.8)|(A<-56),np.nan,x); ax.plot(x,y,color=CO[hm[r.g]],lw=.5,alpha=.38,zorder=3)
ax.scatter(*ee(u.lo.values,u.la.values),s=9,marker='^',color=RED,edgecolor='white',lw=.2,zorder=5)
for h in CO:
    P=np.array([f['ctr'][g] for g in f['ctr'] if hm[g]==h]); ax.scatter(*ee(P[:,1],P[:,0]),s=22,marker=MK[h],color=CO[h],edgecolor='white',lw=.5,zorder=6)
frame(ax,False)
fig.legend(handles=[Line2D([],[],marker='^',ls='',color=RED,ms=4,label='Fossil site beyond the living range')]+[Line2D([],[],marker=MK[h],ls='',color=CO[h],mec='white',ms=6,label='Lives in '+NM[h]) for h in CO],loc='upper center',bbox_to_anchor=(.5,(B-.02)/FH),ncols=3,columnspacing=1.4,handletextpad=.3)
# lower panels: axes in inches
YB=B-.5; b=fig.add_axes([0,0,4.4/7,YB/FH]); b.set_xlim(0,4.4); b.set_ylim(0,YB); b.axis('off'); c=fig.add_axes([4.4/7,0,2.6/7,YB/FH]); c.set_xlim(0,2.6); c.set_ylim(0,YB); c.axis('off')
CI=lambda k,n:f'{100*k/n:.0f}% ({100*(0 if k==0 else beta.ppf(.025,k,n-k+1)):.0f}–{100*(1 if k==n else beta.ppf(.975,k+1,n-k)):.0f})'
tint=lambda col,t:tuple(1-(1-v)*t for v in to_rgb(col))
C1,C2=3.27,4.04; y=YB-.17; b.text(1.13,y,'One mark per genus',fontsize=7,va='center',color='#55616B'); b.text(C1,y,'>500 km\nbeyond range',fontsize=7,ha='center',va='center',color='#55616B',linespacing=1); b.text(C2,y,'On another\ncontinent',fontsize=7,ha='center',va='center',color='#55616B',linespacing=1); y-=.29
dx=.0935; PER=18
for h in ['Asia','AUSTRALASIA','SOUTHERN AMERICA','PACIFIC','NORTHERN AMERICA','AFRICA']:
    q=G[G.living_home==h]; n=len(q); k2=int(q.another_continent.sum()); k1=int(q.beyond_500km.sum()); nr=int(np.ceil(n/PER)); col=CO.get(h,'#7B858D'); mk=MK.get(h,'o'); yc=y-(min(nr,3)-1)*dx/2
    for i in range(n):
        X=1.17+(i%PER)*dx; Y=y-(i//PER)*dx; fc=col if i<k2 else (tint(col,.42) if i<k1 else 'white'); b.plot(X,Y,mk,ms={'D':4.3,'s':4.8}.get(mk,5.3),mfc=fc,mec=col if i<k1 else '#B4BCC2',mew=.55)
    b.text(1.07,yc,f'{NM[h]} ({n})',ha='right',va='center',fontsize=8,color=INK)
    b.text(C1,yc,CI(k1,n) if n>1 else '0 of 1',ha='center',va='center',fontsize=7,color=INK); b.text(C2,yc,CI(k2,n) if n>1 else '0 of 1',ha='center',va='center',fontsize=7,color=INK)
    y-=(nr-1)*dx+.205
b.plot([.05,4.36],[y+.1]*2,color='#C5CCD2',lw=.6); n=len(G); y-=.01
b.text(1.07,y,f'All genera ({n})',ha='right',va='center',fontsize=8,color=INK,fontweight='bold'); b.text(C1,y,CI(int(G.beyond_500km.sum()),n),ha='center',va='center',fontsize=7,fontweight='bold',color=INK); b.text(C2,y,CI(int(G.another_continent.sum()),n),ha='center',va='center',fontsize=7,fontweight='bold',color=INK)
y-=.25
for X,fc,mec,t in ((.42,INK,INK,'Another continent'),(1.62,tint(INK,.42),INK,'>500 km, same continent'),(3.13,'white','#B4BCC2','No fossils >500 km away')): b.plot(X,y,'o',ms=5.3,mfc=fc,mec=mec,mew=.55); b.text(X+.09,y,t,fontsize=7,va='center',color=INK)
# flows from living home to the other continents with fossils
q=fo[fo.outc][['g','cont']].drop_duplicates(); q['home']=q.g.map(hm); X=pd.crosstab(q.home,q.cont)
L=['Asia','SOUTHERN AMERICA','AUSTRALASIA','PACIFIC','NORTHERN AMERICA']; Rr=['NORTHERN AMERICA','EUROPE','SOUTHERN AMERICA','AUSTRALASIA']; X=X.reindex(index=L,columns=Rr,fill_value=0); V=X.values; tot=V.sum(); assert tot==len(q)
top=YB-.36; hgt=1.95; gl=.15; gr=.15; un=min((hgt-gl*4)/tot,(hgt-gr*3)/tot); xl,xr,wd=.75,1.74,.07
def start(tots,gap):
    y=top-(hgt-sum(tots)*un-gap*(len(tots)-1))/2; o=[]
    for t_ in tots: o.append(y); y-=t_*un+gap
    return o
sl=start(V.sum(axis=1),gl); sr=start(V.sum(axis=0),gr); pl=list(sl); pr=list(sr)
for i,h in enumerate(L):
    for j,k in enumerate(Rr):
        if V[i,j]==0: continue
        w=V[i,j]*un; y0,y1=pl[i],pr[j]; xm=(xl+wd+xr)/2; P_=Path([(xl+wd,y0),(xm,y0),(xm,y1),(xr,y1),(xr,y1-w),(xm,y1-w),(xm,y0-w),(xl+wd,y0-w),(xl+wd,y0)],[1,4,4,4,2,4,4,4,79]); c.add_patch(PathPatch(P_,fc=CO[h],alpha=.55,lw=0)); pl[i]-=w; pr[j]-=w
    t_=V[i].sum(); c.add_patch(plt.Rectangle((xl,sl[i]-t_*un),wd,t_*un,color=CO[h],lw=0)); c.text(xl-.05,sl[i]-t_*un/2,NM[h].replace(' ','\n'),ha='right',va='center',fontsize=7,color=INK,linespacing=.95)
for j,k in enumerate(Rr):
    t_=V[:,j].sum(); c.add_patch(plt.Rectangle((xr,sr[j]-t_*un),wd,t_*un,color='#55616B',lw=0)); c.text(xr+wd+.05,sr[j]-t_*un/2,NM[k].replace(' ','\n')+f' ({t_})',ha='left',va='center',fontsize=7,color=INK,linespacing=.95)
c.text(xl+wd,YB-.17,'Lives in',ha='right',va='center',fontsize=7,color='#55616B'); c.text(xr,YB-.17,'Fossils also in',ha='left',va='center',fontsize=7,color='#55616B')
for l,x_,y_ in (('a',.012,B+H-.03),('b',.012,YB-.2),('c',4.5/7,YB-.2)): fig.text(x_,y_/FH,l,weight='bold',fontsize=10)
# Shows: Fig5_fossil_ranges.png: Past ranges of restricted genera: map with lines from living centers to fossil sites, one mark per genus by continent, and flows to other continents. 58 of 126 genera have fossils over 500 km beyond the living range, 38 on another continent.
# Changed: the two dot-and-line panels are now one mark per genus and a flow diagram, with wider spacing; the map is the same.
# Methods: Fig5_fossil_ranges.png
# 1. Took genera native today to ten or fewer botanical regions that have securely named fossils of the past 66 million years.
# 2. Drew great-circle lines from the center of each genus's most recorded living region to its fossil sites more than 500 km beyond the living range.
# 3. Drew one site per genus and 4-degree square; sites are at their present positions, not corrected for continental drift.
# 4. In b, drew one mark for each genus and gave shares with exact 95% binomial intervals.
# 5. In c, counted each genus once for every other continent where it has fossils more than 500 km beyond the living range.
fig.savefig('Fig5_fossil_ranges.png'); check_figure(fig,'Fig5_fossil_ranges.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="PER dx x", back=0)

# ── cell 82 · succeeded ────────────────────────────────────────────
import os,json
# Same drawing as the cell before this one, with 19 marks per row instead of 18, so that no single mark is left on a row
nb=json.load(open(os.environ['WORK_DIR']+'/notebook.ipynb')); code=[''.join(x['source']) for x in nb['cells'] if x['cell_type']=='code' and 'dx=.0935; PER=18' in ''.join(x['source']) and 'nb=json' not in ''.join(x['source'])][-1]
assert code.count('dx=.0935; PER=18')==1
# Shows: Fig5_fossil_ranges.png: Past ranges of restricted genera: map with lines from living centers to fossil sites, one mark per genus by continent, and flows to other continents. 58 of 126 genera have fossils over 500 km beyond the living range, 38 on another continent.
# Changed: 19 marks per row in panel b instead of 18; nothing else.
# Methods: Fig5_fossil_ranges.png
# 1. Took genera native today to ten or fewer botanical regions that have securely named fossils of the past 66 million years.
# 2. Drew great-circle lines from the center of each genus's most recorded living region to its fossil sites more than 500 km beyond the living range.
# 3. Drew one site per genus and 4-degree square; sites are at their present positions, not corrected for continental drift.
# 4. In b, drew one mark for each genus and gave shares with exact 95% binomial intervals.
# 5. In c, counted each genus once for every other continent where it has fossils more than 500 km beyond the living range.
exec(code.replace('dx=.0935; PER=18','dx=.0905; PER=19'))

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="R W Z area b codes d dd g i km la land lat lo n p q r u use z", back=0)

# ── cell 83 · succeeded ────────────────────────────────────────────
import os,numpy as np,pandas as pd
W=os.environ['WORK_DIR']+'/.cache/'; u=np.load(W+'unfilled.npz'); n=np.load(W+'inside.npz'); Z=np.load(W+'grids.npz'); codes=Z['codes']; R=Z['R'].ravel()[u['cell']]
la=90-(u['cell']//4320+.5)/12; lo=(u['cell']%4320+.5)/12-180; km=np.cos(np.radians(la))
dd=pd.read_csv('downloads/wcvp/wcvp_distribution.csv',sep='|',quoting=3,dtype=str,usecols=['area_code_l3','area']).dropna().drop_duplicates('area_code_l3').set_index('area_code_l3')
d=pd.DataFrame({'r':codes[R-1],'u':u['n']*km,'i':n['n']*km,'km':km,'la':la*km,'lo':lo*km}); g=d.groupby('r').sum(); g=g.div(g.km,axis=0).join(dd)
print(g[g.area.isin(['New Caledonia','Brazil Southeast','Portugal','KwaZulu-Natal','Sicilia','DR Congo','Zaire','Congo','India'])].round(1).to_string())
b=np.floor(la/2)*2+1; p=pd.DataFrame({'b':b,'u':u['n']*km,'i':n['n']*km,'km':km}).groupby('b').sum(); q=pd.DataFrame({'lat':p.index,'in_use':(p.i/p.km).values,'not_reached':(p.u/p.km).values,'land':p.km.values}); print(q.round(1).to_string())
q.to_csv(W+'lat_profile.csv',index=False); g.to_csv(W+'region_means.csv')
z=(np.abs(la)<=23.44); print('tropics in use, not reached',(n['n']*km)[z].sum()/km[z].sum(),(u['n']*km)[z].sum()/km[z].sum(),'outside',(n['n']*km)[~z].sum()/km[~z].sum(),(u['n']*km)[~z].sum()/km[~z].sum())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="FH GAP H N NAT P S W X Y a ax b bn by c cax cb check_figure cm col cx d ee enumerate f fc fig frame g i k km l land len log mec n nm o p pe per q r range u use v x1 y0 y1 yy z", back=0)

# ── cell 84 · succeeded ────────────────────────────────────────────
import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
import matplotlib.patheffects as pe
land=landmask(); u=np.load(W+'unfilled.npz'); n=np.load(W+'inside.npz'); P=pd.read_csv(W+'lat_profile.csv'); g=pd.read_csv(W+'region_means.csv').set_index('r')
bn=[0,1,10,30,100,300,1000,2000,3000,4000,6000]; cm=ListedColormap(SEQ(np.linspace(0,1,len(bn)-1))); nm=BoundaryNorm(bn,len(bn)-1)
MW=5.85; H=MW*(YMAX-YMIN)/(2*XMAX); GAP=.42; Y0=.62; FH=Y0+2*H+GAP+.3; fig=plt.figure(figsize=(7.0,FH))
# code: name, label lon, lat, horizontal alignment
LB={'POR':('Portugal',-37,44),'SIC':('Sicily',13,22),'BZL':('Southeastern Brazil',-20,-31),'NAT':('KwaZulu-Natal',56,-36),'NWC':('New Caledonia',166,-10),'ZAI':('DR Congo',-9,-9),'IND':('India',63,6)}
halo=[pe.withStroke(linewidth=1.8,foreground='white')]
for k,(d,l,tt,col,c) in enumerate([(n,'a','Climate in use: species with a native record within 200 km','i','in_use'),(u,'b','Climate not reached: species with no native record within 200 km','u','not_reached')]):
    y0=Y0+(1-k)*(H+GAP); ax=fig.add_axes([0,y0/FH,MW/7,H/FH]); frame(ax); draw(ax,warp(grid10(d['cell'],d['n'],land)),cm,nm)
    for r,(nam,X,Y) in LB.items():
        x1,y1=ee(X,Y); x2,y2=ee(g.lo[r],g.la[r]); ax.plot([x1,x2],[y1,y2],color='white',lw=1.8,zorder=10); ax.plot([x1,x2],[y1,y2],color=INK,lw=.6,zorder=11); ax.plot(x2,y2,'o',ms=2.6,mfc='white',mec=INK,mew=.7,zorder=12)
        ax.text(x1,y1,f'{nam}\n{g[col][r]:,.0f}',ha='center',va='center',fontsize=7,color=INK,linespacing=1,zorder=13,bbox=dict(fc='white',ec='none',alpha=.85,pad=1),path_effects=halo)
    p=fig.add_axes([(MW+.22)/7,y0/FH,(6.93-MW-.22)/7,H/FH]); q=P[(P.lat>-57)&(P.lat<80)]; yy=ee(0*q.lat.values,q.lat.values)[1]; v=np.maximum(q[c].values,1)
    p.fill_betweenx(yy,1,v,color='#4FA8B0',alpha=.35,lw=0); p.plot(v,yy,color='#1F6E8C',lw=1.3); p.set_xscale('log'); p.set_xlim(1,3000); p.set_ylim(YMIN*1.004,YMAX*1.004); p.set_xticks([1,10,100,1000],['1','10','100','1,000']); p.minorticks_off(); p.tick_params(labelsize=7,length=2)
    p.set_yticks([ee(0,z)[1] for z in (-30,0,30,60)],['30°S','0°','30°N','60°N']); p.grid(lw=.4,color='#E3E6E8'); p.set_axisbelow(True)
    if k==0: p.set_title('Average by latitude',fontsize=8,loc='center',pad=4)
    else: p.set_xlabel('Species per cell',fontsize=8,labelpad=2)
    fig.text(.012,(y0+H+.05)/FH,l,weight='bold',fontsize=10,va='bottom'); fig.text(.04,(y0+H+.055)/FH,tt,fontsize=9,va='bottom')
cx=fig.add_axes([.17,.40/FH,.5,.09/FH]); cb=fig.colorbar(matplotlib.cm.ScalarMappable(nm,cm),cax=cx,orientation='horizontal',spacing='uniform'); cb.set_ticks(bn[:-1]); cb.set_ticklabels(['0','1','10','30','100','300','1,000','2,000','3,000','4,000']); cb.outline.set_linewidth(.4); cx.tick_params(length=2,width=.5); cb.set_label('Number of narrow-range species',labelpad=1)
# Shows: Fig1_world_maps.png: Climate in use and not reached: two world maps of species counts with averages by latitude and seven labeled places. New Caledonia suits 2,930 absent species per cell on average, and the Democratic Republic of the Congo 1,496.
# Changed: added averages for seven places and a side panel of averages by latitude for each map.
# Methods: Fig1_world_maps.png
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range center.
# 2. Set each species' climate range as the middle 95% of its native values for five temperature and rainfall variables.
# 3. In a, counted for each map cell the species whose climate occurs there and that have a native record within 200 km.
# 4. In b, counted the species whose climate occurs there but that have no native record within 200 km.
# 5. Counted on every second cell each way of a 5-minute grid; drawn on the Equal Earth projection, which keeps areas true.
# 6. Averaged the counts, weighted by land area, over each labeled botanical region and over bands of 2 degrees of latitude; averages below 1 are drawn at 1.
fig.savefig('Fig1_world_maps.png'); check_figure(fig,'Fig1_world_maps.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="K code k nb p s x", back=0)

# ── cell 85 · succeeded ────────────────────────────────────────────
import os,json
# Same drawing as the cell before this one, with the last tick of the side panels written 1k so that the tick labels do not touch
nb=json.load(open(os.environ['WORK_DIR']+'/notebook.ipynb')); K="['1','10','100','1,000']); p.minorticks_off()"; code=[s for s in (''.join(x['source']) for x in nb['cells'] if x['cell_type']=='code') if K in s and 'nb=json' not in s][-1]
assert code.count(K)==1
# Shows: Fig1_world_maps.png: Climate in use and not reached: two world maps of species counts with averages by latitude and seven labeled places. New Caledonia suits 2,930 absent species per cell on average, and the Democratic Republic of the Congo 1,496.
# Changed: one tick label in the side panels.
# Methods: Fig1_world_maps.png
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range center.
# 2. Set each species' climate range as the middle 95% of its native values for five temperature and rainfall variables.
# 3. In a, counted for each map cell the species whose climate occurs there and that have a native record within 200 km.
# 4. In b, counted the species whose climate occurs there but that have no native record within 200 km.
# 5. Counted on every second cell each way of a 5-minute grid; drawn on the Equal Earth projection, which keeps areas true.
# 6. Averaged the counts, weighted by land area, over each labeled botanical region and over bands of 2 degrees of latitude; averages below 1 are drawn at 1.
exec(code.replace(K,K.replace('1,000','1k')))

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="B C C1 C2 CC CL D FH FW I M N NC P T _ a al ax b by c check_figure cl_ col d e eff f f1 far fig h hi hi_ j k km l lab land left len lo lo_ log m main mec mk n near o od ok p q r range ridge s sea sets t v x xs xx y y0 y_ yt yy z zip", back=0)

# ── cell 86 · succeeded ────────────────────────────────────────────
import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; GR='#55616B'; DOT=dict(color='white',mec=INK,mew=1)
def ridge(ax,xs,c,m,lo,hi,y,h=.86,al=.9,z=2,bar=True,ls='-'):   # curve through the estimate and its 95% interval, each side with its own width
    s=np.where(xs<m,max(m-lo,1e-9)/1.96,max(hi-m,1e-9)/1.96); d=np.exp(-.5*((xs-m)/s)**2); ok=d>.004
    ax.fill_between(xs[ok],y,y-h*d[ok],color=c,alpha=al,lw=0,zorder=z)
    if bar: ax.plot([lo,hi],[y,y],color=INK,lw=1.4,solid_capstyle='butt',zorder=z+.3); ax.plot(m,y,'o',ms=4.6,zorder=z+.6,**DOT)
# ---------- figure 2
t=pd.read_csv(D+'climate_classes_by_continent.csv',index_col=0); C1=pd.read_csv(D+'climate_bound_by_records.csv'); C2=pd.read_csv(D+'real_vs_random_ranges.csv')
FW,FH=6.95,5.0; fig=plt.figure(figsize=(FW,FH)); a=fig.add_axes([.215,.155,.345,.765]); b=fig.add_axes([.69,.62,.30,.30]); c=fig.add_axes([.69,.155,.30,.315])
od=[('All','All species'),('PACIFIC','Pacific'),('AUSTRALASIA','Australasia'),('AFRICA','Africa'),('ASIA-TEMPERATE','Temperate Asia'),('ASIA-TROPICAL','Tropical Asia'),('NORTHERN AMERICA','Northern America'),('SOUTHERN AMERICA','Southern America'),('EUROPE','Europe'),('India','India')]
CL=[('bound','#D97A2B','Almost none elsewhere'),('far','#F2D49B','Only distant connected land'),('sea','#26799C','Across sea'),('near','#B5DCD3','Connected land within 1,000 km')]; yy=np.r_[0,np.arange(1.35,9.35),9.7]
for y,(k,l) in zip(yy,od):
    x=0
    for cl_,col,lab in CL:
        v=t.loc[k,cl_]*100; a.barh(y,v,left=x,color=col,edgecolor='white',lw=.9,height=.82)
        if v>=6: a.text(x+v/2,y,f'{v:.0f}',ha='center',va='center_baseline',fontsize=7,color='white' if cl_=='sea' else INK,fontweight='bold' if k=='All' else 'normal')
        x+=v
a.set_yticks(yy,[f'{l} ({int(t.loc[k,"n"]):,})' for k,l in od]); a.get_yticklabels()[0].set_fontweight('bold'); a.set_ylim(10.2,-.5); a.set_xlim(0,100); a.set_xticks([0,25,50,75,100]); a.set_xlabel('Share of narrow-range species (%)',fontsize=8); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False)
fig.legend(handles=[Patch(color=q[1],label=q[2]) for q in CL],loc='lower left',bbox_to_anchor=(.0,-.005),ncols=4,fontsize=7,columnspacing=1.5,handlelength=1.1,handletextpad=.5)
for d,col,f1 in [('strict','#26799C','#93CBBF'),('main','#C0651C','#EBB27C')]:
    q=C1[C1.definition==d]; xx=np.arange(4); b.fill_between(xx,0,q.climate_bound*100,color=f1,alpha=.45 if d=='strict' else .75,lw=0,zorder=1); b.fill_between(xx,q.lo*100,q.hi*100,color=col,alpha=.25,lw=0,zorder=2); b.plot(xx,q.climate_bound*100,'-',color=col,lw=1.6,zorder=3); b.plot(xx,q.climate_bound*100,'o',ms=4.8,color='white',mec=col,mew=1.3,zorder=4)
b.text(1.12,40,'Strict definition',color='#1B5B77',fontsize=8); b.text(.12,4.2,'Main definition',color='#7A3A08',fontsize=8,ha='left',va='center',zorder=5)
b.set_xticks(range(4),['10–19','20–49','50–199','200+']); b.set_ylim(0,60); b.set_yticks([0,20,40,60]); b.set_xlim(-.08,3.12); b.set_xlabel('Map cells with native records',fontsize=8); b.set_ylabel('Almost none elsewhere (%)',fontsize=8); b.grid(axis='y',lw=.4,color='#E3E6E8'); b.set_axisbelow(True)
xs=np.linspace(0,80,3000); y=0; yt=[]; CC={k:v for k,v,_ in CL}
for d in ['main','strict']:
    for cl_ in ['bound','sea','near']:
        r=C2[(C2.definition==d)&(C2['class']==cl_)].iloc[0]; ridge(c,xs,'#9AA5AE',r.random*100,r.random_lo*100,r.random_hi*100,y,al=.55,z=2+y*.01,bar=False); ridge(c,xs,'#6DB9AB' if cl_=='near' else CC[cl_],r.real*100,r.real_lo*100,r.real_hi*100,y,al=.88,z=3+y*.01,bar=False)
        for m,lo_,hi_,mk in ((r.random,r.random_lo,r.random_hi,'D'),(r.real,r.real_lo,r.real_hi,'o')): c.plot([lo_*100,hi_*100],[y,y],color=GR if mk=='D' else INK,lw=1.3,solid_capstyle='butt',zorder=5); c.plot(m*100,y,mk,ms=3.4 if mk=='D' else 4.4,color='#C9CFD3' if mk=='D' else 'white',mec=INK,mew=.9,zorder=6)
        yt.append((y,{'bound':'Almost none','sea':'Across sea','near':'Nearby land'}[cl_])); y+=1
    y+=.55
c.axhline(2.28,color='#C5CCD2',lw=.6); c.set_yticks([q[0] for q in yt],[q[1] for q in yt]); c.set_ylim(5.85,-1.0); c.set_xlim(0,75); c.set_xticks([0,25,50,75]); c.tick_params(axis='y',length=0); c.spines['left'].set_visible(False); c.grid(axis='x',lw=.4,color='#E3E6E8'); c.set_axisbelow(True); c.set_xlabel('Share of species (%)',fontsize=8)
c.text(75,-.62,'Main',ha='right',fontsize=7,color=GR,va='center'); c.text(75,2.62,'Strict',ha='right',fontsize=7,color=GR,va='center')
c.legend(handles=[Line2D([],[],marker='o',ls='',ms=4.4,label='Real ranges (color)',**DOT),Line2D([],[],marker='D',ls='',ms=3.4,color='#C9CFD3',mec=INK,mew=.9,label='Random (gray)')],loc='lower left',bbox_to_anchor=(-.33,.97),ncols=2,columnspacing=.8,handletextpad=.1,fontsize=7)
for l,x,y_ in (('a',.0,.95),('b',.592,.95),('c',.592,.50)): fig.text(x,y_,l,weight='bold',fontsize=10)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: stacked bars by continent, plus two checks. 9% of 59,759 species have almost none elsewhere. The share falls with more records, and real ranges have a lower share than randomly placed ones (9.5% against 22.4%).
# Changed: new colors shared by all panels, numbers inside the bars, and filled curves in b and c; the values are the same.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; darker bands in b and bars in c are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
# 5. Curves in c are normal shapes drawn from each estimate and its 95% interval.
fig.savefig('Fig2_climate_classes.png'); check_figure(fig,'Fig2_climate_classes.png',final_width_in=7.2,min_pt=7); plt.close(fig)
# ---------- figure 3
M=pd.read_csv(D+'barrier_models_blocks.csv'); P=pd.read_csv(D+'occupancy_by_distance_blocks.csv'); NC,IC='#D97A2B','#26799C'
fig=plt.figure(figsize=(6.95,3.75)); a=fig.add_axes([.105,.155,.41,.77]); b=fig.add_axes([.665,.155,.325,.77]); xx=np.arange(5)
na,pe_=P.natural/P.natural[0],P.introduced_effort_adj/P.introduced_effort_adj[0]
a.fill_between(xx,na,pe_,where=pe_>=na,color='#DCEBE6',alpha=.75,lw=0,zorder=1)
for k,lo,hi,col,mk in [('natural','nat_lo','nat_hi',NC,'o'),('introduced_effort_adj','int_lo','int_hi',IC,'s')]:
    s=P[k][0]; a.fill_between(xx,P[lo]/s,P[hi]/s,color=col,alpha=.28,lw=0,zorder=2); a.plot(xx,P[k]/s,'-',color=col,lw=2,zorder=3); a.plot(xx,P[k]/s,mk,color='white',mec=col,mew=1.5,ms=6 if mk=='o' else 5.5,zorder=4)
a.set_yscale('log'); a.set_ylim(3e-5,12); a.set_yticks([1e-4,.001,.01,.1,1,10],['0.0001','0.001','0.01','0.1','1','10']); a.minorticks_off(); a.set_xticks(xx,['<100','100–\n500','500–\n1,000','1,000–\n3,000','>3,000']); a.set_xlim(-.15,4.18); a.grid(axis='y',lw=.4,color='#E3E6E8'); a.set_axisbelow(True); a.set_xlabel('Distance from the main part of the range (km)',fontsize=8); a.set_ylabel('Share of suitable blocks occupied\n(nearest blocks = 1)',fontsize=8)
a.text(4.1,5.2,'Carried by people',color='#1B5B77',fontsize=9,ha='right'); a.text(1.55,.012,'Natural\nspread',color='#A34F0C',fontsize=9,ha='center',va='center')
N=M[M.spread=='natural'].reset_index(drop=True); I=M[M.spread=='introduced'].reset_index(drop=True); xs=np.linspace(np.log(.13),np.log(15),6000); y=0; yt=[]
for eff,lab,sets in [('distance_doubling_OR','Each doubling\nof distance',[N,I]),('sea_OR','Sea in\nbetween',[N,I]),('climate_OR','Suitable\nclimate',[I])]:
    p=eff.replace('_doubling_OR','').replace('_OR',''); y0=y
    for T in sets:
        col=NC if T is N else IC; r=T.iloc[0]; ridge(b,xs,col,np.log(r[eff]),np.log(r[p+'_lo']),np.log(r[p+'_hi']),y,h=.72,z=2+y*.1); b.text(np.log(r[eff]),y-.76,f'{r[eff]:.1f}' if r[eff]>1 else f'{np.floor(r[eff]*100+.5-1e-3 if eff=="sea_OR" and T is I else r[eff]*100+.5)/100:.2f}',ha='center',va='bottom',fontsize=7,color=INK,fontweight='bold')
        for j in range(1,len(T)): b.plot(np.log(T[eff][j]),y+.17,'o' if T is N else 's',ms=3.2,color='white',mec=col,mew=.9,zorder=6)
        y+=1.22
    yt.append(((y0+y-1.22)/2-.1,lab)); y+=.18
b.axvline(0,color=INK,lw=.8,ls=(0,(4,3)),zorder=1.5); b.set_xlim(np.log(.14),np.log(13)); b.set_xticks(np.log([.2,.5,1,2,5,10]),['0.2','0.5','1','2','5','10']); b.set_ylim(y-1.0,-1.15); b.set_yticks([q[0] for q in yt],[q[1] for q in yt]); b.tick_params(axis='y',length=0); b.spines['left'].set_visible(False); b.grid(axis='x',lw=.4,color='#E3E6E8'); b.set_axisbelow(True); b.set_xlabel('Odds ratio for a block being occupied',fontsize=8)
b.legend(handles=[Patch(color=NC,label='Natural spread'),Patch(color=IC,label='Carried by people'),Line2D([],[],marker='o',ls='',color='white',mec=GR,mew=.9,ms=3.2,label='Other settings')],loc='upper right',bbox_to_anchor=(1.03,1.03),fontsize=7,handlelength=1.1,handletextpad=.5)
fig.text(.0,.95,'a',weight='bold',fontsize=10); fig.text(.545,.95,'b',weight='bold',fontsize=10)
# Shows: Fig3_distance.png: Distance limits natural spread: share of suitable blocks occupied by distance, and odds ratios, for natural spread and plants carried by people. Each doubling of distance cuts the odds to 0.25 naturally and 0.83 with people.
# Changed: shaded gap between the lines, filled curves for the main odds ratios, and colors matched to the other figures; the values are the same.
# Methods: Fig3_distance.png
# 1. Cut land into equal-area blocks about 500 km wide, split where the sea divides them.
# 2. In a, used 15,000 species without crops, with climate ranges set from the main home block only; the colored bands are 95% intervals.
# 3. Corrected values for plants carried by people for recording effort, and scaled both lines to the nearest blocks.
# 4. In b, fitted logistic models with climate, sea, distance, block area and recording effort; bars are 95% intervals clustered by home block, and curves are normal shapes drawn from them.
# 5. Small open marks give the estimates for blocks 100 to 10,000 km away only, and for blocks 300 and 1,000 km wide.
fig.savefig('Fig3_distance.png'); check_figure(fig,'Fig3_distance.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="R_ T b code fc j len n nb o range s x", back=0)

# ── cell 87 · succeeded ────────────────────────────────────────────
import os,json
# Same drawings as the cell before this one, with one label moved off its line (Figure 2b) and white backing behind the odds ratios (Figure 3b)
nb=json.load(open(os.environ['WORK_DIR']+'/notebook.ipynb')); R_=[("b.text(.12,4.2,'Main definition'","b.text(1.02,13,'Main definition'"),("fontsize=7,color=INK,fontweight='bold')\n        for j in range(1,len(T))","fontsize=7,color=INK,fontweight='bold',zorder=9,bbox=dict(fc='white',ec='none',pad=.6))\n        for j in range(1,len(T))")]
code=[s for s in (''.join(x['source']) for x in nb['cells'] if x['cell_type']=='code') if R_[0][0] in s and 'nb=json' not in s][-1]
for o,n in R_: assert code.count(o)==1; code=code.replace(o,n)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: stacked bars by continent, plus two checks. 9% of 59,759 species have almost none elsewhere. The share falls with more records, and real ranges have a lower share than randomly placed ones (9.5% against 22.4%).
# Changed: one label in panel b moved off the line.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; darker bands in b and bars in c are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
# 5. Curves in c are normal shapes drawn from each estimate and its 95% interval.
# Shows: Fig3_distance.png: Distance limits natural spread: share of suitable blocks occupied by distance, and odds ratios, for natural spread and plants carried by people. Each doubling of distance cuts the odds to 0.25 naturally and 0.83 with people.
# Changed: white backing behind the odds ratios.
# Methods: Fig3_distance.png
# 1. Cut land into equal-area blocks about 500 km wide, split where the sea divides them.
# 2. In a, used 15,000 species without crops, with climate ranges set from the main home block only; the colored bands are 95% intervals.
# 3. Corrected values for plants carried by people for recording effort, and scaled both lines to the nearest blocks.
# 4. In b, fitted logistic models with climate, sea, distance, block area and recording effort; bars are 95% intervals clustered by home block, and curves are normal shapes drawn from them.
# 5. Small open marks give the estimates for blocks 100 to 10,000 km away only, and for blocks 300 and 1,000 km wide.
exec(code)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="B C C1 C2 CL D FH FW GR I IC L M N NC None P S T a ax b by c c_ check_figure cl_ col d dx e eff enumerate ex f far fig h hi i j k km l lab land left len lo log m main mec mk n na near o od off p pe_ q r range s s_ sea sets t top v w x xx y y0 y_ yt yy zip", back=0)

# ── cell 88 · succeeded ────────────────────────────────────────────
import os
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
D=os.environ['WORK_DIR']+'/'; GR='#55616B'
t=pd.read_csv(D+'climate_classes_by_continent.csv',index_col=0); C1=pd.read_csv(D+'climate_bound_by_records.csv'); C2=pd.read_csv(D+'real_vs_random_ranges.csv')
print(C1.to_string()); print(C2.round(4).to_string())
# ---------- figure 2
FW,FH=6.95,5.6; fig=plt.figure(figsize=(FW,FH)); a=fig.add_axes([.215,.135,.335,.80]); b=fig.add_axes([.675,.69,.315,.245])
od=[('All','All species'),('PACIFIC','Pacific'),('AUSTRALASIA','Australasia'),('AFRICA','Africa'),('ASIA-TEMPERATE','Temperate Asia'),('ASIA-TROPICAL','Tropical Asia'),('NORTHERN AMERICA','Northern America'),('SOUTHERN AMERICA','Southern America'),('EUROPE','Europe'),('India','India')]
CL=[('bound','#D97A2B','Almost none elsewhere'),('far','#F2D49B','Only distant connected land'),('sea','#26799C','Across sea'),('near','#B5DCD3','Connected land within 1,000 km')]; yy=np.r_[0,np.arange(1.35,9.35),9.7]
for y,(k,l) in zip(yy,od):
    x=0
    for cl_,col,lab in CL:
        v=t.loc[k,cl_]*100; a.barh(y,v,left=x,color=col,edgecolor='white',lw=.9,height=.82)
        if v>=6: a.text(x+v/2,y,f'{v:.0f}',ha='center',va='center_baseline',fontsize=7,color='white' if cl_=='sea' else INK,fontweight='bold' if k=='All' else 'normal')
        x+=v
a.set_yticks(yy,[f'{l} ({int(t.loc[k,"n"]):,})' for k,l in od]); a.get_yticklabels()[0].set_fontweight('bold'); a.set_ylim(10.2,-.5); a.set_xlim(0,100); a.set_xticks([0,25,50,75,100]); a.set_xlabel('Share of narrow-range species (%)',fontsize=8); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False)
fig.legend(handles=[Patch(color=q[1],label=q[2]) for q in CL],loc='lower left',bbox_to_anchor=(.0,-.005),ncols=4,fontsize=7,columnspacing=1.5,handlelength=1.1,handletextpad=.5)
for d,col,dx,h in [('main','#D97A2B',-.2,None),('strict','#F0C9A4',.2,'////')]:
    q=C1[C1.definition==d]; xx=np.arange(4)+dx; v=q.climate_bound.values*100; b.bar(xx,v,.38,color=col,edgecolor='#B5601A' if h else 'white',hatch=h,lw=0,zorder=2); b.errorbar(xx,v,[v-q.lo.values*100,q.hi.values*100-v],fmt='none',ecolor=INK,elinewidth=1,capsize=2,zorder=3)
b.set_xticks(range(4),['10–19','20–49','50–199','200+']); b.tick_params(axis='x',length=0); b.set_ylim(0,60); b.set_yticks([0,20,40,60]); b.set_xlabel('Map cells with native records',fontsize=8); b.set_ylabel('Almost none elsewhere (%)',fontsize=8); b.grid(axis='y',lw=.4,color='#E3E6E8'); b.set_axisbelow(True)
b.legend(handles=[Patch(color='#D97A2B',label='Main definition'),Patch(facecolor='#F0C9A4',edgecolor='#B5601A',hatch='////',lw=0,label='Strict definition')],loc='upper right',bbox_to_anchor=(1.03,1.06),fontsize=7,handlelength=1.1,handletextpad=.5)
S=1.0/FW; Sy=1.0/FH                                  # each grid of 100 squares is one inch wide
for i,d in enumerate(['main','strict']):
    for j,w in enumerate(['real','random']):
        ax=fig.add_axes([.690+j*(S+.012),.345-i*(Sy+.052),S,Sy]); r=C2[C2.definition==d].set_index('class'); v=np.array([r.loc[q[0],w]*100 for q in CL]); assert abs(v.sum()-100)<.5
        n=np.floor(v).astype(int); n[np.argsort(-(v-n))[:100-n.sum()]]+=1; lab=np.repeat(range(4),n)
        for s,c_ in enumerate(lab): ax.add_patch(plt.Rectangle((s%10+.06,9-s//10+.06),.88,.88,color=CL[c_][1],lw=0))
        ax.set_xlim(0,10); ax.set_ylim(0,10); ax.axis('off'); lo,hi=r.loc['bound',w+'_lo']*100,r.loc['bound',w+'_hi']*100
        fig.text(.690+j*(S+.012)+S/2,.345-i*(Sy+.052)-.008,f'{v[0]:.1f}% ({lo:.0f}–{hi:.0f})',ha='center',va='top',fontsize=7,color='#8A4208')
        if i==0: fig.text(.690+j*(S+.012)+S/2,.345+Sy+.008,['Real ranges','Random ranges'][j],ha='center',va='bottom',fontsize=8)
    fig.text(.676,.345-i*(Sy+.052)+Sy/2,['Main','Strict'][i],rotation=90,ha='right',va='center',fontsize=8)
for l,x,y_ in (('a',.0,.96),('b',.582,.96),('c',.582,.545)): fig.text(x,y_,l,weight='bold',fontsize=10)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: stacked bars by continent, grouped columns by number of records, and grids of 100 squares for real and random ranges. Almost none elsewhere: 9.5% of real ranges against 22.4% of random ones.
# Changed: panel b is now columns and panel c grids of 100 squares; the values are the same.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; bars in b and ranges in brackets in c are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
# 5. Each square in c stands for 1% of species, rounded so that every grid has 100.
fig.savefig('Fig2_climate_classes.png'); check_figure(fig,'Fig2_climate_classes.png',final_width_in=7.2,min_pt=7); plt.close(fig)
# ---------- figure 3
M=pd.read_csv(D+'barrier_models_blocks.csv'); P=pd.read_csv(D+'occupancy_by_distance_blocks.csv'); NC,IC='#D97A2B','#26799C'
fig=plt.figure(figsize=(6.95,3.75)); a=fig.add_axes([.105,.155,.41,.77]); b=fig.add_axes([.665,.155,.325,.77]); xx=np.arange(5)
na,pe_=P.natural/P.natural[0],P.introduced_effort_adj/P.introduced_effort_adj[0]
a.fill_between(xx,na,pe_,where=pe_>=na,color='#DCEBE6',alpha=.75,lw=0,zorder=1)
for k,lo,hi,col,mk in [('natural','nat_lo','nat_hi',NC,'o'),('introduced_effort_adj','int_lo','int_hi',IC,'s')]:
    s=P[k][0]; a.fill_between(xx,P[lo]/s,P[hi]/s,color=col,alpha=.28,lw=0,zorder=2); a.plot(xx,P[k]/s,'-',color=col,lw=2,zorder=3); a.plot(xx,P[k]/s,mk,color='white',mec=col,mew=1.5,ms=6 if mk=='o' else 5.5,zorder=4)
a.set_yscale('log'); a.set_ylim(3e-5,12); a.set_yticks([1e-4,.001,.01,.1,1,10],['0.0001','0.001','0.01','0.1','1','10']); a.minorticks_off(); a.set_xticks(xx,['<100','100–\n500','500–\n1,000','1,000–\n3,000','>3,000']); a.set_xlim(-.15,4.18); a.grid(axis='y',lw=.4,color='#E3E6E8'); a.set_axisbelow(True); a.set_xlabel('Distance from the main part of the range (km)',fontsize=8); a.set_ylabel('Share of suitable blocks occupied\n(nearest blocks = 1)',fontsize=8)
a.text(4.1,5.2,'Carried by people',color='#1B5B77',fontsize=9,ha='right'); a.text(1.55,.012,'Natural\nspread',color='#A34F0C',fontsize=9,ha='center',va='center')
N=M[M.spread=='natural'].reset_index(drop=True); I=M[M.spread=='introduced'].reset_index(drop=True); y=0; yt=[]; L=np.log
for eff,lab,sets in [('distance_doubling_OR','Each doubling\nof distance',[N,I]),('sea_OR','Sea in\nbetween',[N,I]),('climate_OR','Suitable\nclimate',[I])]:
    p=eff.replace('_doubling_OR','').replace('_OR',''); y0=y
    for T in sets:
        col=NC if T is N else IC; r=T.iloc[0]; m,lo,hi=r[eff],r[p+'_lo'],r[p+'_hi']; b.barh(y,L(m),height=.62,color=col,lw=0,zorder=2); b.errorbar(L(m),y,xerr=[[L(m)-L(lo)],[L(hi)-L(m)]],fmt='none',ecolor=INK,elinewidth=1.2,capsize=2.5,zorder=4)
        ex=max([hi]+list(T[eff][1:])) if m>1 else min([lo]+list(T[eff][1:])); s_=f'{m:.1f}' if m>1 else ('0.88' if eff=='sea_OR' and T is I else f'{m:.2f}')
        b.text(L(hi)+.12 if m>1 else L(lo)-.12,y,s_,ha='left' if m>1 else 'right',va='center_baseline',fontsize=7,color=INK,fontweight='bold')
        b.plot(L(T[eff][1:]),np.full(len(T)-1,y+.45),'o' if T is N else 's',ms=3.2,color='white',mec=col,mew=.9,zorder=6); y+=1
    yt.append(((y0+y-1)/2,lab)); y+=.55
b.axvline(0,color=INK,lw=.9,zorder=3); b.set_xlim(L(.12),L(17)); b.set_xticks(L([.2,.5,1,2,5,10]),['0.2','0.5','1','2','5','10']); b.set_ylim(y-.85,-.75); b.set_yticks([q[0] for q in yt],[q[1] for q in yt]); b.tick_params(axis='y',length=0); b.spines['left'].set_visible(False); b.grid(axis='x',lw=.4,color='#E3E6E8'); b.set_axisbelow(True); b.set_xlabel('Odds ratio for a block being occupied',fontsize=8)
b.legend(handles=[Patch(color=NC,label='Natural spread'),Patch(color=IC,label='Carried by people'),Line2D([],[],marker='o',ls='',color='white',mec=GR,mew=.9,ms=3.2,label='Other settings')],loc='upper right',bbox_to_anchor=(1.03,1.03),fontsize=7,handlelength=1.1,handletextpad=.5)
fig.text(.0,.95,'a',weight='bold',fontsize=10); fig.text(.545,.95,'b',weight='bold',fontsize=10)
# Shows: Fig3_distance.png: Distance limits natural spread: lines of suitable blocks occupied by distance, and bars of odds ratios, for natural spread and plants carried by people. Each doubling of distance cuts the odds to 0.25 naturally and 0.83 with people.
# Changed: panel b is now bars that start at an odds ratio of 1; the values are the same.
# Methods: Fig3_distance.png
# 1. Cut land into equal-area blocks about 500 km wide, split where the sea divides them.
# 2. In a, used 15,000 species without crops, with climate ranges set from the main home block only; the colored bands are 95% intervals.
# 3. Corrected values for plants carried by people for recording effort, and scaled both lines to the nearest blocks.
# 4. In b, fitted logistic models with climate, sea, distance, block area and recording effort; thin bars are 95% intervals clustered by home block.
# 5. Small open marks give the estimates for blocks 100 to 10,000 km away only, and for blocks 300 and 1,000 km wide.
fig.savefig('Fig3_distance.png'); check_figure(fig,'Fig3_distance.png',final_width_in=7.2,min_pt=7); plt.close(fig)

# ── cell 89 · failed — left out: it did not succeed, so a re-run skips it ──

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="AR C2 G_ H M MS NM NM2 T W _ a_ b_ bs c_ cl codes con d df e_ far hi home k k2 k_ len lo main n_ near nm nu null null2 o_ ob obs okn one q range rb rows s sea v x z", back=0)

# ── cell 90 · succeeded ────────────────────────────────────────────
import os,json
exec(open(os.environ['WORK_DIR']+'/.cache/figure_helpers.py').read())
z=np.load(W+'null.npz',allow_pickle=True); z2=np.load(W+'null2.npz',allow_pickle=True); okn=z['okn']; con_=z['con']
B_=pd.read_parquet(W+'borderless.parquet'); B_=B_.iloc[np.random.default_rng(5).choice(len(B_),4000,replace=False)]     # the same 4,000 species as before
cl=lambda M,T=1e4:np.select([M[:,0]>=T,M[:,2]>=T,M[:,1]>=T],['near','sea','far'],'bound')
con=np.full(4000,'',dtype='<U20'); con[okn]=con_; codes=np.load(W+'grids.npz')['codes']; q=pd.Series(con[okn]).groupby(B_.home_r.values[okn]).nunique(); print('home regions with more than one continent',(q>1).sum())
nu=np.full((4000,3),np.nan); nu[okn]=z['NM'][:,:3]; ob=np.full((4000,3),np.nan); ob[okn]=z['obs']; k2=z2['k2']
ST_={'main':(ob,nu,okn),'strict':(z2['MS'],z2['NM2'],k2)}; print({k:v[0].shape for k,v in ST_.items()})
AR=[('All','All'),('PACIFIC','Pacific'),('AUSTRALASIA','Australasia'),('AFRICA','Africa'),('ASIA-TEMPERATE','Temperate Asia'),('ASIA-TROPICAL','Tropical Asia'),('NORTHERN AMERICA','Northern America'),('SOUTHERN AMERICA','Southern America'),('EUROPE','Europe')]; rows=[]
for d,(o_,n_,k_) in ST_.items():
    for c_,nm in AR:
        s=k_&((con==c_)|(c_=='All')); e_=pd.factorize(B_.eco.values[s])[0]; G_=e_.max()+1; rb=np.random.default_rng(3); Wt=np.stack([np.bincount(rb.integers(0,G_,G_),minlength=G_)[e_] for _ in range(1000)]); a_,b_=cl(o_[s]),cl(n_[s])
        for x in ('bound','far','sea','near'):
            df=(a_==x)*1.-(b_==x)*1.; bs=(Wt*df).sum(1)/Wt.sum(1); rows.append((d,nm,int(s.sum()),G_,x,(a_==x).mean(),(b_==x).mean(),df.mean(),*np.percentile(bs,[2.5,97.5])))
H=pd.DataFrame(rows,columns=['definition','continent','species','ecoregions','class','real','random','difference','lo','hi']); H.to_csv('real_vs_random_by_continent.csv',index=False); print(H[H['class']!='far'].round(3).to_string())
C2=pd.read_csv(os.environ['WORK_DIR']+'/real_vs_random_ranges.csv'); print(C2[['definition','class','difference','difference_lo','difference_hi']].to_string())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="D FH FW H None S Sy V a b c code d enumerate f f_ fig i j k k_ l main n_ nb near new nm p_ q r range s s_ sea v x x_ y_", back=0)

# ── cell 91 · succeeded ────────────────────────────────────────────
import os,json
nb=json.load(open(os.environ['WORK_DIR']+'/notebook.ipynb')); s_='S=1.0/FW; Sy=1.0/FH'
code=[s for s in (''.join(x['source']) for x in nb['cells'] if x['cell_type']=='code') if s_ in s and 'nb=json' not in s][-1]
i,j=code.index(s_),code.index("for l,x,y_ in (('a',.0,.96)"); k=code.index('# ---------- figure 3')
new='''
H=pd.read_csv(D+'real_vs_random_by_continent.csv'); c=fig.add_axes([.692,.185,.298,.325]); KK=[(d,q) for d in ('main','strict') for q in ('bound','sea','near')]; nm=['All','Pacific','Australasia','Africa','Temperate Asia','Tropical Asia','Northern America','Southern America','Europe']
DIV=LinearSegmentedColormap.from_list('div',['#4B2A7B','#9A82BF','#F5F4F2','#7DB59A','#1C6B52']); V=.40; px=lambda i:i+(.18 if i>2 else 0); py=lambda j:j+(.22 if j else 0)
for i,(d,q) in enumerate(KK):
    for j,n_ in enumerate(nm):
        r=H[(H.definition==d)&(H['class']==q)&(H.continent==n_)].iloc[0]; f_=DIV(.5+r.difference/(2*V)); c.add_patch(plt.Rectangle((px(i),py(j)),1,1,color=f_,ec='white',lw=.8)); clear=(r.lo>0)|(r.hi<0); dk=np.dot(f_[:3],[.299,.587,.114])<.55; v=int(np.sign(r.difference)*np.floor(abs(r.difference)*100+.5))
        c.text(px(i)+.5,py(j)+.5,f'{v:+d}'.replace('-','\\u2212') if v else '0',ha='center',va='center_baseline',fontsize=7,fontweight='bold' if clear else 'normal',color='white' if dk else (INK if clear else '#5B656D'))
c.set_xlim(0,6.18); c.set_ylim(9.22,0); [p_.set_visible(False) for p_ in c.spines.values()]; c.tick_params(length=0,pad=3); c.xaxis.tick_top()
c.set_xticks([px(i)+.5 for i in range(6)],['Almost\\nnone','Across\\nsea','Near\\nland']*2,fontsize=7); c.set_yticks([py(j)+.5 for j in range(9)],nm,fontsize=7); c.get_yticklabels()[0].set_fontweight('bold')
for x_,s in ((1.5,'Main definition'),(4.68,'Strict definition')): c.text(x_,-1.35,s,ha='center',va='bottom',fontsize=8)
k_=fig.add_axes([.74,.152,.20,.014]); k_.imshow(np.linspace(0,1,256)[None],aspect='auto',cmap=DIV,extent=(-40,40,0,1)); k_.set_yticks([]); k_.set_xticks([-40,-20,0,20,40],['\\u221240','\\u221220','0','+20','+40'],fontsize=7); k_.tick_params(length=2,pad=1.5); [p_.set_visible(False) for p_ in k_.spines.values()]; k_.set_xlabel('Real minus random (percentage points)',fontsize=8,labelpad=2)
'''
code=code[:i]+new+code[j:k]; assert code.count("('c',.582,.545)")==1; code=code.replace("('c',.582,.545)","('c',.582,.60)").replace('b=fig.add_axes([.675,.69,.315,.245])','b=fig.add_axes([.675,.715,.315,.22])').replace('a=fig.add_axes([.215,.135,.335,.80])','a=fig.add_axes([.215,.135,.325,.80])')
# Shows: Fig2_climate_classes.png: Where suitable climate lies: stacked bars by continent, columns by number of records, and a heat map of real minus random ranges by continent. Overall, real ranges have almost none elsewhere 13 percentage points less often than random ones.
# Changed: panel c is now a heat map by continent in place of the grids of squares.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; error bars in b are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
# 5. Each cell in c is the share of real ranges minus the share of random ranges in that class; bold means that the 95% interval from resampling ecoregions excludes zero.
# 6. Left out of c the small class with only distant connected land.
exec(code)

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="code i n nb o range s x", back=0)

# ── cell 92 · succeeded ────────────────────────────────────────────
import os,json
nb=json.load(open(os.environ['WORK_DIR']+'/notebook.ipynb'))
prev=[s for s in (''.join(x['source']) for x in nb['cells'] if x['cell_type']=='code') if 'DIV=LinearSegmentedColormap' in s and 'prev=' not in s][-1]
for o,n in [("-1.35,s,","-1.62,s,"),("[px(i)+.5 for i in range(6)]","[px(i)+[.44,.55,.5][i%3] for i in range(6)]"),("'#5B656D'))","'#3E4A53'))"),(".185,.298,.325]",".185,.298,.32]")]: assert prev.count(o)==1,o; prev=prev.replace(o,n)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: stacked bars by continent, columns by number of records, and a heat map of real minus random ranges by continent. Overall, real ranges have almost none elsewhere 13 percentage points less often than random ones.
# Changed: small spacing fixes in the headings of panel c.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; error bars in b are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
# 5. Each cell in c is the share of real ranges minus the share of random ranges in that class; bold means that the 95% interval from resampling ecoregions excludes zero.
# 6. Left out of c the small class with only distant connected land.
exec(prev)

