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
