# Record of the tolerance tests and the introduced-record tests (29 December 2026), step by step in the order in which they ran.
# This is a log and not a program: it needs the species table, climate grids and occurrence cells made in analysis_record.py.
# Files: downloads/tol/t50.xlsx is the plant thermal tolerance dataset, downloads/tol/glob.csv and globref.xlsx are GlobTherm (see README.md).

# ── step T1 ─────────────────────────────────────────────

import pandas as pd, numpy as np, os
T='downloads/tol/'
x=pd.ExcelFile(T+'t50.xlsx'); print(x.sheet_names)
for s in x.sheet_names:
    d=x.parse(s); print(s,d.shape); print(d.head(3).T.to_string()[:4500])
g=pd.read_csv(T+'glob.csv',encoding='latin1',low_memory=False); print(g.shape,list(g.columns)); print(g.groupby('Phylum').size() if 'Phylum' in g else '')

# ── step T2 ─────────────────────────────────────────────

import pyarrow.parquet as pq, time, re, statsmodels.api as sm, statsmodels.formula.api as smf
t0=time.time(); W=os.environ['WORK_DIR']+'/.cache/'
S_=pd.read_pickle(W+'species.pkl'); print(S_.shape,list(S_.columns)[:40])
Z=np.load(W+'grids.npz'); VV=['b1','b6','b5','b12','b17']; GV={v:Z[v].ravel() for v in VV}; print(time.time()-t0)
o=pq.read_table(W+'occ.parquet',columns=['s','cell','st']).to_pandas(); print(len(o),time.time()-t0)
import zipfile; zf=zipfile.ZipFile('downloads/wcvp.zip') if os.path.exists('downloads/wcvp.zip') else None
nm=pd.read_csv('downloads/wcvp/wcvp_names.csv',sep='|',quoting=3,dtype=str,usecols=['plant_name_id','taxon_name','taxon_rank','taxon_status','accepted_plant_name_id','species','genus'])
sid={p:i for i,p in enumerate(S_.index)}
nn=nm[nm.accepted_plant_name_id.notna()].copy(); nn['s']=nn.accepted_plant_name_id.map(sid); nn=nn[nn.s.notna()]; nn['r']=(nn.taxon_status!='Accepted').astype(int); nn=nn.sort_values('r').drop_duplicates('taxon_name'); N2=dict(zip(nn.taxon_name,nn.s.astype(int)))
d=x.parse('Sheet 1'); d['nm']=d.updated_species_name.astype(str).str.strip().str.replace(r'\s+',' ',regex=True); d['s']=d.nm.map(N2); d.loc[d.s.isna(),'s']=d.original_species_name.astype(str).str.strip().map(N2)
print('records matched',d.s.notna().mean(),'species',d.s.nunique()); 
for c in ['growing_conditions','Study_type','Experimental_Treatment','Sun_or_Shade','Woodiness','LeafType','Recovery','Duration']: print(d[c].value_counts(dropna=False).head(8).to_dict())
print(d.T50.describe().to_dict()); print(time.time()-t0)

# ── step T3 ─────────────────────────────────────────────

t0=time.time()
on=o[o.st==1]; ok=np.isfinite(GV['b5'][on.cell.values])&np.isfinite(GV['b6'][on.cell.values])&np.isfinite(GV['b12'][on.cell.values])&np.isfinite(GV['b17'][on.cell.values]); on=on[ok]
os_=on.s.values; oc=on.cell.values; k=np.argsort(os_,kind='stable'); os_=os_[k]; oc=oc[k]; u,i0,n0=np.unique(os_,return_index=True,return_counts=True); pos={s:j for j,s in enumerate(u)}
def cells(s): j=pos.get(s); return oc[i0[j]:i0[j]+n0[j]] if j is not None else np.array([],int)
def xyz(c): la=np.radians(90-(c//4320+.5)/12); lo=np.radians((c%4320+.5)/12-180); return 6371*np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]
def feat(s):
    c=cells(s); 
    if len(c)<10: return None
    p=xyz(c if len(c)<400 else np.random.default_rng(0).choice(c,400,replace=False)); m=np.median(p,0); rad=np.quantile(np.linalg.norm(p-p[np.argmin(((p-m)**2).sum(1))],axis=1),.95)
    q=lambda v,a:np.quantile(GV[v][c],a)
    return dict(s=s,n=len(c),rad=rad,tx=q('b5',.975),tx50=q('b5',.5),txlo=q('b5',.025),tn=q('b6',.025),tn50=q('b6',.5),mat=q('b1',.5))
F=pd.DataFrame([f for f in (feat(int(s)) for s in d.s.dropna().unique()) if f]); F['narrow']=F.rad<=500; print('species with native range',len(F),'narrow',F.narrow.sum())
h=d.merge(F,on='s'); print(h.groupby('narrow').s.nunique())
h=h[h.Experimental_Treatment.isin(['Control'])|h.Experimental_Treatment.isna()]
h['grp']=h.growth_site_lat.round(1).astype(str)+'_'+h.growth_site_lon.round(1).astype(str)+'_'+h.Reference.astype(str).str[:40]+'_'+h['Reference.1'].astype(str).str[:40]+'_'+h.Duration.astype(str)+'_'+h.Recovery.astype(str)+'_'+h.growing_conditions.astype(str)
a=h.groupby(['s','grp']).agg(T50=('T50','mean'),k=('T50','size'),W=('Woodiness','first'),LT=('LeafType','first'),fam=('Family','first'),MAT=('MAT_wc','first')).reset_index().merge(F,on='s'); a['lr']=np.log2(a.rad.clip(lower=5))
g_=a.groupby('grp').agg(n=('s','nunique'),nn=('narrow','sum')); print('groups',len(g_),'with both narrow and wide',((g_.nn>0)&(g_.nn<g_.n)).sum()); 
b=a[a.grp.isin(g_[g_.n>=2].index)]; print('species x group rows',len(b),b.s.nunique(),'narrow',b[b.narrow].s.nunique())
def fe(y,X,b,cl='s'):
    D=b[[y]+X].astype(float); D=D-D.groupby(b.grp).transform('mean'); m=sm.OLS(D[y],D[X]).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(b[cl])[0]}); return pd.DataFrame({'b':m.params,'lo':m.conf_int()[0],'hi':m.conf_int()[1],'p':m.pvalues}).round(3)
b=b.assign(narrow=b.narrow.astype(float),needle=(b.LT!='broadleaved').astype(float))
for X in (['tx'],['narrow'],['tx','narrow'],['tx','lr'],['tx','lr','needle'],['tx50','lr'],['tn','lr']): print('T50',X); print(fe('T50',X,b).to_string())
for y in ('tx','tn','mat'): print(y,'narrow'); print(fe(y,['narrow'],b).to_string())
print(fe('T50',['tx','narrow'],b,'fam')); 
sm_=a.groupby('narrow').agg(sp=('s','nunique'),T50=('T50','mean'),sd=('T50','std'),tx=('tx','mean')); print(sm_); print('min T50-tx narrow',(a[a.narrow].T50-a[a.narrow].tx).describe()); print(time.time()-t0)

# ── step T4 ─────────────────────────────────────────────

p=g[g.Phylum=='Streptophyta'].copy(); p['nm']=(p.Genus.astype(str).str.strip()+' '+p.Species.astype(str).str.strip()); p['s']=p.nm.map(N2)
print(len(p),p.s.notna().sum()); print(p.min_metric.value_counts(dropna=False).head(8).to_dict(),p.max_metric.value_counts(dropna=False).head(8).to_dict(),p.Class.value_counts().to_dict())
FC=pd.DataFrame([f for f in (feat(int(s)) for s in p.s.dropna().unique()) if f]); FC['narrow']=FC.rad<=500; c_=p.merge(FC,on='s'); c_['tmin']=pd.to_numeric(c_.tmin,errors='coerce'); c_['Tmax']=pd.to_numeric(c_.Tmax,errors='coerce'); print(c_.groupby('narrow')[['tmin','Tmax']].count())
q=c_[c_.tmin.notna()]; print(q[['nm','tmin','min_metric','tn','rad','narrow','REF_min','location_min']].head(12).to_string())
q=q.assign(gap=q.tn-q.tmin,narrow=q.narrow.astype(float),lr=np.log2(q.rad)); print(q.groupby('narrow').gap.describe()); print(smf.ols('tmin~tn+narrow',q).fit(cov_type='HC1').summary().tables[1]); print(smf.ols('tmin~tn+lr',q).fit(cov_type='HC1').summary().tables[1])

# ── step T5 ─────────────────────────────────────────────

t0=time.time(); B0=pd.read_parquet(W+'borderless.parquet'); nar=B0.s.values
print(q.groupby('REF_min').agg(n=('s','size'),nar=('narrow','sum'),w=('tmin','mean')).to_string()); r=pd.read_excel('downloads/tol/globref.xlsx'); print(r[r.astype(str).apply(lambda z:z.str.contains('Bannister')).any(axis=1)].to_string()[:900])
bl=q[q.REF_min.astype(str).str.contains('Bannister')].copy(); bl['fam']=bl.Family; print('garden',len(bl),bl.narrow.sum())
for X in ('tn+narrow','tn+lr','narrow','tn50+narrow','tn+lr+C(location_min)'):
    m=smf.ols('tmin~'+X,bl).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(bl.fam)[0]}); print(X,pd.concat([m.params,m.conf_int()],axis=1).round(2).values.tolist(),m.rsquared.round(2))
print('median radius narrow heat',b[b.narrow==1].drop_duplicates('s').rad.median(),'cold',bl[bl.narrow==1].rad.median(),bl[bl.narrow==0].rad.median()); print('native coldest-month limit',bl.groupby('narrow').tn.mean(),bl.groupby('narrow').tmin.mean())
# introduced records against native limits
oi=o[o.st==2]; f=np.all([np.isfinite(GV[v][oi.cell.values]) for v in VV],0); oi=oi[f]; ci=oi.groupby('s').cell.apply(lambda z:z.values); 
blk=lambda c:((c//4320)//12)*1000+(c%4320)//12
AX=['b1','b6','b5','b12','b17']; rows=[]
def one(s,rs):
    n_=cells(s); i_=ci.get(s)
    if len(n_)<10 or i_ is None or len(i_)<5: return
    bi=blk(i_); ub,inv=np.unique(bi,return_inverse=True)
    if len(ub)<3: return
    w=1/np.bincount(inv)[inv]; w/=w.sum(); V=np.stack([GV[v][n_] for v in AX]).astype(float); I=np.stack([GV[v][i_] for v in AX]).astype(float); lo,hi=np.quantile(V,[.025,.975],axis=1); 
    ins=((I>=lo[:,None])&(I<=hi[:,None])); R=dict(s=s,nn=len(n_),ni=len(i_),nb=len(ub),inside=(w*ins.all(0)).sum())
    # native hold-out by one-degree squares, 1/2
    bn=blk(n_); un,iv=np.unique(bn,return_inverse=True)
    if len(un)>=4 and len(n_)>=20:
        h_=rs.permutation(len(un))[:len(un)//2]; te=np.isin(iv,h_); l2,h2=np.quantile(V[:,~te],[.025,.975],axis=1); wt=1/np.bincount(iv)[iv][te]; wt/=wt.sum(); R['hold']=(wt*((V[:,te]>=l2[:,None])&(V[:,te]<=h2[:,None])).all(0)).sum()
        R['inside_half']=(w*((I>=l2[:,None])&(I<=h2[:,None])).all(0)).sum()
    for j,v in enumerate(AX): R[v+'_below']=(w*(I[j]<lo[j])).sum(); R[v+'_above']=(w*(I[j]>hi[j])).sum(); 
    od=np.argsort(I[1]); R['cold_reach']=lo[1]-np.quantile(I[1],.1); R['heat_reach']=np.quantile(I[2],.9)-hi[2]; R['dT1']=np.quantile(I[0],.9)-hi[0]; return R
rs=np.random.default_rng(0); NI=pd.DataFrame([z for z in (one(int(s),rs) for s in nar if s in ci.index) if z]); print('narrow with introduced',len(NI),time.time()-t0); print(NI.describe().T[['count','mean','50%']].round(3).to_string())

# ── step T6 ─────────────────────────────────────────────

t0=time.time(); rows=[]
def add(test,var,df,n,nn): r=df.loc[var]; rows.append((test,var,n,nn,r.b,r.lo,r.hi,r.p))
def rn(t,dat,X=('tx','narrow'),cl='s'):
    g__=dat.groupby('grp').s.transform('nunique'); D=dat[g__>=2]; add(t,'narrow',fe('T50',list(X),D,cl),D.s.nunique(),D[D.narrow==1].s.nunique()); return D
rn('main',b); rn('no native-heat term',b,('narrow',)); rn('clustered by family',b,cl='fam')
inn=set(h[h.growing_conditions=='in situ'].grp); rn('in situ only',b[b.grp.isin(inn)]); nat=set(h[h.Study_type=='Natural'].grp); rn('natural vegetation',b[b.grp.isin(nat)]); rn('broadleaved',b[b.LT=='broadleaved'])
b2=b[~((b.rad>250)&(b.rad<1000))].copy(); b2['narrow']=(b2.rad<=250).astype(float); rn('radius <=250 vs >=1000 km',b2)
fc=b.groupby(['grp','fam']).s.transform('nunique'); D=b[fc>=2].copy(); D['grp']=D.grp+D.fam.astype(str); rn('same family, same site',D)
sl=fe('T50',['tx'],b); add('slope on native maximum','tx',sl,b.s.nunique(),b[b.narrow==1].s.nunique())
d1=fe('tx',['narrow'],b); add('native maximum, narrow minus wide','narrow',d1,b.s.nunique(),b[b.narrow==1].s.nunique())
gd=bl[bl.REF_min.str.contains('Lord')].copy(); 
def og(t,dat,f,v='narrow',cl=True):
    m=smf.ols(f,dat).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(dat.fam)[0]}); ci_=m.conf_int().loc[v]; rows.append((t,v,dat.s.nunique(),dat[dat.narrow==1].s.nunique(),m.params[v],ci_[0],ci_[1],m.pvalues[v]))
og('frost, garden main',gd,'tmin~tn+narrow'); og('frost, slope on native minimum',gd,'tmin~tn+narrow','tn'); og('frost, two gardens',bl,'tmin~tn+narrow+C(REF_min)'); og('frost, no native-cold term',gd,'tmin~narrow'); og('frost, by origin',gd,'tmin~tn+narrow+C(location_min)')
g2=gd[~((gd.rad>250)&(gd.rad<1000))].copy(); g2['narrow']=(g2.rad<=250).astype(float); og('frost, radius <=250 vs >=1000 km',g2,'tmin~tn+narrow')
og('native minimum, narrow minus wide',gd,'tn~narrow')
TT=pd.DataFrame(rows,columns=['test','term','species','narrow_range','estimate_C','lo','hi','p']); print(TT.round(3).to_string()); print(gd.groupby('narrow').agg(n=('s','size'),t=('tmin','mean'),tn=('tn','mean'),gap=('gap','median'),rad=('rad','median')),gd.location_min.value_counts().to_dict(),gd.min_pretreatment.value_counts(dropna=False).to_dict())
# share outside, with intervals clustered by main region of home
home=pd.Series({s:int(np.bincount(Z['R'].ravel()[cells(s)].astype(int)).argmax()) for s in NI.s}); NI['home']=NI.s.map(home); NI['tr']=0
def bt(v,n=2000):
    D=NI[v+['home']].dropna(); gg=D.groupby('home')[v].agg(['sum','size']) if False else D.groupby('home')[v].sum(); c=D.groupby('home').size(); r=np.random.default_rng(0); ix=r.integers(0,len(c),(n,len(c))); e=gg.values[ix].sum(1)/c.values[ix].sum(1)[:,None]; return D[v].mean().values,np.percentile(e,[2.5,97.5],0),len(D),len(c)
print(bt(['inside'])); print(bt(['hold','inside_half'])); NI['diff']=NI.inside_half-NI.hold; print(bt(['diff']));
for cut in (20,50,100,300): D=NI[NI.nn>=cut].dropna(subset=['hold']); print('native cells >=',cut,len(D),D[['hold','inside_half','inside']].mean().round(3).to_dict())
D=NI.dropna(subset=['hold']); print('home regions',len(D.home.unique()),'introduced farther out than held-out',(D.inside_half<D.hold).mean()); print(bt([v+k for v in AX for k in('_below','_above')])[0].round(2)); print(time.time()-t0)
