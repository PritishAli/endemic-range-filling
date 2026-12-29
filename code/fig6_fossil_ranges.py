# Figure 6. Past ranges of genera that are now restricted
import os
os.environ['MAP_CENTRE']='150'   # this map is centered on the Pacific
from common import *
from scipy.stats import beta
from matplotlib.path import Path
from matplotlib.colors import to_rgb
land=landmask()
f={'ctr':{r.genus:(r.lat,r.lon) for r in pd.read_csv(I+'living_centres.csv').itertuples()}}; la=lambda c:90-(c//4320+.5)/12; lo=lambda c:(c%4320+.5)/12-180; RED='#B3261E'
fo=pd.read_csv(I+'fossils_beyond_living_range.csv'); G=pd.read_csv(D+'restricted_genera_past_ranges.csv'); hm=G.set_index('genus').living_home; fo=fo.assign(la=la(fo.cell.values),lo=lo(fo.cell.values)); u=fo.assign(a=(fo.la//4),o=(fo.lo//4)).drop_duplicates(['g','a','o'])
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
dx=.0905; PER=19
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
# Shows: Fig6_fossil_ranges.png: Past ranges of restricted genera: map with lines from living centers to fossil sites, one mark per genus by continent, and flows to other continents. 58 of 126 genera have fossils over 500 km beyond the living range, 38 on another continent.
# Methods: Fig6_fossil_ranges.png
# 1. Took genera native today to ten or fewer botanical regions that have securely named fossils of the past 66 million years.
# 2. Drew great-circle lines from the center of each genus's most recorded living region to its fossil sites more than 500 km beyond the living range.
# 3. Drew one site per genus and 4-degree square; sites are at their present positions, not corrected for continental drift.
# 4. In b, drew one mark for each genus and gave shares with exact 95% binomial intervals.
# 5. In c, counted each genus once for every other continent where it has fossils more than 500 km beyond the living range.
save(fig,'Fig6_fossil_ranges.png')
