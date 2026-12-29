# Figure 7. Lost places and returns
from common import *
S=pd.read_csv(D+'share_once_occupied.csv').set_index('area'); O=pd.read_csv(D+'reestablishment_tests.csv').set_index('test'); T=pd.read_csv(I+'lost_regions.csv')
R=GRID['region'].astype(int); land=landmask()
AR={'EUROPE':'Europe','NORTHERN AMERICA':'Northern America','ASIA-TEMPERATE':'Temperate Asia','ASIA-TROPICAL':'Tropical Asia','SOUTHERN AMERICA':'Southern America','AFRICA':'Africa','AUSTRALASIA':'Australasia'}
sh=LinearSegmentedColormap.from_list('sh',['#DCEBE6','#93CBBF','#4FA8B0','#26799C','#234B85']); nm=plt.Normalize(0,28)
lut=np.full(len(GRID['codes'])+1,np.nan)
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
    r=S.loc[n]; lo,hi=(r.lo_resampling_regions*100,r.hi_resampling_regions*100) if i==0 else (r.lo*100,r.hi*100); ridge(b,xs,'#5B6B78' if i==0 else sh(nm(r.share_once_occupied*100)),r.share_once_occupied*100,lo,hi,i)
b.set_yticks(range(8),names); b.set_ylim(7.35,-1.05); b.set_xlim(-1,41); b.set_xticks([0,10,20,30,40]); b.set_xlabel('Suitable but empty places\nthat once held the genus (%)',fontsize=8)
rows=[('last 23 My, main','Past 23 Myr (main test)'),('without Europe','Without Europe'),('woody genera','Woody genera only'),('>=500 km from living range','At least 500 km away'),('2+ collections','Two or more collections'),('last 5.3 My','Only past 5.3 Myr'),('only older than 23 My','Only older than 23 Myr')]
xs=np.linspace(np.log(.4),np.log(6.5),1500)
for i,(k,l) in enumerate(rows):
    r=O.loc[k]; ridge(c,xs,'#D97A2B' if i==0 else '#EBB27C',np.log(r.odds_ratio),np.log(r.lo),np.log(r.hi),i)
ridge(c,xs,'#B3BAC0',np.log(.96),np.log(.67),np.log(1.39),7)
c.axvline(0,color=INK,lw=.8,ls=(0,(4,3)),zorder=2.9); c.set_yticks(range(8),[l for _,l in rows]+['Random regions (control)']); c.set_ylim(7.35,-1.05); c.set_xlim(np.log(.4),np.log(6.3)); c.set_xticks(np.log([.5,1,2,4]),['0.5','1','2','4']); c.set_xlabel('Odds of being naturalized where\nthe genus once lived (odds ratio)',fontsize=8)
for z in (b,c): z.tick_params(axis='y',length=0); z.spines['left'].set_visible(False); z.grid(axis='x',lw=.4,color='#E3E6E8'); z.set_axisbelow(True)
fig.text(.012,.985,'a',fontsize=10,fontweight='bold',va='top'); fig.text(.012,by+bh+.012,'b',fontsize=10,fontweight='bold'); fig.text(.485,by+bh+.012,'c',fontsize=10,fontweight='bold')
# Shows: Fig7_lost_places.png: Lost places and returns: world map of genera lost from regions that still suit them, with curves for the share of empty places once occupied (18% overall, 27% in Europe) and the odds of return (odds ratio 2.02, control 0.96).
# Methods: Fig7_lost_places.png
# 1. Took plant fossils of the past 23 million years from the Paleobiology Database, matched to living genera under current and older names.
# 2. Tested the regions with at least five fossil collections; other land is gray.
# 3. In a, circles count genera with fossils in a region that still suits them but where they no longer live; land color is the estimate for the whole area from b.
# 4. In b, compared fossil finds in suitable but empty regions with the number expected had the genus always been there.
# 5. In c, compared regions within each genus, allowing for region, suitable area, climate difference and distance.
# 6. Bars under the curves are 95% intervals: from resampling genera in b (regions, for all regions) and clustered by genus in c; curves are normal shapes drawn from each estimate and its interval.
# 7. The control redraws the fossil regions at random 40 times; its bar is the 95% spread of those draws.
save(fig,'Fig7_lost_places.png')
