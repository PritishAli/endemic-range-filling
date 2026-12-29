# Figure 4. Measured tolerance and introduced populations. Needs the heat tolerance file, see README
from common import *
import sys
# Excel file from https://doi.org/10.6084/m9.figshare.31456846 (it states no license, so its values are not passed on here)
XL=sys.argv[1] if len(sys.argv)>1 else ROOT+'downloads/plant_thermal_tolerance.xlsx'
d=pd.read_excel(XL,sheet_name='Sheet 1'); up,og=(d[c].astype(str).str.strip().str.replace(r'\s+',' ',regex=True) for c in ('updated_species_name','original_species_name'))
R_=pd.read_csv(I+'heat_species_ranges.csv').set_index('name_in_heat_dataset'); d['nm']=up.where(up.isin(R_.index),og); h=d[d.nm.isin(R_.index)].copy(); h['s']=h.nm.map(R_.accepted_name)
h=h[h.Experimental_Treatment.isin(['Control'])|h.Experimental_Treatment.isna()]
h['grp']=h.growth_site_lat.round(1).astype(str)+'_'+h.growth_site_lon.round(1).astype(str)+'_'+h.Reference.astype(str).str[:40]+'_'+h['Reference.1'].astype(str).str[:40]+'_'+h.Duration.astype(str)+'_'+h.Recovery.astype(str)+'_'+h.growing_conditions.astype(str)
h=h[h.T50.notna()]; h=h[h.groupby('grp').s.transform('nunique')>=2]   # only sites, sources and methods with two or more species
m=h.groupby(['s','grp']).T50.mean().groupby('s').mean(); q=R_.drop_duplicates('accepted_name').set_index('accepted_name'); sp=pd.DataFrame({'T50':m,'tx':q.native_heat_limit_C.reindex(m.index),'narrow':q.narrow_range.reindex(m.index)})
print(len(sp),'species,',int(sp.narrow.sum()),'narrow-ranged')
gd=pd.read_csv(I+'frost_species_ranges.csv').rename(columns={'native_cold_limit_C':'tn','frost_LT50_C':'tmin','narrow_range':'narrow'})
NI=pd.read_csv(D+'introduced_vs_native_climate.csv').rename(columns={'held_back_native_share_inside_half_limits':'hold','introduced_share_inside_half_limits':'inside_half'})
fig=plt.figure(figsize=(6.85,2.95)); ax=[fig.add_axes([.065,.2,.255,.65]),fig.add_axes([.405,.2,.255,.65]),fig.add_axes([.765,.2,.22,.65])]
def sc(a,x,y,n):
    a.scatter(x[n==0],y[n==0],s=13,color=PALE,edgecolor='#6FA3B2',lw=.35,zorder=2); a.scatter(x[n==1],y[n==1],s=20,color=RUST,edgecolor='white',lw=.45,zorder=3)
sc(ax[0],sp.tx,sp.T50,sp.narrow); L=np.array([10,60]); ax[0].plot(L,L,color=INK,lw=.8,ls=(0,(4,3)),zorder=1); ax[0].set_xlim(12,48); ax[0].set_ylim(32,66); ax[0].set_xticks([20,30,40]); ax[0].set_yticks([40,50,60]); ax[0].fill_between(L,L,20,color='#F1F2F0',lw=0,zorder=0)
ax[0].set_xlabel('Warmest-month limit\nof native range (°C)'); ax[0].set_ylabel('Leaf heat tolerance (°C)'); ax[0].text(47.4,34,'less than\nnative heat',fontsize=7,ha='right',color='#59666F')
sc(ax[1],gd.tn,gd.tmin,gd.narrow); ax[1].plot([-20,20],[-20,20],color=INK,lw=.8,ls=(0,(4,3)),zorder=1); ax[1].fill_between([-20,20],[-20,20],20,color='#F1F2F0',lw=0,zorder=0); ax[1].set_xlim(-9,11.5); ax[1].set_ylim(-21,3); ax[1].set_xticks([-5,0,5,10]); ax[1].set_yticks([-20,-15,-10,-5,0])
ax[1].set_xlabel('Coldest-month limit\nof native range (°C)'); ax[1].set_ylabel('Leaf frost tolerance (°C)',labelpad=2); ax[1].text(-8.6,2.6,'less than\nnative cold',va='top',fontsize=7,color='#59666F')
H_=NI.dropna(subset=['hold']); e=np.linspace(0,1,11); h1=np.histogram(H_.hold,e)[0]/len(H_)*100; h2=np.histogram(H_.inside_half,e)[0]/len(H_)*100; y=(e[:-1]+.05)*100; c=ax[2]
c.barh(y,-h1,height=9,color=TEAL,lw=0); c.barh(y,h2,height=9,color=GOLD,lw=0); c.axvline(0,color='white',lw=1.2); c.set_xlim(-32,70); c.set_xticks([-20,0,20,40,60],['20','0','20','40','60']); c.set_yticks([0,25,50,75,100]); c.set_ylim(0,100); c.set_ylabel('Records inside native\nclimate limits (%)',labelpad=1); c.set_xlabel('Species (%)'); 
c.text(-31,103,'Native',fontsize=8,color=TEAL,weight='bold'); c.text(69,103,'Introduced',fontsize=8,color='#8A6410',weight='bold',ha='right')
for s_,v,cl_,ha in ((h1,H_.hold.mean()*100,TEAL,'left'),(h2,H_.inside_half.mean()*100,'#8A6410','right')): c.text(-31 if ha=='left' else 69,84 if ha=='left' else 40,f'mean\n{v:.0f}%',fontsize=8,color=cl_,ha=ha,va='center')
for a,l,x in zip(ax,'abc',(.008,.345,.685)): fig.text(x,.915,l,weight='bold',fontsize=10)
fig.legend(handles=[Line2D([],[],marker='o',ls='',color=RUST,mec='white',ms=5.5,label='Narrow-range species'),Line2D([],[],marker='o',ls='',color=PALE,mec='#6FA3B2',mew=.4,ms=5,label='Wider-ranged species'),Line2D([],[],color=INK,lw=.8,ls=(0,(4,3)),label='Tolerance equals the native limit')],loc='lower left',bbox_to_anchor=(.03,-.075),ncols=3,columnspacing=1.5,handletextpad=.4,fontsize=8)
# Shows: Fig4_tolerance.png: Measured tolerance: two scatter plots and a back-to-back histogram. Narrow-range species hold leaf heat and frost tolerance like wider-ranged ones; 16% of records carried by people, but 50% of held-out native ones, lie inside native limits.
# Methods: Fig4_tolerance.png
# 1. Heat tolerance is the temperature that halves leaf photosystem function, averaged by species, from a published dataset; only untreated leaves were used.
# 2. Frost tolerance is the winter temperature that kills half the leaf tissue, for species grown in one garden in New Zealand.
# 3. Native limits are the 97.5% and 2.5% values of warmest-month and coldest-month temperature over native map cells.
# 4. In c, limits come from half of each species's native one-degree squares; the other native squares and all introduced ones are then tested on five climate variables, each square counting equally.
save(fig,'Fig4_tolerance.png')
