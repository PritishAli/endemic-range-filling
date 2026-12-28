# Figure 4. Davidia and Ancistrocladus. Needs the WorldClim 2.1 5-minute files, see README
from common import *
import sys,rasterio
# folder with wc2.1_5m_bio_1.tif, _5, _6, _12 and _17 (WorldClim does not allow its files to be passed on)
WC=sys.argv[1] if len(sys.argv)>1 else ROOT+'downloads/worldclim/'
land=landmask()
def grid(b):
    with rasterio.open(os.path.join(WC,f'wc2.1_5m_bio_{b}.tif')) as f: a=f.read(1).astype('float32'); a[a<-1e30]=np.nan; return a.ravel()
# ---------- figure 4
GV=np.stack([grid(b) for b in (1,5,6,12,17)]); T_=pd.read_csv(I+'two_genera_cells.csv'); E_=pd.read_csv(I+'two_genera_climate_limits.csv').set_index('genus')
cells=lambda g,q:T_[(T_.genus==g)&(T_.group==q)].cell.values; lim=lambda g:E_.loc[g].drop(columns='limit').values.astype(float)
f=dict(dn=cells('Davidia','native'),e_=cells('Davidia','recorded elsewhere'),an=cells('Ancistrocladus','native'),envD=lim('Davidia'),envA=lim('Ancistrocladus')); DS=pd.read_csv(D+'davidia_fossil_sites_climate.csv')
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
# Methods: Fig4_two_genera.png
# 1. Native cells are open occurrence records on a 9 km grid inside each genus's native regions; other records of Davidia are shown apart and are mostly planted trees.
# 2. Shaded climate is the middle 95% of native values; on the maps all five climate variables must match, in the plots two are shown.
# 3. Fossil sites come from the two published papers and one Nepal leaf record; Davidia sites other than Gurha are placed approximately.
# 4. The dashed line is the middle of the published early Eocene rainfall estimates for Gurha; temperature then is not shown.
save(fig,'Fig4_two_genera.png')
