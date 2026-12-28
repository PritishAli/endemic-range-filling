# Figure 1. Climate in use and climate not reached (world maps)
from common import *
import matplotlib.patheffects as pe
land=landmask(); u=np.load(I+'climate_not_reached.npz'); n=np.load(I+'climate_in_use.npz'); P=pd.read_csv(I+'lat_profile.csv'); g=pd.read_csv(I+'region_means.csv').set_index('r')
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
    p.fill_betweenx(yy,1,v,color='#4FA8B0',alpha=.35,lw=0); p.plot(v,yy,color='#1F6E8C',lw=1.3); p.set_xscale('log'); p.set_xlim(1,3000); p.set_ylim(YMIN*1.004,YMAX*1.004); p.set_xticks([1,10,100,1000],['1','10','100','1k']); p.minorticks_off(); p.tick_params(labelsize=7,length=2)
    p.set_yticks([ee(0,z)[1] for z in (-30,0,30,60)],['30°S','0°','30°N','60°N']); p.grid(lw=.4,color='#E3E6E8'); p.set_axisbelow(True)
    if k==0: p.set_title('Average by latitude',fontsize=8,loc='center',pad=4)
    else: p.set_xlabel('Species per cell',fontsize=8,labelpad=2)
    fig.text(.012,(y0+H+.05)/FH,l,weight='bold',fontsize=10,va='bottom'); fig.text(.04,(y0+H+.055)/FH,tt,fontsize=9,va='bottom')
cx=fig.add_axes([.17,.40/FH,.5,.09/FH]); cb=fig.colorbar(matplotlib.cm.ScalarMappable(nm,cm),cax=cx,orientation='horizontal',spacing='uniform'); cb.set_ticks(bn[:-1]); cb.set_ticklabels(['0','1','10','30','100','300','1,000','2,000','3,000','4,000']); cb.outline.set_linewidth(.4); cx.tick_params(length=2,width=.5); cb.set_label('Number of narrow-range species',labelpad=1)
# Shows: Fig1_world_maps.png: Climate in use and not reached: two world maps of species counts with averages by latitude and seven labeled places. New Caledonia suits 2,930 absent species per cell on average, and the Democratic Republic of the Congo 1,496.
# Methods: Fig1_world_maps.png
# 1. Took 59,759 species whose native records lie mostly (95%) within 500 km of the range center.
# 2. Set each species' climate range as the middle 95% of its native values for five temperature and rainfall variables.
# 3. In a, counted for each map cell the species whose climate occurs there and that have a native record within 200 km.
# 4. In b, counted the species whose climate occurs there but that have no native record within 200 km.
# 5. Counted on every second cell each way of a 5-minute grid; drawn on the Equal Earth projection, which keeps areas true.
# 6. Averaged the counts, weighted by land area, over each labeled botanical region and over bands of 2 degrees of latitude; averages below 1 are drawn at 1.
save(fig,'Fig1_world_maps.png')
