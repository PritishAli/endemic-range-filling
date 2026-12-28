# Figure 2. Where suitable climate lies beyond the present range
from common import *
GR='#55616B'
t=pd.read_csv(D+'climate_classes_by_continent.csv',index_col=0); C1=pd.read_csv(D+'climate_bound_by_records.csv'); C2=pd.read_csv(D+'real_vs_random_ranges.csv')
# ---------- figure 2
FW,FH=6.95,5.6; fig=plt.figure(figsize=(FW,FH)); a=fig.add_axes([.215,.135,.325,.80]); b=fig.add_axes([.675,.715,.315,.22])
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

H=pd.read_csv(D+'real_vs_random_by_continent.csv'); c=fig.add_axes([.692,.185,.298,.32]); KK=[(d,q) for d in ('main','strict') for q in ('bound','sea','near')]; nm=['All','Pacific','Australasia','Africa','Temperate Asia','Tropical Asia','Northern America','Southern America','Europe']
DIV=LinearSegmentedColormap.from_list('div',['#4B2A7B','#9A82BF','#F5F4F2','#7DB59A','#1C6B52']); V=.40; px=lambda i:i+(.18 if i>2 else 0); py=lambda j:j+(.22 if j else 0)
for i,(d,q) in enumerate(KK):
    for j,n_ in enumerate(nm):
        r=H[(H.definition==d)&(H['class']==q)&(H.continent==n_)].iloc[0]; f_=DIV(.5+r.difference/(2*V)); c.add_patch(plt.Rectangle((px(i),py(j)),1,1,color=f_,ec='white',lw=.8)); clear=(r.lo>0)|(r.hi<0); dk=np.dot(f_[:3],[.299,.587,.114])<.55; v=int(np.sign(r.difference)*np.floor(abs(r.difference)*100+.5))
        c.text(px(i)+.5,py(j)+.5,f'{v:+d}'.replace('-','\u2212') if v else '0',ha='center',va='center_baseline',fontsize=7,fontweight='bold' if clear else 'normal',color='white' if dk else (INK if clear else '#3E4A53'))
c.set_xlim(0,6.18); c.set_ylim(9.22,0); [p_.set_visible(False) for p_ in c.spines.values()]; c.tick_params(length=0,pad=3); c.xaxis.tick_top()
c.set_xticks([px(i)+[.44,.55,.5][i%3] for i in range(6)],['Almost\nnone','Across\nsea','Near\nland']*2,fontsize=7); c.set_yticks([py(j)+.5 for j in range(9)],nm,fontsize=7); c.get_yticklabels()[0].set_fontweight('bold')
for x_,s in ((1.5,'Main definition'),(4.68,'Strict definition')): c.text(x_,-1.62,s,ha='center',va='bottom',fontsize=8)
k_=fig.add_axes([.74,.152,.20,.014]); k_.imshow(np.linspace(0,1,256)[None],aspect='auto',cmap=DIV,extent=(-40,40,0,1)); k_.set_yticks([]); k_.set_xticks([-40,-20,0,20,40],['\u221240','\u221220','0','+20','+40'],fontsize=7); k_.tick_params(length=2,pad=1.5); [p_.set_visible(False) for p_ in k_.spines.values()]; k_.set_xlabel('Real minus random (percentage points)',fontsize=8,labelpad=2)
for l,x,y_ in (('a',.0,.96),('b',.582,.96),('c',.582,.60)): fig.text(x,y_,l,weight='bold',fontsize=10)
# Shows: Fig2_climate_classes.png: Where suitable climate lies: stacked bars by continent, grouped columns by number of records, and grids of 100 squares for real and random ranges. Almost none elsewhere: 9.5% of real ranges against 22.4% of random ones.
# Methods: Fig2_climate_classes.png
# 1. Sorted each species by where at least 10,000 square km of suitable land lies, counted only more than 200 km from any native record.
# 2. Main definition: the middle 95% of native values for each of five climate variables; strict adds an ellipse that excludes unusual combinations.
# 3. In b and c, used a random sample of 4,000 species; bars in b and ranges in brackets in c are 95% intervals from resampling ecoregions.
# 4. In c, moved each species' cells, with their spacing kept, to a random place on the same continent and repeated the test.
# 5. Each square in c stands for 1% of species, rounded so that every grid has 100.
save(fig,'Fig2_climate_classes.png')
