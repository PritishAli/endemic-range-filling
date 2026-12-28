# Figure 3. Distance and sea: occupancy curves and odds ratios
from common import *
GR='#55616B'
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
# Methods: Fig3_distance.png
# 1. Cut land into equal-area blocks about 500 km wide, split where the sea divides them.
# 2. In a, used 15,000 species without crops, with climate ranges set from the main home block only; the colored bands are 95% intervals.
# 3. Corrected values for plants carried by people for recording effort, and scaled both lines to the nearest blocks.
# 4. In b, fitted logistic models with climate, sea, distance, block area and recording effort; thin bars are 95% intervals clustered by home block.
# 5. Small open marks give the estimates for blocks 100 to 10,000 km away only, and for blocks 300 and 1,000 km wide.
save(fig,'Fig3_distance.png')
