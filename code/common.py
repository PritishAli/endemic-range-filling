
# Shared style, map projection and file locations for the figures: Equal Earth maps (Savric et al. formula) and one palette
import os,json,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm,LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,PathPatch
from scipy import ndimage as ndi
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'
D=ROOT+'data/results/'; I=ROOT+'data/figure_inputs/'; OUT=ROOT+'figures/'; os.makedirs(OUT,exist_ok=True)
GRID=np.load(I+'grid_5min.npz')   # land mask and botanical-region number on a 5-minute grid, 2160 rows x 4320 columns
A1,A2,A3,A4=1.340264,-0.081106,0.000893,0.003796; M_=np.sqrt(3)/2; LON0=float(os.environ.get('MAP_CENTRE','11'))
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
    return np.unpackbits(GRID['land'],count=2160*4320).reshape(2160,4320).astype(bool)
def grid10(cell,n,land):
    r=np.full((1080,2160),np.nan); r[(cell//4320)//2,(cell%4320)//2]=n
    i=ndi.distance_transform_edt(np.isnan(r),return_distances=False,return_indices=True); return np.where(land,np.kron(r[tuple(i)],np.ones((2,2))),np.nan)
INK='#22303A'; TEAL='#1F6E8C'; RUST='#B5532A'; GOLD='#D9A531'; PALE='#A9CFD9'; PLUM='#5B3E96'; LAND='#E6E7E3'
SEQ=LinearSegmentedColormap.from_list('seq',['#F1EFE2','#CFE3CF','#93CBBF','#4FA8B0','#26799C','#234B85','#1C2459'])
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':9,'axes.titlelocation':'left','legend.fontsize':8,'legend.frameon':False,'xtick.labelsize':7,'ytick.labelsize':7,
    'axes.linewidth':.6,'patch.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':3,'ytick.major.size':3,'axes.spines.top':False,'axes.spines.right':False,
    'figure.dpi':200,'savefig.dpi':400,'savefig.bbox':'tight','pdf.fonttype':42,'ps.fonttype':42})
def save(fig,name): fig.savefig(OUT+name); plt.close(fig); print('saved',OUT+name)
