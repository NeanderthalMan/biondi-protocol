import sys,json,glob,os; sys.path.insert(0,'/Users/adammorgan/neadamthal.projects/biondi-protocol/.claude/worktrees/blind-height-n9g')
import numpy as np, pathlib, tempfile
from biondi.capella import Scene
rows=[];bad=0
for f in sorted(glob.glob('../cat/d/*/*.json')):
    try: s=Scene(os.path.dirname(f))
    except Exception as e:
        bad+=1; err=repr(e); continue
    im=s.meta['image']; bw=im['processed_azimuth_bandwidth']
    fe=np.sin(np.abs(s._theta).max())*s.k0*s.da; half=min(.41,fe*.98)
    x=np.linspace(-half,half,801); hp=s.height_phase(x); q=np.polyfit(x,hp,2)[0]     # phase = q f^2
    lag=abs(2*q*(2*half)*.25/(2*np.pi))*s.da                                          # m azimuth shift per m height, quarter-band separation
    res=s.da/(2*half)*16
    c=im['center_pixel']; ce=np.array(c['target_position']); p=np.hypot(ce[0],ce[1]); lat=np.degrees(np.arctan2(ce[2],p*(1-6.694e-3))); lon=np.degrees(np.arctan2(ce[1],ce[0]))
    rows.append(dict(n=os.path.basename(f)[:-14],lat=lat,lon=lon,Wz=res/lag if lag else 9e9,inc=c['incidence_angle'],dur=s.duration,az=s.da,dr=s.dr,rows=im['rows'],cols=im['columns'],h0=s.h0,size=im['rows']*im['columns']))
json.dump(rows,open('../cat/geo.json','w'))
w=np.array([r['Wz'] for r in rows]); print(len(rows),'Wz pct',np.percentile(w,[1,10,25,50,75,90]).round())
for r in rows:
    if abs(r['lat']-29.975)<.05 and abs(r['lon']-31.13)<.05: print('GIZA',r)

print('bad',bad,err if bad else '')
