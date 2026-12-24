import glob,os,sys,itertools,numpy as np
sys.path.insert(0,os.getcwd())
from biondi.capella import Scene
L=[]
for f in glob.glob(sys.argv[1]+'/cat/d/*'):
    try: s=Scene(f)
    except Exception: continue
    m=len(s._arp)//2; v=s._arp[m]-s.srp; L.append((os.path.basename(f)[8:],s.srp,v,s.wavelength,s._arp[m+1]-s._arp[m],s.meta['image']['processed_range_bandwidth']))
out=[]
for a,b in itertools.combinations(L,2):
    if np.linalg.norm(a[1]-b[1])>1500: continue
    d=b[2]-a[2]; r=a[2]/np.linalg.norm(a[2]); t=a[4]/np.linalg.norm(a[4]); p=np.linalg.norm(d-(d@r)*r-(d@t)*t); ang=np.degrees(np.arccos(np.clip(a[2]@b[2]/np.linalg.norm(a[2])/np.linalg.norm(b[2]),-1,1)))
    out.append((p,ang,a[0],b[0]))
out.sort(); print(len(L),'scenes',len(out),'same-place pairs')

import json,re
from datetime import datetime as D
G={r['n'][8:]:r for r in json.load(open(sys.argv[1]+'/cat/geo.json'))}; Dm=json.load(open(sys.argv[1]+'/cat/dem.json'))
pol={o[2]:0 for o in out}; T=lambda n:D.strptime(re.search(r'_(\d{14})_',n)[1],'%Y%m%d%H%M%S')
w={a[0]:(a[3],a[5],a[2],np.linalg.norm(a[2])) for a in L}
S={}
for p,ang,a,b in out:
    lam,bw,v,R=w[a]; crit=lam*R*bw/299792458*np.tan(np.radians(G[a]['inc']))
    if p<0.3*crit and ang<0.5 and a[7:10]==b[7:10]:
        k=(round(G[a]['lat'],1),round(G[a]['lon'],1)); S.setdefault(k,[]).append((abs((T(a)-T(b)).total_seconds())/86400,p,ang,a,b,crit))
print('sites with usable pairs',len(S))
for k,v in sorted(S.items(),key=lambda x:min(x[1])[0])[:16]:
    m=min(v); g=G[m[3]]; e=Dm.get('%.2f,%.2f'%(g['lat'],g['lon']),{}); print(k,'pairs',len(v),'shortest gap %.1f d perp %.0f m (critical %.0f) along %.2f deg'%(m[0],m[1],m[5],m[2]),'relief %.0f m'%e.get('rstd',-1),m[3][:3],m[3][14:28],m[4][14:28])
