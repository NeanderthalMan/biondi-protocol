import re,json,urllib.request,urllib.parse
import xml.etree.ElementTree as E
b='https://capella-open-data.s3.amazonaws.com/'; ns={'s':'http://s3.amazonaws.com/doc/2006-03-01/'}
import concurrent.futures as cf
def get(u):
    for i in range(3):
        try: return urllib.request.urlopen(u,timeout=30).read()
        except Exception as e: err=e
    return None
def pre(p):
    out,tok=[],None
    while True:
        q={'list-type':2,'prefix':p,'delimiter':'/'}
        if tok:q['continuation-token']=tok
        r=E.fromstring(get(b+'?'+urllib.parse.urlencode(q)))
        out+=[x.find('s:Prefix',ns).text for x in r.findall('s:CommonPrefixes',ns)]
        t=r.find('s:NextContinuationToken',ns)
        if t is None: return out
        tok=t.text
with cf.ThreadPoolExecutor(40) as ex:
    lv=['data/']
    for _ in range(4): lv=[y for r in ex.map(pre,lv) for y in r]
    c=[p for p in lv if '_SP_SLC_' in p]
    from datetime import datetime as D
    def dur(p):
        a,z=re.findall(r'_(\d{14})',p)[:2]; f='%Y%m%d%H%M%S'; return (D.strptime(z,f)-D.strptime(a,f)).total_seconds()
    c=[p for p in c if dur(p)>=25]; print(len(lv),'items; long spotlight SLCs',len(c))
    n=lambda p:p.split('/')[-2]
    ms=list(ex.map(lambda p:get(b+p+n(p)+'_extended.json'),c))
out=[]
for p,m in zip(c,ms):
    if not m: print('no meta',p); continue
    m=json.loads(m)['collect'];i=m['image'];g=i['image_geometry']
    out.append(dict(p=p,dur=dur(p),alg=i['algorithm'],geo=g['type'],srp=g.get('scene_reference_point_ecef'),center=i['center_pixel'],rows=i['rows'],cols=i['columns']))
json.dump(out,open('../cat/long.json','w')); print(len(out))
