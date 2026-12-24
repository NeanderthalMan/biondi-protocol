import json,os,urllib.request,concurrent.futures as cf,collections
L=json.load(open('../cat/long.json')); print(collections.Counter((x['alg'],x['geo']) for x in L))
os.makedirs('../cat/m',exist_ok=True)
def f(x):
    n=x['p'].split('/')[-2]; o=f'../cat/m/{n}_extended.json'
    if not os.path.exists(o):
        try: d=urllib.request.urlopen('https://capella-open-data.s3.amazonaws.com/'+x['p']+n+'_extended.json',timeout=30).read(); open(o,'wb').write(d)
        except Exception as e: print(n,e)
P=[x for x in L if x['geo']=='pfa' and x['rows']*x['cols']*2.6<5.2e9]
with cf.ThreadPoolExecutor(40) as ex: list(ex.map(f,P))
print(len(P),len(os.listdir('../cat/m')))
