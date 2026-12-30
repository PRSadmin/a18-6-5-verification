import sys, json
from collections import Counter, defaultdict
sys.setrecursionlimit(10000)
rows=[l.split() for l in open('roots') if l.split()]
masks={(f[0],f[1]):int(l.split()[2]) for f in [] for l in []}
mk={}
for line in open('masks'):
    f=line.split()
    if f: mk[(f[0],f[1])]=int(f[2])
def family(f):
    S=[frozenset(j for j in range(16) if int(x)>>j&1) for x in f[3:18]]
    for tr in [(0,1,2),(3,4,5),(6,7,8),(9,10,11),(12,13,14)]:
        S.append(frozenset((16,)+tr))
    return S
def refine(S,n=17):
    deg=[0]*n
    for b in S:
        for p in b: deg[p]+=1
    col=[deg[p] for p in range(n)]
    while True:
        new=[]
        for p in range(n):
            sig=sorted(tuple(sorted(col[q] for q in b if q!=p)) for b in S if p in b)
            new.append((col[p],tuple(sig)))
        keys={v:i for i,v in enumerate(sorted(set(new)))}
        nc=[keys[v] for v in new]
        if nc==col: return col
        col=nc
def aut_exists(S,col,p,q):
    # is there an automorphism of S (block set) sending p->q, respecting colours
    n=17
    if col[p]!=col[q]: return False
    blockset={b for b in S}
    # order points: p first, then by cell size asc
    cells=defaultdict(list)
    for x in range(n): cells[col[x]].append(x)
    order=[p]+sorted([x for x in range(n) if x!=p], key=lambda x:(len(cells[col[x]]),x))
    mp={p:q}; used={q}
    def ok():
        # every block's image must be a subset of some block; fully mapped blocks map to blocks
        for b in S:
            img=frozenset(mp[x] for x in b if x in mp)
            if len(img)<len(b):
                # partial: must be contained in some block
                if not any(img <= c for c in blockset): return False
            else:
                if img not in blockset: return False
        return True
    def rec(i):
        if i==len(order): return True
        x=order[i]
        if x in mp: return rec(i+1)
        for y in cells[col[x]]:
            if y in used: continue
            mp[x]=y; used.add(y)
            if ok() and rec(i+1): return True
            del mp[x]; used.discard(y)
        return False
    return rec(0)
out=[]
for f in rows:
    S=family(f); col=refine(S)
    orb=[j for j in range(17) if aut_exists(S,col,16,j)]
    out.append((f[0],f[1],len(orb),sorted(orb),len(set(col))))
    print(f[0],f[1],"orbit16",len(orb),sorted(orb),"cells",len(set(col)),flush=True)
json.dump([(a,b,c,d,e) for a,b,c,d,e in out],open('orbits.json','w'))
