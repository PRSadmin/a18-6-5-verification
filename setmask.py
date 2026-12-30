import sys, json
from collections import defaultdict
sys.setrecursionlimit(10000)
rows=[l.split() for l in open('roots') if l.split()]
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
def find_iso(S1,S2,fix=None):
    n=17; c1=refine(S1); c2=refine(S2)
    if sorted(c1)!=sorted(c2): return None
    B2={b for b in S2}
    cells1=defaultdict(list); cells2=defaultdict(list)
    for x in range(n): cells1[c1[x]].append(x); cells2[c2[x]].append(x)
    order=sorted(range(n),key=lambda x:(len(cells1[c1[x]]),x))
    if fix: order=[fix[0]]+[x for x in order if x!=fix[0]]
    mp={}; used=set()
    def ok():
        for b in S1:
            img=frozenset(mp[x] for x in b if x in mp)
            if len(img)<len(b):
                if not any(img<=c for c in B2): return False
            else:
                if img not in B2: return False
        return True
    def rec(i):
        if i==len(order): return True
        x=order[i]
        cands=[fix[1]] if (fix and x==fix[0]) else cells2[c1[x]]
        for y in cands:
            if y in used: continue
            mp[x]=y; used.add(y)
            if ok() and rec(i+1): return True
            del mp[x]; used.discard(y)
        return False
    return dict(mp) if rec(0) else None
orb={}
for t,b,size,lst,cells in json.load(open('orbits.json')): orb[(t,b)]=set(lst)
bytype=defaultdict(list)
for f in rows: bytype[f[0]].append(f)
allok=True; bad=[]
for t in sorted(bytype,key=int):
    seq=bytype[t]; fams=[family(f) for f in seq]
    R=fams[0]
    # isomorphism R -> fam_b for each b (identity for b=0)
    psi=[{i:i for i in range(17)}]
    for b in range(1,len(seq)):
        m=find_iso(R,fams[b])
        if m is None: print("NO ISO",t,seq[b][1]); allok=False; break
        psi.append(m)
    if len(psi)!=len(seq): continue
    # C_i in R coords
    C=[set(next(p for p in range(17) if psi[i][p]==q) for q in orb[(t,seq[i][1])]) for i in range(len(seq))]
    for b in range(len(seq)):
        m=mk[(t,seq[b][1])]
        mask=set(j for j in range(17) if m>>j&1)
        back=set(next(p for p in range(17) if psi[b][p]==q) for q in mask)
        want=set().union(*C[:b]) if b>0 else set()
        if back!=want:
            allok=False; bad.append((t,seq[b][1],sorted(back),sorted(want)))
    print(t,"rows",len(seq),"mask sets checked",len(seq),"| orbit sizes in R coords",[len(c) for c in C])
print("mask set identity holds for all 65 rows:",allok)
if bad: print("mismatches:",bad[:5])
