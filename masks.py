from collections import Counter, defaultdict
roots={}
order=[]
for line in open('roots'):
    f=line.split()
    if not f: continue
    roots[(f[0],f[1])]=[int(x) for x in f[3:18]]; order.append((f[0],f[1]))
ms={}
for line in open('masks'):
    f=line.split()
    if not f: continue
    ms[(f[0],f[1])]=int(f[2])
print("rows:",len(order),"masks:",len(ms))
def link(masks):
    S=[frozenset(j for j in range(16) if m>>j&1) for m in masks]
    for tr in [(0,1,2),(3,4,5),(6,7,8),(9,10,11),(12,13,14)]:
        S.append(frozenset((16,)+tr))
    return S
badmask=0; badbits=0; pertype=defaultdict(list)
for (t,b) in order:
    S=link(roots[(t,b)]); deg=Counter()
    used=set()
    for s in S:
        for p in s: deg[p]+=1
        for a in s:
            for c in s:
                if a<c: used.add((a,c))
    m=ms[(t,b)]
    if m>>15: badbits+=1; print("bit15/16 set",t,b,m)
    for j in range(16):
        if m>>j&1:
            # j must be a leaf: degree 5 and exactly one missing partner
            miss=[p for p in range(17) if p!=j and (min(j,p),max(j,p)) not in used]
            if deg[j]!=5 or len(miss)!=1:
                badmask+=1; print("masked not leaf",t,b,j,deg[j],miss)
    pertype[t].append((b,m,bin(m).count('1')))
print("masked-not-leaf violations:",badmask,"badbit rows:",badbits)
print("\nper type: (branch, |mask|) in file order")
for t in sorted(pertype,key=int):
    lst=pertype[t]
    sizes=[s for _,_,s in lst]
    inc=[sizes[0]]+[sizes[i]-sizes[i-1] for i in range(1,len(sizes))]
    ok = sizes==sorted(sizes) and all(x>0 for x in inc)
    print(" ",t,[(b,s) for b,_,s in lst],"increments",inc,"monotone&positive" if ok else "*** NOT MONOTONE")
