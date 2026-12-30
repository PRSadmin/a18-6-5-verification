import sys
sys.setrecursionlimit(10000)
def anchor(shape):
    perm=[(i+1)%5 for i in range(5)] if shape==0 else [1,2,0,4,3]
    y=[1]*5; z=[2]*5; q=2
    for i in range(5):
        for j in range(5):
            if i==j or i==perm[j]: continue
            y[i]|=1<<q; z[j]|=1<<q; q+=1
    assert q==17
    return y+z
def pc(x): return bin(x).count('1')
def run(shape):
    A=anchor(shape)
    pool=[w for w in range(1<<17) if pc(w)==4 and all(pc(w&b)<=1 for b in A)]
    n=len(pool)
    adj=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if pc(pool[i]&pool[j])<=1: adj[i]|=1<<j; adj[j]|=1<<i
    stats={17:0,18:0,19:0,20:0}; viol=[]; fam=[]
    def check():
        blocks=A+[pool[i] for i in fam]
        deg=[0]*17; used=set()
        for w in blocks:
            pts=[p for p in range(17) if w>>p&1]
            for p in pts: deg[p]+=1
            for a in range(4):
                for b2 in range(a+1,4): used.add((pts[a],pts[b2]))
        b_=sum(1 for u in range(17) if deg[u]==5 for v in range(u+1,17) if deg[v]==5 and (u,v) not in used)
        t=sum(1 for p in range(17) if deg[p]<=2)
        r=10+len(fam); stats[r]+=1
        if r==20: viol.append(("20 exists",b_,t))
        if b_<1 or b_>2: viol.append(("b range",r,b_,t))
        if r==19 and b_>=1 and t!=0: viol.append(("e1",b_,t))
        if r==18 and b_==2 and t>1: viol.append(("e2",b_,t))
        if r==17 and b_==2 and t>3: viol.append(("e3",b_,t))
    def rec(avail):
        if 10+len(fam)+pc(avail)<17: return
        if len(fam)>=7: check()
        a=avail
        while a:
            lb=a&-a; i=lb.bit_length()-1; a^=lb
            fam.append(i); rec(a&adj[i]); fam.pop()
    rec((1<<n)-1)
    print("shape",shape,"pool",n,"families r17/r18/r19/r20:",stats[17],stats[18],stats[19],stats[20],"violations:",len(viol),viol[:4],flush=True)
for s in (0,1): run(s)
