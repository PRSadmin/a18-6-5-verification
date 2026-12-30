"""Coverage with a correct isomorphism test: the bijection must map blocks to blocks."""
def popc(x): return bin(x).count("1")
R=[frozenset(map(int,l.split())) for l in open("links.txt")]
roots={}
for line in open("allroots"):
    i,j,y,*A=map(int,line.split()); roots.setdefault(i,set()).add(y)

def prep(B):
    L=[[sum(1 for b in B if (b>>i&1) and (b>>j&1)) for j in range(17)] for i in range(17)]
    d=[sum(1 for b in B if b>>i&1) for i in range(17)]
    return L,d

def refine(L,d,a):
    col=[(d[p], 1 if p==a else 0) for p in range(17)]
    for _ in range(4):
        sig=[(col[p], tuple(sorted((L[p][q], col[q]) for q in range(17) if q!=p))) for p in range(17)]
        order={s:i for i,s in enumerate(sorted(set(sig)))}
        col=[order[s] for s in sig]
    return col

def aut_sends(B,L,d,a,b):
    """is there an automorphism of the block system B with a -> b ?"""
    if d[a]!=d[b]: return False
    ca,cb=refine(L,d,a),refine(L,d,b)
    if ca[a]!=cb[b] or sorted(ca)!=sorted(cb): return False
    m={a:b}; used={b}; Bset=set(B)
    def ok_blocks():
        img=set()
        for blk in B:
            nb=0
            for q in range(17):
                if blk>>q&1: nb |= 1<<m[q]
            img.add(nb)
        return img==set(B)
    def partial_ok():
        for blk in B:
            done=0; nb=0
            for q in range(17):
                if blk>>q&1:
                    if q not in m: break
                    nb |= 1<<m[q]; done+=1
            if done==4 and nb not in Bset: return False
        return True
    def rec():
        if len(m)==17:
            return ok_blocks()
        best=None;bk=-1
        for x in range(17):
            if x in m: continue
            k=sum(1 for x2 in m if L[x][x2]>0)
            if k>bk: bk=k; best=x
        x=best
        for y in range(17):
            if y in used or d[y]!=d[x] or ca[x]!=cb[y]: continue
            if any(L[x][x2]!=L[y][y2] for x2,y2 in m.items()): continue
            m[x]=y; used.add(y)
            if partial_ok() and rec(): return True
            del m[x]; used.discard(y)
        return False
    return rec()

tot=0; full=0
for i,B in enumerate(R,1):
    L,d=prep(B)
    deg5=[p for p in range(17) if d[p]==5]
    ys=sorted(roots[i])
    covered=set()
    for y in ys:
        for y2 in deg5:
            if y2 in covered: continue
            if aut_sends(B,L,d,y,y2): covered.add(y2)
    tot+=len(covered); full += (len(covered)==len(deg5))
    print("type %2d deg5 %2d roots %2d covered %2d %s%s" % (i,len(deg5),len(ys),len(covered),
          "ALL" if len(covered)==len(deg5) else "", "" if len(covered)>=11 else "  <<< BELOW 11"))
print("total",tot,"types covering all degree-5 points:",full)
