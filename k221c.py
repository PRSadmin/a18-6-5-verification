from collections import Counter, defaultdict
from fractions import Fraction
rows=[l.split() for l in open('roots') if l.split()]
def link(f):
    S=[frozenset(j for j in range(16) if int(x)>>j&1) for x in f[3:18]]
    for tr in [(0,1,2),(3,4,5),(6,7,8),(9,10,11),(12,13,14)]:
        S.append(frozenset((16,)+tr))
    return S
pat=defaultdict(Counter); Kt=defaultdict(Counter); rowsby=defaultdict(int)
for f in rows:
    S=link(f); deg=Counter()
    for s in S:
        for p in s: deg[p]+=1
    defs=sorted((5-deg[p] for p in range(17) if deg[p]<5),reverse=True)
    K=len(defs); Kt[f[0]][K]+=1; pat[f[0]][tuple(defs)]+=1; rowsby[f[0]]+=1
print("type: K, deficit patterns, #rows")
for t in sorted(pat,key=int):
    print(" ",t,dict(Kt[t]),dict(pat[t]),rowsby[t])
# table check
def c(e,t):
    if e==1 and t>=1: return 0
    if e==2 and t>=2: return 1
    if e==3 and t>=4: return 1
    return 2
def n(e,t): return t*max(0,4-4*e+2*t)
print("\ne  tmax  best(3t+3+c-n)  t* 16e/3  ok(with constraint)  unconstrained-best")
for e in range(1,11):
    r=20-e
    best=None; bestt=None; un=None
    for t in range(0,min(17,(5+4*e)//3)+1):
        val=3*t+3+c(e,t)-n(e,t)
        if un is None or val>un: un=val
        if (17-t)*(16-t)//2 >= max(6*r-6*t,5*r-4*t):
            if best is None or val>best: best,bestt=val,t
    print(f"{e:2d} {min(17,(5+4*e)//3):4d} {best:6d}{'(t=%d)'%bestt if bestt is not None else '':8s} {Fraction(16*e,3)} {str(best<=Fraction(16*e,3)):6s} {un}")
