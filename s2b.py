"""S2b: rooted-form coverage of the 6690 by the 23 representatives.

Own implementation of the rooting procedure implied by the structural lemma:
choose a leaf pair (y,z) with a common unique neighbour p, the covering block
{y,z,u,v}, order the four y-triples (4! ways; the column order is then forced
by the zero pattern) and relabel.  The union of the rooted forms over the 23
representatives must be exactly the set of the 6690 rooted links.
"""
from itertools import combinations, permutations

def popc(x): return bin(x).count("1")
def mask(t): return sum(1 << i for i in set(t))
def pts(m): return [i for i in range(18) if m >> i & 1]

def build_base():
    y, z, p, u, v = 15, 16, 12, 13, 14
    cells = [(i, j) for i in range(4) for j in range(4) if i != j]
    pt = {c: k for k, c in enumerate(cells)}
    T = [[pt[(i, j)] for j in range(4) if j != i] for i in range(4)]
    Sp = [[pt[(i, j)] for i in range(4) if i != j] for j in range(4)]
    blocks = [mask(T[i] + [y]) for i in range(4)]
    blocks += [mask(Sp[j] + [z]) for j in range(4)]
    blocks.append(mask([y, z, u, v]))
    return blocks, T, Sp

def enumerate_rooted():
    base, T, Sp = build_base()
    W = [s for s in (mask(t) for t in combinations(range(15), 4))
         if all(popc(s & b) <= 1 for b in base)]
    assert len(W) == 225
    n = len(W)
    adj = [sum(1 << j for j in range(n) if j != i and popc(W[i] & W[j]) <= 1)
           for i in range(n)]
    out = set()
    def rec(P, chosen):
        if len(chosen) == 11:
            out.add(frozenset(chosen) | frozenset(base)); return
        Q = P
        while Q:
            b = Q & -Q; i = b.bit_length() - 1; Q ^= b
            rec(P & adj[i], chosen + [W[i]])
            P ^= b
    rec((1 << n) - 1, [])
    return out

def rooted_forms(B):
    """all normalised images of the 20-block link B"""
    deg = [sum(1 for b in B if b >> i & 1) for i in range(17)]
    through = {i: [b for b in B if b >> i & 1] for i in range(17)}
    leaves = [i for i in range(17) if deg[i] == 5]
    out = set()
    for y, z in permutations(leaves, 2):
        common = [b for b in B if (b >> y & 1) and (b >> z & 1)]
        if len(common) != 1:
            continue
        cover = common[0]
        # unique leave-neighbour of y and of z
        def hole(w):
            rest = set(range(17)) - {w}
            for b in through[w]:
                rest -= set(pts(b))
            return rest
        hy, hz = hole(y), hole(z)
        if len(hy) != 1 or hy != hz:
            continue
        p = hy.pop()
        u0, v0 = sorted(set(pts(cover)) - {y, z})
        Ty = [set(pts(b)) - {y} for b in through[y] if b != cover]
        Tz = [set(pts(b)) - {z} for b in through[z] if b != cover]
        if len(Ty) != 4 or len(Tz) != 4:
            continue
        if set().union(*Ty) != set(range(17)) - {y, z, p, u0, v0}:
            continue
        for u, v in ((u0, v0), (v0, u0)):
         for order in permutations(range(4)):
             rows = [Ty[i] for i in order]
             cols = []
             for r in rows:
                 zc = [S for S in Tz if not (S & r)]
                 if len(zc) != 1: break
                 cols.append(zc[0])
             else:
                 if len({id(c) for c in cols}) != 4:
                     continue
                 # cell (i,j) -> the unique point in rows[i] & cols[j]
                 cellpt = {}
                 ok = True
                 for i in range(4):
                     for j in range(4):
                         inter = rows[i] & cols[j]
                         if i == j:
                             if inter: ok = False; break
                         else:
                             if len(inter) != 1: ok = False; break
                             cellpt[(i, j)] = next(iter(inter))
                     if not ok: break
                 if not ok: continue
                 cells = [(i, j) for i in range(4) for j in range(4) if i != j]
                 if len(set(cellpt.values())) != 12: continue
                 m = {cellpt[c]: k for k, c in enumerate(cells)}
                 m[p], m[u], m[v] = 12, 13, 14
                 m[y], m[z] = 15, 16
                 assert sorted(m) == list(range(17))
                 out.add(frozenset(mask([m[q] for q in pts(b)]) for b in B))
    return out

if __name__ == "__main__":
    S = enumerate_rooted()
    print("rooted links from the normal form:", len(S))
    assert len(S) == 6690
    R = [frozenset(map(int, l.split())) for l in open("links.txt")]
    assert len(R) == 23
    U = set()
    for k, B in enumerate(R, 1):
        F = rooted_forms(B)
        print("rep %2d rooted forms %4d  inside the 6690: %s" % (k, len(F), F <= S))
        assert F and F <= S
        U |= F
    print("union over the 23 representatives:", len(U))
    assert U == S, len(S - U)
    print("PASS: the 23 representatives generate all 6690 rooted links")
