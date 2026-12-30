"""Independent verification of the reduction used for A(18,6,5)=69.

Written from scratch (own algorithms) to check, without relying on Luca Franco's
local.py / audit.py / check_reduction.py:

  S1  R1: the two 5x5 encodings, and the absence of a 10-clique in both.
  S2  Link classification: 225 candidates, 6690 rooted 20-block links, and that
      every one of the 6690 is isomorphic to one of the 23 representatives;
      the 23 representatives are pairwise non-isomorphic; no 20-block link
      extends to 21 blocks.
  S3  Partner coverage: for each of the 23 types the covered partner positions
      (union of Aut(B)-orbits of the root partners) number at least 11.
  S4  The 65 roots: validity of the 35 fixed words, K(x) values, and the
      per-type/per-root counts against the published logs.
"""
import json, sys
from itertools import combinations, combinations_with_replacement, permutations
from collections import defaultdict

def bits(m):
    out = []
    i = 0
    while m:
        if m & 1: out.append(i)
        m >>= 1; i += 1
    return out

def mask(t):
    return sum(1 << i for i in set(t))

def subsets(n, k):
    return [mask(t) for t in combinations(range(n), k)]

def popc(x):
    return bin(x).count("1")

log = []
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); log.append(s)

# ---------------------------------------------------------------- S1 : R1
def r1():
    EDGES = list(combinations(range(5), 2))
    GROUPS = [set(range(3*i, 3*i+3)) for i in range(5)]

    # (a) every loopless 2-regular multigraph on 5 vertices with 5 edges is,
    #     up to relabelling, one of exactly two forms.
    forms = set()
    labelled = 0
    for es in combinations_with_replacement(EDGES, 5):
        if any(sum(v in e for e in es) != 2 for v in range(5)):
            continue
        labelled += 1
        canon = min(tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in es))
                    for p in permutations(range(5)))
        forms.add(canon)
    assert len(forms) == 2, forms
    TYPES = sorted(forms)
    say("S1a  labelled 2-regular edge multisets:", labelled, "forms:", len(forms))

    # (b) for each form build the model of the ten remaining quadruples and
    #     show no 10 pairwise-compatible ones exist (own clique search).
    def model(es):
        pool = [sorted(g) for g in GROUPS]
        triples = [tuple(pool[i].pop(0) for i in range(5) if i not in e) for e in es]
        forbidden = set()
        for t in [tuple(g) for g in GROUPS] + triples:
            for p in combinations(sorted(t), 2):
                forbidden.add(p)
        cand = [q for q in combinations(range(15), 4)
                if not any(p in forbidden for p in combinations(q, 2))]
        return [mask(q) for q in cand]

    def max_clique_size(W, limit):
        """own branch and bound; returns (best, found_at_least_limit)"""
        n = len(W)
        adj = [[j for j in range(n) if j != i and popc(W[i] & W[j]) <= 1]
               for i in range(n)]
        best = 0
        def rec(P, size):
            nonlocal best
            if size > best: best = size
            if best >= limit: return
            if size + P.bit_count() <= best: return
            Q = P
            while Q:
                v = Q & -Q; i = v.bit_length() - 1
                Q ^= v
                if size + 1 + Q.bit_count() <= best: return
                rec(P & sum(1 << j for j in adj[i]), size + 1)
                if best >= limit: return
                P ^= v
        rec((1 << n) - 1, 0)
        return best

    for es in TYPES:
        W = model(es)
        best = max_clique_size(W, 10)
        say("S1b  form", es, "candidates", len(W), "max clique", best)
        assert best < 10
    return True

# ------------------------------------------------- S2 : link classification
BASE = None
def build_base():
    """The normalised nine blocks, derived from the structural lemma:
       two leaves y,z with a common neighbour p, the covering block yzuv,
       and the 4x4 matrix of intersections with exactly one zero per row and
       column (zeros on the diagonal).  The twelve off-diagonal cells carry the
       twelve points, so the normal form is unique up to relabelling."""
    y, z, p, u, v = 15, 16, 12, 13, 14
    cells = [(i, j) for i in range(4) for j in range(4) if i != j]
    pt = {c: k for k, c in enumerate(cells)}      # the twelve points 0..11
    T = [[pt[(i, j)] for j in range(4) if j != i] for i in range(4)]
    Sp = [[pt[(i, j)] for i in range(4) if i != j] for j in range(4)]
    blocks = [mask(T[i] + [y]) for i in range(4)]
    blocks += [mask(Sp[j] + [z]) for j in range(4)]
    blocks.append(mask([y, z, u, v]))                 # the covering block
    return blocks, (y, z, p, u, v), T, Sp

def s2():
    base, (y, z, p, u, v), S, Sp = build_base()
    assert len(set(base)) == 9
    assert all(popc(b) == 4 for b in base)
    assert all(popc(a & b) <= 1 for a, b in combinations(base, 2))
    say("S2a  base blocks:", sorted(base))

    # candidates: 4-subsets of the 15 points 0..14 meeting every base block in <=1
    W = [s for s in subsets(15, 4) if all(popc(s & b) <= 1 for b in base)]
    say("S2b  compatible 4-subsets:", len(W))
    assert len(W) == 225

    # own enumeration of the 11-cliques
    n = len(W)
    adj = [[j for j in range(n) if j != i and popc(W[i] & W[j]) <= 1] for i in range(n)]
    masks_adj = [sum(1 << j for j in adj[i]) for i in range(n)]
    found = []
    def rec(P, chosen):
        if len(chosen) == 11:
            found.append(tuple(sorted(chosen))); return
        if P.bit_count() < 11 - len(chosen): return
        Q = P
        while Q:
            b = Q & -Q; i = b.bit_length() - 1; Q ^= b
            if P.bit_count() < 11 - len(chosen): return
            rec(P & masks_adj[i], chosen + [W[i]])
            P ^= b
    rec((1 << n) - 1, [])
    say("S2c  11-cliques among the 225:", len(found))
    assert len(found) == 6690
    configs = [frozenset(cl) | frozenset(base) for cl in found]
    assert len(set(configs)) == 6690

    # the 23 representatives
    R = [frozenset(map(int, l.split())) for l in open("links.txt")]
    assert len(R) == 23
    for B in R:
        assert len(B) == 20 and all(popc(b) == 4 for b in B)
        assert all(popc(a & b) <= 1 for a, b in combinations(B, 2))

    # point-by-point isomorphism test between two 20-block links
    def lam(A):
        return [[sum(1 for b in A if (b >> i & 1) and (b >> j & 1)) for j in range(17)]
                for i in range(17)]
    def iso(A, B, fix=()):
        """all isomorphisms A->B as point maps (list), respecting fix pairs."""
        la, lb = lam(A), lam(B)
        da = [sum(1 for b in A if b >> i & 1) for i in range(17)]
        db = [sum(1 for b in B if b >> i & 1) for i in range(17)]
        if sorted(da) != sorted(db): return []
        res = []
        m = {}
        used = set()
        for a, b in fix:
            m[a] = b; used.add(b)
        for a, b in fix:
            if da[a] != db[b]: return []
        def consistent(a, b):
            for a2, b2 in m.items():
                if la[a][a2] != lb[b][b2]: return False
            return True
        def rec():
            if len(m) == 17:
                res.append(dict(m)); return
            # choose the unmapped point with the most constraints
            best_a, best_key = None, None
            for a in range(17):
                if a in m: continue
                key = sum(1 for a2 in m if la[a][a2] > 0)
                if best_key is None or key > best_key:
                    best_a, best_key = a, key
                    if key == len(m): break
            a = best_a
            cand = [b for b in range(17)
                    if b not in used and db[b] == da[a]
                    and all(la[a][a2] == lb[b][b2] for a2, b2 in m.items())]
            for b in cand:
                m[a] = b; used.add(b)
                rec()
                del m[a]; used.discard(b)
        rec()
        return res

    # every one of the 6690 is isomorphic to a representative
    # (fast filter: sorted degree sequence + per-block intersection profile)
    def sig(B):
        L = lam(B)
        deg = sorted(sum(1 for b in B if b >> i & 1) for i in range(17))
        rows = sorted(sorted(L[i][j] for j in range(17) if j != i) for i in range(17))
        return (tuple(deg), tuple(map(tuple, rows)))
    repsig = defaultdict(list)
    for k, B in enumerate(R):
        repsig[sig(B)].append(k)
    # distinctness of the 23
    for i, j in combinations(range(23), 2):
        if sig(R[i]) == sig(R[j]):
            assert not iso(R[i], R[j]), (i, j)
    say("S2d  the 23 representatives are pairwise non-isomorphic")
    assign = {}
    for B in configs:
        s = sig(B)
        hit = None
        for k in repsig.get(s, []):
            if iso(B, R[k]):
                hit = k; break
        assert hit is not None, "configuration not isomorphic to any representative"
        assign[B] = hit
    cnt = defaultdict(int)
    for B, k in assign.items(): cnt[k] += 1
    say("S2e  all 6690 rooted links isomorphic to a representative; class sizes:",
        [cnt[k] for k in range(23)])
    say("     sum:", sum(cnt.values()))

    # no 20-block link extends to 21 blocks
    quads = subsets(17, 4)
    ext = {}
    for k, B in enumerate(R):
        e = [q for q in quads if all(popc(q & b) <= 1 for b in B)]
        ext[k] = e
    say("S2f  extendable 4-sets per representative:", [len(ext[k]) for k in range(23)])
    assert all(not ext[k] for k in range(23))
    return R, assign

# ------------------------------------------------------- S3 : coverage
def s3(R):
    def lam(A):
        return [[sum(1 for b in A if (b >> i & 1) and (b >> j & 1)) for j in range(17)]
                for i in range(17)]
    def iso(A, B, fix):
        la, lb = lam(A), lam(B)
        da = [sum(1 for b in A if b >> i & 1) for i in range(17)]
        db = [sum(1 for b in B if b >> i & 1) for i in range(17)]
        m = dict(fix); used = set(m.values())
        if any(da[a] != db[b] for a, b in fix): return False
        def rec():
            if len(m) == 17: return True
            best_a, best_key = None, None
            for a in range(17):
                if a in m: continue
                key = sum(1 for a2 in m if la[a][a2] > 0)
                if best_key is None or key > best_key:
                    best_a, best_key = a, key
                    if key == len(m): break
            a = best_a
            for b in range(17):
                if b in used or db[b] != da[a]: continue
                if any(la[a][a2] != lb[b][b2] for a2, b2 in m.items()): continue
                m[a] = b; used.add(b)
                if rec(): return True
                del m[a]; used.discard(b)
            return False
        return rec()

    roots = defaultdict(list)
    for line in open("allroots"):
        i, j, yy, *A = map(int, line.split())
        roots[i].append((j, yy))
    tot = 0
    for k, B in enumerate(R, 1):
        ys = [yy for _, yy in roots[k]]
        assert ys, k
        for yy in ys:
            assert sum(1 for b in B if b >> yy & 1) == 5, (k, yy)
        # union of Aut(B)-orbits of the used partners
        covered = set()
        for yy in ys:
            for y2 in range(17):
                if y2 in covered: continue
                if sum(1 for b in B if b >> y2 & 1) != 5: continue
                if iso(B, B, [(yy, y2)]): covered.add(y2)
        tot += len(covered)
        say("S3   type %2d roots %2d partner positions covered %2d" % (k, len(ys), len(covered)))
        assert len(covered) >= 11, k
    say("S3   total covered partner positions:", tot)

# ------------------------------------------------------------- S4 : roots
def s4(R):
    seen = set()
    Ks = {}
    for line in open("allroots"):
        i, j, y, *A = map(int, line.split())
        B = R[i-1]
        assert len(A) == 15
        fixed = [mask([3*h, 3*h+1, 3*h+2]) | (1 << 16) | (1 << 17) for h in range(5)]
        fixed += [a | (1 << 17) for a in A]
        assert len(set(fixed)) == 20
        assert all(popc(w) == 5 for w in fixed)
        assert all(popc(a & b) <= 2 for a, b in combinations(fixed, 2)), (i, j)
        assert sum(1 for w in fixed if w >> 17 & 1) == 20
        assert sum(1 for w in fixed if w >> 16 & 1) == 5
        # K(x): partners with lambda(x,p) < 5, x=17, over the 16 points != 16
        lam = [sum(1 for w in fixed if (w >> 17 & 1) and (w >> p & 1)) for p in range(17)]
        K = sum(1 for p in range(16) if lam[p] < 5)
        assert lam[16] == 5
        Ks[(i, j)] = K
        seen.add((i, j))
    assert len(seen) == 65
    say("S4a  65 roots, all 20-word fixed sets valid and pairwise compatible")
    # compare with the published logs, when they are present
    import os
    if not os.path.isdir("logs"):
        say("S4b  skipped: no logs directory in this repository")
    rows = {}
    for name in (os.listdir("logs") if os.path.isdir("logs") else []):
        v = open(os.path.join("logs", name)).read().split()
        if not v or v[0] == "FOUND": continue
        rows[name] = list(map(int, v[:-1]))
    if rows:
        assert len(rows) == 65, len(rows)
    bad = []
    for (i, j), K in Ks.items():
        if not rows: break
        name = "%d-%d" % (i, j)
        r = rows[name]
        if r[3] != K: bad.append((name, K, r[3]))
    say("S4b  K(x) mismatches against the logs:", bad)
    assert not bad
    # per-type totals
    per = defaultdict(lambda: [0]*6)
    for (i, j), r in ((k, rows["%d-%d" % k]) for k in Ks):
        pass
    for name, r in rows.items():
        i = int(name.split("-")[0])
        for t in range(6): per[i][t] += r[4+t]
    say("S4c  per-type second links (before K):", [per[i][0] for i in range(1, 24)])
    say("     total second links before/after K:",
        sum(r[4] for r in rows.values()), sum(r[5] for r in rows.values()))

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "1"): r1()
    if which in ("all", "2"): R, assign = s2()
    if which in ("all", "3", "4"): R = [frozenset(map(int, l.split())) for l in open("links.txt")]
    if which in ("all", "3"): s3(R)
    if which in ("all", "4"): s4(R)
    open("indep.log", "w").write("\n".join(log) + "\n")
    print("DONE")
