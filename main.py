# Patience, pruning, and proof belong together.
import os

BIT = [1 << i for i in range(40)]


def solve_graph(adj, n):
    """Exact minimum vertex cover size for one graph.

    adj[v] is a bitmask of the neighbours of v.  The answer is
    n - (size of a maximum independent set).  The independent set is
    found by reductions, component splitting, matching on sparse
    bipartite components, and a bitmask branch-and-bound whose bound
    is a greedy partition of the remaining vertices into cliques
    (equivalently a colouring of the complement graph).
    """
    full = (1 << n) - 1
    # Complement adjacency (open and closed neighbourhoods).
    hadj = [full & ~adj[v] & ~BIT[v] for v in range(n)]
    closed = [hadj[v] | BIT[v] for v in range(n)]
    deg = [adj[v].bit_count() for v in range(n)]

    # --- Reductions -------------------------------------------------
    # A vertex of degree 0 or 1, or a degree-2 vertex whose neighbours
    # are adjacent, can always be taken into some maximum independent
    # set; taking it removes it and its neighbours from the graph.
    alive = full
    offset = 0
    stack = [v for v in range(n) if deg[v] <= 2]
    inqueue = [deg[v] <= 2 for v in range(n)]
    while stack:
        v = stack.pop()
        inqueue[v] = False
        if not (alive >> v) & 1:
            continue
        nb = adj[v] & alive
        d = nb.bit_count()
        if d == 0:
            offset += 1
            rem = BIT[v]
        elif d == 1:
            offset += 1
            rem = BIT[v] | nb
        elif d == 2 and (adj[(nb & -nb).bit_length() - 1] & nb):
            offset += 1
            rem = BIT[v] | nb
        else:
            continue
        alive &= ~rem
        m = rem
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            mm = adj[u] & alive
            while mm:
                l2 = mm & -mm
                w = l2.bit_length() - 1
                mm ^= l2
                deg[w] -= 1
                if deg[w] <= 2 and not inqueue[w]:
                    inqueue[w] = True
                    stack.append(w)
    if not alive:
        return n - offset

    # Colouring picks the lowest-degree remaining vertex first when
    # degrees vary enough for that to pay; on regular graphs the plain
    # label order is just as good and cheaper.
    s = sum(deg)
    avg = s / n
    var = sum(d * d for d in deg) / n - avg * avg
    buckets = None
    if avg <= 8.5 and var >= 2.0:
        by_deg = {}
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            by_deg[deg[v]] = by_deg.get(deg[v], 0) | lsb
        buckets = [by_deg[d] for d in sorted(by_deg)]

    def color_classes(P):
        # Partition P into cliques of the graph: each class is built by
        # repeatedly taking a vertex and keeping only its neighbours.
        # An independent set meets each class at most once, so the
        # number of classes bounds its size.
        classes = []
        uncolored = P
        while uncolored:
            avail = uncolored
            cm = 0
            while avail:
                if buckets is not None:
                    for bm in buckets:
                        cand = avail & bm
                        if cand:
                            lsb = cand & -cand
                            break
                else:
                    lsb = avail & -avail
                cm |= lsb
                avail &= ~closed[lsb.bit_length() - 1]
            classes.append(cm)
            uncolored &= ~cm
        return classes

    def matching_alpha(comp, color_masks, k):
        # Bipartite component: alpha = k - (maximum matching), by
        # Koenig's theorem.  Kuhn's augmenting-path search.
        if color_masks[0].bit_count() <= color_masks[1].bit_count():
            left_mask, right_mask = color_masks
        else:
            left_mask, right_mask = color_masks[1], color_masks[0]
        match_r = [-1] * n

        def augment(u, seen):
            m = adj[u] & right_mask
            while m:
                l = m & -m
                w = l.bit_length() - 1
                m ^= l
                if seen[w]:
                    continue
                seen[w] = True
                if match_r[w] < 0 or augment(match_r[w], seen):
                    match_r[w] = u
                    return True
            return False

        matching = 0
        m = left_mask
        while m:
            l = m & -m
            u = l.bit_length() - 1
            m ^= l
            if augment(u, [False] * n):
                matching += 1
        return k - matching

    alpha = offset
    rest = alive
    while rest:
        # One connected component, with a bipartition attempt.
        seed = rest & -rest
        visited = seed
        frontier = seed
        color_masks = [seed, 0]
        ci = 0
        bip = True
        while frontier:
            nb = 0
            m = frontier
            while m:
                l = m & -m
                v = l.bit_length() - 1
                m ^= l
                nb |= adj[v]
            if nb & color_masks[ci]:
                bip = False
            nxt = nb & rest & ~visited
            visited |= nxt
            color_masks[1 - ci] |= nxt
            frontier = nxt
            ci = 1 - ci
        comp = visited
        rest &= ~comp
        k = comp.bit_count()
        if k == 1:
            alpha += 1
            continue
        verts = []
        m = comp
        while m:
            l = m & -m
            verts.append(l.bit_length() - 1)
            m ^= l
        comp_edges = sum(deg[v] for v in verts) // 2
        # Sparse bipartite components go straight to matching; dense
        # ones (crowns, complete bipartite) are settled by the bound
        # below, and very sparse ones (cycles) likewise.
        if bip and 3 * k <= comp_edges * 2 <= 7 * k:
            alpha += matching_alpha(comp, color_masks, k)
            continue
        # Greedy independent set, lowest degree first: the lower bound.
        verts.sort(key=deg.__getitem__)
        blocked = 0
        lb = 0
        for v in verts:
            if not blocked & BIT[v]:
                lb += 1
                blocked |= BIT[v] | adj[v]
        classes = color_classes(comp)
        if len(classes) <= lb:
            alpha += lb
            continue
        if bip and comp_edges * 2 <= 7 * k:
            alpha += matching_alpha(comp, color_masks, k)
            continue
        best = [lb]
        # Leaf reductions inside the search only pay on very sparse
        # components.
        use_red = comp_edges * 2 <= 3.4 * k

        def expand(P, cur, classes=None):
            if classes is None:
                if use_red:
                    while P:
                        m = P
                        acted = False
                        while m:
                            lsb = m & -m
                            v = lsb.bit_length() - 1
                            m ^= lsb
                            nb = adj[v] & P
                            d = nb.bit_count()
                            if d == 0:
                                cur += 1
                                P &= ~lsb
                                acted = True
                            elif d == 1:
                                cur += 1
                                P &= ~(lsb | nb)
                                acted = True
                                break
                        if not acted:
                            break
                    if not P:
                        if cur > best[0]:
                            best[0] = cur
                        return
                    if cur + P.bit_count() <= best[0]:
                        return
                classes = color_classes(P)
            ci = len(classes) - 1
            while P and cur + ci + 1 > best[0]:
                cm = classes[ci]
                lsb = cm & -cm
                newP = P & hadj[lsb.bit_length() - 1]
                if newP:
                    expand(newP, cur + 1)
                elif cur + 1 > best[0]:
                    best[0] = cur + 1
                P &= ~lsb
                cm &= ~lsb
                if cm:
                    classes[ci] = cm
                else:
                    ci -= 1

        expand(comp, 0, classes)
        alpha += best[0]
    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    answers = []
    i = 1
    for _ in range(data[0]):
        n = data[i]
        m = data[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = data[i]
            v = data[i + 1]
            i += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_graph(adj, n)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers) + "\n")


main()
