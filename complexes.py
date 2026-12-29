"""Nerves of simple polytopes. A complex is a set of frozensets (maximal simplices)."""

from collections import Counter, defaultdict
from itertools import combinations, product


def vertices(facets):
    return frozenset().union(*facets)


def faces(facets):
    return {
        frozenset(s)
        for f in facets
        for k in range(len(f) + 1)
        for s in combinations(f, k)
    }


def missing_faces(facets):
    """Every minimal nonface is obtained by adding one vertex to a face."""
    simplices = faces(facets)
    labels = vertices(facets)
    result = set()
    for face in simplices:
        for v in labels - face:
            if face and v < max(face):
                continue
            candidate = face | {v}
            if candidate not in simplices and all(
                candidate - {w} in simplices for w in face
            ):
                result.add(candidate)
    return result


def is_closed_pseudomanifold(facets):
    """Test purity, two facets per ridge and connectedness through ridges."""
    if not facets or len({len(f) for f in facets}) != 1 or frozenset() in facets:
        return False
    incident = defaultdict(list)
    for facet in facets:
        for v in facet:
            incident[facet - {v}].append(facet)
    if any(len(pair) != 2 for pair in incident.values()):
        return False
    seen = set()
    stack = [next(iter(facets))]
    while stack:
        f = stack.pop()
        if f not in seen:
            seen.add(f)
            for v in f:
                stack.extend(incident[f - {v}])
    return seen == facets


def join_boundaries(*blocks):
    boundaries = [[frozenset(block) - {v} for v in block] for block in blocks]
    return {frozenset().union(*parts) for parts in product(*boundaries)}


def link(facets, sigma):
    return {f - set(sigma) for f in facets if set(sigma) <= f}


def subdivide_edge(facets, edge, new):
    edge = frozenset(edge)
    star = {f for f in facets if edge <= f}
    if not star or len(edge) != 2 or new in vertices(facets):
        raise ValueError("Expected an existing edge and a fresh vertex.")
    return (facets - star) | {(f - {v}) | {new} for f in star for v in edge}


def bistellar_move(facets, sigma, tau):
    """Replace sigma * boundary(tau) by boundary(sigma) * tau."""
    sigma, tau = frozenset(sigma), frozenset(tau)
    if not sigma or not tau or sigma & tau or any(tau <= f for f in facets):
        raise ValueError("Invalid support or tau is already a simplex.")
    if link(facets, sigma) != {tau - {v} for v in tau}:
        raise ValueError(f"Unexpected link at {sigma}")
    return {f for f in facets if not sigma <= f} | {(sigma - {v}) | tau for v in sigma}


def check_dimensions(p, q, r):
    if any(type(i) is not int for i in (p, q, r)) or p < 2 or q < 1 or r < 1:
        raise ValueError("Expected integers p >= 2, q >= 1, r >= 1.")


def blocks(p, q, r):
    check_dimensions(p, q, r)
    return tuple(
        [f"{letter}{i}" for i in range(d + 1)] for letter, d in zip("abc", (p, q, r))
    )


def move_simplices(p, q, r):
    a, b, c = blocks(p, q, r)
    return ({"x", *a[1:-1], *b[1:-1], *c[:-1]}, {*a[:-1], *c[1:]})


def nerve_D(p, q, r):
    """Section 4. K_{p,q,r}, with the labels a0,...,ap,b0,...,bq,c0,...,cr,x."""
    a, b, c = blocks(p, q, r)
    sigma1, sigma2 = move_simplices(p, q, r)
    K1 = join_boundaries(a, b, c)
    K2 = subdivide_edge(K1, {"a0", "b0"}, "x")
    intermediate = bistellar_move(K2, sigma1, {"a0", "b0"})
    return bistellar_move(intermediate, sigma2, {"x", *b[1:]})


def nerve_Q(d):
    """Q^d = D_{d-2,1,1}, d >= 4."""
    return nerve_D(d - 2, 1, 1)


def expected_missing_faces_D(p, q, r):
    a, b, c = blocks(p, q, r)
    result = [
        a,
        b,
        c,
        *move_simplices(p, q, r),
        {"a0", "b0", a[-1]},
        {"a0", "b0", c[-1]},
        {"x", *a[1:]},
        {"x", a[-1], *b[1:]},
        {"x", "c0", *b[1:]},
    ]
    if q > 1:
        result.append({"a0", "b0", b[-1]})
    return set(map(frozenset, result))


def nerve_P(r):
    """Section 3. K_r with i_0 = 1 and i_j = 8+j for j >= 1."""
    if type(r) is not int or r < 0:
        raise ValueError("Expected an integer r >= 0.")
    K = join_boundaries([1, 2, 4], [5, 6], [7, 8])
    K = subdivide_edge(K, {4, 7}, 3)
    K = bistellar_move(K, {2, 3, 6}, {4, 7})
    K = bistellar_move(K, {2, 4, 5}, {3, 8})
    path = [2, 7, 3, 4, 8]
    current = 1
    for j in range(1, r + 1):
        new = 8 + j
        # Cone off the boundary of L_{j-1} = {current,5} * Pi_{j-1}.
        ball = {frozenset((current, 5, u, v)) for u, v in zip(path, path[1:])}
        if not ball <= K:
            raise ValueError("The path does not define the required ball.")
        counts = Counter(f - {v} for f in ball for v in f)
        K = (K - ball) | {
            ridge | {new} for ridge, count in counts.items() if count == 1
        }
        K = bistellar_move(K, {current, 3, 7}, {6, new})
        path.append(current)
        current = new
    return K
