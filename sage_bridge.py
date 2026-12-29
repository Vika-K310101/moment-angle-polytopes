"""Optional SageMath adapter. Import inside a SageMath kernel."""

from complexes import nerve_D, check_dimensions
from itertools import combinations


def as_sage(facets):
    from sage.all import SimplicialComplex

    return SimplicialComplex([sorted(f) for f in facets])


def case4_homology(p, q, r):
    """Seven induced subcomplexes in Case 4. Return reduced integral homology."""
    from sage.all import ZZ

    p, q, r = map(int, (p, q, r))
    check_dimensions(p, q, r)
    if q < 2:
        raise ValueError("Case 4 here requires q >= 2.")
    K = nerve_D(p, q, r)
    result = {}
    for size in (1, 2, 3):
        for extra in combinations([f"a{p}", f"b{q}", f"c{r}"], size):
            support = frozenset(("a0", "b0", *extra))
            restricted = {f & support for f in K}
            maximal = {f for f in restricted if not any(f < g for g in restricted)}
            result[tuple(sorted(support))] = as_sage(maximal).homology(base_ring=ZZ)
    return result
