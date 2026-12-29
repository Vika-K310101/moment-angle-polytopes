"""Hochster's formula over Q or F_2. All subset enumeration is exponential."""

from collections import Counter, defaultdict
from complexes import faces, vertices, check_dimensions, nerve_P


def _rank(columns, field):
    """Sparse fraction-free elimination over Q, or symmetric difference over F2."""
    pivots = {}
    for column in columns:
        while column:
            pivot = max(column)
            if pivot not in pivots:
                pivots[pivot] = column
                break
            other = pivots[pivot]
            if field == "F2":
                column = column ^ other
            else:
                a, b = other[pivot], column[pivot]
                column = {
                    i: v
                    for i in column.keys() | other.keys()
                    if (v := a * column.get(i, 0) - b * other.get(i, 0))
                }
    return len(pivots)


def bigraded_betti(facets, field="F2"):
    """Keys (-i,2j), j = |J|, reduced cohomology degree j-i-1."""
    if field not in ("Q", "F2"):
        raise ValueError("Choose Q or F2.")
    bits = {v: 1 << i for i, v in enumerate(sorted(vertices(facets)))}
    boundary = defaultdict(dict)
    for face in faces(facets):
        mask = sum(bits[v] for v in face)
        terms = [mask ^ bits[v] for v in sorted(face)]
        boundary[len(face)][mask] = (
            set(terms) if field == "F2" else {v: (-1) ** i for i, v in enumerate(terms)}
        )
    result = Counter()
    for subset in range(1 << len(bits)):
        j = subset.bit_count()
        counts = {}
        ranks = {}
        for k, columns in boundary.items():
            if k > j:
                continue
            selected = [col for mask, col in columns.items() if mask & subset == mask]
            counts[k] = len(selected)
            ranks[k] = _rank(selected, field)
        for k, count in counts.items():
            dimension = count - ranks[k] - ranks.get(k + 1, 0)
            if dimension:
                result[k - j, 2 * j] += dimension
    return dict(sorted(result.items(), reverse=True))


def total_betti(bigraded):
    result = Counter()
    for (minus_i, two_j), rank in bigraded.items():
        result[minus_i + two_j] += rank
    return dict(sorted(result.items()))


def sphere_product(*degrees):
    result = Counter({0: 1})
    for degree in degrees:
        result += Counter({i + degree: m for i, m in result.items()})
    return result


def expected_betti_D(p, q, r):
    """Additive prediction of the Section 4 ring formula."""
    check_dimensions(p, q, r)
    N = 2 * (p + q + r) + 4
    if q == 1:
        result = sphere_product(2 * p + 2, 3, 2 * r + 1)
        pairs = [(5, 4), (6, 6), (7, 2), (2 * p + 1, 2), (2 * p + 2, 2)]
    else:
        base = Counter(
            [0, 2 * p + 2, 2 * q + 1, 2 * p + 1, 2 * q + 2, 2 * p + 2 * q + 3]
        )
        result = base + Counter({i + 2 * r + 1: m for i, m in base.items()})
        pairs = [
            (2 * p + 2, 1),
            (2 * q + 3, 2),
            (2 * q + 4, 3),
            (2 * q + 5, 1),
            (2 * p + 1, 1),
            (2 * r + 4, 1),
            (5, 3),
            (6, 3),
            (7, 1),
        ]
    for i, m in pairs:
        result[i] += m
        result[N - i] += m
    return dict(sorted(result.items()))


def pair_multiplicities_P(r, field="F2"):
    """Infer pair counts assuming one triple summand S^3 x S^3 x S^(N-6)."""
    N = r + 12
    residual = Counter(total_betti(bigraded_betti(nerve_P(r), field)))
    residual.subtract(sphere_product(3, 3, N - 6))
    pairs = {}
    for i in range(1, N // 2 + 1):
        count = residual[i]
        if count < 0 or count != residual[N - i] or (2 * i == N and count % 2):
            raise ArithmeticError("Residual Betti numbers are inconsistent.")
        if count:
            pairs[i] = count // 2 if 2 * i == N else count
    return pairs
