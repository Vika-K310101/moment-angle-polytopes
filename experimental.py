"""Optional draft series, unrelated to the notation Q^d in Section 4."""

from complexes import join_boundaries, subdivide_edge, bistellar_move


def experimental_series(n):
    """Original generate_Q(n), with its original integer labels."""
    if type(n) is not int or n < 2:
        raise ValueError("Expected n >= 2.")
    a, b, c, x = range(2 * n, 2 * n + 4)
    K = join_boundaries([a, b, c], *[(2 * i, 2 * i + 1) for i in range(n)])
    K = subdivide_edge(K, {0, c}, x)
    K = bistellar_move(K, {b, c, *range(2, 2 * n, 2)}, {1, x})
    return bistellar_move(K, {b, x, *range(3, 2 * n, 2)}, {0, c})
