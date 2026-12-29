"""Section 4. Exact rational and symbolic checks for the perturbed Gale diagram."""

from fractions import Fraction
from functools import lru_cache
from complexes import nerve_D, vertices, blocks, move_simplices


def tetrahedron_families(p, q, r):
    """Return J_0,...,J_5, preserving intersections between families."""
    a, b, c = blocks(p, q, r)
    sigma1, sigma2 = move_simplices(p, q, r)
    ap, bq, cr = a[-1], b[-1], c[-1]
    T = frozenset
    J0 = {T(("a0", bj, ck, "x")) for bj in b for ck in c}
    J1 = {T((ai, "b0", ck, "x")) for ai in a for ck in c}
    J1.remove(T((ap, "b0", "c0", "x")))
    J2 = {T(("a0", ai, bj, ck)) for ai in a[1:] for bj in b[1:] for ck in c}
    J2.remove(T(("a0", ap, bq, cr)))
    J3 = {T((ai, "b0", bj, ck)) for ai in a[1:] for bj in b[1:] for ck in c}
    J3 -= {T((ap, "b0", bj, "c0")) for bj in b[1:]}
    J3.remove(T((ap, "b0", bq, cr)))
    J4 = {T((ap, bq, cr, v)) for v in sigma1}
    J5 = {T((ap, "b0", "c0", v)) for v in sigma2}
    return J0, J1, J2, J3, J4, J5


def checked_families(p, q, r):
    K = nerve_D(p, q, r)
    V = vertices(K)
    families = tetrahedron_families(p, q, r)
    if set().union(*families) != {V - f for f in K}:
        raise ArithmeticError("Families do not cover exactly the facet complements.")
    return families


def Delta(e):
    return 4 + 18 * e + 8 * e**2 - 5 * e**3


def gale_diagram(p, q, r, epsilon):
    """Return affine points and the last three coordinates of delta_epsilon."""
    a, b, c = blocks(p, q, r)
    e = epsilon
    points = {
        "x": (0, 0, 0),
        "a0": (2, 0, 0),
        a[-1]: (1, 0, 0),
        "b0": (0, 2, 0),
        b[-1]: (0, 1, 0),
        "c0": (0, 0, 1),
        c[-1]: (0, 0, 1 + e),
    }
    points.update(dict.fromkeys(a[1:-1], (1 + 3 * e / 4, -e, 0)))
    points.update(dict.fromkeys(b[1:-1], (0, 1 - e / 2, 0)))
    points.update(dict.fromkeys(c[1:-1], (0, 0, 1 + e / 2)))
    delta = (
        4 * e * (2 + 3 * e - e**2) / Delta(e),
        4 * e * (2 - e) / Delta(e),
        2 * (2 - e) * (1 + e) ** 2 / Delta(e),
    )
    return points, delta


def determinant(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


@lru_cache(maxsize=512)
def _cramer(points, delta):
    origin, *others = points

    def offset(point):
        return tuple(x - y for x, y in zip(point, origin))

    columns = list(map(offset, others))
    det = determinant(*columns)
    if det == 0:
        raise ValueError("Degenerate tetrahedron.")
    weights = []
    for i in range(3):
        replaced = columns.copy()
        replaced[i] = offset(delta)
        weights.append(determinant(*replaced) / det)
    return det, (1 - sum(weights), *weights)


def barycentric_coordinates(points, delta, tetrahedron):
    labels = sorted(tetrahedron)
    if len(set(labels)) != 4 or len(labels) != 4:
        raise ValueError("Expected four distinct vertices.")
    det, weights = _cramer(tuple(points[v] for v in labels), delta)
    return det, dict(zip(labels, weights))


def rational_minima(p, q, r, epsilon=Fraction(1, 10)):
    """Minimum over all labelled tetrahedra in each family, at one rational epsilon."""
    if not isinstance(epsilon, Fraction) or epsilon <= 0:
        raise ValueError("Supply a positive Fraction, e.g. Fraction(1,10).")
    points, delta = gale_diagram(p, q, r, epsilon)
    return tuple(
        min(min(barycentric_coordinates(points, delta, T)[1].values()) for T in family)
        for family in checked_families(p, q, r)
    )


def table_rows(p, q, r, e):
    """Expected minima, witness tetrahedra and witness vertices in paper order."""
    ap, bq, cr = f"a{p}", f"b{q}", f"c{r}"
    m0 = e**2 * (2 - e) / Delta(e)
    m1 = e**3 * (10 - e) / ((4 + 3 * e) * Delta(e))
    m2 = e**3 * (10 - e) / ((4 + 5 * e) * Delta(e))
    return [
        (m0 if q > 1 else e**2 * (6 - e) / Delta(e), {"a0", "b1", "c0", "x"}, "x"),
        (m1, {"a1", "b0", "c0", "x"}, "x"),
        (m2, {"a0", "a1", bq, cr}, "a0"),
        (m1, {"a1", "b0", bq, cr}, "b0"),
        (m0, {ap, bq, cr, "x"}, "x"),
        (m0, {ap, "b0", "c0", "a0"}, "a0"),
    ]


@lru_cache(maxsize=1024)
def _certify(expression, e, strict=False):
    """Substitute e=1/(10+t). Same-sign polynomial coefficients suffice for t>=0."""
    import sympy as sp

    t = sp.Symbol("t")
    numerator, denominator = sp.cancel(
        sp.cancel(expression, e).subs(e, 1 / (10 + t))
    ).as_numer_denom()
    if denominator.subs(t, 0) < 0:
        numerator, denominator = -numerator, -denominator
    for poly, positive in [(denominator, True), (numerator, strict)]:
        coefficients = sp.Poly(poly, t, domain=sp.QQ).all_coeffs()
        if min(coefficients) < 0 or (positive and coefficients[-1] <= 0):
            raise ArithmeticError(f"No coefficient certificate for {expression}")


def verify_table(p, q, r):
    """Certify all six rows on 0 < epsilon <= 1/10 for the supplied dimensions."""
    import sympy as sp

    e = sp.Symbol("eps")
    points, delta = gale_diagram(p, q, r, e)
    families = checked_families(p, q, r)
    rows = table_rows(p, q, r, e)
    _certify(Delta(e), e, True)
    _certify(rows[4][0] - rows[1][0], e, True)
    _certify(rows[1][0] - rows[2][0], e, True)
    report = []
    for i, (family, (bound, witness, v)) in enumerate(zip(families, rows)):
        _certify(bound, e, True)
        if frozenset(witness) not in family:
            raise ArithmeticError(f"Missing witness in J{i}")
        for T in family:
            det, weights = barycentric_coordinates(points, delta, T)
            _certify(sp.sympify(det) ** 2, e, True)
            for weight in weights.values():
                _certify(weight - bound, e)
        actual = barycentric_coordinates(points, delta, witness)[1][v]
        if sp.cancel(actual - bound) != 0:
            raise ArithmeticError(f"Wrong witness in J{i}")
        report.append((f"J{i}", len(family), bound, sorted(witness), v))
    return report
