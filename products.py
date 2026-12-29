"""Selected Hochster products in Section 4. All cochains use F_2 coefficients."""

from complexes import blocks, faces, nerve_D


def _reduce(vector, basis):
    while vector and max(vector) in basis:
        vector = vector ^ basis[max(vector)]
    return vector


def _coboundary(simplex, cofaces):
    return {i for i, face in enumerate(cofaces) if simplex <= face}


def _layers(simplices, support, degree):
    return [
        sorted(
            (f for f in simplices if len(f) == size and f <= support),
            key=lambda f: sorted(f),
        )
        for size in range(degree, degree + 3)
    ]


def _boundaries(previous, current):
    basis = {}
    for simplex in previous:
        vector = _reduce(_coboundary(simplex, current), basis)
        if vector:
            basis[max(vector)] = vector
    return basis


def cocycle_basis(simplices, support, degree):
    """Represent reduced classes by sets of simplices where the cochain is 1."""
    previous, current, following = _layers(simplices, support, degree)
    quotient = _boundaries(previous, current)
    pivots = {}
    representatives = []
    for i, simplex in enumerate(current):
        vector = {i}
        image = _coboundary(simplex, following)
        while image and max(image) in pivots:
            pivot, source = pivots[max(image)]
            image = image ^ pivot
            vector = vector ^ source
        if image:
            pivots[max(image)] = (image, vector)
        else:
            reduced = _reduce(vector, quotient)
            if reduced:
                quotient[max(reduced)] = reduced
                representatives.append({current[j] for j in vector})
    return representatives


def selected_products_D(p, q, r):
    """Return nonvanishing flags. None means a requested class is absent."""
    simplices = faces(nerve_D(p, q, r))
    a, b, c = blocks(p, q, r)
    classes = {
        "u": ({"x", *a}, p - 1),
        "u'": ({"x", *a[1:]}, p - 1),
        "v": (set(b), q - 1),
        "v'": ({"a0", *b}, q - 1),
        "w": (set(c), r - 1),
    }
    reps = {name: cocycle_basis(simplices, *data) for name, data in classes.items()}

    def nonzero(left, right):
        I, k = classes[left]
        J, l = classes[right]
        if not reps[left] or not reps[right]:
            return None
        if len(reps[left]) != 1 or len(reps[right]) != 1:
            raise ValueError("Expected one-dimensional factors.")
        if I & J:
            return False
        previous, current, _ = _layers(simplices, I | J, k + l + 1)
        cochain = {
            i
            for i, f in enumerate(current)
            if f & I in reps[left][0] and f & J in reps[right][0]
        }
        return bool(_reduce(cochain, _boundaries(previous, current)))

    pairs = [
        ("u", "w"),
        ("u'", "w"),
        ("v", "w"),
        ("v'", "w"),
        ("u", "v"),
        ("u'", "v'"),
        ("u", "v'"),
        ("u'", "v"),
    ]
    return {f"{left} * {right}": nonzero(left, right) for left, right in pairs}
