# Simple polytopes and moment-angle manifolds

Computational companion to *Moment-angle manifolds diffeomorphic to connected sums of products of spheres: new families of simple polytopes*, by Victoria Kovyrshina. The notation follows Sections 3 and 4.

File simplicial.ipynb is my first draft, included here for reference. That said, it can simply be opened in SageMath — it requires nothing and has no dependencies.

## Start here

Extract all files together. In this directory, with Python 3.10 or later, run

    python -m pip install -r requirements.txt
    python -m unittest -v
    python verify.py 3 2 2

Open **examples.ipynb** in Jupyter with a Python 3 kernel for worked examples and saved results. If needed install Jupyter with `python -m pip install jupyterlab`. Only the symbolic interval check requires SymPy. Construction and rational arithmetic use the standard library.

## What is computed

| Object | Call | Conventions |
|---|---|---|
| Nerve of P_r | `nerve_P(r)` | r ≥ 0. The first eight labels match the paper. i₀ = 1, iⱼ = 8+j for j ≥ 1. |
| Nerve of D_{p,q,r} | `nerve_D(p,q,r)` | p ≥ 2, q,r ≥ 1. Labels a0 through ap, b0 through bq, c0 through cr, and x. |
| Nerve of Q^d | `nerve_Q(d)` | d ≥ 4. This calls nerve_D(d-2,1,1). |
| Draft family outside the paper | `experimental_series(n)` | n ≥ 2. Integer labels from the original draft. |

The first three functions live in **complexes.py**. The fourth is isolated in **experimental.py**. Each returns a set of maximal simplices (frozensets), encoding combinatorics. These functions do not compute Euclidean polytope vertices or render figures. The pseudomanifold test checks purity, two maximal simplices per ridge and connectedness through ridges. It alone cannot certify a sphere or polytopality.

## Reproduce the Gale calculation

Run `python verify.py 2 1 1` for the special first row when q = 1, or `python verify.py 3 2 2` for all interior label types. In **gale.py**, checked_families compares the union of the six families with the complements of maximal simplices. The checks use every labelled tetrahedron for the given triple. The paper reduces to at most 26 representatives. Family sizes include overlaps and repeated geometric types.

- rational_minima evaluates all coordinates at a positive Fraction (default 1/10).
- verify_table checks each coordinate against its row bound, the six specified witnesses, nondegeneracy, and the strict ordering m₀ > m₁ > m₂ > 0.
- For 0 < ε ≤ 1/10 write ε = 1/(10+t), t ≥ 0. After exact cancellation and sign normalisation the denominator must have nonnegative coefficients and a positive constant term. The same test applies to a strictly positive numerator. For a weak inequality the constant may vanish. This is a sufficient certificate. Failure to find one need not disprove an inequality. The original common denominator and tetrahedron determinants are checked separately.

## Cohomology

**betti.py** enumerates all vertex subsets in Hochster's formula. Use small examples first. In bigraded_betti, field="Q" uses fraction-free integer elimination on signed boundaries, and field="F2" uses symmetric differences. The empty face implements reduced homology. The key (-i,2j) corresponds to subsets of size j and reduced degree j-i-1. Comparing ranks alone cannot detect the full integral ring. The pair counts for P_r assume the triple summand specified in the notebook.

**products.py** tests eight selected products over F₂. Values True and False indicate nonzero and zero products. None indicates an absent factor. See the notebook for supports. These tests do not establish integral multiplicative relations.

**sage_bridge.py** is optional. In a SageMath kernel in this directory, use Python integers for the construction parameters, for example

    from sage_bridge import as_sage, case4_homology
    from complexes import nerve_D
    K = as_sage(nerve_D(*map(int, (2, 2, 1))))
    print(K.bigraded_betti_numbers(base_ring=QQ))
    print(case4_homology(2, 2, 1))

The latter returns reduced integral homology for the seven induced subcomplexes in Case 4. The Python suite does not require SageMath or exercise this adapter.
