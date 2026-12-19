Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Run tectonic note.tex with Tectonic 0.17.0 or run pdflatex note.tex twice.
The bibliography is in note.tex.

Run python3 verify.py with Python 3.9 or later, with assertions enabled.
Compare its output with checks.txt. All arithmetic is exact.

For the first twelve rows, A and B list orders of cyclic factors.
The first group is generalized dihedral over A. The second is B except
in the last row, where it is generalized dihedral over B. The three
output columns on the right count subgroups, give the minimum probability
and count minimizing subgroups. The program generates all subgroups by
successively adjoining elements. It counts weighted perfect matchings of
cosets by subset enumeration. It checks that all minimizers are cyclic of
prime-power order, compares every mixed prime-power generator with the
conjugation counts of Theorem 5, checks Theorem 8 including all minimizers
in the first eleven rows and tests the diagonal in Corollary 7 in row twelve.

For Proposition 10 the last calculation enumerates every cyclic subgroup
in the semidirect product of order 128. It intersects all conjugates for
the core and evaluates the double-coset formula for the probability.
The final row gives the number of cyclic subgroups, the number with core
index at most two, their minimum probability and the witness probability.

The note gives written proofs. The linked Lean theorem CoprimeProduct.result
covers the numerical equality for two groups of coprime orders in Corollary 6.
