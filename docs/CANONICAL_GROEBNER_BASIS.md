# Deterministic reduced Groebner basis representation

For a field and fixed admissible monomial order, the reduced Groebner basis of an ideal is a unique **set** of monic polynomials. A list representing that set is not unique without a specified serialization order. If generators arrive in a different order and the reduced basis simply preserves that order, structural list equality can return a false negative even for identical ideals.

After minimalization and full inter-reduction, sort the surviving polynomials by descending leading monomial using the actual active order, with enough variable positions for both operands. A reduced basis cannot contain two distinct members with equal leading monomials: each would be reducible by the other. Thus comparison orders the distinct members without needing coefficient tie-breakers. This ordering is separate from the solver's work-queue order and does not change the ideal.

For ideal equality, normalize both input presentations to the same admissible monomial order (graded reverse lexicographic) before computing their canonical reduced representations. Reordering terms preserves the represented polynomial. Assuming the solver returns a valid reduced Groebner basis, equality of the resulting lists is equivalent to equality of the ideals by uniqueness.

The native acceptance uses the affine ideal <x-1,y-2>, with reversed input, duplicated and zero generators, and an alternate lexicographic input representation. It also checks a genuinely different ideal, unit ideal equivalence, and zero ideal behavior. These tests deliberately isolate canonical presentation from difficult pair selection; the separate F4 row-space tests cover nontrivial pairs.

Ordering adds O(k log k) comparisons of leading monomials for a basis of k members. It does not bound the complexity of constructing the basis itself, and it is not a performance claim.
