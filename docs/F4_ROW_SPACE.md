# Preserving F4 critical-pair row space

Work over a field and a fixed admissible monomial order. For nonzero polynomials f and g with leading terms c_f m_f and c_g m_g, let L be the least common multiple of m_f and m_g. The two normalized shifted polynomials

    r_f = (L / m_f) f / c_f
    r_g = (L / m_g) g / c_g

both lead with L, but their difference is the S-polynomial. Equality of leading monomials is not equality of polynomials or of their spans. A map from leading monomial to a single polynomial can erase r_f or r_g before elimination and lose a nonzero S-polynomial.

The symbolic preprocessing phase now stores every selected pair row in an ordered list. A separate set tracks leading monomials already present. For a monomial appearing in the row list, if no row leads with it and a current basis leading monomial divides it, insert one shifted basis reductor. Examine newly introduced monomials until the work set is empty; a processed set ensures each monomial is examined once. Term order admissibility means a reductor's tail is strictly below its lead. This closure supplies a pivot row for each encountered reducible monomial while preserving every selected pair row. Exact duplicate rows may remain and reduce to zero during elimination; dropping them by leading monomial is not valid.

The Macaulay matrix columns are ordered by the active monomial ordering. Every row is a polynomial multiple of an original or derived ideal generator. Row scaling and subtraction preserve ideal membership. A new echelon pivot at a monomial absent from the input leading set is a candidate generator; the symbolic closure ensures that its leading monomial is not divisible by an existing basis lead. This explains the local row-space invariant; it is not a full proof of the implementation's pair criteria, general F4 completeness or resource bounds.

For example, f=x^2-y and g=xy-1 yield rows x^2*y-y^2 and x^2*y-x, whose difference is x-y^2. For f=x^2-a*y and g=xy-b (a nonzero), the third literal generator y^2-(b/a)*x is in the same ideal because the difference of the shifted initial rows equals -a times this generator. Under graded reverse lexicographic order, these three polynomials satisfy Buchberger's criterion; the test independently checks each pair and ideal membership by division across signed rational coefficients, both input orders, duplicates and zeros.

For P selected pairs and M distinct monomials encountered, preprocessing preserves up to 2P initial rows and at most M additional reducer rows. Leading coverage is a balanced set; reducer lookup still scans the basis in the worst case, and matrix elimination may grow support substantially. No asymptotic or measured runtime improvement is asserted for the full solver.

Run `cabal test syzygy-test --test-show-details=direct` for the native row-space and rational ideal checks.


## Matrix work and rank-loss statistics

A round selects one sugar-degree batch of critical pairs, constructs the
symbolically closed Macaulay matrix and eliminates it over the coefficient
field. Let R be its input row count, C its distinct monomial column count,
and r the number of distinct surviving pivot columns. Echelon elimination
preserves rank, so r is the rank of the input matrix and R-r is the number
of rows discarded as zero (including repeated input rows).

The `f4WithStats` counters therefore have distinct meanings:

- Rounds and pairs count every selected batch and every pair in those batches.
- Peak rows and columns take the maximum input dimensions over **all** rounds,
  including a round that produces no new basis generator.
- Zero reductions sum R-r across those rounds; this is row redundancy, not
  the number of critical pairs with a zero S-polynomial.
- New generators count the nonzero monic rows actually accepted after
  leading-monomial filtering.

For the two proportional inputs x^2-y and 2(x^2-y), monic normalization
makes both inputs equal. Their noncoprime leading monomials select one pair.
The two shifted rows form a 2 by 2 matrix of rank one, so the expected
statistics are one round, one pair, two peak rows, two peak columns, one
zero reduction and zero new generators. By contrast, inputs x and y have
coprime leading monomials and require no matrix round at all.

The native test reconstructs the selected round sequence without reading
the production counters and computes each matrix rank independently using
dense rational elimination. Productive and redundant rounds, reversed
inputs, zeros and repeated generators are checked alongside ideal equality.
These counters describe algebraic work; they are not elapsed-time,
allocation or end-to-end performance measurements.
