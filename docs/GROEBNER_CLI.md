# Exact Gröbner CLI algorithm selection

The command `grobner` (alias `gb`) dispatches to the native Buchberger implementation by default. Specify `--algorithm f4` to use the F4 symbolic preprocessing and sparse matrix reduction path. Both methods use the same monomial-order parser and final canonical inter-reduction; no fallback between algorithms occurs. The output includes one explicit algorithm indicator.

```sh
cabal run syzygy -- grobner --algorithm f4 --order grevlex --vars x,y 'x^2-3/2*y' 'x*y-2/3'
cabal run syzygy -- grobner --algorithm buchberger --vars x,y 'x^2-3/2*y' 'x*y-2/3'
```

For a nonzero rational a, the monic reduced graded reverse lexicographic basis of <x²-a y, xy-b> is x²-a y, xy-b, y²-(b/a)x. The first critical pair produces the third polynomial up to a nonzero constant; the remaining S-polynomials reduce to zero. Their distinct leading degree-two monomials do not divide one another and the tails have lower degree, so this is already reduced. The independent installed-process acceptance derives the coefficients as exact rational numbers rather than trusting solver or row counts, exercising signed parameters, zero b, permutations, duplicate and zero generators, default dispatch, all supported simple order options on an affine ideal, invalid algorithm arguments and corrupted output. This is scoped algebraic acceptance, not a bound on general Gröbner basis construction.
