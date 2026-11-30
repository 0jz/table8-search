# table8-search

Exhaustive x-range searches for integer solutions of the three open equations in
Table 8 of Grechuk, *A systematic approach to Diophantine equations: open problems*
(arXiv:2404.08518 v11). unsolvedscience.org problem ARXM-30111.

- Eq1: `6 + x^3 - y^2 + y^2 z^2 = 0`
- Eq2: `2 + x^3 + x y + y^2 + y^2 z^2 = 0`
- Eq3: `6 + x^3 + x y^2 z + z^2 = 0`

For each fixed x the remaining equation has finitely many solutions, and `range.gp`
finds all of them:

- Eq1: `y^2 (z^2 - 1) = -(x^3+6)`, so y^2 runs over the square divisors of x^3+6.
- Eq2: `(2y+x)^2 + (2yz)^2 = x^2 - 4x^3 - 8`, every representation as a sum of two
  squares (`qfbsolve`, flag 3). No solutions with x >= 0.
- Eq3: in z the roots satisfy `z z' = x^3+6` and `z + z' = -x y^2`, so z runs over the
  signed divisors of x^3+6.

`selftest.gp` checks planted solutions and compares against brute force for
|x| <= 10, k in [-40, 40]. The workflow runs the self-test first, then the search.
Run it from the Actions tab (`table8-search`, inputs X and jobs).
