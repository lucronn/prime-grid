# Can a few sparse tests cover every pair of quotient elements?

For an actual archived factor, **3,019 probes of affine rank two with at
most nine terms each cover at most 69.70% of the quotient pairs**.
The bound also allows a mixture with rank-one probes having up to five
terms. It applies when the terms remain distinct and the coefficients
remain nonzero after reduction. Across an interval of hypothetical prime
quotient orders, even a fixed dictionary designed to exploit accidental
mergers of terms misses some pairs.

The [two-base screen](principal_coset_grid.md) evaluates a particular
pair, the images of 3 and 5. Coverage over all pairs bounds the success
probability under a uniform model only. Targeting these particular bases,
using more information than zero versus nonzero, and evaluating expanded
products implicitly all require separate analysis. The probe count is a
design target. A lower bound on probes does not count multiplications.

## Finite-field bound

Let \(r\) be prime and let a field contain a primitive \(r\)-th root
\(\zeta\). A probe tests a Laurent polynomial \(F\) for zero on a
tuple of \(r\)-th roots. Suppose it has \(t\) nonzero terms with
distinct exponent vectors modulo \(r\) and affine rank \(d=1,2\).
Removing a common monomial and choosing a basis of the span of the
differences reduces the problem to \(d\) variables. The resulting linear
map on logs is onto and has equal-size fibers.

Define \(W_1(1)=0\) and otherwise put
\[
 W_d(t)=\left\lfloor\frac{2r}{(t r^d)^{1/(t-1)}}\right\rfloor.
\]
The fraction of zeros is at most \(B_d(t)/r\), where
\[
 B_1(t)=W_1(t),\qquad
 B_2(t)=\max\{W_2(t),2W_1(\lfloor t/2\rfloor)\}.
\]

**Short direction.** Subtract an anchor exponent and set \(n=t-1\).
Pairing each of the \(n\) differences with a log direction embeds
\(\mathbf F_r^d\) linearly into \(\mathbf F_r^n\). The preimage of
this subspace under reduction from \(\mathbf Z^n\) is a lattice of
determinant \(r^{n-d}\). Consider the symmetric convex body
\[
 \max(0,x_1,\ldots,x_n)-\min(0,x_1,\ldots,x_n)\le D .
\]
Its volume is \((n+1)D^n\). Partition by which entry is smallest,
including zero. If zero is smallest the piece is a cube. If \(x_i\)
is smallest, it ranges from \(-D\) to zero and every other coordinate
ranges from \(x_i\) to \(x_i+D\). Ties have measure zero.

Minkowski's convex body theorem, taking a closed-body limit, gives a
nonzero lattice point at \(D=2r/(tr^d)^{1/n}\). Its span is an integer
at most \(W_d(t)\). If the width reaches \(r\), the bound is trivial.
Otherwise the lattice point represents a nonzero direction \(u\).
For rank one, reindexing all logs along \(u\) and shifting the resulting
exponents by a common amount gives an ordinary nonzero polynomial of
degree at most \(W_1(t)\). The polynomial root bound proves the claim.

**Rank two.** Complement \(u\) by \(w\) and write logs as
\(s u+\tau w\). Group terms by their projection along \(u\).
Rank ensures at least two classes. If any class is a singleton, its
coefficient stays nonzero for each \(\tau\). The polynomial in
\(\zeta^s\) has degree at most \(W_2(t)\) after a common shift.

Otherwise there are at most \(m=\lfloor t/2\rfloor\) classes, and the
smallest has at most \(m\) members. Within this class the projections
along \(w\) are distinct. Its coefficient vanishes on at most
\(W_1(m)\) values of \(\tau\) by the rank-one result. Charge all
\(r\) points on each exceptional line. On each remaining line a
nonzero polynomial with at most \(m\) terms vanishes at at most
\(W_1(m)\) points. Here \(W_1\) is nondecreasing since
\(\log(tr)/(t-1)\) decreases with \(t>1\). Summing proves the bound.

The fraction covered by several probes is at most the sum of their
individual bounds. This includes a product tested for zero in the field,
and probes chosen adaptively from the binary outcomes of earlier tests,
by considering the path consisting entirely of misses.

## An actual factor

The [replay](principal_coset_sparse.py) verifies the prime divisor
\(q=1250556775978070123147639\) of \(2^{333009373}-1\). With the cleaned
exponent \(S\) from the least common multiple through 2,048, the image
of raising to \(2pS\) has prime order
\(r=(q-1)/\gcd(q-1,2pS)=1877660026070903\).
Both projected bases satisfy the order constraint.

| Rank | Maximum terms | Maximum \(B_d\) | Coverage ceiling for 3,019 probes | Minimum probes for full coverage |
|---|---:|---:|---:|---:|
| 1 | 5 | 381,504,983,157 | 61.35% | 4,922 |
| 2 | 8 | 120,710,080,845 | 19.41% | 15,556 |
| 2 | 9 | 433,473,350,267 | 69.70% | 4,332 |

## Avoiding exceptional orders

Take a fixed dictionary of at most 3,019 integer Laurent polynomials
in two variables with nonzero coefficients of magnitude below \(2^{51}\).
Assume each has rank one over the rationals and at most five terms, or
rank two and at most nine terms. Suppose all exponent differences have
coordinates of magnitude below \(2^{3100}\).

For each pair of terms, keep one nonzero coordinate of their difference.
Also keep one nonzero maximal minor of the differences from an anchor.
Outside the primes dividing these integers, all terms stay distinct and
the ranks persist. The sum of the base-two logarithms of all exceptional
primes is at most
\[
 3019(36\cdot3100+6201)=355641219.
\]
For \(2^{51}<r\le 2^{52}\) and a prime field of size \(q\equiv1\bmod r\),
the coefficients also remain nonzero. At every nonexceptional such
order the coverage ceilings are 58.617% for rank one and 66.601% for
rank two. The mixed ceiling is the larger of the two. The replay uses
the unfloored expressions divided by \(r\), which decrease with \(r\),
and allows two units for rounding at the lower endpoint.

There is a nonexceptional prime in this interval. Put \(n=2^{51}\)
and \(\theta(x)=\sum_{\ell\le x,\ \ell\ {\rm prime}}\log_2\ell\).
The central binomial coefficient has at least \(2n-53\) bits of log
mass since it is the largest of \(2n+1\) coefficients summing to
\(2^{2n}\). Each prime power contributes at most one copy of the
prime's logarithm by Legendre's formula. Higher powers involve only
primes up to \(2^{26}\) and cost at most \(52\cdot2^{26}\) in total.
Primes in \((2n/3,n]\) give zero at the first power. Finally,
\(\theta(x)\le2\lfloor x\rfloor\) follows by induction. At \(2m+1\)
the primes above \(m+1\) divide \(\binom{2m+1}{m}\le2^{2m}\), and
even arguments above two add no primes. It follows that
\[
 \theta(2n)-\theta(n)\ge
 2n-53-2\lfloor 2n/3\rfloor-52\cdot2^{26}
 =1501196386129185.
\]
This is a statement about covering arbitrary orders. An actual Mersenne
factor with an order in this interval would require separate evidence.

## Exact identities over the rationals

For a product of nonzero Laurent polynomials over the rationals with
the same difference bound, allow arbitrary term counts \(t_i\) and
write \(K=\sum_i(t_i-1)\). Vanishing on every pair of complex
\(r\)-th roots for every prime \(r\le R=2^{52}\) requires
**at least 1,428,805,881,254 excess terms**.

For \(r>K+1\), each factor has fewer than \(r\) terms. For each of
the \(r+1\) projective log directions \([a:b]\), some factor vanishes
at \((\zeta^a,\zeta^b)\). Grouping its coefficients by exponent
projection modulo \(r\) gives a polynomial of degree below \(r\)
vanishing at \(\zeta\). It must be a constant multiple of
\(\Phi_r=1+X+\cdots+X^{r-1}\). An absent residue forces the constant
to be zero. Hence a chosen anchor in that factor must have a partner
with the same projection. Each partner covers just one direction
unless both coordinates of its difference vanish modulo \(r\).
There are only \(K\) partners in total, so a difference vanishing
modulo \(r\) is necessary.

Choosing one nonzero coordinate per partner charges these primes
at most \(3100K\) bits. Smaller primes through \(K+1\) cost at most
\(52(K+1)\) within the target range. The central binomial argument
above implies
\[
 R-53-52\cdot2^{26}\le\theta(R)\le3100K+52(K+1).
\]
Rounding up gives the stated bound. It concerns expanded support in
each factor. A short arithmetic circuit may generate huge support.

## Replay

Run the following in this directory with the cached Python environment.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_coset_sparse.py

Small-field checks enumerated 429,672 values across 192 rank-one and
168 rank-two polynomials, including two projections without singleton
classes. A separate cyclotomic check inspected 6,720 directions.
