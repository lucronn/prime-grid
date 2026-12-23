# Quadratic signs after a half-length power

## Protocol · December 21, 2026

An extra Jacobi evaluation is outside the [generic equality
bound](gfn_cm_points.md). For \(p=M^2+1\) prime, \(4\mid M\),
write \(\chi\) for its quadratic character. Condition on
\[
 \chi(x)=-1,\qquad\chi(x-1)=\eta,\qquad\chi(x+1)=-\eta .
\]
Test \(z=x^M\), then every split linear or quadratic sign
\(\chi((z-a)(z-b))\) over the prime field. Where defined
this includes ratios, and \(a=0\) gives the one-shift
test since z is a nonzero square. A necessary condition
for a deterministic rule in this family is a constant
sign on all regular inputs in the branch, with zeros or
poles passed through as inconclusive. Exclude equal shifts
and count unordered pairs. The two branches have the same
z multiset by negation.

* Use all eligible primes for \(16\le M\le400\).
  Do not choose a rule on one range and test it on
  recycled inputs. At each prime let even a different
  pair of field constants be used. If there is no pair,
  reject universal validity at that prime. Measure branch
  support and multiplicity, total pairs, and counts of
  constant and complementary signs separately. Verify
  \(\chi(1-z)=(-1)^{n_z}\) where \(n_z\) is multiplicity
  in either branch, including missing values.
* Compare compressed sign words against literal ordered
  evaluations at the smallest two inputs and an independent
  implementation. Use wildcard matches at poles. At the
  larger endpoint, keep memory below 128 MiB if possible.
  Test split products only. Constrain extrapolation with
  a proven character-sum bound on lower-degree variants.
* Grant the screen ideal half-price powering and free
  symbols to assess upside. A perfectly balanced bit
  on composites could save at most a quarter of primary
  work if the other half could continue for free from
  the midpoint without extra multiplications. Do not
  exclude any real input or revise prime odds here.

## Exact compression and a coverage identity

Set \(r=M/2\), \(H=\mu_r\), and
\(Z=\{z:z^r=-1\}\). A nonsquare x maps under \(x^M\)
to Z and all M preimages of every member of Z are
nonsquares. For any such z there are r values
\(y^r=z\), all squares. Each gives two values \(x^2=y\).
They contribute one to each branch precisely when
\(\chi(y-1)=-1\), since negating x swaps the two signs.
Thus, writing \(n_z\) for the multiplicity in either
branch,
\[
 n_z=\#\{y:y^r=z,\ \chi(y-1)=-1\},\qquad
 (-1)^{n_z}=\chi(1-z).
\]
The second formula uses the product of \(1-y\) over
the roots and \(\chi(-1)=1\). Inversion of x exchanges
the branches and gives \(n_{1/z}=n_z\).

There is a second check on coverage. For a fixed z choose
a with \(a^r=-1/z\). Such an a exists since the right
side raised to \(4r=(p-1)/r\) is one. Then \(a^{r^2}=-1\)
since r is even, so \(\chi(a)=1\). The y-fiber equals
\(a^{-1}Z\). Hence \(n_z=0\) exactly when
\(\chi(u-a)=1\) on **all** \(u\in Z\). The point a
cannot lie in Z because that would require \(z=1\).
In particular, the absence of any nonzero constant column
even on the observed support implies full coverage.

Let g generate the multiplicative group, \(w=g^{2M}\)
and \(z_j=g^Mw^j\). For each a encode the negative signs
of \(z_j-a\) as bits and its possible single zero as
a hole. Replacing a by wa rotates both masks by one,
since \(\chi(w)=1\). Thus \(2M\) coset representatives
and r evaluations each produce all \(p-1\) nonzero
columns by rotation. After masking to the observed
support, insert both completions of a hole. Two
different columns have disjoint holes and at least one
common regular position. A constant positive product
has exactly one coincident pair of completions. A
constant negative product has exactly one complementary
pair. Count both by looking up exact integer words before
inserting each new column. The initial all-positive word
belongs to zero. This counts every unordered pair without
evaluating a quadratic table of pairs.

## Results

The [replay](gfn_cm_shift_signs.py) covered 29 primes,
180,196 x-values in each branch and **67,767,617,168**
unordered pairs of distinct constants across those fields.
Every branch covered all of Z. The parity and inversion
relations held everywhere. There were no constant
single-shift signs. Exactly 383 positive and 363 negative
pairs survived, all in the first five fields.

| M | p | Fiber range | Positive | Negative |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 257 | 3–5 | 108 | 140 |
| 20 | 401 | 2–7 | 155 | 125 |
| 24 | 577 | 3–10 | 90 | 60 |
| 36 | 1,297 | 7–12 | 0 | 18 |
| 40 | 1,601 | 8–13 | 30 | 20 |
| 256 | 65,537 | 50–77 | 0 | 0 |
| 400 | 160,001 | 86–118 | 0 | 0 |

There was **no qualifying pair in any of the 24 tested
fields with \(56\le M\le400\)**, even allowing different
constants at every prime. This includes the Fermat example
65,537. Literal Euler evaluations agreed at 257 and 401.
A separate JavaScript comparison classified pairs by zero,
one or two excluded positions. It matched the first five
fields, M=256, and the zero counts at M=56,84,116,120,124.
A direct pair loop in that implementation also matched all
five small positive cases. The counts include dependencies.
Scaling both shifts by H permutes Z, and inversion of z
maps nonzero shifts to their inverses up to sign \(\chi(ab)\).
When \(h=ab\in H\), the product sign is the sign of
\(z+h/z-(a+b)\) since z is a square. Each pair can thus
have far fewer independent-looking entries than r.

### A uniform obstruction for shorter powers

Keep the same branches. Let F be a polynomial of degree d
whose square class over the algebraic closure is outside
the span of \(x,x-1,x+1\). For a rational sign use the
product of numerator and denominator, passing zeros
through. The branch size is \(M^2/8\). Expand its indicator
away from the three exceptional points into eight signed
character products. Every polynomial
\(F\prod_{i\in I}(x-i)\), \(I\subseteq\{0,1,-1\}\),
is nonsquare. The standard Weil bound for quadratic
character sums gives at most \((d+|I|-1)\sqrt p\)
in absolute value for each complete sum. The average
of \(|I|\) is \(3/2\). Removing three exceptional points
adds at most three. A constant regular sign requires
\[
            M^2/8-d \ \le\ (d+1/2)\sqrt p+3 .
\]
For \(8\mid M,\ M\ge16\), substitution of
\(d\le M/8-1\) and \(\sqrt p<M+1\) gives a contradiction.
For \(F=(x^e-a)(x^e-b)\) with \(a\ne b,\ 4\le e<p\),
at least one nonzero shift has e simple roots, including
one outside the three exceptional points. The other factor
does not vanish there. Thus the bound applies and
**\(e\ge M/16\)** is necessary for a two-shift rule.
A single nonzero shift requires **\(e\ge M/8\)**.
The current GFN grid satisfies the divisibility conditions
at any prime. This analytic test covers the shorter powers.
At \(e=M\) the larger-scale behavior is still open.

The finite results falsify a universal all-M formula in
the tested class. They give no guarantee for a particular
hundred-million-digit input or a selected special x.
An isolated nonconstant sign gives no deterministic
exclusion. Even the optimistic balanced-bit model with
a free continuation interface would cost three quarters
of the original primary work. An arbitrary point seed
can cost more than the fused base-three path. No such
timing credit or probability improvement is assigned.
The next test is a general bound on constant products on
the reciprocal trace set for \(ab\in H\), where the
observed small exceptions are most structured.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_shift_signs.py
~~~

One low-priority M4 run took .95 CPU / .97 wall seconds,
peak RSS 39,305,216 bytes. The initial independent JS
comparison took .275 seconds plus follow-up orbit checks.
No cloud or GPU use.
