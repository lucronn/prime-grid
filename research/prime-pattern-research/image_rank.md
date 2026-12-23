# Can a finite-field digit rule encode all the power counts?

## Protocol · 2026-12-16

The [single-coefficient screen](power_image.md) uses one entry
of a distribution over residues modulo \(N=1+2^m k\) on the
wide plus interval. Test a representation of the entire table
as a linear product over the bits of the residue, in any fixed
order. Allow arbitrary padding off the domain. Take
\(\lambda=2^{s-1},\ 2\le s\le32\). Consider both membership
in the image over any finite field and the number of preimages
over an odd prime field. The prime-field case is the price
comparison. Include composite inputs.

* Outside a raw fraction below \(2^{-64}\), seek a necessary
  dense state size above 16 GiB for at least 10,000 cuts.
  Use the [large prime bound](primitive.md), then exclude
  coincidences of sparse binary sums modulo such a prime.
  On every subset of at most 960,000 well-supported rows
  try to isolate each row by a suitable column. Use Weil's
  estimate on multiplicative characters, translated digit
  masks, and the number of short sums of independent rows.
  Distinguish a dimensional obstruction from a bound on
  computing just the one coefficient.
* Test the multiplicative and twisted bounds by enumerating
  all nontrivial products of quadratic or quartic characters
  on up to three distinct shifts from \(0,1,2,3\) at
  \(q=5,13,17,29,41\). Compare the largest twisted sum with
  the bound from the full shift correlations. Use tolerance
  \(10^{-8}\) only on complex sums.
* For each of \(N=41,65,85,221,241\), use squares and fourth
  powers and every split of the low \(\lfloor\log_2 N\rfloor\)
  bits with two row bits. Check the Fourier convolution
  estimate for isolating a pair with the cofactor restriction,
  and count actual isolations. Compare image indicators and
  root counts modulo three via direct enumeration, including
  zeros and nonunits. At every cut check the coding bound
  from the first dependent subset of the four rows by direct
  finite-field arithmetic. Separately verify the sparse-sum
  union bound on the plus intervals \(m=6,7,9\) for differences
  of weight through two and primes above \(2^{m-2}\).
  Require every mathematical and numerical inequality to hold.

No sample can establish the target dimension by extrapolation.
Check the finite target exponents by integer or rational bounds
and ask for an independent proof review.

### Refinement before measurement

An independent review suggested first fixing one residue of
the column modulo the product of the other prime factors.
Then the cofactor count is constant for every retained row.
Also test larger finite fields by taking a complex phase of
a proposed equality of two row sums modulo \(\ell\). Bound
the cost of expanding these phases into power indicators.
Aim to exclude equality for disjoint sums involving up to
\(100000\ell\) rows in total when \(\ell\le2^{31}\) is
an odd prime. On the same pairs of small rows test the
phase average against direct expansion at \(\ell=3,13,53\).

### Fourier table extension

Try the digit product on the additive Fourier table instead.
At any odd characteristic prime to \(N\), test whether the
full table lies in an extension of degree at most \(\lambda\).
For unit frequencies modulo prime powers, try a descent
by \(\lambda\) in the prime exponent. On the large simple
prime require two cosets of distinct values and use the
difference of two columns. For squares try recovering
the original coding bounds. Test both tables in a splitting
prime field on the five cut-control moduli and
\(9,27,81,125,243,405\) at exponents 2 and 4. Use every
frequency, compare CRT products to literal transforms and
test the unit descent and all cosets. On the same moduli
check invariance under multiplying the frequency by
\(\ell^\lambda\) at each of \(3,13,53\) coprime to \(N\).

## Result and scope

Let \(N\) be in the plus interval and let the index be
written on \(2m\) bits. Write \(F(y)\) for the indicator
of the \(\lambda\)-th powers among all residues, or for
their preimage counts. For the latter take odd characteristic.
Fix **any** reading order. Across a cut, let \(J\) be the
matrix rank of the values indexed by digits on the two sides,
over a finite field \(E\) of characteristic \(\ell\).

Outside a fraction below \(2^{-64}\) of raw inputs,
simultaneously for all \(2\le s\le32\) and all orders, there
are 10,001 cuts with
\[
 J\log_2 |E| \ \ge\ 145717920000.
\]
For odd \(\ell\le2^{31}\) the lower bound can also be
taken to be \(15177550000\ell\). In particular a dense
linear state for the square table in characteristic 53
requires at least **100.55 GB per cut**. The same bounds
hold for the additive Fourier tables of squares when
\(\ell\) is odd and coprime to \(N\), even though those
transform values lie in a field of degree at most two.

An exact linear digit product factors the matrix across a
cut through its intermediate dimension. These estimates
apply to materializing a dense vector of that dimension.
Sparse evaluation, symbolic operators and a direct algorithm
for the single entry \(-1\) can have other costs.

## Reducing to many shifts at one prime

By the [large prime estimate](primitive.md) take a factor
\(q>2^{8200000}\) outside raw risk \(2^{-65}\).
By the [divisor estimates](literal_paths.md) we may also take
\(q\) of exponent one and \(\omega(N)\le200\) outside
additional risk below \(2^{-149}\). The elementary divisor
bound \(\mathbb E\tau(N)<2^{31}\) suffices for the latter.

Exclude coincidences modulo any such \(q\) between two
distinct strings supported on the same 320,000 digits.
Their nonzero difference is a signed sum using each power
of two at most once. For \(r_0=320000\) there are at most
\[
 (r_0+1)(4em/r_0)^{r_0} < 2^{19+13r_0}
\]
possibilities by the binomial bound. Each has fewer than
41 prime divisors above \(2^{8200000}\), and each such
prime divides a raw input with probability at most
\(1/q+4/2^m\le5/2^{8200000}\). The total additional risk
is below \(2^{-4000000}\). The combined exception across
a uniform \(10^8\)-position block is below \(2^{-37}\).

Fix the highest digit to zero and use the whole prefix of
length \(W=2^{2m-1}<N\). Cut after the first \(r\) of its
free digits for \(310000\le r\le320000\). Each row is
an integer \(u\), each column \(y\), and the index is
\(u+y\) without carries. The rows are distinct modulo \(q\).
The [triangular mixture](orbit_rank.md) expresses the
uniform column distribution as a mixture of translated
differences. For at most \(r+1\) free runs the lost bit
count is dominated by the number of fair coin tosses to
obtain \(r+1\) successes. Drop the terms losing over
740,000 bits. Hoeffding bounds the discarded mass by
\(\exp(-2(370000-r)^2/740000)<2^{-9740}\).
The remaining subprobability \(\mu\) has
\[
 \sum_{a\bmod N}|\widehat\mu(a)|\le 2^{1+r+740000},
 \qquad
 \widehat\mu(a)=\sum_y\mu(y)e^{2\pi i ay/N}.
\]
Indeed each retained difference uses a set of at least
\(W/2^{r+740000}\) distinct integers, and Parseval gives
the \(\ell^1\) bound for its squared transform.

Write \(P=\prod_{p\mid N,\ p\ne q}p\).
At each such prime prescribe one coset of the \(\lambda\)-th
powers of units. Their joint density \(\alpha\) is at least
\(2^{-6400}\), since each costs a fraction at least
\((1-1/p)/\lambda\ge2^{-32}\). Choose the actual power
cosets for the original tables. At prime powers this
condition lifts without further cost by the unit derivative.

Average over all rows and the original uniform columns.
The fraction with \(u+y\) in the prescribed classes is at
least \(\alpha(1-P/W)\) by counting complete periods.
Here \(P/W<2/q\). After truncation the joint mass still
exceeds \(\alpha/2\). Column classes modulo \(P\) with
mass below \(\alpha/(4P)\) together cost at most
\(\alpha/4\). Some remaining class \(a\) therefore has
at least \(\alpha 2^r/4\) rows satisfying the prescriptions
on \(u+a\). Keep these rows and condition the truncated
columns on \(y\equiv a\bmod P\), obtaining a probability
measure \(\nu\). The cofactor multiplicity is the same
nonzero power of two on every retained entry.

For any complex test \(B(y\bmod q)\) and constant \(b\),
write \(\mathcal F_q\) for Fourier coefficients normalized
by \(1/q\). Then
\[
 |\mathbb E_\nu B-b|
 \le 2^{1+r+740000}\frac4\alpha
      \max_t|\mathcal F_q(B-b)(t)|.                 \tag{1}
\]
Indeed, each normalized Fourier coefficient of
\(1_{y\equiv a\bmod P}(B(y)-b)\) on \(\mathbb Z/N\)
has size at most the displayed maximum divided by \(P\).
This follows by CRT on \(Pq\) and repetition to \(N\).
The mass of the chosen class cancels this factor.

## Producing independent rows

Put \(d=\gcd(\lambda,q-1)\ge2\). For a multiplicative
character \(\chi\) of order \(d\), extend nontrivial powers
by zero. Consider a product \(B(x)\) of at most \(h\)
nontrivial powers on distinct shifts \(x+u\), using at
least one shift. For every nonzero \(z\) the correlation
polynomial for \(B(x+z)\overline{B(x)}\) has at most \(2h\)
roots and a multiplicity not divisible by \(d\). In fact a
nonempty proper subset of \(\mathbb F_q\) cannot be stable
under that translation. Use the [multiplicative Weil
bound](splits.md) to bound the correlation sum by
\((2h-1)\sqrt q\). Expanding the squared Fourier sum by
translations, including the zero shift with cost \(q\),
yields
\[
 \max_t|\mathcal F_q B(t)|\le\sqrt{2h}\,q^{-1/4}.
\]

Unit power coset indicators are averages of all \(d\)
character powers with phases. A nonresidue indicator
uses just the constant and the quadratic character. Taking
the constant literally also at zero gives an error supported
on one point per shift. All these approximate indicators
are in \([0,1]\). Thus for any prescribed product of \(h\)
indicators, subtracting the product of their constant
coefficients leaves normalized Fourier coefficients of size
at most \(\sqrt{2h}\,q^{-1/4}+h/q\). The expansion has
coefficient absolute sum one.

Given up to 960,000 retained rows and one distinguished row,
require a unit power at that row and quadratic nonresidues
at the others. The constant product is at least
\(2^{-31-(h-1)}\). The bound from (1) is below
\(2^{-960032}\). A column satisfying the requirements exists.
On it the distinguished entry is nonzero and the others
vanish. This proves independence of every such set of rows
even over the specified finite fields.

All sums of \(k=480000\) different retained rows are
therefore distinct. There are \(G\ge2^{r-6402}\) retained
rows. The rank-\(J\) space contains only \(|E|^J\) vectors,
so
\[
 J\log_2|E|\ge\log_2\binom Gk
 \ge k(\log_2G-\log_2 k)
 \ge480000(310000-6402-19).
\]

## A larger bound from the characteristic

Take odd prime \(\ell\le2^{31}\). If two sums of
\(k=50000\ell\) distinct rows coincide, cancel their common
rows. Let \(\sigma_i=\pm1\) denote the two sides on the
remaining \(1\le h\le100000\ell\) rows. Away from the
\(h\) possible zeros modulo \(q\), divide by the common
nonzero multiplicity. The equality would give
\(\sum_i\sigma_i X_i=0\bmod\ell\) for the local power
indicators \(X_i\). Take \(z=\exp(2\pi i/\ell)\).
The function
\[
 B=\prod_i(1+(z^{\sigma_i}-1)X_i)
\]
would equal one away from those zeros. Its independent
constant term, replacing every \(X_i\) by \(1/d\), has
modulus at most \(1-4/(d\ell^2)\). This follows by squaring
one factor and using \(\sin(\pi/\ell)\ge2/\ell\).

The expanded coefficients have absolute sum at most
\((1+2\pi/\ell)^h\le 2^{907000}\).
Each nonempty indicator product has the Fourier error above.
The possible zero positions add at most \(2h/q\) before
multiplying by the factor in (1), by applying (1) to their
indicators with constant zero. Since \(h<2^{48}\), the
resulting total error is below \(2^{-76000}\), less than
the modulus gap. Thus no such collision exists. Using
\(k<2^{47}\) in the same counting bound gives
\[
 J\log_2 |E|\ge 50000\ell(310000-6402-47).
\]

## The additive transform

Take odd characteristic \(\ell\nmid N\), choose a primitive
\(N\)-th root \(\zeta\) in a splitting field, and write
\(S(a)=\sum_yF(y)\zeta^{ay}\). Multiplication of the
frequency by any unit \(\lambda\)-th power preserves \(S\).
In particular \(S(a)^{\ell^\lambda}=S(a)\), so every
entry lies in \(\mathbb F_{\ell^\lambda}\). The Fourier
table factors by CRT up to fixed unit scalings of the
local frequencies.

At every prime \(p\mid N\), the local transform assumes
at least two different values on nonzero frequencies.
Otherwise inverse transformation would make \(F\) constant
off zero modulo \(p\), impossible for even \(\lambda\)
and odd characteristic. These values are constant on
power cosets. At \(p^e,\ e>1\), the unit inputs contribute
zero at every unit frequency, since each unit power class
lifts in complete fibers modulo \(p\). For the indicator
the remaining value is 1 when \(e\le\lambda\) and the
transform at \(p^{e-\lambda}\) otherwise, with the induced
root of unity. For counts, use \(x=pz\) in the sum of
\(\zeta^{a x^\lambda}\). This gives \(p^{e-1}\) in the
first case and \(p^{\lambda-1}\) times the smaller transform
in the second. Each local factor is therefore nonzero and
constant on at least one unit frequency coset specified
modulo \(p\).

Use those cosets away from \(q\) in the row selection.
At \(q\) choose two power cosets giving distinct values.
Prescribe the first on every row and then change just one
row to the second. The constant products are at least
\(2^{-31h}\), so (1) gives both columns for \(h\le31000\).
Subtracting those columns isolates the row. For squares
the lower bound on the constant product is \(2^{-h}\),
allowing the original 960,000 rows. On unit frequencies
the square transform is an affine function of the quadratic
indicator with nonzero slope. Equal-cardinality subset sums
cancel the constant, so the stronger phase argument also
applies.

## Checks and pricing

Run [python3 -B image_rank.py](image_rank.py). All 870
character products, 1,306 CRT entries, 328 finite-field
matrices and 5,130 phase comparisons passed. Of 4,020
small class restrictions, 2,072 admitted the specified
isolation. The large-field estimates do not require all
tiny examples to do so. The signed-sum controls found
4, 3 and 2 affected small inputs. Direct transforms agreed
on 6,172 frequencies with 2,968 unit and 14,312 invariance
checks. Apple M4, 0.41 s wall, 0.40 CPU seconds and peak
RSS under 37 MiB. An independent review checked the original
argument and supplied the common residue, phase and transform
refinements.

At 320 GB/s one dense state write per indicated cut costs
at least 569 seconds per covered candidate for the original
bound and 3,142 seconds in characteristic 53. For the
4,972,340 ordinary full-test count this traffic alone
would cost over 89.69 and 495.15 years respectively.
The scalar budget is 3.23870 seconds per survivor. This
excludes that dense implementation. The actual TF26
estimate with one replay is still about 355,449 T4-years.
