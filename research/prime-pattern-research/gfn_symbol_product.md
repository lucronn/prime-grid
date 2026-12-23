# Do aggregate power symbols determine how many prime factors there are?

## Protocol · December 21, 2026

Grant a selector the sums of the oriented power symbols of
every rational prime dividing the base, over all prime factors
of a generalized Fermat candidate with multiplicity. Even
computing such aggregates cheaply would leave an identification
question. Can their sums together with the candidate's residue
modulo an arbitrary fixed W rule out all formal decompositions
with multiple factors? This extends the [oriented product
controls](character.md) to rational prime axes and explicitly
allows nonzero aggregate rows.

* Derive necessary conditions on CRT classes and oriented rows,
  then count all formal tuples at any length with the prescribed
  product class and sum. Ask whether individual rows can occur
  at actual primes passing a finite smooth projection of the
  order condition. Distinguish support, relative density and
  the actual equality of a product to N. Check the need for a
  primitive exponent vector. Require every row in an admissible
  class to be feasible for any fixed smoothness bound.
* An independent preliminary calculation used order A = 8,
  W = 320, smoothness through five and bases 10 and 20.
  Reproduce the actual rows for 10,001 and 160,001, and the
  formal tuples through three factors. Reproduce the finite
  support scan on primes in (160001, 2^21] with direct powers
  and a separate row extraction by repeated squaring. Test
  the proposed pair 88,873 and 117,977 against the prime
  control with base 320. Test the negative control with base
  four and class 17 modulo 64.
* On the third axis use base 70, A = 8, W = 2240 and smooth
  part through seven. Check all two-factor completions and
  count represented cells among primes through 2^20, holding
  out larger moduli. Record every missing cell. Finite fullness
  is a diagnostic. The theorem concerns the limiting distribution.
  Reject any row identity, exact completion count or primality
  check that disagrees. Use no extrapolation of small-prime
  frequencies to the physical grid.

## Aggregate constraint

Let \(A=2^a,\ a\ge3,\ L=A/2,\ N=B^L+1\) with even
\(B=\prod_{i=1}^d p_i^{v_i}\) on distinct rational primes.
Take \(\gcd(v_i)=1\), as follows on the [physical grid](gfn_doubled_order.md)
from primitivity on the odd axes. One may include any fixed
extra rational primes with zero exponent. Fix W divisible by
\(A^2\) and \(8\prod_i p_i\), coprime to N. Include additional
fixed CRT moduli as needed subject to coprimality. For a unit c
modulo W write \(\chi_i(c)=(p_i/c)\) using the Jacobi symbol
and \(\chi_B=\prod_i\chi_i^{v_i}\). Put
\[
 k(c)=(c-1)/A\bmod A,\qquad
 H=\{c\equiv1\bmod A:\ \chi_B(c)=(-1)^{k(c)}\}.
\]
The function k is additive under multiplication on these
classes since \(A^2\mid W\). The Jacobi signs are fixed there
by W. Toggling the next dyadic bit while preserving odd
coordinates reverses the target sign and preserves the Jacobi
signs. Hence H is a subgroup of size \(\varphi(W)/A\).
Also \(N\bmod W\in H\) since \(N\equiv1\bmod 2A\) and
\(N\equiv1\bmod p_i\) for axes dividing B.

At any true prime divisor q of N the order of B is exactly A.
It follows that \(q\bmod W\in H\) and there is a unique row
\(s(q)\in(\mathbb Z/A)^d\) defined by
\[
 p_i^{(q-1)/A}=B^{s_i(q)}\pmod q.
\]
Raising to \(A/2\) and multiplying the equalities with the
exponents of B give the two row requirements at \(c=q\bmod W\)
\[
 (-1)^{s_i}=\chi_i(c),\qquad v\cdot s=k(c)\pmod A.
\]
For any \(c\in H\) the parity of the dot equation already
agrees. After removing the parities, a primitive coefficient
vector maps onto \(\mathbb Z/(A/2)\), so exactly
\(J=(A/2)^{d-1}\) rows are possible algebraically.

The admissible pairs \((c,s)\) form a subgroup under class
multiplication and row addition. Sum true rows with prime
multiplicity to get U. Then \((N\bmod W,U)\) belongs to the
same subgroup. Given any such target and any positive integer r,
there are exactly \(|H|^{r-1}\) ordered class tuples with
product \(N\bmod W\). For each tuple there are exactly
\(J^{r-1}\) ordered row panels summing to U. Choose the first
\(r-1\) classes and rows freely, and the last is forced.
All smaller dyadic orders are already included by reducing
the rows. Any product of symbols on rational monomials is
determined by these rows by linearity.

## Can individual formal rows occur at primes?

Fix a finite smoothness bound \(Y\ge2\). For \(q\equiv c\bmod W\)
prime write \(q-1=mu\) where m is the whole part supported
on primes through Y. The formal test requires
\(\operatorname{ord}_q(B^u)=A\). Set
\(\beta=(B^u)^{u^{-1}\bmod A}\) on a pass, and use this
primitive A-th root in place of B to read the row. True
divisors pass and have \(\beta=B\bmod q\). The formal
test leaves the part of the order supported above Y free.

Refine the progression to fix m exactly and u modulo m.
For instance, once the valuations are specified, use modulus
\(W'=\operatorname{lcm}(W,m^2,m\prod_{\ell\le Y}\ell)\)
with the product over primes and take a compatible unit class.
At least one such refinement exists per c. For each prime
power in W where \(c-1\) vanishes, lift to valuation exactly
that power's exponent. For a missing odd prime choose a unit
different from one. Other valuations are already fixed.

In \(F=\mathbb Q(\zeta_{W'})\) all \(\sqrt{p_i}\) and
\(\mu_m\) occur by the quadratic conductor condition and
\(m\mid W'\). A rational product \(\prod p_i^{b_i}\)
is an m-th power in F exactly when \(m/2\mid b_i\) for all i.
Indeed its positive real m-th root belongs to F if any root
does. Complex conjugation is central in the abelian Galois
group of F, so all conjugates of this root are real. They
are equal up to sign. Its square is rational, proving the
divisibility by rational prime valuations. The converse
follows from the included square roots.

Kummer theory applied to \(F(p_i^{1/m}:1\le i\le d)\)
therefore gives the full translation subgroup
\((2\mathbb Z/m)^d\) on the chosen m-th roots. Over the
fixed cyclotomic Frobenius, write the action on each root
as multiplication by \(\zeta_m^{e_i}\). Reduction gives
\(p_i^u=\zeta_m^{e_i}\) in the residue field. The available
vectors e are precisely all \((m/2)^d\) choices with parities
given by \(\chi_i(c)\). Conjugating the Frobenius multiplies
all coordinates by the same unit modulo m since it fixes
\(\mu_m\). Thus the following pass and row events are unions
of conjugacy classes. Chebotarev counts their relative densities
by their numbers of elements in this fiber.

Write \(h=m/A\). A pass is equivalent to \(v\cdot e=ht\bmod m\)
for some unique unit t modulo A. The corresponding row is
\(s_i=u e_i/t\bmod A\). Fix an admissible s and a unit t.
Start with \(e_i=t u^{-1}s_i\bmod A\). The dot condition
holds modulo A since \(k(c)=hu\bmod A\). Adding multiples
of A leaves a single surjective equation on d variables
modulo h by primitivity. Exactly \(h^{d-1}\) lifts work.
There are \(\varphi(A)\) choices of t, all giving the same
count. The pass fraction in this refinement is therefore
\[
 \frac{J\varphi(A)h^{d-1}}{(m/2)^d}=\frac A m .
\]
Conditional on passing, every compatible row has mass \(1/J\).

## Class bias and limitations

To average over m, truncate each valuation at a large cutoff.
The upper density of omitted primes tends to zero by the
progression densities of \(q\equiv1\bmod\ell^b\) as b grows
for each of the finitely many primes. Let \(w=v_\ell(W)\).
The pass fraction within the original c is
\(A\prod_{\ell\le Y}M_\ell\), where
\[
 M_\ell=
 \begin{cases}
 1-\ell/(\ell^2-1)&w=0,\\
 \ell^{-v_\ell(c-1)}&w>0,\ c\ne1\bmod\ell^w,\\
 \ell^{1-w}/(\ell+1)&w>0,\ c=1\bmod\ell^w .
 \end{cases}
\]
These are CRT averages of \(\ell^{-v_\ell(q-1)}\).
At a saturated unit class the additional exponent j has
mass \((1-1/\ell)\ell^{-j}\). With no condition at an odd
prime, positive exponents j have mass \(\ell^{-j}\).
Thus every formal cell has positive limiting density and
classes can have very different frequencies. Under independent
formal prime sampling, conditional on the class tuple and
passes, the aggregate is uniform on the allowed slice for
every number of factors. Conditioning on the class product
alone preserves that uniformity by mixing. This sampling
statement does not describe the unknown true divisors.

For fixed A, W, Y, axis support, r and relative tolerance,
take one compatible refinement per class. As v varies there
are only finitely many exponents modulo the respective m,
so the fields and Frobenius conditions used for support
come from a fixed finite list. The Chebotarev prime asymptotic
eventually supplies a prime in each of r disjoint fixed-relative
intervals about \(N^{1/r}\), chosen so their product lies
within the given relative tolerance of N. There is no
target-scale threshold here. Exact equality, a shrinking
tolerance or moduli growing with N need further information.

**Primitivity matters.** For A = 8, B = 4 and class 17
modulo 64, the sign passes but \(s_2\) is even and
\(2s_2=2\bmod8\) is impossible. Even the row equations can
miss a restriction when primitivity fails. With B = 36 and
class 1 modulo 384, row (2,2) passes both. But \(128\mid m\),
so \(16\mid h\). Both lifts must coincide modulo eight at
2 or 6. Then \(2e_1+2e_2=8\bmod16\), contradicting \(ht\).

## Reproduction and results

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symbol_product.py
~~~

The [driver](gfn_symbol_product.py) uses an Eratosthenes sieve,
verifies the small decompositions with FLINT and checks each
oriented exponent by removing successive low bits and replaying
the direct power. Extra checks at base 24, W = 192, Y = 3
gave pass densities \(1/48,1,1/8\) in classes 1, 41, 49.
All parity lifts at \((m,u)=(8,5),(48,5),(576,1)\) gave
four rows with 4, 24 and 288 lifts per row respectively.

* \(10001=73\cdot137\) gives rows (0,1) and (2,7) on axes
  two and five. The prime 160,001 gives (0,0). Each target
  had 1, 64 and 4,096 admissible panels at one, two and
  three factors. Of 35,160 progression primes in the specified
  range, 6,577 and 6,615 passed for bases 10 and 20 respectively.
  Both covered all 64 cells. None was an actual divisor.
* \(24010001=17\cdot353\cdot4001\) gives rows (2,3,5),
  (4,1,7) and (4,4,4). The target is (1681,(2,0,0)).
  There were 1,536 ordered two-factor completions. Both
  invalid targets (4,0,0) and (3,7,0) at that class gave
  zero. An independent blocked enumeration also verified all
  2,359,296 three-factor completions. Of 20,453 progression
  primes through \(2^{20}\), 2,782 passed, covering 975 cells.
  The 561 absent cells included the target. Classes 1, 561,
  1121 and 1681 were entirely missing with limiting pass
  fractions \(5/4608,5/768,5/1536,5/768\). There were 736
  ordered complementary observed cell pairs and 8,788 ordered
  pairs of distinct observed primes. The SHA-256 of all sorted
  missing cells packed as a little-endian uint32 class and
  three symbol bytes was
  `7c9b02b9c4ad79fb4d64357567666d0e74750eff697e08d3f1104e81b5ddf256`.
* The prime \(320^4+1=10485760001\) has aggregate (0,0).
  Formal primes 88,873 and 117,977 have projected bases 47,899
  and 75,451 and rows (4,5) and (4,3). Their product has the
  correct class modulo 320 but lies 790,080 below N, a gap of
  75.348 ppm. Neither divides N.

Two low-priority M4 runs took .53 CPU / .58 wall seconds,
peak RSS 42,582,016 bytes. Independent checks including the
preliminary scan took about .68 CPU seconds. No device work
or target labels. These aggregates alone cannot separate
formal factor counts by feasibility. No improvement to the
[full-cost projection](gfn_prefix_recovery.md) follows.
A stronger proposal would need to use information lost in
the smooth projection or the additive aggregation.
