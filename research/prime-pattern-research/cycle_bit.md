# A high-order cycle bit for candidate selection

## Protocol · 2026-12-16

On the plus interval use any unit \(g\) of Jacobi symbol
\(-1\). Let \(U_g\) permute the nonzero residue indices
by multiplication by \(g\). Take \(s=80\) and
\(b=g^{2^{s-1}}\bmod N\). Test the hypothesis that the
single bit \(\det(I+U_b)=0\bmod3\) passes every prime
and almost no composite. Try to isolate it via parity
of the number of cycles of \(U_g\) of length divisible
by \(2^s\). Compare this with a restricted Jacobi
character. Also test \(s=m\) as a possible exact
primality criterion. Seek a rigorous upper bound on
the chance of **any** false pass at \(s=80\) in a
uniformly translated block of 100 million raw inputs,
with a target below \(10^{-6}\).

* For witness selection give every method the same
  TF26 bank of residues. Choose the first Jacobi-negative
  of the first 128 odd primes. Charge failure to find
  a witness as a lost block. Price the 79 modular squares
  at the earlier T4 parity rate, then the time available
  for an exact evaluator of the determinant through
  proof and independent replay, including 75 days for
  sieving, setup, interruptions and retries. Check the
  result also for a smaller \(s\). Treat the determinant
  evaluator as missing until implemented.
* Check direct elimination over the field of three elements,
  cycle enumeration, order arithmetic and the local prime
  formula at every odd modulus \(3\le N\le95\), each
  unit \(g\) between 2 and 9 and \(s=1,\ldots,5\).
  Include repeated prime powers and explicit counterexamples
  to any equivalences failing outside the target conditions.
  Test the inverse on a single orbit when the determinant
  is nonzero and compare sparse affine word traces with
  exact counts.
* On all plus inputs for \(m=5,6,7,9,10,11\) after trial
  division through 23, use the first Jacobi-negative prime
  among \(3,\ldots,23\). Use direct gcd when a base
  exposes a factor. Record unresolved witnesses. Evaluate
  \(s=3,4,m\) by **factor-assisted** order computation
  and compare through proof and replay to uniform testing
  and trial division through 97 on the same pool. Count
  all factorization work. Report precision, recall, missed
  primes and costs as exact control results. Preserve
  the unused binary and root blocks.

For a cheap evaluator, investigate the low-order traces
and the inverse of \(I+U_b\), and test whether a product
on a compressed subgroup can witness singularity. Distinguish
the cost of a full inverse or eigenvector from computation
of the single scalar. Reject any method requiring the hidden
factorization at the target.

### Refinements before measurement

Compare the elementary divisor sum to a Brun–Titchmarsh
estimate applied to the large prime after fixing its
complementary divisor. Try reducing \(s\) to 54 for
the false-pass threshold, and to 38 for the 50% target
alone, in addition to 64 and 80. Use the same cost model
throughout. In the small census send unresolved witnesses
to the full test and count their outcomes separately.
For the affine checks count fixed points on all residues
for dilation powers one through eight and translations
from zero through three.

An independent suggestion is to use a Swan discriminant
on roots of unity and on sets built from tuples of roots
with monomial relations. Check which signs are actually
obtainable. Test every pair of homogeneous equations with
coefficients in \(\{-1,0,1\}\) on two variables at odd
\(N=3,\ldots,25\) with 3 invertible. Compare the signs
on intersections and their complements with the Smith
invariant formula. Include examples with a proper gcd
and check the proposed indistinguishable pairs at
\(N=65,257,2465\). Require agreement on every case.

For proper Smith divisors also use the matrices
\(\operatorname{diag}(5,1)\) and \(\operatorname{diag}(5,7)\)
at \(N=35\). A further review suggested a reduction in
characteristic three on simultaneous-inversion-stable
sets. For each of \(N=5,7,13,35,65,91,1001\) compare a direct
gcd with \(X^N-1\) against the predicted Frobenius sign
after taking the union of an equation and its reciprocal.
Use all nonempty supports in \(\{0,1,2,3\}\) with coefficients
\(\pm1\) up to overall sign and include \(1-X-X^{27}\).
Compute parity by the degrees of distinct irreducible
factors via Frobenius powering. Check a non-invariant
counterexample at 1001.

## The two bits

Write \(D=2^m,\ m=166096404\) and use the
[plus interval](digit_sieve.md) of \(D/4\) odd multipliers
\(D/2<k<D\), \(N=1+Dk\). Put \(A=2^s,\ \lambda=A/2\),
\(1\le s\le m\). For any unit \(g\) let \(U_g e_x=e_{gx}\)
on indices \(1\le x<N\), reducing subscripts modulo \(N\).
Let \(b=g^\lambda\bmod N\) and \(V=U_b\). Over \(\mathbb F_3\)
one has
\[
 \det(I+V)=0 \quad\Longleftrightarrow\quad
 A\mid\operatorname{ord}_N(g).
\]
Indeed a cycle of length \(h\) contributes \(1-(-1)^h\).
If every length is odd there are evenly many cycles, so the
determinant is one. The orbit of 1 has the full order and
all other lengths divide that order. Powering by \(\lambda\)
leaves some even cycle exactly under the displayed condition.

At a prime, \((g/N)=-1\) forces the order to contain the
full two-part \(D\) of \(N-1\). At a composite the order
condition implies that some prime \(q\mid N\) is one modulo
\(A\), since the kernel of reduction from units modulo
\(q^e\) to units modulo \(q\) has odd size. Either \(q\)
or \(N/q\) is between 1 and \(D\) exclusively and is one
modulo \(A\). This is impossible for \(s=m\), so that choice
gives an exact primality criterion with a negative Jacobi
witness. For smaller \(s\) treat a zero determinant as a
request for a full proof.

Another candidate bit counts the cycles of \(U_g\) with
length divisible by \(A\), modulo two. This counts the
dimension of the eigenspace of a primitive \(A\)-th root
over a splitting field, modulo two. Each additive order
\(d>1\) contributes \(\varphi(d)/\operatorname{ord}_d(g)\)
cycles of length \(\operatorname{ord}_d(g)\). For \(d\) with
two or more distinct prime factors this quotient is even
by the lcm formula. At \(d=q^j\) it is odd exactly when
\((g/q)=-1\), in which case the two-part is that of \(q-1\).
Thus the parity equals
\[
 \sum_{q^e\parallel N}e\,1_{q\equiv1\bmod A}\,1_{(g/q)=-1}
 \pmod2 .
\]
Its sign is the rational \(A\)-th power residue symbol of
\(b\) at \(N\). The local identity is also Lemma 2.6 of
[Hittmeir, Computational aspects of rational residuosity](https://arxiv.org/abs/1604.07791).
Odd parity suffices for a zero determinant. At \(s=2,g=2\)
there are two qualifying cycles at 25 and 114 at 1365,
both with even parity. The latter has negative Jacobi symbol.
Both bits pass every prime given the specified witness.

## Composite risk without a model of prime labels

Take \(10^8\) successive raw positions starting at a uniform
index with wraparound. Every position is uniform. An odd
\(d\le D\) divides an input with probability at most
\(1/d+4/D\le5/d\). Summing over \(d=1+jA,\ j\ge1\)
gives at most \(5(1+\log D)/A\) per position. This alone
gives a block bound below \(4.8\cdot10^{-8}\) at \(s=80\).
All logarithms here are natural.

The following sharper count bounds **any** prime \(q\)
as above, even if the multiplier \(g\) is chosen adaptively.
Use \(r=m-s,\ \ell=\log 2\), with \(1000<r<2^{28}\).
Use the interval Brun–Titchmarsh inequality
\(2y/(\varphi(h)\log(y/h))\) for a reduced class modulo
\(h\) in an interval of length \(y>h\).
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708).

* For \(q\le D\) put \(\pi(t)=\pi(t;A,1)\). Partial summation
  gives a bound \(5\pi(D)/D+\int_A^D\pi(t)t^{-2}\,dt\).
  Use \(\pi(t)\le t/A\) through \(2A\) and
  \(\pi(t)\le4t/(A\log(t/A))\) above. This costs at most
  \((\ell+4\log r+20/(r\ell))/A\).
* For \(q>D\) put \(d=N/q\). Compositeness gives \(d>1\).
  For \(d\le D/16\) the prime is in
  \((D^2/(2d),D^2/d)\) with
  \(q\equiv(1+D)d^{-1}\bmod 2D\).
  Divide the interval bound by \(D/4\) to get
  \(4/(d\log(D/(4d)))\). This function decreases on the
  stated range. Replace \(d=1+jA\) by \(jA\) and sum the
  first term and the integral. The cost is at most
  \((4/A)(1/((r-2)\ell)+\log((r-2)/2))\).
* For \(D/16<d<D\) sum \(1/d+4/D\) directly, at cost
  at most \((1+\log16+4)/A\).

Their sum is less than \(164/A\). This requires neither
independence nor squarefreeness. The estimates below use
the three terms with each log involving \(r\) rounded up
to \(28\ell\).

## Price at the target

Use the [TF26 density](cf_sieve.md) and [variance](overlap.md)
with a gap of \(10^5\). The planning range is 6.10–6.35
million survivors except with risk at most \(0.000625+2^{-254}\).
The product of all odd trial primes has fewer than 97 million
bits. Replacing a uniform start by residues modulo this product
and ignoring wrap costs below \(2^{-254}\). For a fixed position
surviving the sieve, its residues are independent uniform nonzero
classes in that model. Since \(N\equiv1\bmod4\), quadratic
reciprocity makes the Jacobi signs for the first 128 odd primes
independent fair signs at that position. A union bound costs
at most \(10^8 2^{-128}+2^{-254}\) for losing a block to
witness failure. The starting residues suffice to select
witnesses for each position by small modular updates.

Assume ordinary independent prime odds \(e^\gamma26/(2m)\)
on these survivors, an unsearched block, 75 days for generation,
sieving, setup, I/O, interruptions and retries, then 26.11 days
each for one deterministic proof and independent replay. Count a
composite reaching the proof step anywhere in the block as
failure. The lower estimate uses
\(1-\exp(-6100000\cdot1.78\cdot26/(2m))\) less the three
risk bounds. A 365.25-day year allows 3.2387074 seconds per
survivor, charging \(s-1\) full squares at 6.6899224 ms each.
The remainder must cover witness selection, exact evaluation
and all other per-survivor work. Throughput is a parity
assumption from the [T4 segments](LEDGER.md).

| \(s\) | Block false-pass bound | Seconds of squares | Seconds left | Conditional success above |
| ---: | ---: | ---: | ---: | ---: |
| 80 | \(1.355\cdot10^{-14}\) | 0.52851 | 2.71020 | 57.18% |
| 64 | \(8.876\cdot10^{-10}\) | 0.42147 | 2.81724 | 57.18% |
| 54 | \(9.089\cdot10^{-7}\) | 0.35457 | 2.88414 | 57.18% |
| 38 | 0.059566 | 0.24753 | 2.99118 | 51.23% |

The determinant or parity evaluator at those prices is missing.
The block probability bounds for particular bad events are
unconditional. The existence and timing terms are projections.

## Attempts to evaluate the determinant

**Literal witnesses.** If \(L=\operatorname{ord}_N(b)\) is
odd, then
\[
 (I+V)^{-1}e_1=2^{-1}\sum_{j=0}^{L-1}(-1)^j e_{b^j}.
\]
These \(L\) distinct nonzero entries force at least \(L\)
terms even in a Laurent polynomial inverse in \(V\).
For the fixed witness bank the [rational order bound](literal_paths.md)
gives \(L>2^{55000000-79}\) for \(s\le80\) outside a raw
fraction below \(2^{-149}\). Conversely, at a target prime,
an eigenvector \(Vw=-w\) over the three-element field lifts
entrywise to a complex one via \(0,\pm1\). The odd power of
\(b\) generating its two-primary subgroup still acts by
minus one. This subgroup has index \(2^{s-1}\) in the one
of order \(D\). The [rank bounds](orbit_rank.md) apply
to the lifted vector, which is even for \(s<m\).

**Traces.** A word in translations and multiplications on all
residues reduces to \(x\mapsto g^j x+a\). Its trace is zero
unless \(\gcd(1-g^j,N)\mid a\), in which case it is that gcd.
Thus for nonidentity dilations a trace different from one
requires an ordinary order hit. A diagonal additive phase
only weights those fixed points by a geometric sum. When
there is a unique fixed point its phase follows from one
modular division. This recovers [existing probes](order.md).

**Frobenius signs.** At \(g=3,\ 3\nmid N\), the permutation
on the \(N\)-th roots of unity is Frobenius. The determinant
asks whether any irreducible factor of \(X^N-1\) over
\(\mathbb F_3\) has degree divisible by \(A\). A squarefree
polynomial discriminant gives only the sign of the permutation
of its roots, since Frobenius acts on the Vandermonde by that
sign. More generally the quadratic character of the discriminant
of the trace form of a finite étale algebra gives the same
sign on its geometric points. Use the reduced set when
intersections or repeated presentations are involved.

Any construction equivariant under all permutations of the
initial root set gives only the trivial character or the
original sign, by the abelianization of the symmetric group.
Extending the base field just powers the sign. Even on
\(N=2465\), the multipliers 3 and 13 have negative Jacobi
symbols and orders 112 and 28 respectively, giving opposite
determinants at \(s=3\). With multiplier 3, the moduli
257 and 65 are both one modulo 64 and five modulo 12, but
give orders 256 and 12.

One can allow the multiplicative group structure as well.
Take a Boolean formula of monomial equalities on \(t\)-tuples
of \(N\)-th roots. On the intersection of a set of equations,
Smith reduction gives a product of groups of sizes
\(d_i=\gcd(N,u_i)\), with \(u_i\) the invariant factors
and \(u_i=0\) on free coordinates. All sizes are odd, so the
permutation sign is \(\prod_i (3/d_i)\) by Zolotarev's lemma
and the Cartesian product formula. Express the Boolean
indicator over the binary field as a sum of intersection
indicators. This adds parities of even cycles, including for
complements. Unless a Smith invariant exposes a proper gcd,
each sign is just a power of the Jacobi symbol with exponent
specified by the formula and the vanishing invariants modulo
\(N\). Computing arbitrary lists of these data may itself
be costly.

**Four-term extension.** Allow Laurent equations with at
most four terms and nonzero coefficients \(\pm1\) over
\(\mathbb F_3\). Assume only that the **final** Boolean
set is stable under simultaneous inversion. Orbits exchanged
by inversion occur in equal-length pairs and give sign \(+1\).
On each other orbit the inverse tuple is one common Frobenius
power of the tuple. Thus a vanishing sum of signed terms \(u_i\)
has \(\sum u_i^{-1}=0\) too. For two terms this means opposite
values. For three terms the first two elementary symmetric
functions vanish, so the three values coincide in characteristic
three. For four terms the first and third vanish, so their
root polynomial is even and the terms pair into opposites.
Zero and one term give constant tests. Conversely every listed
pattern suffices for vanishing.

Monomials have odd order. Equal signed terms require equal
coefficients and identical monomial values, and opposite terms
require opposite coefficients and identical monomial values.
Replace each predicate by the corresponding disjunction of
monomial equalities. The new set is inversion-stable and agrees
on all self-reciprocal orbits, proving equality of signs.
This argument concerns the entire set. At \(N=1001\),
\(1-X-X^{27}\) has one orbit of degree six and order 91,
with sign \(-1\). Adjoining its inverse orbit changes the
sign to \(+1\). At 35 the five-term polynomial
\(1+X+X^2+X^3+X^4\) has sign \(-1\) despite \((3/35)=1\)
and unit exponent differences. These delimit the reduction.

## Controls and costs

Run [python3 -B cycle_bit.py](cycle_bit.py),
[python3 -B cycle_check.py](cycle_check.py) and
[python3 -B swan.py](swan.py). The separate prime-order,
cycle and Gaussian elimination tests agreed on 1,555 matrices,
346 singular. Only 215 gave odd parity. All 1,209 inverse
columns and 9,952 affine traces agreed. The Smith comparisons
on 650 systems and complements and the 287 reciprocal equations
passed. All 287 reciprocal unions had positive sign. An extra
binomial with a proper exponent gcd at 35 gave negative sign.

The 952 raw plus inputs gave 311 survivors and 139 primes
proved by Proth and independently replayed. Complete trial
division and ordinary full order reduction agreed on the labels
and selections. The two unresolved witnesses at 979969 and
4085761 both went to full tests and both were primes. Dropping
these inputs would have missed two primes. Each cycle screen
charged 309 factorizations. All methods kept every prime, giving
100% recall and zero misses. These are census values on small
arithmetic controls, with no fit or statistical extrapolation.

| Method | Full tests | Prime fraction | Lift | Seconds through replay |
| --- | ---: | ---: | ---: | ---: |
| Uniform after TF23 | 311 | 44.69% | 1 | 0.001469 |
| Trial division through 97 | 236 | 58.90% | 1.318 | 0.001396 |
| Order from factors, \(s=3\) | 175 | 79.43% | 1.777 | 0.004066 |
| Order from factors, \(s=4\) | 152 | 91.45% | 2.046 | 0.003881 |
| Order from factors, \(s=m\) | 139 | 100% | 2.237 | 0.003028 |

The three final runs on Apple M4 used 0.35 s summed wall
time, 0.30 CPU seconds and under 22 MiB peak RSS. Independent
reviews supplied the two parity comparisons and Frobenius
reductions and checked the block bounds. The affordable-year
criterion requires an efficient scalar algorithm. The ordinary
TF26 projection is still 4,972,340 full tests plus one replay,
about 355,449 T4-years before overhead.
