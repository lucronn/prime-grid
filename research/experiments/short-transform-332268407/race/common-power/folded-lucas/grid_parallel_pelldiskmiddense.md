# A 27-byte search result for a dense Proth grid

Two independent trial sieves left 15,624,622 candidates on this
134,217,728-position grid. [Archived results](grid_parallel_pelldiskmiddensereuse.md)
ruled out 422,537 more, leaving **15,202,085**. A single binary series can identify the
positions of up to eight marks from its last 216 requested bits.
The marks include every prime and may include composites.
The original model below gives a conditional estimate of 50.4437%
for proposing a prime for one proof. The
[updated model](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse)
gives 50.0257% with the lower mean scaled to the remaining candidates.
Both require exact bits and unverified count assumptions.

At a small exponent and the full grid width, two independent calculations
returned identical masks and identical 27-byte results. Computing that
result at the prize exponent remains open. The
[polynomial interpolation bound](grid_parallel_pelldiskmiddensebranch.md)
reduces the number of rows in an exact sweep, but still needs
exponentially many. A [fifth-power identity](grid_parallel_pelldiskmiddenseimplicit.md)
gives an exact contribution at 8,461 positions. At least 7,237
cancel against the rest of the series. A
[shortened congruence](grid_parallel_pelldiskmiddensecover.md)
can yield any 27-byte answer just by varying the outer boundary.

Two [shorter weighted results](grid_parallel_pelldiskmiddenseprobe.md) need
162 or 104 bits for a single proposal. The 104-bit version scans
five eighths of the row and took 0.108 seconds at exponent four,
compared with 0.235 seconds for the full sweep and division. It
relies on stronger local count assumptions. At prize depth the
[projected matrix](grid_parallel_pelldiskmiddenseproject.md) still has
exponential rank even for individual bits. The
[boundary calculation](grid_parallel_pelldiskmiddensechirp.md) and
[Hecke formula](grid_parallel_pelldiskmiddensecontact.md) also have
exponential costs in their tested implementations.

Under the [aggregate sampling model](grid_parallel_pelldiskmiddensedraw.md),
one proposal needs a fixed support of at least 9,156,169 eligible
positions. A [109-bit weighted answer](grid_parallel_pelldiskmiddensefive.md)
on this support meets the conditional 50% target.
The [lower bound](grid_parallel_pelldiskmiddensebits.md) rules out 108 bits
for the same support. A [full-size decoder test](grid_parallel_pelldiskmiddenselist.md)
recovered all five planted positions. The [200-bit design](grid_parallel_pelldiskmiddensesimple.md)
uses a simpler function of the physical addresses over the whole row.
The [104-bit divisor calculation](grid_parallel_pelldiskmiddensebinom.md)
verified a partial answer at prize size. A [holdout test](grid_parallel_pelldiskmiddensepartial.md)
found 80 primes on the learned bands, against 81.25 expected at random.

The [64-bit progression](grid_parallel_pelldiskmiddensealign.md)
uses 17,159,689 times fewer root lifts in a direct scan. Extending
the stride to a [primorial](grid_parallel_pelldiskmiddensewheel.md)
still leaves more than \(2^{159516151}\) lifts even under a
lower bound allowing other widths and exponents. On the original
grid, [two fixed forms](grid_parallel_pelldiskmiddenseform.md)
give 2,828 further upper contributions and five more layers of
the fifth power vanish. [Changing fields at every label](grid_parallel_pelldiskmiddensecompose.md)
gives a known pair at every position. Those pairs sum to zero
in the 200-bit result, leaving the corrections to compute.

The [shared Proth test](grid_parallel_pelldiskmiddensejointtest.md)
verified the prime product in 24 reduced batches given an initial
polynomial. [Constructing it directly from the grid](grid_parallel_pelldiskmiddensepade.md)
worked in 66 further batches. Separate tests ran about 19 to 46
times as fast in the timed comparisons. The
[fixed-base bounds](grid_parallel_pelldiskmiddensefixedpower.md)
measure writes for explicit intermediate polynomials. A
[four-polynomial refinement](grid_parallel_pelldiskmiddensemultibase.md)
also covers skipped states. A [shorter exponent](grid_parallel_pelldiskmiddenseendalias.md)
matched every small modular reading tested while losing all 142
primes in eight control rows. Tests of
[archive reuse](grid_parallel_pelldiskmiddenseinherit.md) and a
[designed family](grid_parallel_pelldiskmiddensedesign.md) found no speedup.
A [rank bound](grid_parallel_pelldiskmiddenseeulerread.md)
applies to every fixed nonempty binary mask when the start varies.
The [nonlinear prediction test](grid_parallel_pelldiskmiddenseenrich.md)
concerns separate random inputs. On the signed square-complement
grid, a [butterfly](grid_sphere_butterfly.md) speeds up the coarse
group calculation but still needs exponentially many blocks for
the requested labels.

On other candidate families, [predicted endpoints](grid_parallel_pelldiskmiddenseskipseed.md)
save 24 and 25 squarings. The [extended trial screen](grid_parallel_pelldiskmiddenseconductor.md)
proved eight ternary candidates composite. Dividing the exponent
by the cyclotomic index alone saves at most 32 binary squarings
on homogeneous cyclotomic values of 100 to 200 million digits.

For 1088 the [archived factor screen and checkpoint proof](grid_parallel_pelldiskmiddensequarter.md)
cover trial divisors through \(2^{56}\) and give a way to verify a
supplied checkpoint with about a quarter of the full exponentiation.
Producing that checkpoint takes the other three quarters. Keeping
[both ends of a pooled residue](grid_parallel_pelldiskmiddenseearlyword.md)
still permits opposite outcomes. A [generalized Fermat grid](grid_parallel_pelldiskmiddenseordergrid.md)
encodes the exact count and up to two prime addresses in 126 bits.
Computing the input directly at full width takes over 408,471 years
of writes at 320 GB/s.

On the same 6,688 archived bases, the [polynomial checkpoint screen](grid_parallel_pelldiskmiddenseprescribe.md)
rules out 26,728 proposed witnesses. A [conditional conversion](grid_parallel_pelldiskmiddensebring.md)
requires target-modulus powers missing from the reports. On a
[two-dimensional grid](grid_parallel_pelldiskmiddenserectangle.md), 55,309,176 positions
are provably composite and a 31-bit gcd residue identifies a single
hit. Direct group tests still cost more than separate powers.

[Replay](grid_parallel_pelldiskmiddense.py) ·
[Native sweep](grid_parallel_pelldiskmiddense.cpp) ·
[Independent full-width check](grid_parallel_pelldiskmiddensecontrol.py) ·
[Native sieve and division](grid_parallel_pelldiskmiddensecontrol.cpp) ·
[Trial exclusions](grid_parallel_pelldiskmiddensecheck.md) ·
[Certificate](grid_parallel_pelldiskmiddenseproof.md)

## One series spanning the whole row

Take \(q=332192812,\ Q=2^q,\ H=2^{27}\) and
\(N_j=1+Q(1+30j)\) for \(0\le j<H\). Ball arithmetic gives
\(100000000.75596<\log_{10}N_j<100000010.38893\).
All numbers are 17 modulo 120. By the
[two-class count](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5),
the parity \(m_j\) of positive representations \(5x^2+12y^2=N_j\)
is one precisely when \(N_j=P u^2\) with P prime and \(v_P(u)\) even.
All solutions have \(x^2=1\bmod24,\ y^2=1\bmod10\).
Over the binary field put
\[
 F(z)=\left(\sum_{x>0,\ x^2=1\bmod24} z^{(x^2-1)/24}\right)
      \left(\sum_{y>0,\ y^2=1\bmod10} z^{(y^2-1)/10}\right),
 \quad D=Q/4,\quad b=(Q-16)/120 .
\]
Then \(m_j=[z^{b+Dj}]F\). In particular,
\[
 W(X)=\sum_{j=0}^{H-1}m_jX^j
     =\Lambda_{4,0}\Lambda_{16,2}^{83048202}F(X)\bmod X^H
\]
where \(\Lambda_{s,r}\) retains powers \(r+si\) and returns them at i.
Indeed \(b=2(16^{83048202}-1)/15\), and \(D=4\cdot16^{83048202}\).
This row has consecutive addresses after the section. The
[centered grid](grid_parallel_pelldiskmidcenter.md#one-interval-of-addresses)
has sparse quadratic addresses in a 58-bit interval.

## The 216 coefficients

Use the polynomial-basis element a with
\(a^{27}+a^{12}+a^{10}+a^9+a^7+a^5+a^3+a^2+1=0\) over the binary
field. The replay verifies order \(H-1=7\cdot73\cdot262657\).
The binary polynomial
\[
 R(X)=\prod_{i=1,3,\ldots,15}\prod_{s=0}^{26}(X+a^{i2^s})
\]
is squarefree of degree \(r=216\) with \(R(0)=1\). The replay
checks these properties and \(X^{H-1}=1\bmod R\). The coefficient
word of R, constant term at bit zero, is

~~~text
1ce66d7d283a28f0f803658e48fd96ea27250cbd74db780d65c880d
~~~

Set \(n=H-r\). The answer V consists of just r bits,
\[
 V_i=[X^{n+i}]\frac{W(X)}{R(X)}
     =[z^{b+D(n+i)}]\frac{F(z)}{R(z)^D},\qquad 0\le i<r .
\]
The second equality uses \(R(z)^D=R(z^D)\). The bits are consecutive
after the section, separated by D in the original product.
The series inverse may also be replaced by \(R(z)^{D(H-1)}\)
through the requested range since \(R(z)^{DH}=1\bmod z^{DH}\).

Write \(V(X)=\sum V_i X^i\). With \(L\) the first n terms of the
quotient, \(\deg(RL)<H\), so
\[
 W=RL+X^n(RV\bmod X^r),\qquad
 W\bmod R=X^n(RV\bmod X^r)\bmod R.
\]
Conversely, given only the remainder, multiply by \(X^{-n}\)
modulo R, then divide by R modulo \(X^r\) to get V. These identities
permit both a forward quotient and a backward remainder check.

## Decoding and choosing one candidate

Evaluate the last identity at \(a^i\) for odd \(i\le15\).
This gives \(\sum_{m_j=1}(a^j)^i\) for each i. Squaring supplies
the even powers through 16. The only equal tags in the full grid
are at 0 and \(H-1\). At the prize exponent
\(N_0=119\bmod289\), so 17 divides exactly once. But
\(17N_0\) is a nonsquare modulo 11. Hence \(m_0=0\).

The [power-sum decoder](grid_parallel_pelldiskmidpowers.md#reading-a-sparse-set)
recovers every tag if there are at most eight marks. The denominator
of \(\sum_{m_j=1}a^j/(1+a^jX)\) has degree at most eight and its
numerator has smaller degree. Sixteen coefficients suffice by cross
multiplication. Verify the recovered tags against all eight sums,
then match them by one forward pass through the public row, beginning
at label 1. Choose uniformly among the recovered trial survivors.
An empty or inconsistent answer produces no proposal. With more
than eight marks the answer can be ambiguous. The estimate gives
zero credit for all such cases.

The first trial survivor \(j=10,\ N=1+301Q\) has a recorded divisor
665,765,279. After archive reuse the first survivor is \(j=24,\ N=1+721Q\).
Every selected label admits the [base-three Proth test](grid_parallel_pelldiskmiddenseproof.md).
A successful full test plus independent verification costs at most
415,259,278 squarings and 31 triplings. At one continuous year,
the average budget is 75.943 ms per square before selection and
overhead. A reduced 1,048,693-bit verifier ran 2.70 times as fast
as the FLINT loop on one CPU. Two full-size CPU steps at label 24
took about 0.8 seconds each. [GPU throughput](grid_parallel_pelldiskmiddensetime.md)
remains unmeasured for this test.

## Conditional chance of one proof

Let X count primes, F count marked composites among the trial
survivors and G count marks on known composites removed by that
screen. The [independent exclusions](grid_parallel_pelldiskmiddensecheck.md#conditional-allowances)
leave 823,897 possible contributors to G. The calculation assumes

* \(110C/10^9\le\mu=E X\le180C/10^9\) with \(C=15624622\),
  and \(E[X(X-1)]\le1.30\mu^2\).
* Per retained position, the probability of a square divisor
  \(p^2\) at \(p>71582789\) is at most \(1/(p(p-1))\).
* On the possible extra positions the expected prime-cofactor
  count after removing the small square part is at most
  \(180/10^9\) per position on average.

These unverified assumptions give \(E F<0.015359293\) and
\(E G<0.149111366\). For realized counts \(x,f,g\), credit
\(x/(x+f)\) if \(x+f+g\le8\), zero otherwise, with \(0/0=0\).
A lower bound is
\[
 h(x)-f/4-5g/24,\qquad h(x)=x(7-x)/12 .
\]
For \(1\le x\le6\), check \(h(x)\le5(9-x)/24\) to cover overruns,
and \(h(x)-f/4\le x/(x+f)\) for every \(0\le f\le8-x\).
Outside that x range the polynomial is nonpositive. The expectation
is bounded below by
\(\mu(6-1.30\mu)/12-E F/4-5E G/24\).
The minimum at the two mean endpoints gives **50.4437%** rounded
down. With seven-mark capacity the same calculation with both
penalties \(5/18\) gives 49.3655%. This is a model for a selection
given the exact readout. It excludes the cost of obtaining it.

## Tests at actual grid width

At \(q=4,\ H=2^{27}\), the first implementation chooses the unique
sign \(y=1\bmod10\), and solves \(5x^2=1+Q-12y^2\bmod2Q\)
for two x classes modulo Q. It visits positive x in those classes
with \(3\nmid x\), clipping by the norm. The 14,655 root calculations
produced 108,871,478 pairs in 0.217 CPU seconds. A high-to-low
polynomial remainder pass with a 16-bit table plus reconstruction
of V took 1.21 CPU seconds.

The second calculation sieves \(17+480j\) for the prime-times-square
criterion and divides the resulting binary series in increasing
order eight bits at a time. The sieve and division took 0.224 and
0.058 CPU seconds. Both gave **22,569,904 marks**, far above
the eight-mark decoding capacity. They returned the following
mask SHA-256 and tail word, both packed with the lowest index first.

~~~text
ecbcf77cfa230c533ea3ea8676b1e254cff44dac37d3fce456989054716a12d8
d1947be118b490d1b90f8bb9355da738c15729501d377747db8359
~~~

Direct series products at \(q=4,8,12\) matched the sweep and
quotient. In 2,560 labels with q from 4 through 40, all 484
primes were among 516 marks. Rebased blocks of 16 yielded 159
decodable groups and 507 recovered marks. One group exceeded
capacity. The same decoder passed 144 synthetic full-width
patterns, including the last address. A single scan matched
all 576 distinct tags in 0.128 CPU seconds. A synthetic pair
at 10 and 99 selected 10 after the trial mask.

[Joint quadratic sweep](grid_parallel_pelldiskmiddensejump.md) ·
[Higher-degree interpolation and its limit](grid_parallel_pelldiskmiddensebranch.md)
