# Short filters for the ternary prime-power coefficient

## Protocol · 2026-12-17

Use the [inert TF28 mask](inert_cube.md) of \(h=5179132\)
inputs \(N=2^{332192807}k-1\), \(1\le k\le2^{28}\),
\(k=3,6\bmod9\). The [previous test](cyclic_trace.md)
needs new quadratic characters at up to 76 rounds,
and assumes a bound on square contamination. Test
whether Dirichlet convolution can remove that dependency,
share work, or shorten the input to the evaluator.
Require actual extraction before claiming a speedup.

1. Over \(\mathbb F_3\) let \(Q(d)=(d^2-1)/3\)
   for \(3\nmid d\) and \(P=\mu*Q\) under Dirichlet
   convolution, restricting to indices prime to six.
   Check the lift of the previous character trit and
   removal of its inverse L-factor by cubing. Try an
   **untwisted** triple-product coefficient directly
   at the target. Characterize all failures of the
   first truncation and bound contamination under the
   corresponding cube-divisibility assumption. Seek a
   modular coefficient formula and test the scope of
   a Hecke recurrence obstruction. For \(N\le4096\)
   odd and prime to three, compare independent trial
   factorization, local signs and explicit convolution
   for \(a=1,-3,-4,5\) on units. Check each truncation
   and the exact product. Include powers and 875, 1445
   and 1715. Check the dyadic section formula on the
   eligible grids \(7\le n\le11,\ k\le64\).
2. Try a fixed filter on the **cofactor**, assigning
   weight one to \(c=1\bmod\ell\), where \(\ell\)
   is a single shared prime chosen uniformly in a
   short dyadic interval. Price 64 through 112 bits.
   Seek a uniform probability below \(10^{-3}\) of
   any mixed-position pass, including repeated prime
   factors. Also price the alternative of storing all
   mask residues and filtering the prime powers
   themselves. Check all small prime moduli through 43
   on the same dyadic grids. Account for sampling,
   reduced residue classes, and the work of extracting
   the filtered trit. Test if a finite sum of separated
   terms can replace the congruence with small rank.
3. Consider the additive prefix
   \(H_N(x)=\sum_{t=1}^x Q(\gcd(t,N))\bmod3\)
   on \(0\le x<N\). Seek composite detection at
   least \(1/4-2^{-29}\) for a uniform endpoint with
   no restriction on repeated factors on the mask.
   Compare the CRT carry proof and a local window
   argument. Check every endpoint for all odd
   \(N=2,5\bmod9\) through 1023 and the repeated
   examples. Test the exact carry-table distance for
   coprime odd side lengths at most nine by exhausting
   ternary column corrections. Price 76 independent
   shared words and a cap of 4.04 calls per input.
4. On the eight deduplicated [TF64 positions](inert_cube.py)
   compare uniform, TF997, the triple count, the
   cofactor filter and prefixes. Charge factorization
   in any diagnostic, preparation, misses, generation,
   deterministic Lucas V proof and independent U replay.
   Fix seed 20261217 for 76 words of 164 bits and
   a toy filter modulus 101. Use small local controls,
   leaving the ranking holdouts and large candidates
   untouched. These are checks of exact algorithms
   on known inputs.

### Extension before coefficient comparison

Check both the direct inverse of \(\chi\) and the
prime-researcher agent's inverse of \(D=1*\chi\).
At \(\chi=(-3/\cdot)\) compare the sections of
\(D\) and \(C=1*(Q\chi)\) modulo three with Euler
powers eight and sixteen by actual series products
through index 4096, including even indices. On the
TF64 controls also evaluate the entire prefix table
once per input, so all endpoints can reuse the work.
Use an upper bound uniform over the TF28 positions
when pricing the prefix route. Check both one 88-bit
prime and three independent 64-bit primes in the
cofactor calculation.

### Higher powers before testing the final coefficient

For \(K=3^t\) count ordered \(K\)-tuples with product
\(N\), including unit entries, modulo \(3K\). Test
whether \(t=15\) removes every repeated-factor
exception on the actual mask by a valuation argument.
Cross-check using Dirichlet cubing without factors and
stars and bars independently on eligible \(N\le4096\)
for \(t=1,\ldots,15\). Verify the weighted rotation
identity and stress both sides of the exponent cutoff.
On the same TF64 controls use a memoized recursion on
complementary divisors to compute the final residue
without calling a factorization routine. Price the
remaining costs separately from the small modulus.

## An exact 26-bit residue on the mask

For \(K\) a positive integer let \(\tau_K(N)\) count
ordered \(K\)-tuples of positive integers with product
\(N\). Ones are allowed. Set
\[
 K=3^{15}=14348907,\qquad 3K=43046721.
\]
On the entire inert TF28 mask,
\[
 \tau_K(N)\bmod 3K=
 \begin{cases}
 K&N\text{ prime},\\
 0&N\text{ composite}.
 \end{cases}
\]
The modulus fits in 26 bits. Evaluation remains open
at the required price.

**Proof.** Every \(p^e\parallel N\) has
\(e<(332192807+28)/28<K\) by the sieve. Since
\(N=2,5\bmod9\) it cannot be a cube. There is a
prime exponent prime to three. The [power exclusion](inert_cube.md)
ensures every composite survivor has at least two
distinct prime factors. Stars and bars gives
\[
 \tau_K(N)=\prod_{p^e\parallel N}\binom{K+e-1}{e},
 \qquad
 v_3\binom{K+e-1}{e}=15-v_3(e).
\]
Indeed the factor is \((K/e)\prod_{1\le j<e}(K+j)/j\)
and all ratios in the product are 3-adic units. One
local factor therefore contributes valuation 15,
and every other contributes at least one. A prime
has exactly \(K\) ordered tuples. At the cutoff
\(e=K\), \(\binom{2K-1}{K}=1\bmod3\) by Lucas.
For instance \(7^K\cdot5\) would mimic a prime
without the exponent bound.

### How this arises from the character lift

Use Dirichlet convolution \(f*g\) on indices prime
to six, with \(1\) the constant sequence of ones
and \(\varepsilon\) the identity supported at index 1.
Write \(Q(n)=(n^2-1)/3\bmod3\) and \(\chi(n)=(a/n)\).
The local Euler factors of
\(\zeta(s)L(s-2,\chi)/L(s,\chi)\) give
\(\sum_{d\mid N}\chi(d)J_2(d)\), equal to
\(1+3S_a(N)\bmod9\) by the [previous identity](cyclic_trace.md).
For \(\chi\) imprimitive use its actual values
including zeros. All omitted Euler factors at
two and three are immaterial at the selected indices.

The trit \(P=\mu*Q\) has \(P(1)=0\),
\(P(p^e)=Q(p)\) and \(P(d)=0\) at mixed moduli,
by complete additivity of \(Q\). Thus over
\(\mathbb F_3\),
\[
 S_a=1*(P\chi)=C*\chi^{*-1}
             =1*C*D^{*-1},\qquad
 C=1*(Q\chi),\quad D=1*\chi .
\]
For any \(f\) with \(f(1)=1\), let \(f_{[r]}\)
put its coefficient at \(m\) at index \(m^r\),
with zero elsewhere. Cyclic rotation cancels
nonconstant triples, so \(f^{*3}=f_{[3]}\).
Consequently
\[
 f*\mathop{\Large *}_{j=0}^{t-1}
       (f_{[3^j]}*f_{[3^j]})=f_{[3^t]} .
\]
Replacing either inverse by this truncated product
is exact at every \(3^t\)-power-free index. The
error is explicitly the convolution of \(S_a\) with
\(f_{[3^t]}-\varepsilon\). In particular \(1*C*D*D\)
works on cube-free inputs even for nonprincipal
characters. At \(t=15\) both inverses are exact
on the fixed mask.

Applying this instead to \(P=Q*1^{*-1}\) gives
a short description without character changes,
\[
 P(N)=\sum_{x\prod_{j=0}^{14}(y_j z_j)^{3^j}=N}Q(x)
       =Q(N)\frac{\tau_K(N)}K\bmod3 .
\]
For the second equality first count ordinary
ordered tuples. Rotation acts freely since a
nontrivial period would make \(N\) a cube. Each
orbit contributes \(Q(N)\) from its first entries.
The quotient by \(K\) is over the integers.

At \(t=1\), a mixed input with \(N=2,5\bmod9\)
passes the nonzero test on \(\tau_3/3\) exactly
when one exponent is \(1,2,4,5\bmod9\) and
all others are divisible by three. This follows
by examining \(v_3((e+1)(e+2)/2)\). On the
additional model \(\Pr(p^3\mid N)\le1/(p^2(p-1))\)
for each \(p>B=2^{28}\), the union bound over the
mask is at most
\(8h(B^{-3}+1/(60B^2))<9.584\cdot10^{-12}\),
by the eight classes modulo 30 and an integral
tail as in [the square model](pell.md).
The exact higher power requires no such assumption.

### Dyadic dissection

Write \(H=2^{332192807}\) and fix a product
\(Y=\prod_j(y_jz_j)^{3^j}\) in the sum. For \(Y\)
odd, \(xY+1=Hk\) forces \(x=x_0+bH\) with
\(x_0=-Y^{-1}\bmod H,\ 1\le x_0<H\).
Put \(k_0=(x_0Y+1)/H\). The contribution in the
multiplier variable is
\[
  \frac{\sum_{b=0}^8 Q(x_0+bH)Z^{k_0+bY}}{1-Z^{9Y}},
\]
using zero at multiples of three and rejecting \(3\mid Y\).
This follows from period nine. For \(Y>B\) at
most one position is in range. For \(1<Y\le B\)
the sieve eliminates all hits. The unit tuple
\(Y=1\) supplies the prime answer everywhere.
Every other nonzero contribution on the mask
exhibits a proper divisor, since \(Y=N\) gives
\(Q(1)=0\). Enumerating even one such tuple would
already resolve that input. A direct sum over
all possible \(Y\)'s still has exponential length.

## What ordinary modular forms provide

For \(\chi=(-3/\cdot)\) extend to even indices
by the character modulo three. Set
\(E(z)=\prod_{j\ge1}(1-z^j)\). The classical
three-core identity
\(\sum_{m\ge0}D(3m+1)z^m=E(z^3)^3/E(z)\)
gives the following sections modulo three,
\[
 D(3m+1)=[z^m]E^8,\quad
 C(3m+1)=mD(3m+1),\quad
 C(3m+2)=2[z^m]E^{16}.
\]
For the middle identity pair complementary divisors
and use \(Q(3m+1)=2m\bmod3\).
For the last, \(D(n)=\sigma_1(n)\bmod3\) and
\(C(n)=(\sigma_3(n)-\sigma_1(n))/3\bmod3\)
at \(3\nmid n\). Ramanujan's convolution formula
\[
 12\sum_{i=1}^{n-1}\sigma_1(i)\sigma_1(n-i)
 =5\sigma_3(n)+(1-6n)\sigma_1(n)
\]
at \(n=3m+2\) gives the result after division by
three. Here \(\sigma_1(n)=0\bmod3\) by divisor
pairing, so only the pair of classes \(1,1\)
contributes to the ordinary convolution.
These identities supply ingredients. The outer
convolution still multiplies indices.

### A scope check on replacing the outer operation

The prime-researcher agent supplied this obstruction
for a fixed finite list of holomorphic modular
coefficient sequences on **unbounded** progressions.
Assume integral or half-integral weights and finite
Hecke-stable coefficient lattices reduced modulo
fixed powers of three, with the usual good-prime
Hecke formulas. Include the fixed dyadic modulus,
levels, 9, the conductor of a nonprincipal quadratic
character and any fixed sieve in \(M\). Choose a
prime \(p=1\bmod M\) beyond the sieve.

For \(p\nmid m\), in integral weight use coefficient
vectors \(b_r\) at \(p^r m\). In half-integral
weight use \(p^{2r+1}m\), so the middle Legendre
term in \(T(p^2)\) vanishes. In both cases
\(b_{-1}=0,\ b_{r+1}=T b_r-c b_{r-1}\) with
\(c\) a unit, using the corresponding Hecke
operator on the lattice. The two-block transfer
is invertible over a finite module. For a common
multiple \(t\) of all its orders the coefficients
at \(p^{2t-1}m\) therefore vanish simultaneously.
The factor \(p^{2t-1}\) preserves the prescribed
residues and adds zero to \(S_a\).

In any reduced class \(R\bmod M\), the pair
\((Q,\chi)\) on units has image
\(\mathbb F_3\times\{\pm1\}\) by coprime orders.
Choose unit classes \(u,v\) giving \((q,1)\)
and \((-q,-1)\), then \(w=R/(uv)\). By Dirichlet
lift the three classes to distinct primes different
from \(p\) and let \(m\) be their product. As
\(q=0,1,2\) varies, \(S_a(m)=2q-\chi(R)Q(R)\)
takes all three values. Thus even arbitrary
postprocessing of these simultaneous coefficient
values and the prescribed residues cannot recover
the trit universally. This construction uses
repeated factors and arbitrarily large multipliers.
It leaves cube-free restrictions, the actual finite
window and the cost of Dirichlet convolution open.

## One short random cofactor filter

Take one uniform \(b\)-bit prime \(\ell\), shared
across the entire mask. Use the single coefficient
\[
 T_\ell(N)=\sum_{\substack{d\mid N\\N/d=1\bmod\ell}}P(d)
 =[X^N]\sum_{d\ge1}P(d)\frac{X^d}{1-X^{\ell d}} .
\]
Here the sum uses \(P(d)=0\) outside the domain.
Keep exactly \(T_\ell(N)=Q(N)\). This always keeps
primes. On a mixed input every contributing \(d=p^j\)
is proper, so \(\ell\mid N/d-1\) is necessary for
a pass. There are at most \(L/28\) such powers per
input with \(L=332192835\). Each nonzero difference
has fewer than \(L/(b-1)\) prime divisors in the band.

The Rosser–Schoenfeld bounds
\(\pi(x)>x/\log x\) for \(x\ge17\) and
\(\pi(x)<1.25506x/\log x\) give at least
\(2^{b-1}/(b-1)\) primes there for \(b\ge64\).
The single-position collision bound is
\(\rho_b=\lfloor L/28\rfloor L/2^{b-1}\).
The simultaneous union costs at most \(h\rho_b\)
with no independence assumption on the positions.
At 86 and 88 bits this is 0.00052764 and 0.00013191
rounded up. It includes repeated factors. With the
same 20-moment assumption and a cheap coefficient,
one 88-bit filter would give **54.03194%** through
a proof and one replay. An alternative of retaining
any \(d\) in the full set of candidate residue
classes costs an extra factor \(h\) in the union
bound, giving 0.00004072 at 112 bits. Distinct
survivors are coprime, so a proper prime power
cannot equal a different survivor.

Three independent 64-bit draws, stopping at the
first rejection, give \(h\rho_{64}^3<0.000405\)
false-pass risk. Expected extra calls beyond one
per composite total at most
\(h(\rho_{64}+\rho_{64}^2)\). Reserving two extra
calls for the first prime and applying Markov
to the composite excess at \(0.04h-2\) gives a
loss below 0.010688. This yields over 52.9359%
conditional success.

Sample odd integers uniformly from each band and
allow 4,096 proposals per prime, with the existing
[small-prime and 64-round strong tests](cubic_short.py).
A genuine prime has probability at least
\(2/(b-1)\) per proposal. Across four slots of at
most 112 bits the total exhaustion and accidental
composite cost is at most
\(4e^{-8192/111}+16384\cdot4^{-64}<2^{-95}\)
using independent uniform test bases. Coupling
to perfect rejection sampling justifies the
uniform-prime calculation. A test seed below is
for reproduction only.

There is a sparse dissection of the geometric
series. For odd \(\ell\) and fixed \(d\), the
eligible multipliers start at the least positive
\(k_0=(d+1)H^{-1}\bmod \ell d\), with period
\(\ell d\). For \(\ell=2\) use the automatic
odd cofactor instead. On the target each active
term yields at most one position. Decomposing
the filter into all Dirichlet characters has
a high cost. On units modulo \(\ell\) the matrix
\([uv=1\bmod\ell]\) is a permutation matrix of
rank \(\ell-1\) over every field. A universal
representation by separated terms therefore
needs at least that many. This leaves open a
direct operation at the chosen coefficient.

## A prefix test valid at repeated factors

Let \(x\) be uniform on \(0,\ldots,N-1\). Then
\[
 H_N(x)=\sum_{t=1}^x Q(\gcd(t,N))
       =\sum_{p^j\mid N,\ j\ge1} Q(p)\lfloor x/p^j\rfloor
       \pmod3.
\]
Every prime gives zero, and every composite in
the mask gives a nonzero trit with probability
at least \(1/4-2^{-30}\).

**Local window proof of a weaker bound.** Let
\(p\) be the smallest prime factor with \(Q(p)\ne0\),
which exists by additivity. Put \(l=(p-1)/2\).
In the next \(l\) indices the indicator of a
multiple of \(p\) has probability \(l/p\) and
is independent of the other primes' contributions
by CRT. Ignoring higher powers of \(p\), the chance
of a nonzero difference is at least \(l/p\)
for any fixed other contributions. Charge \(l/p^2\)
for hitting a higher power and \(l/N\) for wrapping.
The two endpoints give
\(2\Pr(H_N\ne0)\ge l/p-l/p^2-l/N\).

**Four translates.** The independent agent argument
writes \(A=\sum_{p^j\mid N}Q(p)/p^j\bmod3\),
\(H_N(x)=Ax-\sum_p f_p(x\bmod p^e)\), using
\(\lfloor x/d\rfloor=(x-(x\bmod d))/d\).
Reflection gives
\(H_N(x)+H_N(N-1-x)=NA-Q(N)\).
If this is nonzero, at least half the entries
are nonzero. Otherwise \(NA=Q(N)\ne0\).
Take \(N=UV\), \(U,V>1\) coprime, possible by
the power exclusion. Put \(a=V(U-1)/2\),
\(b=U(V-1)/2\) and take cyclic differences.
The second mixed difference kills all local terms:
\[
 \Delta_b\Delta_a H_N(x)=NA\big([x\ge N-a]
                  -[(x+b\bmod N)\ge N-a]\big).
\]
Exactly \(2\min(a,b)\) starting positions make
it nonzero. The union over its four translates
gives the claimed bound because
\(\min(U,V)>2^{28}\).

**Sharp carry approximation in this model.**
For odd \(U\le V\), parameterize
\(x=Vu+Uv-N[u/U+v/V\ge1]\).
An additive row and column fit to the carry
has suffix lengths \(k_u=\lfloor Vu/U\rfloor\).
For fixed column corrections \(g\), let \(n_i(k)\)
count entries of \(g+\mathrm{suffix}(k)\) of
color \(i\in\mathbb F_3\). Interpolate the three
counts linearly between integers. The best row
error \(e(k)=V-\max_i n_i(k)\) is 1-Lipschitz,
with a periodic extension since the colors rotate
after \(V\) steps. At some point \(t\) the maximum
ties and \(e(t)\ge V/2\). Hence
\(e(k)\ge\operatorname{dist}_V(k,t+V/2)\).
A sum of circular distances is minimized at a
sample point, as its slopes jump up only at
sample points. Taking \(g=-\mathrm{suffix}(k_j)\)
attains these distances. The exact minimum is
\(\min_j\sum_u\operatorname{dist}_V(k_u,k_j)\).
Pairing the offsets \(\pm r\) gives a sum at
least \(V(U^2-1)/(4U)-(U-1)/2\) by rounding each
paired length down by at most one. The actual
local functions need not be extremizers.

## Measurements and price

~~~sh
/usr/bin/time -l nice -n 15 python3 -B dirichlet_lift.py
/usr/bin/time -l nice -n 15 python3 -B dirichlet_prefix.py
~~~

* [Coefficient checks](dirichlet_lift.py) matched
  5,187 exact lifted coefficients. The two cube
  truncations each matched on all 5,131 cube-free
  cases. At \(\chi=(-3/\cdot)\) the \(D\) truncation
  failed at 1715, 2401 and 3773. The untwisted
  triple trit differed from \(P\) at 875, 1625,
  1715, 3125, 3773 and 3875 among eligible residues.
  Ninth-power and higher truncations were exact
  on the small grid. The agent independently checked
  1,632 exact and 1,614 cube-free cases. All 4,097
  ordinary Euler coefficients matched. All 6,825
  higher-power comparisons agreed with stars and
  bars and with weighted rotation.
* Across 980 position-modulus pairs, dyadic
  dissection and the local formula agreed. All
  252 prime cases passed, with 102 passes among
  728 composites and none in the 540 cases with
  no collision. The [prefix audit](dirichlet_prefix.py)
  checked 73,926 endpoints and 61 window bounds.
  Minimum observed rejection was \(12/19\) among
  squarefree composites and \(3/5\) among mixed
  repeated inputs. All five carry minima matched
  after 14,661 normalized correction comparisons.
* On the eight TF64 positions uniform order kept
  eight, all other methods kept exactly the six
  primes. Setup, proof and replay took 0.328 ms
  for uniform, 4.305 ms for TF997, 0.698 ms for
  triples, 0.450 ms for the factored filter,
  245.485 ms for the prefix table and 9.560 ms for
  the full ordered power. The latter used 1,616
  convolutions and 12 divisor scans. The prefix
  table built 293,368 entries and served 458
  queries. The auxiliary sampler took 204 proposals,
  287 strong tests and 24.921 ms. All wall times
  are noisy individual low-priority measurements.
* Apple M4, Python 3.14.6 and NumPy. The initial
  coefficient run, separate higher-power extension
  and prefix run summed to 2.46 CPU seconds and
  9.53 wall seconds, under 38 MiB peak RSS plus
  agent checks. No GPU, Colab, target powers or
  new ranking holdouts.

For the prefix test use the [same pairwise
word and variance calculation](cyclic_trace.md)
with success bound per composite draw
\(s=3/4+2^{-30}\) and 76 shared words totaling
6,311,665,100 bytes. With 4.04 calls per position,
the overrun and false-pass charges are 0.00325007
and 0.00165544 rounded up. There is no repeat
charge. The conditional lower estimate is
**53.55458%**. One 88-bit filter or the exact
ordered power has 3.9662, 3.1080 and 2.2498
seconds per position at the historical, doubled
and tripled product prices. The three-round
64-bit cap leaves 3.8136, 2.9884 and 2.1633
seconds per call. The prefix cap gives 0.9817,
0.7693 and 0.5569 seconds per call. Each includes
the previous 76-day reserve, 1 ms per position
and two full Lucas paths. The shared prime draw
must also fit the reserve. The 88-bit model with
common relative rate half-widths 0.25, 0.5 and
1 gives approximately 53.16%, 50.52% and 39.43%
after the collision charge.

The ordered-power implementation scans through
the square root for divisors. The table visits
\(N\) entries, and the factored filter uses trial
factorization. None achieves the conditional
price. Retain **325,150 T4-years** for a modeled
50% including one replay before overhead. Next
try to remove the outer Dirichlet convolution
by testing just the ordinary coefficients \(D\)
and \(C\) under chosen quadratic twists, measuring
the exact loss at repeated factors and the price
of changing levels.
