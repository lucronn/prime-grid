# Cyclic products, twisted signs and exact trits

## Protocol · 2026-12-17

Use the [inert mask](inert_cube.md), with \(N=k2^n-1\),
\(n=332192807,\ k\le2^{28},\ k=3,6\bmod9\).
Preserve the trial sieve through \(2^{28}\), the
5,179,132 positions, existing 20-moment hypothesis
and independent Lucas V and U paths. The current
[exact-screen ceiling](ternary_count.md) is 3.9662
seconds per input on the full mask. Seek a cyclic
product giving \(J_2(N)/3\bmod3\) without factoring.

1. In characteristic three multiply \(1-tX^j\)
   over all \(j\bmod N\) with \(X^N=1\).
   Apply the second-moment weight from the previous
   primitive sum. Compare the entire polynomial in
   \(t\) with its decomposition by root order and
   the first derivative at one with the exact trit.
   Test all odd moduli coprime to three through 95,
   including repeats. Compare with the reduced
   product omitting \(j=0\). For a two-variable
   product try a single jet followed by a trace,
   including the normalization modulo nine. Test
   the jet by literal small products through 13.
2. For units \(a\), try the twisted scalar
   \[
     S_a=\sum_{p^e\parallel N}Q(p)
                    \sum_{j=1}^e(a/p)^j\bmod3,\qquad
     Q(p)=(p^2-1)/3\bmod3.
   \]
   A prime should give \(Q(N)(a/N)\). Compare to a
   quadratic sum on pairs and an independent algorithm
   using ordered residue counts. Exhaust all units
   for odd \(N=2,5\bmod9\) through 161, plus 275
   and an eligible mixed modulus with three active
   signs. Include mixed repeated-factor exceptions.
   Require exact agreement, no missed primes and
   at most \(3/4\) conditional survival on squarefree
   composites. Check sign vectors independently of
   the choice of primes. Try recovering the trit by
   adaptively chosen rational Jacobi probes.
3. Compare uniform order, TF997, the ordered count and
   a factored diagnostic on the same [eight TF64
   cases](inert_cube.py) with seed 20261217 and 76
   shared independent 164-bit words. Reject proper
   gcds, use 1 for a zero residue. Charge setup and
   all rounds through full proof and replay. Test
   the possibility of a 4.04-call cap per position
   including overrun risk, shared long-word bias,
   repeated-factor sensitivity and full reserves.
   Keep all ranking holdouts untouched.
4. Independently examine the narrower proposal of
   replacing a dense product by bounded-degree cyclic
   resultants modulo nine. Bound possible transcripts
   on this fixed mask, then test how much degree is
   needed to identify the input. Distinguish an input
   fingerprint from evidence of primality. For the
   two-variable jet challenge the use of sparse
   binomial factors whose coefficients in the
   exponents never disclose a proper gcd.

All controls are arithmetic checks on known inputs.
Require a fully priced algorithm from the input
before crediting a target gain.

### Additional tests before bounded-degree enumeration

Use the four monic lifts of degrees four through
seven from the prime-researcher agent. For each
odd exponent residue modulo \(3^j-1\), check
the complete set of constant and single-coefficient
perturbations by three with companion determinants
modulo nine. Test \(4((1+X)^4+3)\) as an everywhere
unit primitive product, against direct cyclotomic
reduction for all odd \(N>1\) prime to three
through 257. Seek the minimum degree for the
**exact trit** under the unit condition on unbounded
progressions. Also calculate what adaptive global
Jacobi queries with clean polynomial factors can
reveal about the twisted trit on this actual mask.
Test the conditional sign argument on two small
squarefree inputs by enumerating local signs and
all joint transcripts.

## What the dense product computes

Write \(\mu_N\) for the \(N\)-th roots of unity,
\(N>1\) coprime to six. In characteristic three,
\(X^N=1\), set
\[
 F(t,X)=\prod_{j=0}^{N-1}(1-tX^j),\qquad
 L(P)=-\sum_{\xi\in\mu_N\setminus\{1\}}
                   \frac{\xi P(\xi)}{(1-\xi)^2}.
\]
The second difference of the weights, or summing
the finite geometric series twice, gives
\[
 L(X^r)=\frac{N^2-1}{12}-\frac{r(N-r)}2,\qquad 0\le r<N .
\]
Indeed the first value follows by logarithmically
differentiating \((X^N-1)/(X-1)\) at 1 over the
rationals, then reducing the integer. The cyclic
second difference is \(1-N[r=0]\), and symmetry
fixes the first difference. In particular when
\(N=-1\bmod3\), this is \(Q(N)+[r=1\bmod3]\).

At a root of order \(d\) we have
\(F(t,\xi)=(1-t^d)^{N/d}\).
By [primitive summation](ternary_count.md),
\[
  L(F(t,X))=\sum_{\substack{d\mid N\\d>1}}
               \frac{J_2(d)}3(1-t^d)^{N/d}\pmod3.
\]
Taking the negative derivative at \(t=1\) isolates
\(N J_2(N)/3\). Equivalently apply \(L\) to
\(P(X)=\prod_{j=1}^{N-1}(1-X^j)\), whose reduced
coefficients are Ramanujan sums \(c_N(r)\). This
also proves
\(2\sum_{r<N}r(r-N)c_N(r)=N J_2(N)/3\bmod3\)
since \(P(1)=0\). Only prime-power indices contribute
to the displayed polynomial. Every nonzero interior
coefficient exposes a proper gcd of its index with
\(N\). Its constant and leading coefficients are
\(Q(N)\) and \(-Q(N)\), respectively. On a composite
the smallest prime factor \(p\) with \(Q(p)\ne0\)
gives a nonzero coefficient at \(p\). It is a proper
factor because \(Q(N)\ne0\). The product trades
the primitive projection for an unsolved summation.

### A two-variable jet

The prime-researcher agent proposed
\[
 B(Z,X,Y)=\prod_{a,b\bmod N}(1-ZX^aY^b),
 \qquad X^N=Y^N=1.
\]
On a pair of combined order \(d\) this becomes
\((1-Z^d)^{N^2/d}\). The coefficient of
\(u^N\) after \(Z=1-u\) equals \(N^N\) for
combined order \(N\) and vanishes otherwise.
Counting primitive pairs by CRT and averaging,
\[
 [X^0Y^0u^N]B(1-u,X,Y)=N^{N-2}J_2(N)
\]
in the reduced group ring, including modulo nine.
The averaging identity follows over the integers
by first working over the complex numbers. It avoids
an explicit list of primitive roots. The retained
jet has order exponential in the input bit length.

Even with arbitrarily many binomials there is a
restriction on replacing this jet by a vanishing
order cut. Fix a primitive \(\zeta\) and work at
\(X=\zeta^x,Y=\zeta^y\). Allow signed sums
\[
 V(x,y)=C+\sum_i w_i[a_i x+b_i y=c_i\bmod N]
\]
from factors \(1-Z\zeta^{-c_i}X^{a_i}Y^{b_i}\)
and their inverses at \(Z=1\). Assume each
\(a_i,b_i,c_i\) is zero or a unit modulo \(N\).
Any exception already supplies a factor by gcd.
Absorb constant rows in \(C\). Suppose \(V\) has
one fixed value on every primitive pair
\(\gcd(x,y,N)=1\), with \(N\) mixed.

Average over simultaneous unit dilations of
\((x,y)\). A unit right side contributes
\(w_i/\varphi(N)\) exactly when the left side
is a unit. A zero right side keeps its incidence.
Let \(A\) be the total normalized unit-right-side
weight for \(a_i\) a unit and \(b_i=0\), and
\(D\) the total for both coefficients units.
On a CRT mixture of the two coordinate axes with
both axes occurring, this average is \(C+D\).
Now put \(x=1\) and make \(y\) uniform among
units at just one prime power \(p^e\parallel N\)
and zero elsewhere. Again no homogeneous row hits.
Averaging also over \(y\) gives
\(C+A+D(p-2)/(p-1)\), so \(A=D/(p-1)\).
Two different primes force \(D=A=0\). Therefore
the dilation average on \((1,0)\) equals the value
at \((p,0)\), where all unit right sides fail
and the homogeneous incidences agree. These two
strata cannot be separated by such orders. This
argument concerns ordinary integer multiplicities,
including signed cancellations.

## A twisted test using one ordered count

For a unit \(a\bmod N\), define
\(G_a(\xi)=\sum_{x\bmod N}\xi^{a x^2}\).
At order \(d\), the complete Gauss product is
\[
 G_1G_{3a}=(N^2/d)(-3a/d)=(a/d)\pmod3.
\]
Here \((-3/d)=1,-1\) according as \(d=1,2\bmod3\).
Consequently \(L(G_1G_{3a})=S_a\) by the same
primitive sum. In particular
\[
 S_a=Q(N)+\#\{x,y\bmod N:
          (x^2+3ay^2\bmod N)=1\bmod3\}\pmod3
\]
for \(N=2,5\bmod9\). This replaces the unknown
orders by an explicit quadratic sum. Equivalently
\[
 1+3S_a=\sum_{d\mid N}J_2(d)(a/d)\pmod9 .
\]
The special split case \(a=-3\) can also be
obtained from the previous middle-residue table
by the invertible change \(u=x+3y,\ v=x-3y\).

For a factor-free evaluator tabulate the counts
of \(r=x^2\bmod N\) by residue modulo three and
prefix. With \(s=3ay^2\bmod N\), take the count
of class \(1-s\) below \(N-s\) and class \(-s\)
at or above \(N-s\), because \(N=-1\bmod3\).
Fold equal shifts at \(y,-y\). This needs linear
work and storage in \(N\), improving the direct
pair scan while still exponential in bit length.

### Exact strength and exceptions

Write \(\sigma_p=(a/p)\). For every prime power
\(p^e\parallel N\) its contribution is
\[
 Q(p)\big(\lfloor e/2\rfloor+\lceil e/2\rceil\sigma_p\big).
\]
A prime always passes \(S_a=Q(N)(a/N)\).
At a squarefree composite the test on independent
fair signs is
\(\sum_p Q(p)\sigma_p=Q(N)\prod_p\sigma_p\)
over \(\mathbb F_3\). Fix all but two signs.
The coefficient of their product in the difference
is nonzero, so the four evaluations cannot all be
zero. Thus the survival probability is at most
\(3/4\). This is sharp at \(455=5\cdot7\cdot13\),
with 216 passes among 288 units. At 275 the count
is 50 among 200. At \(1445=5\cdot17^2\) all 1,088
units pass since \(Q(17)=0\). Repeated factors
require a separate charge.

### Why global Jacobi symbols alone lose information

On a fixed squarefree composite in the target mask,
consider an adaptive tree given \(N\) and
\((a/N)\). It can ask for global Jacobi symbols
of products or ratios of polynomials in \(a\).
Allow arbitrary coefficients chosen from \(N\)
and previous signs. On each ordinary path take
a common list of polynomial atoms, including \(T\)
for the argument. Require their reductions to be
nonconstant, squarefree and pairwise coprime at
every \(p\mid N\), with unit leading coefficients.
Permit repeated atoms and integer powers. Bound
the sum of distinct atom degrees on that path
by \(D\le1024\). Record any nonunit as an exceptional
branch. These hypotheses allow general rational
queries with such good reductions. Arithmetic
inspection of the raw argument lies outside this
sign model.

Fix all local signs \(\sigma_p\), take a uniform
unit with those signs and exclude the roots of the
atoms on a path. At each \(p\), any nonempty product
of atoms other than \(T\) has conditional sign bias
at most \(4D/\sqrt p\). Indeed the sign restriction
is \((1+\sigma_p(T/p))/2\) on nonzero arguments.
The two character sums after expansion both have
nonsquare polynomials of degree at most \(D\).
The quadratic Weil bound gives at most
\((D-1)\sqrt p\) each, and excluding zero and
all roots costs at most \(D\) additional points.
Divide by at least \((p-1)/2-D\) allowed points.
At \(p>2^{28}\) the claimed bound follows and
is at most \(p^{-1/14}\).

CRT independence multiplies the biases to at most
\(N^{-1/14}\). By Fourier expansion of the sign
indicators, any consistent path fixing \(r\)
independent global parities besides the given
Jacobi sign has conditional mass at least
\[
 2^{-r}\big(1-(2^r-1)N^{-1/14}\big)
\]
after excluding the roots. In particular every
consistent ordinary sign path occurs for **every**
local sign vector giving the same product.
An ideal tree can assign fair independent new
signs to the atoms and answer repeated requests
by ordinary parity relations. The ordinary leaf
weights \(2^{-r}\) sum to one when these relations
are respected as the tree grows. For the exact
impossibility it suffices to follow any one such
path. Choose a pair of primes including one with
nonzero \(Q(p)\). Choose their starting signs to
make the sum of their contributions nonzero,
then flip both. The same transcript occurs with
two different trits. Even the pass bit varies
on some fixed-product fiber, since all signs
positive pass and some pair of \(Q\)'s has nonzero
sum. If all pair sums were zero at three or more
primes, all \(Q\)'s would vanish. At two primes
their sum is \(Q(N)\ne0\).

The exceptional mass conditional on local signs
is at most \(2D\sum_{p\mid N}1/(p-1)\) on each
path. Multiplying the preceding lower bound by
one minus this mass and summing the common mass
over leaves bounds the transcript total variation
from the ideal tree by this exception plus
\(2^D N^{-1/14}\). The Fourier term is below
\(2^{-23727033}\). For a full-mask average charge
over squarefree composites, count a prime at most
once by [pairwise coprimality](inert_cube.md).
In \(2^j<p\le2^{j+1}\) the primes divide
\(\binom{2^{j+1}}{2^j}\le2^{2^{j+1}}\), so the
sum of \(1/(p-1)\) there is at most \(2/j\).
Above \(2^{50}\) each input has fewer than
\(332192835/28\) prime factors. The resulting
average exception charge over 5,179,132 positions
is below 0.000487. For a chosen smaller subset
the denominator must be adjusted. The result
constrains evaluation of this particular trit.

## How much a bounded cyclic resultant can encode

Write \(R_N(P)=\prod_{\xi^N=1}P(\xi)\bmod9\).
The following degree threshold concerns fixed
polynomials with unit leading coefficient or
adaptive choices using only earlier replies.
All calculations can use an unramified extension
of the 3-adic integers containing the required
roots of unity and then reduce modulo nine.

### An everywhere unit kernel

The prime-researcher agent found the degree-four
polynomial \(B(X)=4((1+X)^4+3)\). For every odd
\(d\) prime to three,
\[
 R_d(B)=4d^2\bmod9 .
\]
Indeed the product of \(1+\xi\) is two. Expanding
the perturbation gives \(16\cdot4^d(1+3s_d)\)
where
\[
 s_d=\sum_{\xi^d=1}(1+\xi)^{-4}
 =[Y^3]\frac{d(1-Y)^{d-1}}{1+(1-Y)^d}
 =Q(d)+(1+d)/2\pmod3.
\]
For \(d=3q+1,3q+2\), expand
\((1-Y)^{3q}=(1-Y^3)^q\) through degree three
to get \(1-q,1+q\) respectively. Substitution
proves the product identity. The primitive product
for \(N>1\) is therefore
\[
 \prod_{\operatorname{ord}\xi=N}B(\xi)
 =\prod_{d\mid N}(4d^2)^{\mu(N/d)}
 =\Phi_N(1)^2
 =1+J_2(N)\pmod9 .
\]
This realizes the earlier scalar with units even
at 1. Taking the full product instead reveals only
\(N\bmod9\). The conversion still uses the divisors.

### Degree bounds from the local expansion

Write \(P=P_0+3E\bmod9\) using the lifted leading
coefficient and replacing the roots of the reduction
modulo three by zero or their Teichmüller lifts,
with multiplicities, in \(P_0\). A nonzero root
of degree \(j\) has order dividing \(3^j-1\).
For degree at most seven on TF28 all such roots
except 1 have order coprime to \(N\). A zero at 1
makes \(R_N(P)\) equal to \(P(1)\) times the product
at the other roots computed modulo three. The
latter needs only \(N\bmod3\) and \(N\bmod(3^j-1)\)
by the geometric product, including the derivative
\(N\) at 1. When \(P(1)\) is a unit the linear
correction is \(3\sum_{\xi^N=1}E(\xi)/P_0(\xi)\)
relative to \(R_N(P_0)\). Partial fractions at
\(\alpha\) of multiplicity \(e\) need just
\[
 \sum_{\xi^N=1}(\xi-\alpha)^{-r}
 =[Y^{r-1}]\frac{-N(\alpha+Y)^{N-1}}
                       {(\alpha+Y)^N-1},\qquad r\le e.
\]
At \(\alpha=0\) the sum vanishes for \(r<N\).
At other roots the coefficients through degree
six depend only on the powers of \(\alpha\) and
\(N\bmod9\) by Lucas' theorem. Unit leading factors
raised to \(N\) need at most \(N\bmod6\).

Through degree three one can replace nine by three.
The only questionable term is \(r=3\), where the
sum is the cube of the \(r=1\) sum modulo three.
Consequently even the **primitive** products of
fixed degree at most three with \(P(1)\) a unit
cannot recover the exact trit universally on the
unbounded progression. At primes they are
\(R_N(P)/P(1)\). Choose two large primes
\(2,5\bmod9\) respectively with the same residues
modulo all \(3^j-1,\ j\le3\), both \(-1\bmod2^n\).
For instance prescribe \(-1\) at those latter
moduli and apply Dirichlet. All replies agree
and the trits differ. This proves minimality for
the exact trit under the unit and fixed-probe
hypotheses. The singular kernel \(1-X\) already
gives \(\Phi_N(1)\) on primitive roots.

### A transition within the actual multiplier window

Through degree six the odd part of the common
semisimple period is
\(L=5\cdot7\cdot11^2\cdot13=55055\).
The two-part is fixed by \(N=-1\bmod2^n\).
Since \(N\bmod9\) has two choices and \(N\)
is a unit modulo \(L\), all possible replies at
these degrees separate at most
\(2\varphi(L)=63360\) classes on the mask. Under
the existing per-position marginal upper model,
the chance that a prime exists and a transcript-only
rule can label **every** position exactly is at most
\(63360\,p_{\rm upper}=0.009512\) rounded up.
If the event holds, some fixed representative of
a nonempty class must be prime. The union bound
needs no independence. The pigeonhole statement
by itself only forces duplicate transcripts.

At degree seven just 27 raw probes can identify
the input. Use the following four polynomials
and the perturbations \(P+3X^h,\ 0\le h<j=\deg P\).
\[
 X^4+X^3+2,\quad X^5+2X^4+1,\quad
 X^6+X^5+2,\quad X^7+2X^6+X^5+1 .
\]
They reduce to primitive irreducibles. For a root
\(\alpha\) in the residue field the ratio to the
base product equals
\[
 1+3\,\operatorname{Tr}\!\left(
 \frac{-N\alpha^{N-1+h}}{P'(\alpha)(\alpha^N-1)}
 \right)\pmod9 .
\]
This follows by simple partial fractions. The
nondegenerate trace pairing on the power basis
determines \(\alpha^N\) by inverting a fractional
linear map since \(-N=1\bmod3\). Thus the probes
recover the four exponent residues. The extra
probe \(B\) recovers \(N\bmod9\) on the mask.
The new odd period is \(60175115\) and
\(9\cdot60175115=541576035>2^{28}\), so CRT
identifies \(k\) uniquely. The recovered data are
already known to the search. An arbitrary lookup
table would still require finding the labels.

## Checks, price and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B cyclic_trace.py
/usr/bin/time -l nice -n 15 python3 -B cyclic_period.py
~~~

* The [product and sign checks](cyclic_trace.py)
  covered 1,566 coefficients over 31 moduli, four
  full torus jets modulo nine, 2,888 unit inputs,
  1,340 independent literal pair tables and 640
  sign classes with up to 16 factors. The largest
  squarefree survival fraction was \(3/4\).
* The [period check](cyclic_period.py) used exact
  companion determinants and all 1,618 odd residue
  signatures. The four maps were injective on 40,
  121, 364 and 1,093 residues. A prime-researcher
  agent independently enumerated finite-field
  powers and traces and matched 132 perturbation
  ratios by integer circulant determinants for
  \(N=5,11,17,23,29,35\). Direct cyclotomic division
  agreed with Möbius products on 85 moduli. At
  \(101\cdot107\) and \(197\cdot499\) each of four
  local sign choices realized all eight global
  sign transcripts for \(a+1,a-1,a+2\), with
  minimum cell counts 298 and 2,924.
* On eight TF64 inputs uniform, TF997, ordered
  and factor-assisted tests kept 8, 6, 6 and 6
  with all six primes. Both sign versions took
  458 calls and rejected both composites on the
  first challenge. Wall times including setup,
  proof and replay were 0.164, 1.804, 1,197.960
  and 128.130 ms. These are individual low-priority
  runs with scheduling noise. Combined on Apple
  M4, Python 3.14.6 and NumPy, the two scripts took
  1.86 CPU seconds, 10.10 wall seconds and under
  76 MiB peak RSS, plus the agent's checks. No
  target powers, GPU runs, Colab or new holdouts.

**Conditional price.** Share one independent
\(664385798\)-bit word per round, 6,311,665,100
bytes total for 76 rounds. Distinct positions
are coprime. The marginal and pair reduction
errors over all rounds are at most
\(\delta=76\cdot2^{-128}\) by the same argument
as the [inert budget](inert_cube.md). The zero
residue fallback adds at most \(2^{-56}\) on a
squarefree composite. With \(s=3/4+2^{-56}\)
use \(\mu=\sum_{j<76}s^j\) and
\(m_2=\sum_{j<76}(2j+1)s^j\). These bound the
first two raw moments of calls per such composite.
For \(h=5179132\), bound total variance by
\(h(m_2-1+76^2\delta)+3h^2 76^2\delta\)
and reserve 76 more calls for the first prime.
Cantelli with slack \(h(4.04-\mu-76\delta)-76\)
charges 0.00325007 overrun probability rounded up.
The false-pass union costs 0.00165544. The
[additional square hypothesis](pell.md) costs
\(8h(2^{-56}+1/(30\cdot2^{28}))=0.00514501\)
rounded up. This hypothesis is necessary for
the stated price because of the repeated-factor
exception. The full-mask 20-moment estimate
0.54045138 leaves **0.53040087** rounded down.
Under the earlier common-rate mixtures at relative
half-widths 0.25, 0.5 and 1, the corresponding
approximate chances after charges are 52.17%,
49.52% and 38.44%.

Keep the prior 76-day reserve, 1 ms per position
and two Lucas paths. At the historical product
cost and twice and three times that cost,
4.04 calls per position leave 0.98173, 0.76930
and 0.55688 seconds per call or 146, 57 and 27
products, including setup and reduction. Even
at \(10^{15}\) entries per second the ordered
method cannot scan a target row. The conditional
price depends on a missing evaluator. Retain
**325,150 T4-years** for 50% through proof and
replay before overhead. Next examine the
multiplicative lift \(1+3S_a\) as a coefficient
of \(\zeta(s)L(s-2,\chi_a)/L(s,\chi_a)\).
Test whether a sparse dissection of that quotient
can produce the required coefficients on the
dyadic progression, including the cost of changing
the character between challenges.
