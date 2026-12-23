# A signed root on every attempt

## Protocol · 2026-12-16

The [folded quartic trace](cubic_quartic.md) gives
both a verified cubic root at a mixed shift and a
signed square root even at an equal shift. Price
the two certificates jointly before seeking a
scalar implementation. Compare the simpler demand
for only one signed square or fourth root.

* For an adjusted \(D_0\), use independent uniform
  \(t\) on each attempt and \(D'=D_0(1+t\sqrt{-3})^3\).
  Reject a nonunit norm and account for singular
  \(C=-64x^2/(27m)\) in the notation of the trace.
  Require the proposed \(F\) to be a unit and check
  the quartic reduction with a **single** sign
  \(s=\pm1\). Set \(Q=CsF^2/16\). Accept the
  certificate as equal if \(Q=1\). Otherwise require
  \(Q-1\) invertible and \(G=C/[8(Q-1)]-1\) to obey
  \(G^2=Q\) and the original cubic check. Try clearing
  denominators by \(12xU=-4x^2sF^2-27m\). A claimed
  equal retry must also pay for its certificate.
  Determine whether a different answer could pass
  without the signed square root \(4G/F\). Include
  the prime exception \(C=-8\) and composite
  zero divisors explicitly.
* At a prime the twists give a mixed fraction near
  \(3/4\). At a composite, use a prime divisor
  \(1\bmod4\) or a pair \(3\bmod4\); the signs
  of \(C\) are those of a fixed factor times
  \(1+3t^2\). Derive the exact local bias including
  nonunits. Require a successful cubic root by the
  retry limits in the preceding experiment. Charge
  continuation after each failed or equal attempt
  using the signed certificate and after a complete
  challenge using the pivot line. Bound any false
  pass, prime loss and overrun even for a solver
  accurate only on prime inputs. Keep the random
  CRT words, gcds, verification and two proof paths
  in the price. Try a budget with many retries but
  few draws on composites. State precisely where
  the short bank needs Hecke GRH.
* Test the alternative \(W^2=\pm R\) with independent
  uniform scalar \(R\). For \(N=7\bmod24\) every
  prime has an answer. Test the stronger single
  request \(W^4=\pm R\) at the same inputs, including
  the cases with two distinct prime factors and
  a repeated power. Seek a uniform \(1/4\) survival
  bound for squarefree composites and find the exact
  worst nonsquarefree examples. Include the earlier
  square-divisibility sensitivity separately. Extend
  the quadratic version to short weighted rational
  primes using only even Dirichlet characters when
  possible. Quantify the output height and cost of
  the known exponent \(R^{(N+1)/4}\), and test
  whether shorter operations exploiting \(k2^n=N+1\)
  can furnish either certificate.
* On every \(N=7\bmod24\) below 2048 use all scalar
  residues to verify square and fourth-root
  coverage, including a complete local census and
  planted repeated factors. On the smaller grid
  through 255 use every twist and \(F\bmod N\) for
  the first available adjusted small field, both
  signs and direct verification. Compare the reused
  25 TF64 positions at seed 20261216 with TF997
  and uniform through proof and replay. Include
  counts for computationally truncated or failed
  attempts. Run no target powers, new ranking
  holdouts or GPU tasks.

### Implementation choices before measuring

Use the first field from `cubic_lift.fields()` with
unit \(mxy\) and zero global label. Scan every
\(t\) and every pair \((F,s)\) even if the twist
is singular. Compare the rational and cleared
verifiers, then use an integer binomial sum as
a check on the cubic power sum. On TF64 use the
first 20 seeded prime ideals with the fixed pivot
and independent twist words from seed 20261216.
Stop on a bad denominator, incompatible answer or
exhausted cap. Compare the previous increasing
schedule with eight retries throughout. For scalar
roots try \(d=2,4,2^{n-1}\) with a common stream of
32 uniform words. The truncated control keeps only
the leading half of the exponent bits, rounded up.
Count failures, retained inputs, proofs and replays.

The agent also proposed a sixth power on the norm-one
torus of \(\sqrt{-3}\). Test this separately on all
\(N=7\bmod24\) through 2047, using the first unit
noncube pivot with norm at most 163 when available.
Use sets of possible sixth powers, a single sign
and one common cubic correction. Verify the scalar
Cayley relation independently on the smaller grid.
Compare with a factor-free power implementation on
TF64 using 13 challenges. Require a bound valid on
every composite in TF28, including repeated factors,
and check whether producing the witness still costs
a full-length power.

### Short input and trace test before measurement

Try the same sixth-power test on 13 of the seeded
192-bit prime ideals. Use the unique pivot correction
and norm sign predicted by reciprocity. For
\(2D=x+y\sqrt{-3}\), \(m=D\bar D\), test the trace
\(u=W+W^{-1}\) by
\(m(u^3-3u)^2=x^2\) or \(3y^2\), respectively.
Require \(mxy\) to be a unit for this version.
Search all \(u\) and compare with the torus test
over prime powers and products through 255, before
and after the unit condition. Record a spurious
singular case if there is one. On TF64 check the
trace of every solver reply and both adjustments,
including any singularity. Extend the ideal bias
argument to a joint quadratic and cubic label.
Keep all work on the small controls.

## Signed scalar roots

Write \(N=\prod p^e=7\bmod24\). Work on the
[TF28 mask](eta.md), with \(B=2^{28}\) and
\(S=7,766,338\). Every composite there has two
distinct prime divisors. Indeed an even power is
impossible modulo eight. An odd power \(a^e\),
\(e\ge3\), would have \(v_2(a+1)=v_2(N+1)\ge n\)
and hence exceed the size limit. The raw control
\(343=7^3\) shows why the restriction matters.

Let \(d=2^r\), \(r\ge1\). At each prime power the
unit group is cyclic. The image index of taking
\(d\)-th powers is \(g_p=\gcd(d,p-1)\). At least
one \(p=3\bmod4\) occurs, so the two global images
with opposite signs are disjoint on units. The
soluble fraction for \(W^d=\pm R\) there is
\(2/\prod g_p\). Including nonunits, the unsigned
local image size is
\[
 A_{p,e}=1+\sum_{0\le j<e,\ d\mid j}
               \varphi(p^{e-j})/g_p .
\]
Partition by valuation to see this. The local
intersection with its negative has size \(I=A\)
if \(2d\mid p-1\), and \(I=1\) otherwise, since
only zero can then have both signs. The full count
is \(2\prod A-\prod I\). Require a unit in the
screen so the bound on units also applies to raw
uniform draws.

Squares pass at most half of a composite's units.
Fourth powers pass at most one quarter if there are
at least three distinct factors or some factor
\(1\bmod4\). A remaining pair \(p,q=3\bmod4\)
requires one even multiplicity, giving precisely
one half for **every** \(r\). The [census](signed_root.py)
checked all 88,322 residues on 86 moduli, including
41 primes and the pure power. Exactly 847 and 1519
violate the quarter bound among the 44 other
composites. Without the unit guard the signed
fourth fraction reaches \(447/847\) there and
\(23/55\) even at a squarefree modulus.

At primes, \(W=R^{(N+1)/(2d)}\) works up to
\(r=n-1\). Direct verification of this particular
power is equivalent on units to the Euler test
\(R^{(N-1)/2}=\pm1\). Its count is exactly
\(2\prod\gcd((N-1)/2,\varphi(p^e))\). Since the
exponent is odd, every distinct factor costs at
least two in the denominator, and a factor
\(1\bmod4\) costs at least four. Repetition
costs an additional \(p^{e-1}\) since \(p\nmid N-1\).
Thus the actual power passes at most a quarter on
TF28 composites. A solver guaranteed only on
primes gets the weaker existence bound.

**Cost of moving the power.** The agent obtained
a sharp rational degree bound. At a prime put
\(m=(p-1)/2\), \(a=d^{-1}\bmod m\) in \([1,m-1]\)
and \(\delta=\min(a,m-a)\). Every solution is
\(\pm R^a\), since the quotient of the unit group
by its signs has odd order \(m\). A single rational
selection of degree \(D<\delta\) on all units would
give \(P^2-X^{2\delta}Q^2=0\) there, interchanging
numerator and denominator for a negative exponent.
The degree is below \(2m\), so the identity holds
formally and forces degree at least \(\delta\).
The power or its negative-exponent representative
attains this bound. For \(r=1\) the minimum is
\((p-3)/4\). For \(2\le r\le n-1\) it is
\(k2^{n-1-r}\). Hence \(d\delta\ge m-1\) and
even adding just the \(r\) squarings of the
direct check brings a single rational formula
back to at least \(\log_2(m-1)\) products or
divisions. For \(b\) binary decision bits and
\(M\) such operations after a fresh input arrives,
each branch has degree at most \(2^M\). Clearing
the two signs bounds its coverage by \(2d2^M+2\)
points since neither rational identity can hold
formally. This bound does not address arbitrary
integer algorithms or input-dependent preprocessing.
Even supplying the sign for free leaves \(m\)
sites per class and the nonzero polynomial
\(P^d-\sigma XQ^d\) of degree at most \(dD+1\).
Hence \(D\ge\lceil(m-1)/d\rceil=\delta\) on
each class in the stated dyadic range.
At \(r=n-1\), the candidate answer \(R^k\) is
cheap and the original long chain is in the check.

For short square probes take the [weighted rational
primes](cubic_short.md). A necessary even character
is \((R/p)\) at a \(1\bmod4\) factor or
\((R/p)(R/q)\) at two \(3\bmod4\) factors.
On two distinct positions the product is also
nonprincipal by coprimality. The same even-character
explicit formula under Dirichlet GRH, now with
four Fourier terms, gives total variation below
\(3.11\cdot10^{-18}\) per draw. With mean at least
150 accepts, the lower tail for fewer than 32 is
at most \(\exp(-118^2/300)<2^{-66}\). Adding the
64-round sampling error still costs below \(2^{-65}\).
This reduces the scalar bank to 768 bytes. A rational
answer \(a/b\) for a fresh prime \(\ell\) must have
\(a^2\mp\ell b^2\) a nonzero multiple of \(N\).
Thus \(\max(|a|,|b|)\ge\sqrt{N/(1+\ell)}\)
for squares, with the analogous fourth-root bound.
Small input alone does not make the output small.

## Two certificates per twist

In the notation of the protocol put
\(L=-4x^2sF^2-27m=27m(Q-1)\), \(A=12x\).
After the unit guards, \(L=0\) is precisely an
equal reply. Otherwise check
\[
 L^3-3mLA^2-mxA^3=0.
\]
This forces \(L\) to be a unit, since any prime
dividing it would divide the nonzero constant
term locally. Dividing by \((27m)^3\) and multiplying
by \(-64\) gives
\(C^2-16C(Q-1)-64(Q-1)^3=0\), exactly \(G^2=Q\).
In either branch \(G\) is a unit and \(4G/F\)
is a signed square root. Conversely a signed root
\(W\) permits the equal answer \(F=4/W\) regardless
of the cubic. At a split good local input, one may
choose any cubic root giving \(G\ne0\) and set
\(F=4G/W\). Indeed the three simple cubic roots
give distinct \(Q-1=12xU/(27m)\), and at most one
has \(Q=0\). The simple roots lift and CRT combines
them with the same global sign. For the true
prime solver the [minority argument](cubic_quartic.md)
already handles \(C=-8\).

The two verifiers agreed on all 481,460 pairs of
answers and signs across the ten available moduli.
Only \(N=7\) lacked an eligible field. There were 5,094 mixed
and 2,554 equal replies, including alternative answers
to the same input. All 24 regular prime twists with
\(C=-8\) produced nonzero scalars. The independent
integer calculation used twice each binomial
coefficient, since the individual rational factors
can have denominator two. The power implementation
sets \(U=J+2\) in \(J(J+3)^2=27C/64\), giving
\(U^3-3U=2+27C/64\). Taking the multiplication
trace of \((U-2)^{(N-3)/4}\) and dividing by
\(2(-3)^{(N-3)/4}\) works also on the composite
controls. All 367 regular composite attempts on
55, 175 and 247 failed this actual proposal.

### Joint stopping cost

For each independent twist, the local quadratic
sign of \(C\) is a fixed sign times that of
\(1+3t^2\). With \(z=1+(-3/p)\) zeros, the two
counts for the latter are
\((p-z\mp(3/p))/2\), by the quadratic character
sum or by counting the factorizations of a
difference of squares. At a \(1\bmod4\) factor
a square is required. With only \(3\bmod4\)
factors, the signs on any two must agree.
Condition on one and bound the required sign
at the other. In both cases a necessary event
has probability at most \(s=(1+1/B)/2\). This
holds for every fixed bank, including failures
of the unit guards. The cubic label is unchanged
by each cubed twist. Completion of a challenge
also requires the [pivot line](cubic_moment.md),
with ideal probability \(u=1/3\).

For a cap \(b\), let \(H_b\) be the number of
draws until the first failure of independent
Bernoulli \(s\) trials or the cap. Write
\(\mu_b=\sum_{i=0}^{b-1}s^i\) and
\(\nu_b=\sum_{i=0}^{b-1}(2i+1)s^i\).
The cost of the remaining challenges is dominated
by \(V=1+S_1(H_{b-1}+L V')\), where \(S_1\) is
the first signed event and \(L\) the cubic line.
A later attempt requires all earlier signed
events, and advancing requires at least the
first signed event and the line. Thus, backwards
from zero,
\[
 \mu=\mu_b+su\mu',\qquad
 \nu=\nu_b+2u(\mu_b-1+s)\mu'+su\nu'.
\]
Here the envelope permits taking all retries even
if it also advances. For each trial pad a necessary
event of probability \(a\le s\) on its complement
by an independent coin of probability \((s-a)/(1-a)\).
This is for the analysis alone. Under pairwise CRT
the padded trials are now independent across trials
and the two positions conditional on the bank,
with a law independent of that bank. Apply the
Hecke GRH error only to the projected line labels.

With \(J\) challenges, \(T=\sum b_j\) and
\(\Delta=J10^{-16}+T2^{-128}\), any composite
pass costs at most \(S((su)^J+\Delta)\). On a
prime at most eight \(t\)'s are singular and
at most \((p-7)/4\) give equal signs. Thus
\(R=\prod_j(1-4^{-b_j}-b_j2^{-128})\)
lower-bounds retention in the uniform model.
Stop the success analysis at the first two primes.
With the earlier supply estimates \(P_1,P_2\),
their contribution is at least
\(P_1R+P_2R(1-R)\) before charging the pairwise
word error. The common bank does not reduce this
lower bound since it holds conditional on each
good bank. Count a miss on both of the first two
primes as a failure. On the success event charge
selection at up to two primes and proof and replay
only for the first survivor.

## A single sixth-power certificate

Take \(s_0=\sqrt{-3}\), conjugation denoted by a
bar, and the first [certified pivot](cubic_moment.md)
\(P\) with nonzero global cubic label. Write
\(g=P/\bar P\), \(z=A/\bar A\).
The agent proposed asking for **one** norm-one
\(W\) and a common pair \(j\in\{0,1,-1\}\),
\(\sigma=\pm1\) such that
\[
                       W^6=\sigma z g^j.
\]
At a prime \(p\) the norm-one torus is cyclic
of order \(H_p=p-(-3/p)\), divisible by six at
every \(p>3\), split or inert. At a target prime
\(H_p=p-1\) has exactly one factor two. Hence
\(-1\) supplies the missing quadratic class and
the pivot supplies all three cubic classes.
For \(A=1+ts_0\), nonsingular \(t\)'s cover
the torus except \(-1\), once each. At any two
distinct factors \(p,q\), each of six common
choices permits at most \((H_p/6)(H_q/6)\)
pairs. Thus raw uniform survival is at most
\((1+1/B)^2/6\), without a squarefree or
character-distribution assumption. The inequality
uses only reduction modulo the primes. Conversely
every local solution lifts at powers since the
sixth-power map has invertible differential there.

For \(P_j=1,P,\bar P\) according to \(j=0,1,-1\),
set \(D=AP_j\). Parameterize
\(W=(1+ws_0)/(1-ws_0)\). At most one of six roots
is omitted locally. Write \(R+s_0 I=(1+ws_0)^6
\bar P_j\). Check \(I-tR=0\) for plus or
\(R+3tI=0\) for minus, using five long products
before the norm guard. A pole of \(w\) cannot
pass on a unit input since only one of its two
split components vanishes. Even omitting the
input gcd and allowing every singular site to
pass locally costs at most \((1+11/B)^2/6\):
at a split prime add two to \((p-1)/6\).

The [torus census](signed_torus.py) compared all
494,658 choices to independent local group powers.
All 39,325 regular prime inputs passed. Among 44
composites 5,772 of 43,118 regular inputs passed.
There were 5,536 singular inputs in total and one
unavailable pivot at 343. The largest raw fractions
were \(109/655\) for squarefree and \(13/79\)
at 1975 for repeated factors. All 1,292,214 direct
Cayley checks through 255 agreed, including poles.
The agent used a different pivot rule and checked
the same number of cleared congruences independently.
At 847 both pivots gave 99 of 605 valid arguments.
At 1519 the counts were 161 and 175 of 1,015.
The omitted torus point makes these counts sensitive
to the pivot.

### Trace and short inputs

For \(2D=x+ys_0\), \(m=D\bar D\), the unique
possible \(j\) zeroes the global cubic symbol.
The quadratic character of \(D/\bar D\) is
\((m/p)\) locally, since it is a square exactly
when \(D\) can be divided by a scalar of norm \(m\)
to give a norm-one element. For the negative
choice use \(s_0 D\), of norm \(3m\). Since
\((3/N)=-1\), any successful choice must have
\(\sigma=(m/N)\), including on composites.

One scalar \(u=W+W^{-1}\) verifies the whole
claim on unit \(6mxy\) by three products and
short-coefficient arithmetic:
\[
 m(u^3-3u)^2 =
 \begin{cases}x^2 & \sigma=+1,\\3y^2 & \sigma=-1.\end{cases}
\]
Indeed this says \(\operatorname{Tr}(W^6)=
Z+Z^{-1}\) with \(Z=\sigma D/\bar D\).
For the converse put \(J=u^5-4u^3+3u\),
\(K=u^4-3u^2+1\). The recurrence modulo
\(W^2-uW+1\) gives \(W^6=JW-K\), hence
\(J^2(u^2-4)=(Z-Z^{-1})^2\), a unit.
Thus \(W=(Z+K)/J\) has trace \(u\) and norm
one, and recovers the desired value. On the small
grid all 6,828 regular trace cases agreed. There
were 89 spurious successes without the unit guard,
starting at \(N=7,D=1,\sigma=-1\), where \(u=0\)
would allow a sixth power of \(-1\) in a group
of order six.

Use [weighted split ideals](cubic_moment.md) of
prime norm \(163<\ell<2^{192}\). Omitting smaller
norms costs less than \(2^{-300}\) in mass by
\(w(\ell/X)\le\ell/X\). The fresh ideal has
valuation one in \(D/\bar D\), so \(xy\ne0\)
over the integers and all short coefficients
are below the target primes. For each of four
local primes on two composite positions, use
the pair of quadratic and cubic labels. The
quadratic label is the norm character and the
cubic one is the previous ray character. Each
is nontrivial by the local cyclic torus and
surjectivity from units. Coprime orders and CRT
make every nonconstant Fourier term nonprincipal.
The same conductor and Hecke GRH calculation with
\(6^4\) terms gives total variation less than
\(5.03\cdot10^{-17}\), rounded up to \(10^{-16}\).
At two factors at most six of 36 joint labels
are soluble. This prices short trials at \(1/6\)
before the distribution error.

**What remains expensive.** The short trace
polynomial is irreducible over the rationals.
Over the Eisenstein field \(X^6-Z\) is Eisenstein
at the fresh prime ideal, and the inverse formula
recovers its root from the trace. For a full
witness \((a+bs_0)/c\) with unit denominator,
norm one turns the relation into a cubic:
write \(R=a^3-9ab^2,\ I=3a^2b-3b^3\).
Then \(xI-yR=0\) for plus or \(xR+3yI=0\)
for minus modulo \(N\). Neither vanishes over
the integers for a nonzero pair, by the same
valuation argument. Consequently
\(2\sqrt{208m}\max(|a|,|b|)^3\ge N\).
A full witness needs large numerators even with
an unrestricted common denominator. For a fresh
uniform \(t\), any single rational branch of
degree \(d\) in \(t\) for \(w\) works on at most
\(6d+1\) regular sites per choice. Composing a
sixth power with a rational map has degree a
multiple of six and cannot equal a Möbius map.

The slow control sets \(N-1=Lm_0\) with
\(L=2\cdot3^{v_3(N-1)}\), \(e=6^{-1}\bmod m_0\).
For \(b=g,z\), compute \(b^e\) and
\(E_b=(b^e)^6/b\). At a prime \(E_g\) generates
the full ternary part since \((6e-1)/m_0\) is a
unit modulo six. Thus \(-E_g^2\) generates the
order-\(L\) subgroup. Use discrete logs there to
choose \(j,\sigma\) making the combined error
log divisible by six, then subtract one sixth
of that log from the proposed root. Only the tiny
controls tabulate this subgroup. The established
\(v_3(N-1)\le18\) still leaves \(e\) with at
least 332,192,774 bits on TF28. The pivot also
takes a long power per position. The bound for
rational branches does not settle the short
fixed-input case.

## Conditional budgets and measurements

[Exact price calculations](signed_price.py) use
\(P_1=0.68836144377,\ P_2=0.32501851512\) from
the existing joint moment model. The total cost
envelope has a variance bound
\[
 S(\nu-\mu^2+T^2\Delta)+3S^2T^2\Delta .
\]
The first term uses the square centered at the
ideal mean, the second the pairwise change in the
cross moment and both means. Apply Cantelli at
\(S(c-\mu-T\Delta)-rT\), where \(c\) is the cap
per position and \(r=1\) or 2 prime positions are
reserved. For simple stopping, use the geometric
moments above. A full shared word has
\(2(n+28)+128\) bits and costs 83,048,225 bytes
padded. Each draw has pairwise deviation below
\(2^{-128}\) by CRT. Charge all selection, gcds,
words, transfers, inference, verification, failures
and retries inside the caps. Reserve 76 days,
two 25.72159-day paths and an illustrative 1 ms
per position for fixed lookups. The remaining
budget is 2.644585 seconds per position.

* Signed squares or fourth powers, 32 rounds,
  cap 2.009, allow 1.31637 seconds per attempt
  at 68.3381% conditional probability. Short
  square probes give 68.3381% under Dirichlet GRH.
  The 16-round fourth-power variant with the
  [extra square-divisibility model](eta.md)
  charges 0.00771516 risk, giving 67.8226% at
  1.96916 seconds. Actual Euler powers permit
  68.5941% at the latter price.
* The joint certificate at the previous increasing
  caps has 64.5399% prime retention and a mean
  envelope of 1.30152 attempts. A cap of 1.312
  permits 2.01569 seconds at 51.7858% conditional
  probability. Eight attempts throughout give
  68.3257% at 1.10145 seconds. A prefix \(1,2,2,2\)
  then eight through round 13 gives 50.0712% at
  2.01723 seconds and uses 6,560,809,775 bytes.
* Thirteen full torus draws need 1,079,626,925
  bytes. The cap of 1.21 costs 0.00030904
  overrun risk, and any false pass costs at most
  0.00059464. The conditional estimate is 68.7458%
  at 2.18561 seconds per attempt, leaving 2.15216
  after five products. At twice and three times
  the historical rate per product the corresponding
  net budgets are 1.64573 and 1.13931 seconds.
  The short ideal trace allows 2.18742 seconds
  at 68.7385%, with 2.16735 after three products.
  These are required speeds. A common 100% rate
  half-width already drops the two-point mixture
  to 45.1441% before any selection losses.

Reproduce on the reused 25 TF64 controls with
Python 3.14.6 and NumPy on Apple M4:

~~~sh
/usr/bin/time -l nice -n 15 python3 -B signed_root.py
/usr/bin/time -l nice -n 15 python3 -B signed_torus.py
/usr/bin/time -l nice -n 15 python3 -B signed_price.py
~~~

Uniform and TF997 took 0.469 and 0.561 ms through
proof and independent replay. The complete signed
powers for \(r=1,2,n-1\) took 0.777, 2.781 and
0.805 ms before 0.048 ms shared setup. All 19
primes passed each method. The half-length
exponents kept zero, zero and one prime, the last
only at \(k=1\). The two twisted schedules kept
14 and 18 primes and took 122.47 and 85.49 ms
before 340.78 ms setup. The increasing cap ran
out five times. With eight retries the prime 127
had a singular twist. The full torus control
kept 18, missing 1663 at a pole, in 4.35 ms
before 0.146 ms setup. Short inputs gave 114
positive and 133 negative traces, keeping all 19
in 45.43 ms before 386.90 ms bank preparation.
Every method with a certificate rejected all six
composites. Timings vary with system load. All
counts are paired diagnostics on reused labels,
with no inference of target enrichment.

The direct 50% estimate remains 4,617,173 tests
plus one replay or **325,150 T4-years**. A single
102.8863-day normalized quartic evaluation per
such position would already take 1,300,599
T4-years before retries and other selection work.
This latter figure only prices one evaluation
per position. The short torus test reduces the
verification cost but still lacks a fast solver.
