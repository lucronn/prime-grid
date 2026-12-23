# Oriented fourth powers of three consecutive states

## Protocol · December 21, 2026

At an ordinary mixed step the next state is \(z'=3^b z^2\).
Compare the four signed sums \(z_i+\sigma z_{i+1}+\tau z_{i+2}\)
at each of four successive starts in a six-state window.
The [earlier trial](gfn_additive_prefix.md) used a constant,
two separated powers and quadratic signs. Here evaluate
a fourth-power residue symbol in the Gaussian integers at
\(1+iM\) for \(M=B^{E/2},\,N=M^2+1\). The low bit gives
the usual sign. At a prime the orientation sends i to M.
A pilot fixed the codes on ten inputs at E=4 by independent
local Euler powers. Require every code including both zeros,
direct modular powers on every prime, and the Jacobi sign
on every evaluated sum.

* Take \(B=16d\) with d odd, coprime to three and not a
  perfect power. Generate 3,072 ascending survivors beyond
  43,800,000 at E=8 to select a rule. Freeze it on 4,096
  ascending survivors beyond 44,100,000 at E=16. Limit each
  scan to 100,000 consecutive integers. Trial division through
  65,535, then prove primes with the predecessor certificate
  and composites by Euler failure or an independent verdict.
  Preserve later intervals. Use \(H=d^E/\mathrm{rad}(d)\)
  on these reduced inputs. Take six consecutive prefixes
  ending at floor of a quarter or half of the bit length
  of H. Within each window order starts first, then
  \((\sigma,\tau)=(++,+-,-+,--)\).
* Independently for each stage and for quartic codes and
  their low bits, optimize over a choice of two different
  columns and any subset of their joint cells to reject.
  Continue on nonunits of the queried pair. Grant zero cost
  to the symbols and allow a rejected input to save 82%
  and 64% of its initial work at the two stages. For each
  pair add cells in order of increasing prime rate, breaking
  ties by code, and keep the highest ratio of prime recall
  to charged work. Include the empty rejection set. Resolve
  exact ties by first encounter with lexicographic pairs.
  Select on E=8 only. Evaluate only the frozen features on
  E=16. Compare with the sieve alone, the low-bit rule,
  and exact label permutations within d modulo three.
  Also replace rejected frequency by the rejection rate
  among composites to simulate a rare positive.
* Require a gain in both ratios on each sample and an exact
  lower tail at most .05/4 on confirmation. Independently
  replicate any promising result before pricing it. Report
  costs and missed primes even on failure. Conditional
  inference under permutation assumes exchangeability
  within the two groups. No physical screening credit
  solely for these reduced inputs.
* Check algebraically whether the whole vector can obey
  extra constraints. For the 16 signed forms and all 32
  bit words reproduce an independent resultant check in
  every allowable local characteristic. Test the larger
  hypothesis of joint support for all rotations through
  order 8,192, using the variable entry of the
  [prefix theorem](gfn_prefix_relation.md), up to one
  million steps and four million queried character bits.
  Check short gaps, the long preimage count and numerical
  inequalities separately. Quantify the effect of uniform
  fourth-power perturbations on primes and composites
  through 83-bit screening. Distinguish this model from
  the exact starting state. One low-priority thread. No GPU.

### Additional algebra check

An independent symbolic calculation put the largest
normalized coefficient bounds at gaps 1, 2, 3 below
\(2^9,2^{18},2^{33}\). Check the formal resultants by
signed specialization against the integer calculation and
verify the bound for all words. At the full physical
rotation order try to exclude two exact zeros in four
successive starts, and prove that any character relation
requires a complete set of 16 related rotations at its
earliest start. No additional labels or fitting.

## Literal transfer results

The [experiment](gfn_quartic_triples.py) uses Gaussian
division with nearest integer coordinates. For a primary
denominator \(c+di\), its norm n, and an odd primary
numerator of norm m, the supplementary exponents for
\(1+i\) and i are \((c-1-d-d^2)/4\) and \((n-1)/4\).
Rotating the numerator to primary subtracts the latter
exponent per quarter turn. Reciprocity adds two exactly
when \(n=m=5\bmod8\). Return a separate nonunit code.
At a prime the answer j satisfies
\(S^{(N-1)/4}=M^j\bmod N\), because \(i=M\bmod(1+iM)\).
This direct power was used for verification only.
Every positive passed the [predecessor proof](gfn_base_twists.py).
All other labels had Euler failure at base three.

| E | Eligible d considered | Last d | Survivors | Proved primes | Symbols | Nonunits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 14,600 | 43,843,801 | 3,072 | 369 | 98,304 | 0 |
| 16 | 10,956 | 44,132,873 | 4,096 | 241 | 28,672 | 0 |

Each stage tests 120 pairs per representation. For n rows
with P primes, rejecting w including h primes at saving s
has relative yield \(Y=(1-h/P)/(1-sw/n)\). For a fixed
pair, a cell improves Y exactly when its prime rate is
below \(sPY/n\). At the optimum take all cells below
that threshold and optionally ties. This justifies the
sorted search over all subsets. The rare-column sensitivity
replaces \(w/n\) by \((w-h)/(n-P)\).

For orientation, even allowing the shortest mixed width
\(332192804-480-10L\) and the largest total width
333,192,839, reaching the two checkpoints requires over
18% and 36% of the long steps. Mixed steps have the higher
modeled rate. These are favorable step-count allowances
for a screen, with symbol extraction and validation free.

Number columns from zero, start first and signs in protocol
order. The joint code is the first value times the number
of possible values plus the second. The low-bit control
optimizes over its own pairs.

| Stage and symbol | Pair | Rejected codes | Selection lost / discarded | Selection Y | Selection rare |
| --- | --- | --- | ---: | ---: | ---: |
| Quarter, fourth | 12,14 | 10,13,15,8 | 57 / 741 | 1.054003 | 1.066917 |
| Quarter, sign | 6,12 | 0 | 74 / 766 | 1.004933 | 1.011882 |
| Half, fourth | 6,10 | 0 | 7 / 174 | 1.017930 | 1.021418 |
| Half, sign | 0,1 | empty | 0 / 0 | 1 | 1 |

| Frozen rule | Lost / discarded | Recall | Enrichment | Y | Rare | Null 95% lost | Lower tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Quarter, fourth | 54 / 982 | .775934 | 1.020624 | .965802 | .966770 | 45–71 | .308086 |
| Quarter, sign | 59 / 1,001 | .755187 | .999433 | .944450 | .944424 | 46–72 | .549180 |
| Half, fourth | 10 / 238 | .958506 | 1.017636 | .995527 | .996215 | 8–21 | .149351 |
| Half, sign | 0 / 0 | 1 | 1 | 1 | 1 | 0–0 | 1 |

The two quartic screens break even at savings of approximately
**93.46%** and **71.41%** respectively on each rejected
confirmation row. The counts allow losses of at most 47
and eight primes at the granted savings. All rules failed.
An independent replay used direct powers for the individual
prefixes and reproduced the confirmation digest, all 241
proofs and both quartic decisions in each stratum. All
40 small pilot codes matched local prime calculations,
including two nonunits.

Hash each d as eight little-endian bytes, then the label
as a byte, then each exponent plus one as a byte, zero
for a nonunit. Use columns 0 through 15 at both stages
for selection, then 6,12,14 and 0,1,6,10 for confirmation.

~~~text
772000690e458355eef30fe49e90535b44364b6b91081ade48a2e720df090228
2e74f2ff09b71cc77788f2ff8c62747b90dcbc14509e5b6f213d41c863ae9653
~~~

## Exact exclusions for consecutive triples

Use \(L=2^{23}, A=2L, N=1+B^L, 2^{39}<B<2^{40}\)
on the [shift-four grid](gfn_shift_four.md). A rotation
is any power of B modulo N. It has a lift to
\(\mu_A\) under \(\zeta_A\mapsto B\). For two successive
bits r,s the normalized observation is
\[
  f(X)=1+\sigma 3^r X+\tau 3^{2r+s}X^3,
  \qquad \sigma,\tau\in\mu_A,\qquad X=z_i .
\]
The omitted factor \(z_i\) is a unit. At distance d the
new variable is \(Y=3^h X^t,\ t=2^d\), where h is the
actual d-bit word starting with those bits.

**Separation in characteristic zero.** Over any dyadic
rotation field each cubic is irreducible by reduction
at the prime above two to \(1+X+X^3\) over the binary
field. The leading coefficient is a unit there. Distinct
normalized cubics at one start have no common root.
For a root x in its cubic extension the three elementary
symmetric functions begin at \(S=0\) with P and D
units above two. On squaring they become
\[
                 S^2-2P,\quad P^2-2SD,\quad D^2 .
\]
P and D stay units. From the first step on S is twice a
unit, also after multiplication of all roots by a power
of three. Thus \(3^h x^t\) has nonzero trace for every
positive d and cannot have another of these irreducible
trace-zero cubics as minimal polynomial.

**All physical rotations and exact zeros.** If two
polynomials vanish at the same input modulo N their
resultant maps to zero. N then divides the integer norm
of that resultant, since the product of the conjugates
also maps to zero. Powers of three can be removed since
\(3\nmid N\). The same-start resultant at each embedding
has magnitude at most \(739^3<2^{29}\) by Hadamard.
The discriminant has magnitude at most 22,599. The
rotation field has degree L. For gaps one through three
the [checker](gfn_triple_bounds.py) expands
\[
 \operatorname{Res}_X(1+aX+bX^3,\ 1+uX^t+vX^{3t}).
\]
Assign powers of three to \(a,b,u,v\) with exponents
\(r,2r+s,h+r',3h+2r'+s'\), respectively, using the
later bits \(r',s'\). Remove the least common power
over the monomials. Sum their absolute coefficient
bounds at each embedding, maximizing over bit words.

| Gap | Monomials | Maximum normalized bound |
| ---: | ---: | ---: |
| 1 | 15 | 400 |
| 2 | 21 | 143,260 |
| 3 | 37 | 7,691,389,192 |

Every bound is below \(2^{39}\). Nonzero norms therefore
have magnitude below N. **At most one of all four starts
and all \(A^2\) normalized rotations can vanish modulo N**
in a six-state window. This applies even to composite N.
A proper common divisor of an observation and N is a
different event. The bound also gives disjoint simple
roots over the algebraic closure when N is prime.

### Longer gaps at rotation order 8,192

Restrict the rotations to \(\mu_J,\ J=8192\). For
\(2\le d\le14\) put \(\lambda=h/t\) and
\(m=\min(0,r-\lambda,2r+s-3\lambda)\).
Scale \(X\mapsto3^{-\lambda}X\) and multiply the first
polynomial by \(3^{-m}\). The later polynomial becomes
a cubic in \(X^t\). The new resultant equals the old
one divided by \(3^{9h+3tm}\). This exponent is a
nonnegative integer. Each determinant term loses the
same power by homogeneity, and every scaled coefficient
has nonnegative exponent of three. Thus the division
is integral in the rotation field.

The squared Euclidean norm of the scaled first coefficient
vector is at most \(1+3+\sqrt{27}<37/4\). To see this
take \((2r+s)/4\le\lambda<(2r+s+1)/4\).
For bits 00 the normalized exponents are
\(3\lambda,2\lambda,0\), for 11 they are
\(0,1-\lambda,3-3\lambda\). For 01 and 10 the range
is at most one half. Hadamard bounds the scaled resultant
at every embedding by
\[
 739^{3/2}(37/4)^{3t/2}<2^{15+155t/32}.
\]
The last inequality uses \((37/4)^{48}<2^{155}\).
Multiplying the exponent by \(J/2\) gives less than
\(39L\) throughout the range. The integer tests checked
all 8,064 signed cases through gap six and reproduced
the maxima of 19, 23, 36, 65, 130 and 259 bits after
scaling. An extra factor three failed 3,860 times.

## Joint support at a fixed prime with variable entry

Use the [entry comparison](gfn_prefix_digits.md) at
\(p=N\) prime. Write \(B=2^s d\) here with d odd,
\(F=2^{sL},\, H=d^L/W\) for the retained-side W.
Fix an actual positive strict prefix e of H, its
subsequent bits, and
\[
 G=FW\gcd(e,H),\quad z_0=3^e u^G,\quad
 u\in\mathbb F_p^*,\qquad \log_2(\sqrt p/G)>L-369 .
\]
The last inequality is the existing good-position
bound. It holds for \(\gcd(e,H)<2^{(18.5-s)L}\).
All entries have the prescribed e-th power status and
the same projection under \((p-1)/G\). All \(z_i\)
have their actual dyadic characters through order F.

**Claim.** Through a million ordinary steps, prescribe
up to four million bits in total of dyadic characters
of distinct normalized consecutive triples, with
rotations through order J. Each character has order
dividing F. Every assignment occurs on a nonzero
transcript. At full rotation order A the same holds
whenever the collection has no complete orbit
\[
 (\sigma\eta,\tau\eta^3),\qquad\eta\in\mu_{16}
\]
at any one start. For example, up to 15 observations
per start per fixed \(\tau/\sigma^3\) always qualify.
Merge duplicate observations and consistent lower bits
of the same character first.

**Proof.** In a nonconstant Fourier term, use one common
character order R and reduce exponents modulo R. Take
the earliest start with a nonzero exponent and a root
x of one selected cubic. Compare two lifts at which
that state equals x and \(\omega x\), where \(\omega\)
has order \(2J=2^{14}\). Such lifts exist over the
algebraic closure and are unramified at these nonzero
points since \(p\nmid G2^i\). At this start no other
cubic vanishes at x, and none at \(\omega x\).
Indeed substitution sends its phases to
\(\sigma\omega,\tau\omega^3\) outside the original
set. The same-start resultant bound works even over
the enlarged field. For the next 13 starts the phase
change is by powers of \(\omega^{2^d}\in\mu_J\);
short-gap separation excludes a zero at either point.
From step 14 the states coincide. The two valuations
of the whole product thus differ by the selected
nonzero exponent modulo R, ruling out an R-th power.

For order A take \(\omega\) of order 16 instead.
The next three starts are protected by the full-order
calculation. Equality of valuations modulo R now
requires equal coefficients at every rotation of
the selected cubic by \(\mu_{16}\). A missing member
contradicts that requirement. This proves the second
claim under the stated orbit condition.

An alternative count at order J starts with a root at
the latest selected time. At delay \(15\le d\le24\)
its \(2^d\) predecessors include at most J forbidden
points. Two forbidden predecessors differ by a rotation
of order dividing \(2^d\), and the same-start resultant
forces their ratio into \(\mu_J\). For larger d partition
the predecessors into \(\mu_A\) orbits and use the
independent count of \(3J^2\) possible earlier roots.
Thus the total fraction lost is bounded by
\[
 \sum_{d=15}^{24} J/2^d+14J/A+3J^2/2^{38}
 =.507080078125.
\]
In a small independent test 696 roots across 752
polynomials occupied 125 nonempty fibers under the
\(2E\)-th power, every occupied fiber having size J
in its fixed rotation panel. Tested \((E,B)\) were
\((4,1073742128),(8,1073742272),(16,1073743360)\)
at orders two and four, also eight for E above four.

For b requested bits and n steps the sum of the
degrees before Fourier multiplicities is at most
\(S=3bG2^n\). The multiplicative Weil bound for
each nonconstant term costs at most \(S\sqrt p\)
using distinct roots. Removing zero and every
original observation zero adds at most \(S+1\).
Relative to the main term \(p/2^b\) the error is
below \(2^{-3388212}\) at the stated limits.
The actual search has \(u=1\). This theorem rules
out necessary constraints from the retained projection
and recurrence alone. A law unique to the literal
entry would need additional evidence.

## A conditional limit for randomized entries

For the 16 signed observations with no extra rotations
let q be any prime dividing a physical candidate.
Necessarily \(q=1\bmod 2L\). Check all 32 five-bit
words by restarting at the earlier of two triples.
After stripping twos and threes, the derivative
resultants, same-start resultants and gap 1, 2, 3
resultants have maxima 85, 1, 31, 16,571, 959,655,077.
None of the 285 distinct integers is divisible by
any \(1+2Lk\) through the maximum with \(k>0\).
Thus the normalized factors have disjoint simple
roots even at each separate prime divisor.

For this comparison **randomize the entry** by a
uniform unit raised to the fourth power, preserving
the entering quartic character. Assume all prime
divisors exceed \(2^{83}\). The Gaussian symbol
is a product of local characters at the orientation
given by M, weighted by multiplicities. At least one
multiplicity is odd since \(M^2+1\) is nonsquare.
Use that q. Substitution multiplies the total
degree \(12(1+2+4+8)=180\) by four. Every nontrivial
Fourier coefficient of the 16 quartic codes, conditional
on no zero, has magnitude at most
\[
                (720\sqrt q+721)/(q-721).
\]
This follows from the same simple-root test and Weil
bound. Other prime components are independent under
unit sampling and only translate or mix the codes.
Parseval and Cauchy–Schwarz multiply the bound by at
most \(4^{16/2}/2=2^{15}\) for total variation.
Adding the probability of any zero, bounded by
\(\lfloor333192839/83\rfloor720/(2^{83}-1)\), gives
distance to uniform below \(7.59\cdot10^{-6}\).

For a common decision based on that single vector,
the prime and composite acceptance rates differ by
at most twice this distance. If prime acceptance is
a and total acceptance is b, relative yield
\(a/(1-s+sb)\) is at most \(1/(1-2s\,\mathrm{TV})\)
by \(b\ge a-2\,\mathrm{TV}\) and \(a\le1\). For
\(s=.82\) the upper bound is **1.00001245**. This
calculation concerns the randomized comparison only.
The measured transfer above uses literal three.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quartic_triples.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_triple_bounds.py
~~~

The M4 experiment used 17.99 CPU / 19.24 wall seconds
with peak RSS 81,870,848 bytes. The independent
confirmation used 6.28 CPU / 6.47 wall seconds and
34,881,536 bytes. The first algebra check incorrectly
tested coprimality with composite progression entries.
Small shared factors can occur. Direct divisibility
by each entry gives the required exclusion. All three
algebra runs including that correction used 3.34 CPU
/ 4.43 wall seconds, peak RSS 72,138,752 bytes.
Independent local, gap, fiber and formal checks
used .20, .28, .38 and .28 CPU seconds respectively.
No new GPU or cloud use. Retire the four frozen rules.
The [pooled price](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
retains 1,578,477 initial jobs and 3,144,414 retry starts
at 111,472.349 conditional T4-years for roughly 50% odds.
An open case is the product over a complete 16-element
orbit at full rotation order. It is a cubic in \(X^{16}\)
and can be compared with the state four steps later.
The necessary orbit condition gives no prediction of
whether that product carries a prime-specific constraint.
