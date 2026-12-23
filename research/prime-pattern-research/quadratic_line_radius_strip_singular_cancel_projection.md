# How small can the combined answer be?

## Protocol · 2026-12-19

Hold the [iid two-start geometry](quadratic_line_radius_strip_singular_homogeneous_iid.md)
fixed at \(n=2^{22}\) per arm. Permit one deterministic
proof attempt and its independent replay. Try a lower
rank binary projection of the original 48-bit word.
Compare a new geometric weight on 46 bits and an
alternative that recovers one true address on every
support of size one or two. Require a conditional floor
above half after all failures and false marks. Measure
output size separately from the recurrence needed to
acquire a scalar coefficient.

* For a uniform one- or two-dimensional projection
  kernel, prefer a singleton, then a within-arm pair,
  then a cross-arm pair. Break ties uniformly. Use
  the original marginal and pair bounds, with no
  assumption that different prime positions are
  exchangeable. Check the weighted tangent against
  direct iid probabilities for all count laws on
  zero through five with denominator 12 and mean at
  most .57. Compare the weighted bound to uniform
  tie-breaking without the arm preference.
* In the circle of order \(2^{23}+1\), predict a
  singleton ambiguity only for cubic companion pairs.
  Check its exact effect on the prime credit. Test a
  translated tag set including zero, and the cost of
  its extra term. Seek an impossibility bound for
  universal 45-bit additive recovery and for 44-bit
  linear projections of the original answer using
  the same conditional moment information.
* On the toy circles with \(2^3,2^5\) slots and fresh
  \(2^7\), test all singleton and pair sums against
  both new policies. On the 8-bit original field
  exhaust kernels of dimension one and two with
  eight slots. Verify both direct field recurrence
  and the scalar Hankel rank at production degree
  and the degree-46 tag endpoints. Use one low-priority
  thread, small integers and no production label.

Before the first run, also search reciprocal degree-46
polynomials of weight five, then seven if necessary,
for an exact-order circle generator. Split its polynomial
into even and odd powers to inject both inputs sparsely
in a single binary shift recurrence. Compare against
the fixed old generator in its own power basis, count
tap costs separately from bit acquisition, and test
the scaled recurrence with exact Euler rows.

## Result

For \(n=2^{22}\) slots per arm, \(N=2n\), use the
[iid two-start probability bounds](quadratic_line_radius_strip_singular_homogeneous_iid.md)
under Dirichlet GRH. Both starts can coincide. Keep
distinct tags per visit, credit one or two prime visits,
subtract \(Ne\) for any extra composite mark and allow
one proposed address with one proof and its replay.
The following are conditional lower bounds, rounded down.

| Observation | Bits | Floor |
| --- | ---: | ---: |
| Original geometric word | 48 | .542212891676 |
| Random quotient, one kernel bit | 47 | .508324580559 |
| Random quotient, two kernel bits, equal pair priority | 46 | .495542380988 |
| Same quotient, within-arm pairs preferred | 46 | .506524049184 |
| New geometric word | 46 | .542212740958 |
| New tags translated by one | 46 | .542212891676 |

The new geometric word has a single degree-46 shift
recurrence with five polynomial terms. Translation
needs an extra parity term. The two random quotients
still need linear state dimension 48 in the original
streaming model. None of the readouts supplies the
underlying Euler bits.

## A five-term binary recurrence

Use the irreducible polynomial and element
\[
     P(X)=X^{46}+X^{43}+X^{23}+X^3+1,\qquad
     \beta=X\bmod P .
\]
The [replay](quadratic_line_radius_strip_singular_cancel_projection.py)
checks the full Frobenius identity, both proper Rabin
gcd tests at 2 and 23, and exact order
\(L=2^{23}+1=3\cdot2796203\) by testing the two prime
divisors. Use \(\beta\) in place of the original
\(\alpha\) at exactly the same numerator offsets and
geometric stride. In particular define the two input
streams \(a_i,b_i\) as the Euler marks in increasing
slot order in arms zero and one. The word is
\[
 W=\sum_{i=0}^{n-1}\beta^{n-1-i}(a_i+\beta^n b_i).
\]
Write \(P(X)=E_0(X)^2+X E_1(X)^2\) with
\[
       E_0=1+X^{23},\qquad E_1=X+X^{11}+X^{21}.
\]
The order gives \(\beta^{2n}=\beta^{-1}\), so
\(\beta^n=E_1(\beta)/E_0(\beta)\) by injectivity of
squaring. Starting from zero, update
\[
   w\gets \beta w + E_0(\beta)a_i+E_1(\beta)b_i .
\]
The terminal state is \(E_0(\beta)W\) and a single
fixed linear transformation recovers \(W\). In this
power basis, shift left one bit, keeping 46 bits.
Let \(c\) be the old high bit. XOR \(c\) at 43 and 3,
\(c+a_i\) at 23 and 0, and \(b_i\) at 21, 11 and 1.
This takes seven binary XORs per step with free wiring
and fan-out, since bit zero starts empty. The literal
shift feedback of the fixed old generator in its own
power basis has 16 lower taps before input injection.
These are circuit counts for the chosen bases.

There is also a scalar coefficient formula. Put
\(t=q^M\) and let \(\lambda\) select the coefficient
of \(\beta^{45}\). The scalar sequence
\(\lambda(\beta^j)\) begins with 45 zeros and one,
then obeys the reciprocal recurrence \(P\). For
\(0\le k\le45\) this gives
\(\lambda(\beta^k/(1+\beta t))=t^{45-k}/P(t)\).
With the original Euler product \(E(q)\) and endpoints,
\[
 \lambda(E_0(\beta)W) =
 [q^{A_*}] E(q)^7
 \frac{q^{A_*-A_0}(t^{45}+t^{22})
       +q^{A_*-A_1}(t^{44}+t^{34}+t^{24})}
      {1+t^3+t^{23}+t^{43}+t^{46}} .
\]
The other linear functionals still have to be supplied
to recover the complete state. Multiplying each injection
by a power of \(\beta\) and reducing it modulo \(P\)
gives analogous numerators for a basis of functionals.

### Exactly which pairs are lost?

The tags are the circle elements \(\beta^j,\ 0\le j<N\),
leaving out \(\beta^N\). For any distinct pair \(u,v\),
its sum \(w\ne0\) determines \(uv=w/\bar w\) by the
[norm-one identity](quadratic_line_radius_code.md).
Consequently the unordered pair is unique. The sum is
on the circle precisely when \(u/v\) is a nontrivial
cube root of unity. Each coset of the order-three
subgroup is a triple summing to zero. One coset loses
a member and the others give exactly \(L-3=N-2\)
pairs that collide with active singletons.

Prefer the singleton in those cases. If the sum is the
excluded tag, return one of its two cubic companions.
For other pair sums use the original quadratic decoder.
Every exceptional pair has joint prime probability at
most \(h^2+\epsilon\). Within one arm this is the
averaged pair bound. Across arms it follows from
conditional independence given the stride and the
uniform conditional marginals. Subtracting
\((N-2)(h^2+\epsilon)\) costs less than
\(1.51\cdot10^{-7}\) in probability.

### Universal recovery of one address

Replace each tag by \(1+\beta^j\). The answer changes
by the unweighted parity of both rows, an additional
term with denominator \(1+q^M\). For a zero result
choose the address tagged by zero. Otherwise recover
the unique **ordinary** pair summing to the word,
including the cubic case, and choose a member different
from 1. A singleton at \(\beta^j\ne1\) gives the
ordinary pair \(\{1,\beta^j\}\). A pair gives its own
ordinary sum. Thus on every nonempty support through
size two, the chosen address belongs to that support.
On a truly empty row the zero guess can cost a proof
attempt, already included in the worst-case budget.
One cannot in general distinguish a singleton from a
pair containing the zero-tagged address.

For \(N=2^{23}\), **46 bits are minimal** for this
universal one-address task with additive binary tags.
Distinct singletons need distinct tags. Equal sums of
two distinct pairs would then imply disjoint pairs
with no common correct address. All pair sums must
therefore be distinct. A triple of distinct tags sums
outside the tag set, and triples with the same sum
are disjoint. Thus \(d\) bits require
\[
        \binom N3\le (2^d-N)\lfloor N/3\rfloor .
\]
At \(d=45\) the right side is \(N(N-2)^2/6\) since
\(N=2\bmod3\), strictly too small.

## Projecting the original word

Sample a uniform binary subspace of dimension one or
two in the original 48-bit space, independently of the
draw and its labels. Output the coset of the original
word in quotient coordinates. Try all two or four lifts,
keeping only singleton or pair supports on the active
tags, and use a single decision across the list.
For a fixed pair of distinct words the probability
of identification is \((2^k-1)/(2^{48}-1)\) at kernel
dimension \(k\), by symmetry. For \(k=1\), break a
tie uniformly. Every credited support loses probability
at most \((N+\binom N2-1)/(2(2^{48}-1))\). Apply this
loss to the original prime floor before composite debit.

For \(k=2\) prioritize a singleton, then a within-arm
pair, then a cross-arm pair. Break ties uniformly
within a class. Any singleton collision costs at most
\(3N/(2^{48}-1)\) overall, charged separately.
Each equal-priority competitor costs at most one half
its collision probability, since \(j/(1+j)\le j/2\)
for \(j\) other equal-priority choices. There are
\(n(n-1)\) within-arm and \(n^2\) cross-arm pairs.
Thus conditional on any fixed true pair, its additional
loss is bounded by
\[
    d=\tfrac3{32}\ \text{within an arm},\qquad
    w=\tfrac9{32}\ \text{across arms}.
\]
For example the latter uses
\(3(n(n-1)+n^2/2)/(2^{48}-1)\). Giving both pair types
equal priority instead gives \(d=w=3/16\). The bounds
hold for arbitrary locations of the true support.

### Weighting the iid probability

Use the [conditional notation](quadratic_line_radius_strip_singular_homogeneous_iid.md)
\(l=n\ell,\ H=nh,\ c=\binom n2(h^2+\epsilon)\).
At fixed stride let \(x\) be the arm mean, \(p_j\)
the count probabilities, \(z=p_0\),
\(a=p_2+\sum_{j\ge3}jp_j\), \(t=\sum_{j\ge3}jp_j/3\).
Then \(l\le x\le H,\ 0\le a\le x,\ \mathbb E a\le c\)
and \(z\ge1-x+a-t,\ p_1=x-2a+3t,\ p_2=a-3t\).
Before subtracting the singleton and composite debits,
the weighted expression is
\[
 \begin{aligned}
 2z(p_1+(1-d)p_2)+(1-w)p_1^2
 &\ge 2x-(1+w)x^2+[-2(1+d)+(2d+4w)x]a\\
 &\quad + A a^2 + B t + C t^2 ,\\
 A&=2-2d-4w,\qquad C=9-6d-9w,\\
 B&=6d+(4-6d-6w)x-(10-8d-12w)a .
 \end{aligned}
\]
For the arm-aware policy put \(y=.12\), and for the
equal-pair comparison put \(y=c\). In both cases
\(A>0,\ AC\ge4,\ B+4(a-y)\ge0\) throughout the
trapezoid \(l\le x\le H,\ 0\le a\le x\), by checking
the four vertices for the linear expression. Hence
\(A(a-y)^2+Bt+Ct^2\ge0\). The constant-in-\(a\) part
is increasing in \(x\), and the slope at \(x=l\)
after taking the tangent is negative. The floor is
therefore
\[
  2l-(1+w)l^2+[-2(1+d)+(2d+4w)l+2Ay]c-Ay^2
              -\frac{3N}{2^{48}-1}-Ne .
\]
The equal-priority comparison falls below half under
this bound. The bound leaves its actual success open.

### A 44-bit limitation using only the given moments

Consider a selector supplied only a linear projection
of the 48-bit support word, the public stride and
independent coins. It can choose one address. The
following admissible **abstract** moment law bounds
what can be guaranteed from these data. At every
stride set \(x=n\ell\) and
\[
   p_2=\binom n2\ell^2,\quad p_1=x-2p_2,\quad
   p_0=1-x+p_2 .
\]
Choose uniform positions given counts and independent
arms. This realizes the conditional marginals and
pair bounds exactly at rate \(\ell\), with no false
marks. A singleton at a particular address has
probability \(s=p_0p_1/n\). Each cross pair has
probability \(p=(p_1/n)^2\), and each within pair has
probability \(p_0\ell^2\ge p\).

For rank \(k\le44\) keep one representative of each
distinct projected tag, discarding \(D\) other tags.
At least \(D\) singleton outcomes lose. Pairs of
representatives with common observed sum are disjoint,
so at most \(2^k\) such pairs can yield a correct
proposal. The lost mass is at least
\[
 Ds+p\left(\binom{N-D}{2}-2^k\right)
       \ge p\left(\binom N2-2^{44}\right)
\]
since \(s>Np\). This holds for every choice of the
projection and of the decoder with all coins fixed.

Even granting credit for larger supports, at a given
observed word and proposed address, a successful
triple leaves a pair with at most \(2^{48-k}\) lifts
of its sum. Each lift determines at most one pair.
For a quadruple, fix the other address in the proposed
arm in at most \(n-1\) ways and apply the same argument.
The full success probability is at most
\[
  2p_0(p_1+p_2)+p_1^2-p\left(\binom N2-2^{44}\right)
     +2^{48}\left((p_1/n)\ell^2+(n-1)\ell^4\right)
        <\boxed{.481634}.
\]
This rules out certifying half from the stated moment
information in this observation model. An input-dependent
selector using further information about primality is
outside the bound. The 45-bit probabilistic case is open.

## Acquisition, controls and price

Any nonzero binary linear functional \(\lambda\) on
the original field gives a scalar weight sequence
\(\lambda(\alpha^j)\) of linear complexity 48.
Indeed \(\alpha\) has degree 48 since its order is
\(2^{24}+1\) and a proper divisor of 48 is at most
24. The Hankel matrix on the first 48 powers is the
matrix of \((u,v)\mapsto\lambda(uv)\) on a basis.
It is nonsingular because multiplication by a nonzero
element is surjective. The same argument gives degree
46 for the new circle. A scalar observation of the
translated sequence with \(\lambda(1)=1\) has the
additional relatively prime factor \(1+X\), hence
degree 47. These are bounds for constant binary linear
state recurrences. They allow other methods of
computing the requested coefficient.

The fixed old generator has minimum polynomial
**0x125820ba08349**, weight 17. The new polynomial
is **0x480000800009**, weight five. A reciprocal
irreducible degree-46 polynomial of weight three would
be \(X^{46}+X^{23}+1\), giving order dividing 69.
Weight five is therefore minimal for the new primitive
circle in a power basis. The scaled input polynomials
are **0x800001** and **0x200802**. The measured scalar
Hankel ranks were 48, 46 and 47, respectively, for the
old, new and translated low coordinate.

For the toy circles, the direct check was over every
unordered pair and every singleton. Positive norm
counts fed the scaled recurrence on three two-arm
draws at each height. The independent comparison
used divisor parity. The toy wheel is through five,
\(m=15\cdot2^a\), first base
\(8m+2^a(2(2^a)^{-1}\bmod15)-1\). The two start
offsets and common stride, in units of \(m\), were
\((0,0,17),(0,2,18),(3,1,20)\). The equal start
checks repeated labels.

| Slots | Pairs | Cubic singleton aliases | Translated wrong addresses | Height | Euler visits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 28 | 6 | 0 | 7 | 24 |
| 32 | 496 | 30 | 0 | 9 | 96 |
| 128 | 8,128 | 126 | 0 | 11 | 384 |

All 45 pair checks on the selected production field
tags passed, including three active cubic collisions.
The scalar recurrence and sparse field updates agreed.
All 29 weighted iid probability laws passed. With
eight slots in the old eight-bit toy field, averaging
over all 255 one-dimensional and 10,795 two-dimensional
kernels verified the priority bounds separately for
every support. At kernel dimension two, the minimum
over supports of the individual success probabilities
was .95947 for singleton, .84931 for within-arm pair
and .70919 for cross-arm pair. Production probabilities
use the combinatorial bounds, independently of these
miniature frequencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cancel_projection.py
~~~

One M4 run took .43 CPU seconds, .53 wall seconds and
34,897,920 bytes peak RSS. No training, accelerator,
cloud or production label. The competing tag schemes
use the same 62,286,625 random input bytes. A random
quotient additionally samples one or two independent
48-bit basis vectors, resampling zero or dependent
choices, and breaks ties over at most four lifts.
Address lookup can check all candidate tags together
in one pass through the powers. Charge these steps,
including the fixed final scaling, to the setup and
lookup reserve.

At seven XORs per pair of already available inputs,
the new streaming step costs 29,360,128 binary XORs
on \(2^{22}\) updates. The [same proof and replay](quadratic_line_radius_strip_singular_homogeneous_margin.md)
cost 84.69–108.65 modeled T4-days. After 75 days for
setup, sampling, validation, certification and retries
and 1 ms per visit, the full coefficient allowance is
**15,660,524–17,730,512 seconds**, including producing
every input. The projected Euler index still exceeds
\(2^{166107699}-1\) at the first slot. The state and
tap reductions have no measured end-to-end speedup.
A useful next test would evaluate a single binary
coefficient of the displayed five-term denominator,
then account for the remaining independent functionals.
