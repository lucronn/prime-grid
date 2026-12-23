# Sharing the whole low interval across all candidate slots

## Protocol · 2026-12-20

Try a different sampling law after the
[translation experiment](prime_norm_half_lottery_translate.md).
Take \(H=332192840=2k,\ X=2^H,\ N=2^{k-20},\ G=4N^2\)
and the odd primorial \(W\) through \(2^{25}\).
Use \(d=117521287,\ D=2^d,\ m=2DW,\ q=128NW\).
These depths were chosen by preliminary exponent bounds.
The label stride is \(q(2b+1)\). Then the degree stride
\(F=q(2b+1)/96\) is divisible by the **entire** interval
length and another factor four. Use no auxiliary guards.

* Test the prime-researcher proposal of varying the unit
  residue \(C\bmod q\) while fixing \(D-1\bmod 2D\),
  one at three and two at five. Take \(B=q\lceil
  (9X/2^{37})/q\rceil,\ K=2^{H-\operatorname{bits}(q)-56}\)
  and \(J=K/2^{32}\). Use \(A_i=B+C+q(a+i(2b+1))\)
  with independent uniform \(a<K,b<J\).
  A pointwise prime-count error at \(q\) exceeds the
  main term. Freeze the first label index, keeping the
  common second-label interval of all the \(C\)'s.
  Try Cauchy–Schwarz on the [simultaneous class bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md).
  Require a normalized pair error below \(2^{-222}\).
  Check digit count, fixed-slope prime supply, sampling
  cap, ordinary extra marks, proof distance, proof and
  independent signed replay. Recalculate the conditional
  floors and annual allowances at widths 23, 24 and 25.
* For \(N=16,64,256\), use \(E=3N^2/4+j\) for
  \(j=-3,0,5\), strides \(F=4N f\) with \(f=1,3,5\)
  and four slots. Keep slots below \(N^2\) and test
  the first one even on short panels. Compare every
  exact slot count with positive norms. Verify the
  affine inverse on all four slots even beyond the clip.
  Try a single inverse in the first parameter and a
  reflection to obtain the other branch for free.
  Require at most one possible address across both
  branches per second parameter. Drop the factor
  four, use a wrong reflection at the wrap or omit
  the derivative. Check the two-adic filter separately
  from an actual hit.
* On a miniature sampler use \(N=16,\ D=8,\ W=15,105\)
  and \(K=4,\ J=3\), four slots, \(B=q\).
  Check every unit class, both factorizations of its
  sampling law, every clipped pair window and prime
  count by exact enumeration and an independent prime
  table. Include actual prime pairs and empty windows.
  Check that a single common residue fails to cover
  every class. Test support of the second-label step
  only on gaps covered by these wheels.
* Test the number of pairs left by the common congruence
  modulo \(4NW/3\), using the odd wheel as well as
  the dyadic part. Predict a relative error below
  \(2^{-5000000}\) for each branch via complete sums
  and interval Fourier weights. On odd primes through
  43 from five check every unit norm and all frequencies
  by direct transforms. On \(N=4,8,16\) with odd
  factors \(5,7,35\), take every unit target represented
  by \(0\le E<35\), and check the full-period count,
  primitive and imprimitive estimates, and the clipped
  count by inversion. Require detectable errors if the
  local densities or constant term are discarded.
  Separate the number of survivors from the cost of
  finding them. These small arithmetic panels do not
  fit a prime rate or consume a prediction holdout.

### Reduction before the replay

The prime-researcher audit suggested bounding the
odd transform by Parseval on one coordinate. Keep
the **whole** odd part \(O=W/3\) when reducing the
dyadic conductor to \(l\). Use frequencies modulo
\(h=lO\) and sum one frequency over successive
blocks of length \(O\). Include the zero frequency
on the other axis. Try to avoid both a product
of pointwise estimates and the odd divisor count.
Test the odd row norms on both axes as well as
the pointwise bounds above. For the mixed panels
use CRT to verify the component transforms, and
an independent one-dimensional Fourier inversion
on the sums of the two degrees for both full and
clipped counts. Use each applicable smaller dyadic
conductor in checking the interval weights. For
the short sampler restrict wheel support to the
prescribed gaps 1, 2, 3. Separately remove the
factor four in the reflection filter at \(F/N=2\).
Look for two eligible branches before the final
division. One failure rejects the two-part claim.

### Stronger tests following the first run

The one-axis bounds passed. Test a second estimate
using complete Parseval on **both** odd coordinates,
treating the two axes separately. Predict an absolute
error below \(2^{110}\sqrt{4NO}\), independent of
the odd factor count, and a relative error below
\(2^{-10000000}\) here. On the same mixed panels
check the product of interval norms on every pair
of odd-sized frequency blocks, the two-axis complete
energy and the zero-axis correction. Remove the
first block's special bound as a control by using
only the first later block's norm estimate on it.

For fixed \(C\), the survivors of the mixed strip
are independent of **both** long index words.
Test how many nonzero entries remain after XOR by
the exact resulting index \(z\), before choosing
the progression. Aim for at least \(K/2^{24}\)
entries except on probability \(2^{-600}\) over
the class draw, using a common interval of length
\(qK\) and a second application of the simultaneous
prime estimate. Check all clipped index entries
and the merged parities on miniature intervals
\(N=64,256,\ O=1,5,7\) with the first four unit
origins at or above \(N^2/2\), stop strictly below
\(N^2\) and compare every prime position. Include
a genuine cancellation between representations.

## Result

One low inverse and **at most one integer division per
second parameter** suffice for the entire \(2^{25}\)-slot
row, including both parity branches. The calculation
uses one centered interval of length \(N=2^{166096400}\).
It can discard most inputs using a congruence common
to every slot. Even this congruence leaves more than
\(2^{117522230}\) points per branch at every draw.
Under Dirichlet GRH, the exact index table after parity
cancellation contains at least \(2^{117522190}\) ones
except on a fraction below \(2^{-649}\) of the accepted
classes. The improvement is in sharing the work across
slots. Summing the selected entries implicitly remains
the missing operation.

### Changing the sampler

Write \(s=k-20,\ O=W/3,\ T=4NO\) and \(q=96T=128NW\).
Write \(w_W=\operatorname{bits}(W)\). The odd primorial
contains three once. Use the protocol's \(d,D,m,K,J,B\).
The independent inputs are a uniform accepted \(C\),
a uniform \(0\le a<K\) and a uniform \(0\le b<J\).
For \(i=0,\dots,n-1,\ n\le2^{25}\) the degrees are
\[
  E_C=(B+C-31)/96,\quad z_i=a+i(2b+1),\quad
  E_i=E_C+Tz_i=E+iF,\qquad F=T(2b+1).
\]
Every \(A_i=96E_i+31\) is a wheel unit, equals
\(31\bmod96\) and has exact two-part \(D\) in \(A_i+1\).
The labels strictly increase. Since
\(X/2^{57}\le qK<X/2^{56}\) and \(2nJ\le K/64\),
the full row lies between \(9X/2^{37}\) and
\(9X/2^{37}+2qK\). The [digit comparison](prime_norm_half_lottery_linear.md)
therefore applies. In particular
\(.749N^2<E_i<N^2\), and all labels have exactly
100 million decimal digits. These bounds include
the endpoints used below, with room for \(2nq\).

There are \(P=\varphi(q)/(8D)>q/(256D)\) legal
values of \(C\). Indeed \(\varphi(2D)=D\) and
fixing the two units at three and five costs
another factor eight. Sample the unique \(C_*\)
in \([0,30D)\) satisfying the three fixed residues.
Write
\[
 C=C_*+30D r+m t,\quad 0\le r<W/15,\quad
       0\le t<q/m=2^{s+6-d}.
\]
Reject nonunits of \(C_*+30Dr\) at \(W/15\).
Propose \(r\) from its shortest binary range, also
rejecting values above the last valid index. By the
[free-unit calculation](prime_norm_split.md) success
per proposal exceeds \(15/248\). Cap at 1,024 proposals,
charging less than \(2^{-89}\). The other words are
sampled once. For each accepted \(r\), combining \(t\)
and \(a\) gives one uniform index of length
\[
 K'=Kq/m=2^{H-d-w_W-57}\ge2^{166097333}.
\]
This recovers a full progression at step \(m\) for
each fixed \(b,i,r\). The pair calculation needs
the full freedom in \(C\).

### Why the large stride preserves the pair estimate

Put \(V=\varphi(q)/q=\varphi(m)/m\).
Use the TF25 product bounds
\(.03240017066179<V<.03240017180909\) and
the [one-level constants](prime_norm_half_lottery_linear.md)
\(u,v_0,C_2,\epsilon,L=2^{21}\). A single position
has prime probability between \(u/L\) and \(v_0/L\)
under Dirichlet GRH at every fixed \(b,r\). Indeed
the individual interval error at step \(m\) is below
\(2^{k+29}/K'<2^{-880}\) in probability. The ordinary
mark on a composite requires \(pf^2,\ f>2^{25}\).
For \(f\le2^{128}\) divide the interval by \(f^2\)
and use the same step with a reduced residue and lower
logarithm \((H-290)\log2\). For the rest count at
most \(K'/f^2+1\) terms for each \(f<2^k\). Thus
the [extra bound](prime_norm_prefix.md) is still
\(\epsilon/L=v_0(H-34)/(L2^{25}(H-290))+2^{-127}\).

The modulus \(q\) itself exceeds \(\sqrt X\).
A prime-researcher supplied the following common
interval argument. For \(i<i'\), freeze
\(z=a+i(2b+1)\) and set \(h=i'-i\).
The allowed \(b\)'s form a consecutive interval,
say \(b_0,\ldots,b_0+M_z-1\) when nonempty.
The first label \(B+qz+C\) is fixed for each \(C\).
All second labels for a given \(C\) are precisely
the terms of a single class modulo \(Q=2hq\) on
\[
 (U,U+QM_z],\quad U=B+q(z+h(2b_0+1)),\quad
         \text{class } U+C\bmod Q .
\]
The interval is common to all \(C\). These classes
are distinct units, since every prime of \(h<2^{25}\)
already divides \(q\). Also \(Q/\varphi(Q)=1/V\).

By the [simultaneous prime bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
the vector of log-weighted prime errors over all
classes of this interval has Euclidean norm below
\(2^{105}\sqrt X\). Its proof applies with
\(K_{\rm log}=166096420\) in place of 166490646.
Both endpoints exceed \(X/2^{35}\), \(Q<X\),
and the bounds \(2^{30}(1+j/K_{\rm log})\) for
the logarithms and \(2(K_{\rm log}+1)+4\) for
the dyadic sum remain valid. This is a statement
about an entire vector on **one** common interval.

Divide by \((H-34)\log2\) to upper-bound the
unweighted count. For the main term multiply
\(M_z/[V(H-34)\log2]\) by the first prime flag
and sum. Regrouping by slope gives at most
\((v_0/L)^2\) after normalization. Cauchy–Schwarz
bounds the weighted error against the first flags
by \(2^{105}\sqrt{XP}\) per \(z\). There are
fewer than \(2K\) such \(z\). Even dropping the
log denominator, the probability error is below
\[
 \frac{2^{106}\sqrt X}{J\sqrt P}
       <2^{199}\sqrt{qD/X}<2^{-292}
\]
by \(J\ge X/(2^{89}q)\) and
\(\operatorname{bits}(q)\le214670570\).
This fits \(C_2/L^2=(v_0/L)^2+2^{-222}\).
No independent prime flags are needed. The pair
upper holds on averaging the class and slope.

The [certificate distance](prime_cube_certificate.md)
condition uses \((A_i+1)/D\) modulo \(D\), uniform
on odd classes at fixed \(b,r\) because \(K'\)
is a multiple of \(D\) and \(m/D=2W\).
Reject distances below \(2^{H-2d}\) from \(D\mathbb Z\)
for the proposed label. The union loss is below
\(2^{H-3d+26}<2^{-60}\). There are more than
\(2^{k+888}\) proof-eligible prime anchors per slot
at each fixed \(b,r\), using \(K'\ge2^{k+913}\)
and \(u>1/4\). This counts distinct anchors within
one such progression.

### One reflection for both branches

Let \(I=[-N/2,N/2)\cap\mathbb Z\),
\(a_\epsilon(v)=6v^2+(6\epsilon-1)v+\epsilon\)
and \(b_*(t)=8t^2+3t\), using a subscript to
distinguish the polynomial from the slope word.
As in the [signed count](prime_norm_half_lottery_pull.md),
each positive representation of the norm occurs once.
Outside either interval the corresponding degree
exceeds the core. Inside, \(0\le a_\epsilon+b_*<
3.501N^2<G\). No cyclic alias can contribute.

At fixed \(v,\epsilon\) the full inverse
\(\tau=b_*^{-1}(E-a_\epsilon(v))\bmod G\)
for the first slot gives the exact inverse for slot
\(i\) by
\[
              \tau_i=\tau+Fi/(16\tau+3)\pmod G .
\]
This follows by substitution since \(G\mid8F^2\).
There is a shorter way to count the hits. For each
\(t\in I\) compute just the centered inverse
\[
 v=a_0^{-1}(E_C-b_*(t))\bmod N,\quad x=12v-1 .
\]
The inverse exists by the odd difference quotient.
For the other branch take
\(v'=(Nc-1)/3-v\), with \(c=1\) if
\((N-1)/3-v<N/2\), and \(c=-2\) otherwise.
Since \(N=1\bmod3\), this centers \(v'\) exactly,
and \(12v'+5=4Nc-x\). Squaring gives
\[
 q_0=(a_0(v)+b_*(t)-E_C)/N,\qquad
 q_1=(a_1(v')+b_*(t)-E_C)/N
                  =q_0+c(2Nc-x)/3 .
\]
Here \(q_0,q_1\) denote signed quotients for the two
branches. Their difference has two-adic valuation
zero or one, so at most one is divisible by four.
For that quotient alone test
\[
             i=\frac{q_\epsilon-4Oa}{4O(2b+1)}
                       \quad\text{integral and }0\le i<n .
\]
One division with remainder suffices. XOR the natural
tag for the address if accepted. Both branch inverses
are unique modulo \(N\), so no occurrence is missed.
The low inverse and branch selection depend just on
\(C,t\). This reflection was supplied independently
by a prime-researcher. Visiting every \(t\) still
requires \(N\) iterations.

### The size of the common congruence

Even before sampling \(a,b\), require
\[
             a_\epsilon(v)+b_*(t)=E_C\bmod T,\qquad
             T=A O,\quad A=4N,\quad O=W/3 .
\]
The following bound applies separately to each branch
and every legal \(C\). Define
\[
  \rho=\prod_{p\mid O}(p-\chi_p(-3)),\qquad
  M_0=\frac{N^2}{T}\frac{\rho}{O}.
\]
Here \(\chi_p\) is the quadratic character modulo \(p\).
The number of pairs in the actual box differs from
\(M_0\) by less than \(2^{110}\sqrt T\).
At an odd prime the invertible change to the signed
norm gives \(4x^2+3y^2=96E_C+31\ne0\bmod p\).
Counting the roots in \(x\) and summing the quadratic
character in \(y\) gives \(p-\chi_p(-3)\). At two the
graph is a permutation. The full count modulo \(T\)
is therefore \(A\rho\), giving the displayed zero
frequency. The wheel bounds imply
\(1/16<3V\le\rho/O\le(3V)^{-1}<16\).

For clarity, use unnormalized discrete Fourier sums
on each axis, and an overall division by \(T^2\).
Group the frequencies by their common dyadic conductor
\(l\mid A\). This means both coordinates are multiples
of \(A/l\), and when \(l>1\) at least one reduced
coordinate is odd. Use frequency indices \(a',b'\)
modulo \(h=lO\). By CRT the magnitude of the complete
graph transform is bounded by
\[
             (4A/\sqrt l)\,|S_O(\alpha a',\alpha b')|
\]
where \(\alpha\) is a unit modulo \(O\) and \(S_O\)
is the unnormalized odd graph transform. The dyadic
bound is trivial through \(l=16\), then follows
from the [complete phase formula](prime_norm_half_uniform.md)
after multiplying the equation by three and using
\(-3v\) or \(3v+1\). Reducing the dyadic conductor
gives the lift factor \(A/l\).
One-axis Parseval bounds the squared norm of each
odd row by \(O\,2^{\omega(O)}\rho\) since each fiber
has at most two choices per odd prime. The stronger
estimate below uses
\(\sum_{a',b'\bmod O}|S_O(a',b')|^2=O^2\rho\).

Let \(I_h(a')\) be the transform of \(N\) consecutive
parameters modulo \(h\). On the nonzero frequencies
use the least signed representatives, splitting
positive and negative indices separately into
successive blocks of length \(O\). Sum the Euclidean
norms of the interval weights over those blocks.
The first on either side has norm at most \(\sqrt{hN}\).
Indeed the entire squared norm off zero is \(r(h-r)\)
for \(r=N\bmod h\), by Parseval on the counts of
interval residues. This works also for \(h<N\).
On the next blocks numbered \(j\ge1\), the geometric
bound \(h/(2|a'|)\) gives norm at most \(h/(2j\sqrt O)\).
The sum of block norms is thus at most
\[
       2\sqrt{hN}+(1+\log h)h/\sqrt O
                         <2^{30}\sqrt{lT}.
\]
Here \(l\le4N,\ h\le T\), and \(\log T<2^{28}\).

On each product of two blocks the odd frequency
indices are distinct in each coordinate. Apply
Cauchy–Schwarz and the complete odd energy, then
sum products of block norms. For both coordinates
nonzero, the contribution per \(l\) is bounded by
\[
 \frac{4A}{\sqrt l\,T^2}\,O\sqrt\rho\,2^{60}lT
            \le 2^{64}\sqrt T .
\]
For either axis use \(|S_O|\le\rho<16O\), the
zero weight \(N\), and the sum of nonzero weights
at most \(h(1+\log h)\). This costs less than
\(2^{36}\sqrt T\) on both axes together, since
\(Nh/(T\sqrt l)=N\sqrt l/A\). The joint zero
was already counted in \(M_0\). There are fewer
than \(2^{28}\) dyadic conductors. These estimates
give the claimed absolute error with slack.
The one-axis estimate also suffices, with an extra
\(2^{\omega(O)/2}\) in the error allowance, by
using the row norm on the first coordinate and the
weight sum \(N+h(1+\log h)\) on the other.

Using \(\operatorname{bits}(T)\le214670565\), the
main term exceeds \(2^{117522231}\), the error is
less than \(2^{107335393}\), and the relative error
is less than \(2^{-10186838}\). This bound on the
common sieve uses no prime-distribution conjecture.

### What survives merging equal indices?

For fixed \(C\), XOR the mixed survivors by their
exact signed index \(z=(a_\epsilon(v)+b_*(t)-E_C)/T\)
across both branches. A prime at \(B+C+qz\) for
\(0\le z<K\) has exactly one positive representation,
so the resulting bit is one. Apply the same simultaneous
estimate on \((B,B+qK]\). A class with less than
half its log-weight main term has absolute error
above \(K/(2V)>K/2\). The probability over legal
\(C\) of such a class is at most
\[
       \frac{2^{212}X}{P K^2}
          <2^{334}qD/X<2^{-649}.
\]
On every other class there are at least
\(K/(2V\log X)>K/2^{24}\ge2^{117522190}\)
distinct prime positions. This lower bound is
conditional on Dirichlet GRH. It also applies to
a list of **all** nonzero entries prepared for that
class. The calculation is before restricting to
the \(n\) indices selected by \(a,b\). It bounds
neither the support on that small progression nor
the cost of evaluating only its answer.

### Cost and checks

With the [natural address tag and decoder](prime_norm_half_lottery_pull.md)
and \(t_*=3,5,10\), debit the probability of false
marks, the distance check, .002002 execution loss and
sampling failure. Under Dirichlet GRH, zero prior
exclusions and the annual price assumptions, use
\[
 \frac{t_*nu/L-n(n-1)C_2/L^2}{\lfloor(t_*+1)^2/4\rfloor}
              -n\epsilon/L-.002002-2^{-60}-2^{-89}.
\]
A single primary and independent signed trace-three
replay each use at most 546,864,323 squares and
761,535,842 linear actions from \(H-d-34\) prefix
bits and \(d-2\) doublings. Use .0066899224 T4
seconds and 0–.001 seconds respectively. The two
uniform words plus rejected and accepted proposals
take at most 135,982,578 bytes in expectation and
6,253,088,461 bytes at the cap. Scaling the prior
16–80 seconds per 41,524,201 bytes to the full cap
gives 2,410–12,048 seconds. Also charge 10,800 setup
seconds, 75 reserve days, and .001 seconds per slot,
bit and visit in a 365-day year.

| Width | Output bits | Conditional floor | Packed seconds left | One visit per bit per slot |
|---:|---:|---:|---:|---:|
| 23 | 70 | .52523208 | 16,176,343–17,709,052 | 15,597,529–17,130,238 |
| 24 | 121 | .68543284 | 16,159,565–17,692,275 | 14,146,300–15,679,009 |
| 25 | 251 | .82291974 | 16,126,011–17,658,721 | 7,737,403–9,270,113 |

The residual budget must pay for constructing the
wheel, testing all proposed residues, finding and
summing the selected entries, field decoding, traffic,
retries and any other costs. The explicit methods
above exceed it. The floor is conditional on a fast
reader. The [direct model](prime_near_precision.md)
still gives 139,017–159,354 years for 50% on one M4
thread and one T4 under its pilot prices and
independent-survivor assumption.

The [replay](prime_norm_half_lottery_whole.py) uses
the [one-thread command](prime_norm_half_mix.md).
It checked 896 classes, 35,840 common windows and
5,997 prime pairs, with 148 empty windows.
All 3,024 reflections, 24,192 affine inverses and
67 clipped slot counts passed. Of 1,497 two-part
passes there were 48 exact hits. Omitting the wrap
changed 1,026 reflections. Without the second factor
of two, 471 cases admitted both branches. Dropping
the derivative changed 18,144 inverse values.

The numerical Fourier controls covered 272,952 odd
frequencies, 14,280 row norms, 2,952 dyadic and
interval checks and 984 count inversions. Omitting
the odd density changed 492 full counts and omitting
the constant term changed 56 rounded clipped counts.
The stronger control passed 492 complete energies,
294,216 block pairs and 2,952 axis bounds. The wrong
first-block estimate failed 1,968 times. The fixed-class
test covered 224 indices, 49 primes, 52 nonzero bits
and 48 full cancellations. The original run and the
follow-up on the two new controls used **1.73 M4 CPU
seconds**, 2.18 summed wall and 82,329,600 bytes peak
RSS. No GPU, cloud or target-size primality tests.
