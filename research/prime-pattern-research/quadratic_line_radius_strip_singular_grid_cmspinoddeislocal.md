# A prime count from one progression and centered norm representatives

## Protocol · 2026-12-19

Audit the [forced draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
at primes above its frozen modulus. Compare the size of the
box with a square-root error. Test a different draw with a
dyadic root depending on the center. Require an explicit
prime first moment under Dirichlet GRH and an unconditional
second-factorial-moment upper, with no conjectural two-prime
correlation. Retain the one-answer count and tag XOR on a
centered interval. Count one first odd answer as the final
attempt and allow independent fresh draws before it.

Use \(T=2^K,\ X=T^2,\ D=2^d\) at the existing 55M dimensions.
Draw even \(3\nmid y\) in \([T/4,T)\) and an eligible origin
below \(2^{K-s}\) uniform subject to \(x_0=1\bmod4\) and
\(x_0^2=1+2y^2-D\bmod 2D\). Keep \(|x|<y\) with
\(X/8\le 2y^2-x^2<X\) and \(3\nmid x\). Check the
one-to-one correspondence for primes against direct
enumeration and trial division on two disjoint miniature
width ranges. Test the sharp ideal multiplicity for every
false mark, a looser ordinary divisor control, and the
variable-center local pair fractions on small prime fields.
Reject an exact identity on any discrepancy.

Try \(7\le s\le24\), a pair sieve with level exponent
51,900,000 and 256 equal height slices. Compare the
unsliced ceiling. Include all false marks, the distance
test, .002 whole-procedure readout error, a proof pair,
two hours of setup and decoding and 75 reserve days.
Prefer the largest evaluator allowance per independent draw
at a half floor. Charge all required masks and input
generation. Use directed arithmetic for prices. No target
powers, candidate search, model fitting or accelerator work.

## Conditional result

**521 fresh centers and origins, with 21 bits per draw,**
give a .50049969 discovery floor under Dirichlet GRH,
the stipulated whole-procedure reliability and the timing
caps below. The per-draw lower prime mean is .00397523374,
with second factorial moment below .00209523012. The latter
is a sieve bound. There is no prime-pair conjecture here.
The cost of getting even one readout remains open.

## Why change the progression?

At the forced law's \(p>B=2^{20}\), the two moving coordinates
are uniform in a complete local box. At a split prime,
\(x\pm\rho y\), \(\rho^2=2\bmod p\), vary independently.
For an offset gap \(a\), the single survival and pair survival
are \((1-1/p)^2\) and \((1-(2-[p\mid a])/p)^2\). At an
inert prime they are \(1-1/p^2\) and
\(1-(2-[p\mid a])/p^2\), since both coordinates must
vanish for a hit. Relative to the nonzero fixed-center
single law, the full moving-center correction is
\[
 \prod_{\substack{p>B\\{\rm split}}}\left(1+\frac1{p(p-2)}\right)
 \prod_{\substack{p>B\\{\rm inert}}}(1-1/p^2)
 \in [1-1/B,\exp(1/(B-1))].
\]
Use the all-integer telescoping products or sums. At a
forced split prime the single and pair fractions are
\(1-1/p\) and \(1-2/p+[p\mid a]/p\). At the other
frozen split primes use the two-root formula in the
[pair calculation](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md).
Above \(B\) the normalized excess over the old fixed-unit
split pair baseline \((1-2/p)^2\) occurs only at \(p\mid a\),
with factor \(((p-1)/(p-2))^2\). Since \(0<|a|<B^2\) there
is at most one such prime. The inert factors only decrease
the comparison. This local sensitivity is tiny, but says
nothing about the error in replacing actual primes by
complete local probabilities.

The old box has \(2^{163648021}\) choices per slot.
Even removing the odd CRT entirely, the restrictions
\(2^{d/2}\mid y,\ x=1\bmod 2^{d-1}\) leave only
\(O(2^{2K-3d/2})\) points at this scale. This exponent
is \(165745323\), already 745,323 bits below \(K\).
A direct prime-count estimate with absolute error of order
\(2^K\) times logarithms cannot certify that main term.
Moving the odd CRT alone or repeating that same draw
does not improve this comparison.

## Coupled origin and prime bijection

Take \(K=166490646,\ W=55000000,\ d=K-W=111490646\),
\(D=2^d,\ T=2^K,\ X=T^2,\ q=2^s,\ k=K-s\).
Choose \(y\) uniformly among the even integers prime to
three in \([T/4,T)\). There are exactly \(T/4\) choices,
or \(D\) choices of residue modulo \(3D\) followed by
\(2^{W-2}\) consecutive lifts. The right side of
\[
             a^2=1+2y^2-D\bmod 2D
\]
is one modulo eight. Its four square roots reduce to
two opposite classes modulo \(D\), exactly one of which
is one modulo four. Use that \(0<a<D\), and take
\[
  x_0=a+Dv,\quad 0\le v<2^{W-s},\quad
  x_i=x_0+2^k i,\quad N_i=2y^2-x_i^2,\quad -q\le i<q .
\]
The draw of \(v\) is uniform and independent of \(y\).
There are \(H_0=X/(4Dq)\) equally likely starts. Keep
only \(|x_i|<y,\ X/8\le N_i<X,\ 3\nmid x_i\).
The real restrictions cut out at most two intervals in
the signed index, each with two classes modulo three.
The latter selection is automatic in the
[reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
The real restrictions **must** be included in the readout.
Every label exceeds \(10^{99999999}\), has
\(N_i=7\bmod24\), and has \(N_i+1\) of exact two-part \(D\).

Let \(c_0\) denote the unique reduced class modulo \(6D\)
with \(c_0=D-1\bmod 2D,\ c_0=1\bmod3\). **Every prime in
that class in \([X/8,X)\) occurs exactly once** across all
starts and retained slots. Indeed such a prime splits in
\(\mathbb Z[\sqrt2]\), a norm-Euclidean ring. Each of
its two prime ideals admits a generator \(\xi=x+y\sqrt2\)
of norm \(-p\) positive in the first embedding. Its remaining
unit freedom is multiplication by \(\epsilon^{2j}\) with
\(\epsilon=1+\sqrt2\). The fundamental domain
\(\epsilon^{-1}<\xi/\sqrt p<\epsilon\) means \(|x|<y\).
Endpoints would give a square norm. The two centered
generators are \((x,y)\) and \((-x,y)\) by negative
conjugation. The prime congruences force \(x\) odd, \(y\)
even and both units modulo three. Exactly one sign has
\(x=1\bmod4\). The inequalities
\(\sqrt{p/2}\le y<\sqrt p\) place it in the draw, and
ordinary Euclidean division by \(2^k\) determines the
origin and index. The converse follows from the construction.

Write \(Z\) for the number of prime positions. Under
Dirichlet GRH the [explicit progression bound](quadratic_line_radius_strip_grh.md)
has endpoint error below \(\sqrt X\log X\) here, with
\(\varphi(6D)=2D\). The main term is at least
\(7X/(16D\log X)\) and the relative error is below
\(2^{-256}\), since \(K-d=55000000\). Thus
\[
            \mathbb EZ\ \ge A=(1-2^{-256})\frac{7q}{4\log X}.
                                                               \tag{1}
\]
The same interval gives an upper by replacing \(\log X\)
by \(\log(X/8)\) and reversing the sign on the error.

For a recovered label let \(c=(N+1)/D\). The
[trace-four verification](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
works when \(\|c\|_D>(c-1)/(D-1)\). For \(c\le X/D\)
there are at most \((X/D^2+1)(4X/D^2+1)\) exceptions by
counting residue classes within \(2X/D^2\) of zero.
Divide by \(H_0\) using the prime bijection. For \(s\le24\)
the per-draw loss from any failing prime is below
\(40qX/D^3<2^{-256}\). This avoids a simultaneous
distance test on the nonlinear origin.

## Marked composites on the same starts

Let \(a_b\) count integral ideals of norm \(b\) in the real
quadratic ring. Every odd ideal-divisor mark has, by the
[parity formula](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md),
exactly one odd prime-ideal exponent. The norm is nonsquare
so that prime ideal has rational prime norm \(P\), and
\[
              (\xi)=\mathfrak p\,\mathfrak a^2,\qquad
              N=P b^2,\quad {\rm n}\mathfrak a=b .
\]
For fixed \(P,b\), the at most \(2a_b\) choices of ideals
pair by conjugation, with one permitted sign in the centered
domain. Thus the marked multiplicity is at most \(a_b\),
including common factors and \(P\mid b\). Also \((b,6)=1\).
For \(1<b\le2^{160}\) use the progression bound on
\(P=c_0 b^{-2}\bmod 6D\) in \([X/(8b^2),X/b^2)\).
All lower endpoints have log at least \((2K-323)\log2\).
The total endpoint error divided by \(H_0\) is below
\(2^{-256}\), even paying \(2\sqrt X\log X\) for each
of \(2^{320}\) terms with multiplicity.

For larger \(b\le T\), use \(X/(6Db^2)+1\) integers.
With \(a_b\le\tau(b)\),
\(\sum_{b>2^{160}}\tau(b)/b^2<9\cdot2^{-80}\) by
\(\zeta(3/2)^2<9\), and
\(\sum_{b\le T}\tau(b)\le T(1+\log T)\). Together these
cost less than \(2^{-45}\) per draw including the preceding
endpoint error. For the number \(F\) of false marks this gives
\[
 \begin{aligned}
 C_F&=\prod_{p\ {\rm split}}(1-p^{-2})^{-2}
      \prod_{p\ge5\ {\rm inert}}(1-p^{-4})^{-1}-1<.062972898,\\
 \mathbb EF&\le F_+=\frac{7qC_F}{4(2K-323)\log2}+2^{-45}.
 \end{aligned}                                                 \tag{2}
\]
The split primes here and below are \(p=\pm1\bmod8\).
Removing the prime seven from the square cofactors would
need a further condition on \(x\) or \(N\). A unit center
at seven still admits two roots for \(x\) modulo seven.

## Second factorial moment

Partition \([T/4,T)\) into 256 equal slices. Conditional
on the slice and the residue of \(y\bmod3D\), the center
runs over \(2^{W-10}\) consecutive lifts. The root \(a\)
is now constant. Condition further on \(v\bmod3\), fixing
the two accepted index classes. The remaining coordinates
are independent, varying by steps \(3D\) in both \(y,x_0\),
with log-base-two box area at least \(2W-s-12\).
This also holds for one unsliced interval.

For fixed distinct offsets with gap \(b\), ignore the
real restrictions after bounding possible offsets in this
slice. At an odd split prime the two affine coordinates
\(x_i\pm\rho y\) are independent in a complete residue box,
so the pair survival is \((1-(2-[p\mid b])/p)^2\).
Use the [two-slot upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
at \(J=51900000\) with **all** split primes through \(2^J\).
Every counted prime is larger. The forbidden union even
for two distinct offsets uses at most four lines minus
four intersections. The lattice differences after
cancelling \(3D\) satisfy \(m\mid 2u'^2-v'^2\).

For clarity the [mixed displacement estimate](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
still works without a frozen prime prefix. A nonzero
displacement of scaled length at most one has nonzero
absolute norm below \(2^{2W+2}\). At most \(2^{19}\) of
its distinct odd prime factors are below \(2^{20}\), and
at most \(\lfloor(2W+2)/20\rfloor\) are larger. Put
\(\Omega=2^{19}+\lfloor(2W+2)/20\rfloor\),
\(S=2W-36\). The three relative error exponents are at most
\[
 \begin{gathered}
 5+2J+23\cdot27-S,\quad 5+24\cdot27+W-S,\\
 6+(2J+575\cdot27+26+\Omega-S)/2 .
 \end{gathered}
\]
Here \(24=3\cdot8\) includes the allocations to the two
Selberg divisors, \(575=24^2-1\), and
\(1+\log(2^{2J})<2^{27}\). Each exponent is below
\(-70000\). Even \(2^{90}\) ordered pairs leave less
than \(2^{-256}\) total error.

The twofold [odd ideal harmonic lower](quadratic_line_radius_strip_singular_grid_cmfinite.md)
is \(\gamma^2(J-40)^2/2\), with
\(\gamma=.6232\cdot.6931/2\), by partial summation as
in the pair proof. Remove all inert factors at a cost
\(I^2\), \(I=\prod_{p\ {\rm inert}}(1-p^{-2})^{-1}
<1.197660572\) over odd primes. At each split prime
dividing \(b\) remove one copy of its local factor.
Collapsing prime powers in the remaining convolution
decreases the product index and its local positive
weights are no greater than the Selberg weights, since
\((1-2/p)^{-2}\ge(1-1/p)^{-4}\).
The resulting upper main term per pair is
\[
  2\left(\frac{I}{\gamma(J-40)}\right)^2 R(b),\qquad
  R(b)=\prod_{\substack{p\mid b\\p\ {\rm split}}}(1+r_p),
  \quad r_p=\frac{2p-1}{(p-1)^2}.
\]
If at most \(m\) indices in up to four step-three runs
are possible, the number of partners for a fixed index
at difference divisible by an active squarefree \(a\)
is at most \(m/a+3\), excluding itself. Expand \(R\)
with positive coefficients. The mean product
\(C_2=\prod(1+r_p/p)<1.071978650\) runs over split
primes. The mass through \(2^{45}\), larger than any
gap used here, is less than 26 by
\(\log\prod(1+r_p)\le(7/6)\sum 2/p<(7/6)2.77\)
from the [active-prime count](quadratic_line_radius_strip_singular_grid_shortscan.md).
Thus the factorial moment upper in this slice is
\[
    B_2(m)=2\left(\frac I{\gamma(J-40)}\right)^2
                 (C_2 m^2+78m)+2^{-256}.                    \tag{3}
\]
For a slice \(l\le y/T<h\), the allowed \(|x|/T\) lies
between \(\sqrt{\max(0,2l^2-1)}\) and
\(\min(h,\sqrt{2h^2-1/8})\). Multiply by \(q\) and
round the lower endpoint down and upper up to count
the intersecting unit cells. Neither boundary of the
actual cell is attained because \(0<x_0<2^k\).
If there are \(j\) such cells per sign, use
\(m=2\lceil2j/3\rceil\). Average (3) over slices for
the unconditional bound \(B_2\).

## Repeated reads

At each draw acquire the parity and the XOR of the
\((s+1)\)-bit tags \(i+q\) on the retained marked slots.
Parity distinguishes the empty set from the first tag.
Continue after zero parity. Stop at the first odd parity,
checking that the returned position is permitted and
attempting one proof with independent replay if eligible.
No origin is reused. The chance of a clean singleton is
at least \(g=A-B_2-F_+-2^{-256}\), using
\(z(2-z)\le[z=1]\). A failed stop costs at most
\(b=B_2/6+F_++2^{-256}\) because, apart from the two
exceptions, an odd count other than one is at least three.
For a continuation value \(V\in[0,1]\) this gives
\(V+(1-V)g-Vb\). Thus for \(g>0\) and \(g+b\le1\)
the floor after \(m\) draws is
\[
       \frac{g}{g+b}\big(1-(1-g-b)^m\big)-.002.              \tag{4}
\]
Charge a whole-plan readout error by coupling to the
error-free sequence, even for correlated readout errors.

| Height slices | \(s\) | \(A\) lower | \(B_2\) upper | \(F_+\) upper | Draws | Floor |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 16 | .00049690421 | .00018705458 | .00003129153 | 2,796 | .50008244 |
| 256 | 19 | .00397523374 | .00209523012 | .00025033223 | 521 | .50049969 |

The second row needs 115,396,615,625 random bits and
10,941 readout bits in the worst case. The [original
proof and replay estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
of 86.06894–109.21294 T4-days is conservative for
\(N<X\). With 75 reserve days and two hours for setup
and final decoding, 180.70372–203.84772 T4-days remain,
or **29,966–33,805 seconds per draw**. This must include
drawing the center, lifting its square root, building
the mask, evaluating all requested weights and any
retries. There is no timing measurement for that work at
full size. The model uses no fit, feature ranking or
test-set transfer.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.py)
rounds products upward through 65,536 with grid \(2^{-64}\).
For \(I\) and the cofactor product the all-integer tails
cost at most \((65537/65536)\) and its square. For
\(C_2\) the tail sum is below \(2/65535\); use a geometric
series for its product. Survival powers in (4) round up.
The 282 local pair controls passed. At \(K=7,8\), 192
starts included 621 positions and all 230 expected primes
exactly once. At \(K=9,10\) another 768 starts included
2,476 positions and all 706 expected primes exactly once.
Every marked composite passed the ideal multiplicity bound,
21 then 80 instances. Ordinary divisor parity disagreed
36 then 122 times. The run used **.13 M4 CPU seconds**,
.15 wall, peak RSS 16,990,208 bytes. No production power,
accelerator or cloud. This checks the finite arithmetic
and toy bijections in one implementation.

### Refinement after the first price

Test the existing odd field sums at capacities 3, 4, 6,
8, 10 and 12, screening all recovered labels through
65,536 before deciding to stop. Require the first threshold
crossing to remain valid for every continuation value
through .502. Charge false marks only at overflow and
after the late screen. Check the joint polynomial against
the finite integer count cases, including all-false lists.
Compare whole-vector and per-bit budgets assuming one
26-bit field for all rows.

Use tags \(i+2q\) in the [26-bit field](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md).
They are distinct and nonzero since \(s\le24\). Acquire
the first \(t\) odd power sums and use the
[ordinary locator](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
for up to \(t\) marked positions. Validate the list and
delete every member divisible by a prime through 65,536.
Stop on the first surviving list and try its least position.
Failures to decode, including detectable overflow, may
continue. For \(F_L\) false marks surviving this check,
the proof of (2) gives an upper \(F_{L,+}\) on the mean
by replacing \(C_F\) with \((65537/65536)^2-1\).
All prime divisors of \(b\) now exceed 65,536.

Fix \(\beta=.502\) and for \(2r\le t\) set
\[
 h_r(z)=\frac{z(2r+1-z)}{r(r+1)},\qquad
 d(z)=\beta+(1-\beta)h_r(z).
\]
Retain choices with \(d(t+1)\le0\), and take
\(\lambda=\max_{0\le z\le t} d(z)/(t+1-z)\).
For any continuation floor \(0\le V\le\beta\), the
pointwise lower before distance failures is
\[
 V+(1-V)h_r(Z)-\lambda F-F_L .
\]
Indeed \(h_r(z)\le1\) on the integers, so advancing
\(V\) to \(\beta\) only increases the first two terms.
At overflow, \(Z>t\) gives a nonpositive bound by
monotonicity above \(t\), and \(Z\le t\) requires
\(F\ge t+1-Z\). Within capacity an empty screened
list continues, a clean nonempty one wins, and one
unstruck false mark covers any possible loss.
Thus with
\[
 p=\frac{2r A-B_2}{r(r+1)},\qquad
 b=\lambda F_++F_{L,+}+2^{-256},\qquad g=p-b,
\]
(4) applies through the first crossing of \(\beta\)
before the .002 subtraction. The replay bounds the
penultimate value from above as well. For a power with
exponent \(m\) the \(m\) base roundings and \(m-1\)
internal products in the expanded multiplication tree
cost less than \(2m/2^{64}\) in total.

| Capacity | \(s\) | \(r\) | Draws | Floor | Total bits | Seconds/vector at high proof cost |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 20 | 1 | 205 | .50007800 | 15,990 | 76,160 |
| 4 | 20 | 1 | 198 | .50036522 | 20,592 | 78,852 |
| 6 | 21 | 2 | 151 | .50031529 | 23,556 | 103,396 |
| 8 | 21 | 3 | 146 | .50207298 | 30,368 | 106,936 |
| 10 | 22 | 4 | 132 | .50084995 | 34,320 | 118,278 |
| 12 | 22 | 4 | 125 | .50264711 | 39,000 | 124,902 |

The last two rows use \(A>.03180186999\),
\(B_2<.134068112,\ F_+<.002002658\) and
\(F_{L,+}<.000000971\). The 125-draw plan allows
124,902–140,899 seconds per whole 312-bit vector
including the masks, decoding and trial division for
each draw. At the slower proof price independent bit
evaluations would have about 400 seconds each, while
the original count and XOR plan allows over 1,426.
These are caps on as-yet unmeasured work. A decisive
test is an evaluator that includes the two real intervals
or a bound on the extra marks if those cuts are dropped.

Two more replays including the lists and directed
threshold check used .22 CPU and .24 wall each.
Total **.57 M4 CPU seconds**, .63 summed wall, peak
RSS 17,596,416 bytes. These are exact count and price
controls. Independent review of the full law is pending.
