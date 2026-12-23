# Coarse Gaussian keys chosen after seeing the panel

## Protocol before the replay · December 21, 2026

Keep the [signed Gaussian box](gfn_theta_line_circle_section.md#all-ranks-inside-one-affine-section)
at the identical progression, with the same pre-existing wheel.
Let \(r_0=110730952,\ D=2^r,\ r=r_0+g\).
Use precision \(32D^2\) on the norm but charge a single
folded row even for a whole block of \(2^h\) fine
residues, with key \(\pm b\bmod C,\ C=D/2^h\).
A coarser key exposes a possible saving if one can
remove rows collectively before finding the fine roots.
Try \(0\le g\le24,\ 0\le h\le 60\), with primary test
\(g=24,\ h=36\), so the key is twelve bits shorter
than at the original optimum. Compare with identical
modular reports processed individually. Count the
classes still exposed by any exact grouped parity
reader, including the first and every nontrivial
recovery mask of the [two-reply design](gfn_theta_line_circle_half.md).
Do not give time credit for a change of precision.

Use one exceptional event for the entire unmasked
panel. Target probability below \(2^{-28}\) at the
primary setting that **any** choice of a quarter
of the ranks, even made after seeing the reports,
has fewer than one eighth of the full expected
report count as singleton coarse keys. Test the
same guarantee at every intermediate refinement,
including a different stopping depth per key.
Compare to a calculation that charges collisions
only at fixed rank. Also price the preparation of
the modular reports if one uses the old section scan.
The test concerns the intermediate modular parity.
Integer equality may discard a modular singleton.

Check reduced rank translations at coarser keys,
the equal-rank displacement permutation on complete
cycles, the torus-width bound and the clipping of
signed representatives, including the two fixed
classes. Compare the entire hierarchy to direct
quadratic enumeration over complete small start
cycles. Enumerate all quarter masks and fixed one-
and three-coordinate half masks, check the worst
adaptive choice and retain a larger width for
transfer. Drop the translated correction, ignore
inter-rank collisions and ignore a fixed class as
failure controls. Reject identities on any mismatch.
Budget one low-priority M4 CPU second, no fitting,
cloud, GPU or production inputs.

### Additional test before computing the small cases

Let each retained rank choose **its own** odd test
modulus q, up to \(2^{512}\), with prime factors
through \(2^{25}\). Keep only modular reports
satisfying the same norm equation modulo q. Include
powers of odd primes, the prime three and combinations.
Let \(g=448,\ h=624\), shortening the key by 176
bits relative to the old optimum. Aim for at least
\(2^{-643}\) times the unrestricted full report mean
as singleton keys on every adaptive quarter, except
with probability below \(2^{-70}\). Check all unit
norm counts on a small prime-power and product grid.
Use the unit derivative to establish lifting, including
the nonunit control. Test the shift and derivative
when the Fourier interval has odd step. Enumerate
per-rank choices of odd tests on small rank subsets.
This test never credits the longer precision at
the old setup cost.

## One event for all the masks

Use \(n=2^{23},s=112000000,X=2^{166096418}\) and
\(N_i=1+2^sPw k_i,\ k_i=1+3i\), with w uniform on
the [original progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
of \(W>2^{171700000}\) starts of step six. Put
\[
 T=16D^2,\quad Q=T/8,\quad U=X/4,\quad
 \theta=2X/T,\quad F=nU\theta=2^{r-2-3g}.
\]
A report has \(1\le b\le U,\ -X\le x<X,\ x=1\bmod4\)
and \(x^2+16b^2=N_i\bmod 2T\). Group it at
\(\min(b\bmod C,-b\bmod C)\) using nonnegative
remainders. Either sign of b gives the same key.
Count both fixed classes once.

After seeing **all** reports choose at least \(n/4\)
ranks. At each chosen rank optionally impose the odd
norm congruence at its own allowed modulus q. At each
key one may refine the key by more low bits of b up to
r bits and choose the stopping depth adaptively.

| g | h | Allowed q | Exceptional probability below | Singleton keys at least |
| ---: | ---: | --- | ---: | ---: |
| 24 | 36 | 1 | \(2^{-29}\) | \(2^{110730899}\) |
| 448 | 624 | odd, \(q\le2^{512}\), all prime divisors \(\le2^{25}\) | \(2^{-199}\) | \(2^{110729537}\) |

Each line is simultaneous over **every** such choice
on the same sampled start. A further arbitrary
deletion of t reports costs at most t of these
guaranteed singleton keys. The first half-mask has
\(n/2\) ranks and each second-reply coordinate selects
\(n/4\), since the pivot is omitted and that coordinate
is free on the chosen side. Thus even the branch chosen
from a previous answer is covered without conditioning
on that answer. No terminal model is used.

### Uniform number selected before collisions

We use the [uniform Gaussian rectangle estimate](gfn_theta_line_circle_fold.md#uniform-gaussian-rectangles)
with the following extension. The same absolute
error \(D\,2^{-3000}\) holds through \(r=r_0+448\),
with the auxiliary binary restriction on the ordinate
through 1,300 bits and **both** intervals replaced by
arithmetic progressions of arbitrary odd step and at
most X terms.

Here are the changes in its proof. Write \(m_0=2r+1\).
Throughout the extension \(m_0<2^{28}\) and
\(X\le2^{3m_0/4}\). In the Fourier inversion take
odd steps l on the input interval and j on the output.
At common valuation v, conductor \(m=m_0-v\), reindex
the geometric weights by the frequencies \(ja\) and
\(z=l(t-\rho 2^{m-e})\) modulo \(2^m\). Here the
auxiliary residue has e bits and character \(\rho\).
For \(m<e\) the latter grid has a fractional translation.
Only its absolute sum is used there, and separating
the two nearest terms gives exactly the previous
bound. For \(v<10000\) the shift is divisible by
\(2^{4096}\), so the small valuations of z and t
agree. Incrementing z by \(2^\ell\) increments t
by \(l^{-1}2^\ell\) over the binary residues.
The fifth coefficient acquires the odd unit
\(l^{-5}\), preserving the differenced denominator.
The origin terms remain linear and the geometric
denominator still has the same variation in z.
All the bounds for large v, large frequency
valuation and the four differences therefore
hold with their original constants. Reindexing a
by j also preserves its parity. The character
average does not enlarge the error.

For fixed rank and q, take any allowed residue pair
\(x,b\bmod q\). The input is b and the output
coordinate is \((x-1)/8\bmod Q\), since a report
has \(x=1\bmod8\). Both intervals have \(U/q\)
terms up to one due to rounding. Hence each pair
has
\[
   (1\pm 2^{-290}) U\theta/q^2
\]
reports. Indeed \(U\theta=D\,2^{-25-3g}\),
\(25+3g+2\log_2 q<2700\) in either test, and
\(q/U<2^{-1000}\). The estimate holds even when
the residue pair is selected after seeing the start.

At each odd \(p\mid q\), \(N_i\) is a unit. The
number of solutions modulo p is \(p-\chi_4(p)\)
by splitting the Gaussian norm or using the norm of
the quadratic extension. At least one derivative is
a unit, giving p lifts at each next power. Thus
there are \(q\prod_{p\mid q}(1-\chi_4(p)/p)\)
allowed pairs. Each split factor is at least
\(p^{-1/4}\) since \(p\ge5\). Inert factors exceed
one. The retained proportion is at least
\(q^{-5/4}\), apart from the stated relative error.
This gives the initial \(2^{-73}\) exceptional
probability at \(g=448\).

An independent review gave a tighter bound. The j-th
distinct split prime is at least \(4j+1\), so at most
80 occur since \(4^{81}81!>2^{512}\). The product
is at least \(\prod_{j=1}^{80}4j/(4j+1)>1/4\)
by integer comparison. Take \(\eta=1,2^{-514}\)
respectively. Every
chosen quarter therefore contributes at least
\((1-2^{-290})\eta F/4\) modular reports before
grouping. The proof allows different q by rank.
Choosing q separately for each individual report
would not have this guarantee.

## Collisions before a mask is selected

Let Z count ordered pairs of **distinct** reports
at the same coarse key over the entire panel without
odd filtering. We prove
\[
                   \mathbb E Z < 32 F^2/C.                 \tag{1}
\]
Use either table setting, or \(0\le g\le24\) and
\(0\le h\le60\) without the odd filter. Keep the
first b positive. For the second, at least one
choice of sign gives \(b'=b+L,\ L=Cc,\ |L|<X/2\).
At the extreme where both positive coordinates
equal \(X/4\), take \(L=0\). There are fewer than
\(X/C\) possible c. For an upper bound take **all**
\(1\le b\le U\) at each shift, relaxing the clip
on \(b'\). Count only \(c\ne0\) at equal ranks,
since a fixed b and rank specify at most one x in
the box. This counts the endpoints too.

Put \(A=2^{s-1},\ f(b)=\sqrt{1-16b^2}=1\bmod8\)
in the binary integers. On a complete cycle of odd
starts the two x roots are
\[
 f(b)+A z k,\quad f(b')+A z k'\pmod T,\qquad
                z=Pw/f(b)\bmod(T/A).
\]
Here \(A^2=0\bmod 2T\), and \(f(b')-f(b)\)
is a multiple of \(16C\), divisible by \(T/A\)
because \(r+h+1\le s\). For each b, z is uniform
over the odd residues. The probability of the first
clip is exactly \(\theta\), since \(2A\,2^{v_2(k)}\)
divides \(2X\). The finite w interval changes every
nonnegative cycle average by at most
\(T/(2AW)<2^{-62000000}\) in relative terms.

### Equal ranks with merged low words

At \(L\ne0\) the displacement divided by \(16L\) is
\[
 \frac{f(b+L)-f(b)}{16L}
       =-\frac{b+L/2}{(f(b+L)+f(b))/2}.
\]
The denominator is odd. As b changes, the denominator
difference has at least two more powers of two than
the input difference, by subtracting squares. The
quotient therefore preserves the first differing bit
and permutes every binary residue ring. The unscaled
displacement is uniform on a mesh modulo T of step
\(a=16\gcd(L,D^2)\), since \(T/a\le D2^h\) divides U.
Also \(a\le4X\) since \(0<|L|<X/2\) and X is
a power of two. To allow both clips the distance
from zero must be below \(2X\). At most
\((4X+a)/T\le4\theta\) of the mesh qualifies.
The summed joint probability for this shift and
rank is at most \(4U\theta^2\). This argument
needs no secant affine in the coarse word.

### Different ranks with merged low words

Use the [two-rank projection](gfn_theta_line_circle_fold.md#two-different-ranks-in-the-same-low-class).
Write \(u=k'/\gcd(k,k'), v=k/\gcd(k,k')\),
\(d=u-v\ne0,\ m=\max(u,v)\).
Set \(\tau=u f(b)-v f(b')\bmod T\).
The two clips require \(|\tau|_T<(u+v)X\).
The common parameter travels once along the line
of direction \((v,u)\). In the clipped square
only one lift is possible, of parameter length
at most \(2X/m\). With mesh
\(a=2A\,2^{v_2(\gcd(k,k'))}\), the joint probability
is therefore at most \(\theta/m+a/T\) when the
distance condition holds, zero otherwise.

In the translated projection put \(y=b-vL/d\).
The division is integral in the binary integers after
cancelling the two-part of d. As in the fine case,
\[
       \tau=d f(y)+8uv L^2/(d f(y)^3)\pmod T .
\]
Indeed \(v_2(d)\le24\) and \(3(r-h-24)>2r+4\)
so terms past the quadratic vanish. The second term
is constant on classes modulo \(2^{2h+25}\) of y.
On each such class the distance test is an interval
pulled back by multiplication by d on the circle
of length Q in the coordinate \((f(y)-1)/8\).
Split its inverse into intervals of length at most
X and round endpoints. There are fewer than
\(2^{30}\) pieces per class by \(u,v<2^{25}\).
Hence the number of b passing is bounded by
\[
 U(u+v)\theta+D\,2^{-3000+2h+55}+2^{30}U/Q .
\]
The last term covers rounding with the number of
inputs summed over the classes. The error is below
\(2^{-290}U\theta\) since \(2h+55+25+3g\le2700\).
Also \(am/(2X)<2^{-50000000}\). Multiplying by the
joint probability ceiling gives less than
\(3U\theta^2\) per shift and ordered rank pair.

Using \(4U\theta^2\) throughout, the complete cycle
cost is less than \(4n^2(X/C)U\theta^2=16F^2/C\).
The incomplete-cycle adjustment gives (1). No
independence across ranks, keys or masks was assumed.

## After the adaptive choice

At most Z records belong to nonsingleton keys.
Every other record that the mask and odd test keep
remains isolated under every refinement, since
equality up to sign modulo a finer power implies
the original equality up to sign. Thus outside
\(Z\ge\eta F/16\) the number of retained singleton
keys exceeds \(\eta F/8\). Markov's inequality
bounds that event by \(512 F/(\eta C)\), strictly
less than the table thresholds using (1) with
its strict inequality. In the primary test
\(F/C=2^{-38}\), and in the additional one it is
\(2^{-722}\). Screening just the diagonal rank
pairs would lose this guarantee.

## Stronger pricing at the original precision

Before testing the decoder on finite sections, try
a separate bound directly at \(g=h=0\). Fix the
linear form and pivot independently of the panel.
Allow arbitrary selection between the two possible
second answers, including one determined from
integer equalities. A selected lane should have
at least \(3D/64\) singleton rows on average up
to negligible discrepancy. A packed vector should
give a stronger nonzero-row count since the XOR of
two distinct ranks in one arm cannot vanish.
Test both arms jointly on every small panel and
include a repeated-rank cancellation and the zero
output as controls. Check that the bound survives
when always choosing the cheaper arm. Charge the
original affine setups at each precision.

### Adaptive word at the optimum

Set \(g=h=0\) and use only interior keys. At every
rank the two excluded endpoint classes have at most
\(X/(2D)+2\) reports since there is at most one x
for each b. This is absorbed into the discrepancy.
For a fixed set of q ranks the deterministic report
total is within \(D2^{-2900}\) of \(qD/(4n)\).
The [ordered pair bound](gfn_theta_line_circle_fold.md#singleton-count-and-cost)
is additive over ordered rank pairs, at most
\((1+2^{-2500})D/(8n^2)\) for each on average,
including the same rank twice with distinct reports.

For a single lane, each possible arm includes
\(n/4\) ranks carrying a one. Whichever arm is
selected, subtract the ordered collisions in
**both** lane supports from the smaller raw total.
The expected singleton count exceeds
\[
        D/16-2(D/128)-D2^{-2400}
               =(3/64-2^{-2400})D .
\]
This also bounds the mean number of odd keys for
that lane. Summing over 22 lanes counts key-lane
incidences. They can share storage and work.

For the packed reply, each arm contains \(n/2\)
ranks. On one key with m reports, charge at most
\(\binom m2\) for reducing the m records to a single
nonzero XOR indicator, with two exceptions. At
\(m\ge3\), the charge already covers m. At two
the two words can sum to zero only at the same
rank, because the omitted pivot is recoverable.
Charge another unit for each repeated unordered
same-rank pair. At one the unique zero address in
the chosen arm can give zero. Charge all records at
that rank. Subtract the unordered costs for both
possible arms and the deterministic maximum over
the zero-address ranks. The average number of
nonzero modular word keys therefore exceeds
\[
 D\left(\frac18-\frac1{32}
                -\frac1{16n}-\frac1{4n}-2^{-2400}\right)
                  >(3/32-2^{-24})D.
\]
No independence of the branch and the report
distribution is required. The first parity, charged
separately, has the [fixed-half lower bound](gfn_theta_line_circle_fold.md#result-and-scope).
These bounds cannot be added as a charge for
distinct physical keys.

## Cost and reproduction

The [ordinary affine construction](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
spends \(2^{r_0+g-1}+1\) setups if it lifts every
fine root. Against \(g=0\) it multiplies the leading
setup count by \(2^g\) and scales the full report
mean by \(2^{-2g}\). Directly scanning the coarse
keys would cost \(C/2+1\) visits before any work
inside a key. Even granting free identification
of the singleton keys, at the second setting just
one materialized bit per singleton takes over
\(2^{110729470}\) years at 320 decimal GB/s
outside the exceptional event. A year at this rate
carries fewer than \(2^{67}\) bits.

The result applies to explicit reports of grouped
modular parity or grouped binary words. Integer
equality can discard almost every modular report.
A direct sum across keys or a method imposing
integer equality before these filters remains open.
There is no safe inference of compositeness from
the parity of an intermediate key.

Keep the [proof and replay costs](gfn_theta_line_circle_half.md#cost-and-validation)
of 7,390,834.534344016 seconds each plus 75 days
for preparation and reserves. They leave 10,295,930.931
seconds for acquisition and all excess work. No
campaign time saving, 0% and 1.0000×. Keep
[112,704.968230 / 113,828.111210 modeled T4-years](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
at nominal / .99 density for just over 50%.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_adaptive.py
~~~

The [checker](gfn_theta_line_circle_adaptive.py)
passed 63 displacement permutations on 7,840
residues, 1,344 translations with 852 failures
without the correction, and 1,344 joint clips.
It matched 416 unit norms with 221 nonunit
discrepancies and 36 odd-step fifth differences.

For \(r=6,7,8,\ X=8D,\ s=r+5,\ P=5\) over
all 224 starts of the three odd cycles, direct
quadratic enumeration found 472, 1,000 and
2,040 reports. On each panel take the cheapest
unfiltered quarter or prescribed half at \(h=3\).
The sums of these minima in singleton keys were
1, 9 and 51, with a positive minimum on 1, 9
and 40 starts respectively. These toy examples
test the accounting. Their asymptotic margins
are too small for the physical probability bounds.

All 58,240 masked panels passed with 133,328
selected records, including per-rank tests at
\(q=1,3,5\). Omitting the cross-rank charge
overstated the lower bound in 3,113 cases.
Dropping the two fixed keys lost 344 reports.
The packed charges passed 384 adaptive choices
and 768 lane comparisons. There were 1,369
zero-address singleton occurrences and no
identical pairs at the fine key in that sample.
A forced identical pair checked the extra term.

The last low-priority M4 run used .24 CPU and
.25 wall seconds. The three runs totaled .74 CPU
and .80 wall seconds, peak 19,234,816 bytes.
An independent review checked the displacement
permutation, translated count, exceptional event
and improved odd product. Separate controls on
12 twisted Fourier inversions, 72 odd-step fifth
differences, all 449 width margins and the exact
product took .27 CPU seconds, peak 21,397,504
bytes. No training, target norms, GPU or cloud.
