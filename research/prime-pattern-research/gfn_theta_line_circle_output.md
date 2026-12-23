# Size of the exact two-square output over random starts

## Protocol before the finite tests · December 21, 2026

The [true divisor list](gfn_theta_line_hit_volume.md) is
too large for the scheduled explicit reader on all four
112-million-bit designs under its original assumptions.
Take the [primitive Gaussian representation](gfn_theta_line_full_series.md)
of the same prime bit. Test whether an output list of
*all actual* odd-positive, even-positive pairs across
the candidate panel is small enough for a single write.
Measure size over the specified uniform starts. Use no
assumption about typical primes or independent divisors
for this output calculation.

For each k, replace the W successive norms by an annulus
with one residue modulo \(D=6Fk\). Count full signed
circle points by upper and lower sums of translated
triangular weights of radius \(h=2^{166096240}\).
Use square frequency shells including both axes, and
group by the sum of the two frequency squares in the
[odd second moment](gfn_theta_line_full_construct.md#averaging-dual-products-instead-of-charging-every-wheel-prime).
Check the power-of-two term separately. Test a mean
within .015 of one ordinary representation per slot
for all four rows. Use the ordinary count only as an
upper bound on the primitive output. With 332,193,024
bits per record, including both coordinates and slot,
require one write at 320 GB/s to exceed 1,000,000
seconds with probability under .0008. Charge this risk
to the existing conditional 25-answer score by union
bound. Include proof, independent replay and retries.
Record the remaining cost target for actual extraction.

Require direct lattice enumeration over complete small
progressions to reproduce the annulus counts. Test
geometric clipping on inner and outer boundaries, zero
frequency normalization, imperfect last periods and
the need for both signs and coordinate orders. Check
a full triangular Fourier sum including the axes
against direct evaluation on small mixed moduli. Try
omitting the axes, restricting to one coordinate parity
without changing the normalization, and counting ordinary
pairs as primitive. Hold out the largest mixed modulus
and the last wheel. Compare literal prime labels with
primitive parity under the actual power exclusions at
small scale. Budget one low-priority M4 CPU second for
these checks plus separate local-product and complete-sum
replays. No target arithmetic, GPU, cloud or training.

### Additional cases before the first replay

The square-root error ceiling on the 56-million row
already exceeds the certified number of starts. Report
this failed comparison. Test a 55-million replacement
with the same q and h before padding, and find the
largest integral common shift in this family supported
by the proof with conservative margins. For the passing
rows also try Möbius inversion to obtain the primitive
mean, using the [divisor tail](gfn_theta_line_full_construct.md#removing-pairs-with-a-common-divisor).
If extraction yields one stream of records for the
entire panel, the consumer can keep one parity bit per
slot. Price that more informative outcome separately
with a 100,000-second write allowance. Charge extraction,
control, the bit updates, proof and replay as before.

## Completing an entire progression of actual norms

Fix one of the [112-million-bit panels](gfn_theta_line_rays.md#physical-choices-and-supply)
and one slot k. For \(w=w_0+6i,\ 0\le i<W\), write
\[
 N_i=u+Di,\qquad u=1+Fw_0k,\qquad D=6Fk=RP,
\]
where R is the exact power of two and P is odd. The
odd primes in P are exactly those through \(Y=2^{26}\).
The target is two modulo three, one modulo four, and
a unit. Denote the positive, odd-first, even-second
two-square count by \(a(N)\) and its coprime version
by \(a_*(N)\). There are no square norms, so there
are exactly eight signed ordered points per pair.
The exact count summed over every possible start is
one eighth the number of integer points satisfying
\[
  u\le x^2+y^2<u+DW,\qquad x^2+y^2=u\bmod D .
\]
No discretization of w or rounding of k remains. On
these panels \(a_*(N)\bmod2\) is the exact prime bit
by [Gaussian factorization](gfn_theta_line_full_series.md#interval-coefficient-and-its-intermediate-matrix).
In particular an odd prime power with exponent at least
three would have a base one modulo \(2^{112000000}\)
and smaller than that modulus. The larger shift in the
earlier example is unnecessary for this argument.

### One triangular weight

For an integer h take \(v(x)=(1-|x|/h)_+\). At a grid
point \((ih,jh)\) use the product of the two translated
weights v. In either variable the sum over all grid
centers is one and each weight has integral h. The sum
on the integer lattice also equals h. On reducing the
function periodically modulo D, the absolute normalized
Fourier coefficients at centered frequencies a are
\[
 \frac1{hD}\left|\sum_{0\le x<h}e^{2\pi i ax/D}\right|^2
 \le\min(h/D,D/(4ha^2)),
\]
with value \(h/D\) at zero. For \(Q/2<\max(|a|,|b|)\le Q\)
and Q a power of two, the product weight is at most
\(\min(h^2/D^2,Q^{-2})\). Translation only affects phase.

For a frequency pair other than \((0,0)\) put
\(d=(a,b,D)=sp\) with s binary, p odd, \(m=P/p\).
Here p ranges over divisors. The [complete conic sum](gfn_theta_line_circle_fourier.md#statement)
has magnitude at most
\[
   2^{11}d\sqrt{R/s}\,|K_m(1,\eta n)|,\qquad
   n=(a/d)^2+(b/d)^2,\quad (\eta,m)=1
\]
with fixed twist per d. This treats the singular lifts
at two by the additive multiplier, including frequencies
on either axis. For fixed d, \(1\le n\le L=2Q^2/d^2\).
There are at most \(4\tau(n)\) signed representations
by the two-square formula. Orthogonality gives
\(\sum_{n\bmod m}|K_m(1,\eta n)|^2=m\varphi(m)\).
Using one extra period and
\(\sum_{n\le L}\tau(n)^2\le L(1+\log L)^3\)
from the [divisor bound](gfn_theta_line_full_construct.md#removing-pairs-with-a-common-divisor)
gives by Cauchy–Schwarz a kernel sum at most
\[
               4\sqrt{L(1+\log L)^3(L+m)m}.
\]
Empty ranges are omitted. Multiply by the conic prefactor
and sum over d. Splitting the square root of \(L+m\)
gives weights \(d^{-3/2}\) and \(p^{-1}s^{-1/2}\)
as in the [product completion](gfn_theta_line_full_construct.md#averaging-dual-products-instead-of-charging-every-wheel-prime).
The resulting bound for the shell before Fourier weights is
\[
 2^{14}\sqrt D(1+\log(2Q^2))^{3/2}
       \left(3Q^2+4(1+\log P)\sqrt P Q\right).
\]
The shell weight times \(Q^2\) is at most one and times
Q at most \(h/D\). There are fewer than \(2^{28}\)
shells, \(Q\le D,\ \log_2 D<223000000\). Thus the error
for a single translated product is less than
\[
                  2^{200}(\sqrt D+h/\sqrt R).
\]
The main term from zero frequency is
\[
 \frac{2h^2}{D}\prod_{\ell\mid P,\ \ell\ {\rm prime}}
                      (1-\chi_4(\ell)/\ell).
\]

### From the grid to the annulus

Take \(h=2^{166096240}\). For an upper sum retain all
grid weights whose closed support square meets the
annulus. For a lower sum take only squares contained
in the annulus. By the partition of unity these bound
the exact indicator, including at the radial endpoints.
Their integrals are bounded by dilating or eroding the
radial interval by \(2\sqrt2h\) at both ends. The relative
area error is at most
\[
        4\sqrt2h\,(\sqrt u+\sqrt{u+DW})/(DW)<2^{-110}.
\]
Indeed \(DW>k2^{332192808-27}\) by the start width
less one step, and each radius is below \(2^{166096418}\)
including the one-past end. For the gcd calculation below,
divide both radii by f and use the greatest power of two
at most \(h/f\). The same relative area bound holds and
fewer than \(2^{370}\) grid weights suffice in either sum.
For instance the scaled outer radius divided by the new
spacing is below \(2^{179}\) and we can cover its square.

If \(D<2^d,\ W>2^w\), require
\[
       w-\max(\lceil d/2\rceil,166096240-56000000)\ge5000.
\]
After division by W even \(2^{4096}\) scaled sums have
combined nonzero-frequency error below \(2^{-110}\),
since \(370+201+4096+110<5000\). For the main term,
divide by eight and use the annulus area \(\pi DW\).
With the [finite local product](gfn_theta_line_circle_mass.md),
\[
 C=\frac{\pi}{4}\prod_{3\le\ell\le Y,\ \ell\ {\rm prime}}
                 (1-\chi_4(\ell)/\ell),\qquad
 .999774148747<C<1.000222887853,\qquad
 |\mathbb E a(N)-C|<2^{-108}.
\]
These are first moments under the uniform draw for each
fixed slot. They do not require independent slots.

### Which rows pass

For \(F=J2^t\) times the prescribed additional prime
powers, let r count these powers with multiplicity.
At \(h_J=\lfloor\log_2 J\rfloor\) use
\(f_0=h_J+1+t+26r,\ d=f_0+27,\ w=332192808-30-f_0\).
The 52-million row includes the three additional primes.
For 43 through 56 million with \(h_J=166096403,\ r=2\),
vary the two binary parts with sum 112 million. The
largest unpadded J in this range still has log below
\(69000000+96987712<h_J-48\), and the one-band
determinant condition holds throughout.

| Common shift | w | d | Margin before the 5,000-bit requirement |
| ---: | ---: | ---: | ---: |
| 43,000,000 | 123,096,322 | 209,096,483 | 13,000,082 |
| 49,000,000 | 111,084,374 | 221,108,431 | 530,158 |
| 52,000,000 | 114,096,244 | 218,096,561 | 4,000,004 |
| 55,000,000 | 111,096,322 | 221,096,483 | 548,080 |
| 56,000,000 | 110,096,322 | 222,096,483 | −951,920 |

The original 56-million row fails the certificate. Its
mean is unresolved by this estimate. The 55-million row
replaces it with another admissible design. In the
two-power family the last passing shift for the ordinary
bound is 55,362,053 with margin 5,001, then 4,999 at the
next integer. For the following stronger primitive estimate
also require \(w\ge111073000\), ending at 55,023,322.
Both are cutoffs for the stated estimates only.

## Primitive output

For \(f\le2^{4096}\) dividing both coordinates, \((f,D)=1\).
Apply the smaller radii and grids just described and
replace the target by \(uf^{-2}\bmod D\). It remains a
unit, two modulo three and one modulo four. The main
term for the scaled count divided by W and eight is
\(C/f^2\). Sum with Möbius weights. The relative area
errors now cost at most \(2C\cdot2^{-110}\) absolutely
by the reciprocal-square sum.

For the remaining f write \(N=c f^2\), with at most
\(\tau(c)\) positive pairs per \((c,f)\) by the
two-square formula. Each pair of integers c and f
fixes at most one start at this k. Take \(X=2^{332192835}/F\).
The [common-factor tail proof](gfn_theta_line_full_construct.md#removing-pairs-with-a-common-divisor)
applies with its Q equal to F, since \(cf^2=1\bmod F\).
Here \(X>W,\ X/W<2^{57}\), and \(X<2^{123096433}\)
by the lower bounds on F. In the first range
\(4096<\log_2 f\le12000000\), the bound divided by W
is below \(2^{4+128\cdot26-4096+57}<2^{-700}\).
In the next range through \(2^{98000000}\) use
\[
           (X2^{-12000000}+2^{98000000})2^{11853571}/W .
\]
It is below \(2^{-700}\). The final five Hölder bounds
there give in total at most \(5\cdot2^{111072225}/W
<2^{-700}\) at this supply. The reciprocal-square tail
of the main series is at most \(2^{-4096}\). Consequently
\[
 \left|\mathbb E a_*(N)-
    C\prod_{p>Y,\ p\ {\rm prime}}(1-p^{-2})\right|<2^{-107}.
\]
The [prime-square estimate](gfn_theta_line_square_tail.md#two-different-guarantees-on-the-same-line)
puts the product above \(1-1.196679\cdot10^{-9}\).
Both means lie strictly between .999774 and 1.000223.
For just the output upper bound one may use \(a_*\le a\)
and omit the entire Möbius argument.

## Comparison at equal inputs

Count one write per pair at [320 GB/s](https://www.nvidia.com/en-us/data-center/tesla-t4/).
Use 332,193,024 bits for two full coordinates, a 23-bit
slot and padding to a word boundary. Across 5,420,000
slots the mean written volume is below 225.111 decimal
TB and the ideal time for that traffic below 703.472
seconds. This permits a streaming consumer with one
parity bit per slot. It does not require the stream to
fit in device memory at once.

On the 43-million row the [divisor list](gfn_theta_line_hit_volume.md#adaptive-stop-and-the-annual-comparison)
has expected size above \(2.20698\cdot10^{20}\) bits,
charging just the smaller partner. Thus the ratio of
expected writes exceeds **122,500×**, a reduction above
99.99918% on that component. The 49-million and
52-million rows give over 99,790× and 105,280×.
On the 43-million panel, with probability above .9831
over the same start, the divisor writes exceed a year
and the two-square writes take at most 100,000 seconds
at the assumed rate. This uses .99014 minus the
Markov debit below, with no independence. These are
volume comparisons. Generating either stream is separate.

### Conditional cost of consuming the stream

Use \(p_{26}\) and [the same prime and gate assumptions](gfn_theta_line_lift.md#supply-and-calibrated-comparison),
retaining 75 days, the execution debit, independent
terminal choices, total mean at most 1.2 and no prior
exclusions. The start interval supplies over \(2^w\)
panels of distinct eligible-size integers by the
[coefficient separation](gfn_theta_line_linear.md#two-complete-progressions).
Assume a complete stream for the sampled panel that can
be consumed once. With budget B seconds for the writes,
the probability their volume exceeds \(320\cdot10^9 B\)
bytes is at most \(703.471758/B\), by Markov on the
entire stream. Abort on overflow and charge this risk
by union bound. This does not presume a label-independent
stream length.

* For 25 interval answers keep the .15 concentration
  cap. XOR the bits for each required interval after
  building the per-slot bitmap. Allow one million
  seconds for the output writes.
* With every slot bit available one can instead select
  the first one. The independent-label lower bound before
  debits is \(1-\exp(-np_{26})\), with no concentration
  assumption. Allow 100,000 seconds for the writes.

Under the [generic price](gfn_theta_line_rays.md#odds-costs-and-controls)
a base-three proof and a separate replay each cost
7,390,834.534344016 modeled seconds. Include the small
discriminator and all administrative costs within the
allowance or the residual. Remaining seconds must cover
excess setup, finding the representations, all other
memory traffic, gcd tests, checks, retries beyond the
reserve, parity operations and selection.

| Consumer | Write risk upper | Nominal net floor | .99 net floor | Remaining seconds |
| --- | ---: | ---: | ---: | ---: |
| 25 answers | .000703472 | .503485873 | .500191238 | 9,295,930.931 |
| All slot bits | .007034718 | .517582328 | .514023755 | 10,195,930.931 |

The second route permits about 1.88117 seconds per
slot if there is no fixed overhead. No extraction
algorithm has reached either allowance. The theorem
counts over every allowed w to bound the random output
size. It gives no efficient way to recover the points
for the particular w selected. No campaign time credit
or physical prime discovery follows.

## Reproduction and negative controls

The [checker](gfn_theta_line_circle_output.py) confirmed
the supply and error inequalities and both adjacent
shift thresholds. All 16 triangular sums on moduli
24, 40, 48 and 72 agreed within \(10^{-7}\) after
rescaling to integer weight. Omitting the axes changed
all 16. At the following exact lower endpoints and
excluded upper endpoints there were points on both
boundary circles. Direct per-circle counts agreed with
the signed annulus divided by eight. Keeping only odd
first coordinates in the signed count halved it.

| D | First norm | Starts | Inner weighted | Signed count | Outer weighted |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 17 | 4 | 12 | 40 | 64 |
| 48 | 17 | 7 | 21⅓ | 56 | 83⁵⁄₉ |
| 72 | 41 | 5 | 12 | 40 | 80 |

On the 5, 7 and 11 wheels, all 66 primitive prime
labels agreed with literal division. Counts were 22
primes, 69 ordinary points and 68 primitive points.
Dropping the gcd changed a label on the 7-wheel.
These scaled controls supply no inference on physical
prime rates. A separate hand audit confirmed the
complete-sum reduction, square frequency shells,
grid bounds and the scaled inversion argument.
The numerical comparison of supply against the
square-root error is essential even with that argument.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_output.py
~~~

First parent replay .05 CPU / .07 elapsed M4 seconds,
peak 21,561,344 bytes. Separate complete-sum checks
used .34 CPU seconds and the signed product .25 CPU.
No GPU, cloud or target primality tests. Next bound
how often a slot has **any** primitive representation,
since the mean can include many records at a single slot.
