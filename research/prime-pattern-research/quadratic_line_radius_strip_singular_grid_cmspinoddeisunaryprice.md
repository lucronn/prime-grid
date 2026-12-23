# Wheels chosen for the cost of the two unary forms

## Protocol · 2026-12-19

Use the [integer moment](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md) and
the [occupied-address calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md)
to choose a wheel before the grids are drawn. A prime
\(p=1,7\bmod24\) in the real split list also splits for
both unary forms. Extending the wheel only at these
primes should lower the population of hits while leaving
the leading occupied count per draw unchanged. Compare
extending all split primes or only \(17,23\bmod24\).

Start from the [existing wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
Choose the upper binary cutoff of each of these two
split lists independently from \(16,18,20,21,22,23\).
Retain the original inert list and upper bound on
ordinary false marks. Hold \(B=2\) fixed and compare
\(q=2^s,\ s=10,\ldots,14\), up to 16,384 draws,
requiring a guaranteed rank capacity of \(2^{24}+1\)
using [active ranks](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md).
Use a reduced pair sieve level after accounting for
both shorter high lifts. Recheck the moment minimum,
the first crossing at .503 after .002 read loss, the
preceding count and the worst-case capacity. The
tag map must still work with the affine correction.

For every passing plan charge the two full proof
paths and price the acquisitions against the
original budget. Minimize the predicted number of
integer hits on the \(4u^2+3v^2\) form. Also report
the fewest draws, fewest active ranks, and least
leading occupied count. Compare with the original
681 draws. Seek at least 20 percent fewer exact
integer hits and a separate reduction in the leading
occupied count. The added CRT and wheel work is
a real cost even where hit counts improve.

Use a compact local prime sieve and directed integer
products, then independently check the leading
plans. Compare compressed tags with direct centered
scans through both signed pieces on the three
miniature shapes. Challenge the weight adjustment
and rank gaps. No large powers, production search
or GPU. Reject an exact identity on one mismatch.

## Which primes to put in the wheel

The smallest charged mean among the 180 tested shapes
uses \(q=1024,\ B=2\) and **7,997 draws**. Keep every
prime from the [original wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
Add just the primes \(p=1,7\bmod24\) from 65,537
through \(2^{23}\). The wheel now contains 142,543
primes and has at most 3,106,064 bits. The mean
integer count decreases by **38.75 percent** and
the mean number of occupied positions decreases by
at least **26.60 percent** from the 681-draw law.
This needs many more independent starts. At the
original \(q=16384\), the same wheel needs only
603 starts and still lowers both means.

The reported counts concern the exact quotient.
A method producing aliases needs to price them in
addition. All probability floors below assume
Dirichlet GRH and the modeled acquisition, proof
and replay budget. They are for one or two recovered
marks after .002 joint read loss. If a second
loss is used to cap reported pairs, subtract it
from the floors.

| Split cutoffs as powers of two | \(q\) | Draws | Guaranteed active tag upper | Floor, down | Preceding bound, up | Mean integer upper | Occupied upper |
|---|---:|---:|---:|---:|---:|---:|---:|
| 23, 16 | 1,024 | 7,997 | 11,163,812 | .5030128733 | .5029828334 | 6,622,788 | 2,621.065 |
| 23, 16 | 16,384 | 603 | 13,445,694 | .5033070654 | .5029974279 | 7,990,078 | 3,162.190 |
| 22, 22 | 16,384 | 544 | 12,130,112 | .5030798373 | .5027565421 | 8,640,420 | 3,344.591 |
| 23, 23 | 1,024 | 6,698 | 9,350,408 | .5030221914 | .5029864820 | 6,649,448 | 2,631.616 |

The third row minimizes the number of starts in
the registered comparison, the fourth minimizes
the upper on active tags. For the original wheel
at \(q=1024\), 9,556 draws give upper means
9,483,013 and 3,132.037. Enlarging only the
second list through \(2^{23}\) gives 7,994 draws
but increases these means to 9,509,574 and
3,140.809. Here the distinction is between
reducing the number of starts and reducing the
number of representations.

### Changes in the mean

Use \(4u^2+3v^2\). For a new split wheel prime
let \(p\) be in list A when \(p=1,7\bmod24\)
and in list B when \(p=17,23\bmod24\). From
the [integer moment](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md) and
[occupied moment](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md) the exact
multipliers on the main terms per grid, at fixed
\(q\), are
\[
\begin{array}{c|cc}
 &\text{integer pairs}&\text{occupied addresses}\\ \hline
 A&(p-1)/(p+1)&1\\
 B&(p+1)^2/(p^2+1)&(p+1)^2/(p^2+1).
\end{array}
\]
For example, removing \(p\) in list B from the
infinite occupation product divides by
\((1+p^{-2})/(1-p^{-2})\). The wheel and density
supply \((p+1)/(p-1)\), giving the stated factor.
The finite analytic bounds in the occupied proof
still apply to either list. There are fewer than
282,000 wheel primes, all below \(2^{23}\), and
the log derivative bound there was taken over
**all** integers through the cutoff. The initial
upper using the full remaining list B tail can
be multiplied by the exact removal factors. Use
the uniform bounds on \(\log X\) for every \(M\)
before this multiplication.

Starting from the reference means, the code uses
upper constants 15,877.793849 and 5.244096 at
\(q=16384\), leaving more than \(10^{-8}\) slack
in each before changing the wheel. Multiply by
\(q/16384\), the local ratios and the draw count.
The contour errors are below the rounding margin.
This compares expected work only for a future
algorithm that can skip nonmatching pairs.

## Probability and finite errors

All previous wheel primes remain. Every wheel
prime divides both grid strides. The original
[population, prime supply and proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
apply because the density \(\delta>1/8\) even in
the largest tested wheel, and \(K-\ell-d>45000000\).
The lower and upper prime estimates \(A,U\) are those
of the [circle calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md) with
the new density. Under Dirichlet GRH the progression
still contains more than \(2^{221490615}\) distinct
primes. The original [ordinary cofactor majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
continues to apply, with \(C<.00006745555\) and the
new population denominator. All accepted starts are
independent draws with replacement.

Bound the new wheel bit length above by \(E\), the
old exact 47,693 plus the sum of bit lengths of
the extra primes. In the [ordered-pair bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
use
\[
 S=110000000-2E-36,\qquad
 J=\min(51900000,51950000-E).
\]
Both bounding box lengths still satisfy the original
upper \(2^{55000000}\). With the same
\(\Omega=2^{19}+\lfloor110000002/20\rfloor\),
\[
     2J+575\cdot27+26+\Omega-S<-35000 .
\]
The two other error exponents are also below
\(-35000\), by the area and level bounds. The
third exponent \(6+(2J+575\cdot27+26+\Omega-S)/2\)
is below \(-17494\). All new wheel factors are
well below the sieve level. Charge their two split
roots through the updated \(\delta_s^{-2}\) in
the ordered-pair bound \(B_2\). The residual collision
factor \((65537/65536)^2\) remains an upper bound.
The phase ambiguity estimate holds since even
\(55000000-E-s>45000000\).

For each width take the 256 upper active counts
\(M_z\) from that same calculation. Use \(n\max M_z
\le2^{24}+1\). For the tested \(n\) the code checks
\[
   (n-2)A^2<(2A-3B_2)(1-U).
\]
This verifies the decreasing derivative in the
[coupled minimum](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md). Put \(x=1-U+B_2/2\).
The lower for one or two primes on the whole batch
is
\[
    n(A-B_2/2)x^{n-1}
       +\binom n2 (A-B_2)^2x^{n-2}.
\]
Use \(A\) rounded down and \(U,B_2\) rounded up
consistently throughout that argument. Charge .002
and \(n\) times the ordinary false upper with
\(2^{-95}\) in place of its \(2^{-96}\) error.
The extra \(2^{-96}\) covers \(2^{-99}+2^{-128}
+2^{-220}\) for endpoints, sampler and proof
distance. The numerical replay uses units of
\(2^{-96}\) and rounds each power down. For the
survival product, each rounded multiplication
by a local survival loses less than one unit.
Since these factors are at most one, the total
loss is bounded by the count plus eight for
combining the lists. The price products themselves
are rounded up at every step. Every registered
shape crossed .503 before reaching its cap.

For the 7,997-draw choice the independent numerical
values of \(A,U,B_2,f\), where \(f\) includes
the small per-grid errors, are respectively
\[
 .0001018762140161,\quad .0001018762156929,\quad
 .00000100120925121,\quad 6.872122766\cdot10^{-9}.
\]
The accepted density is about .1524227905844
and the level is \(J=48843936\).

## The weight after removing holes

Use the same signed pieces and increasing indices
\(j\) as in the [affine correction](quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.md).
In a nonempty piece let \(j_0\) be its first active
index and \(l\) the total active count so far.
For active \(j\) put \(g=j-j_0\). Its tag becomes
\[
             a^{l+2\lfloor g/3\rfloor+[3\nmid g]} .
\]
Indeed every three positions add two active indices.
Within an incomplete last block the other active
position, when reached, has rank one greater than
the first. This works on both signs and across real
gaps, including a hole at the first real position.
In a common row indexed by \(j=t+2^h n'\), use
this weight inside the sum for each address. It
is also geometric on each fixed residue of \(n'\)
modulo three. The correction of the vertical
index is unchanged. All affine lookups still have
to be evaluated. The original two-power decoder
works because the active ranks are consecutive.
A marker testing exactly one positive pair can also
use these weights. Every prime has this property
and its false marks are a subset of the old ones.

## Time and acquisition inputs

With \(\operatorname{bitlength}(M^2\delta)\le2\ell\),
the [mixed-radix wheel sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
needs at most \(2K-d-s-3+128\) random bits per
draw. Upper totals in table order are
1,771,261,615,717, 133,558,926,471, 120,490,971,808
and 1,483,545,117,178 bits. Stream one start at
a time. The two list-A-only plans involve at most
1,139,916,371 and 85,953,429 local wheel digits
respectively before the long root lifts. Charge
the prime list, local roots, full CRT, fair ranks,
phase and endpoint checks, all grid and field
work, complete identification of empty and
singleton queries, validation and retries. The
large wheel increases the cost of input generation.
If the two setup and decoding hours are exceeded,
debit the excess to the evaluator.

Use the original 75 reserve days and
86.06894–109.21294 modeled T4-days to prove
one decoded candidate and reproduce the proof
independently. The remaining 15,612,801–17,612,443
seconds allow about 1,952–2,202 seconds per
draw at 7,997 starts or 25,892–29,208 seconds
at 603 starts. These are cost thresholds. No
production timing extrapolation for the coefficient
is available.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.py
~~~

The [directed sweep](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.py) checked
180 choices. The two lists were sieved separately
in their four residue classes. Active-rank weights
and direct factor counts agreed on 672 two-grid
words. Keeping real-position ranks changed 657
words. Keeping the first active rank but advancing
through every gap changed 231. Timed .53 M4 CPU
seconds, .55 wall, peak RSS 26,116,096 bytes.

The independent comparison below sieves the full
odd interval, sums logarithms and computes the
slice bounds with decimal square roots. It
reproduced all four first crossings and the prior
failures, with the floors within \(2\cdot10^{-15}\)
of the directed results. It used .46 M4 CPU
seconds, .50 wall and 44,613,632 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from decimal import Decimal as D, localcontext
from math import isqrt, fsum, log1p
limit = 2**23
flags = bytearray([1])*(limit//2)
for j in range(3, isqrt(limit)+1, 2):
    if flags[j//2]:
        first = j*j//2
        flags[first::j] = bytes(1+(len(flags)-1-first)//j)
bins = {r:[] for r in (1,7,17,23)}
inert, fixed = 1.0, []
for i, ok in enumerate(flags):
    p = 2*i+1
    if not ok or p < 5:
        continue
    if p%8 in (1,7):
        if p < 65536:
            fixed.append(p)
        else:
            bins[p%24].append(p)
    elif p <= 1024:
        inert *= 1-1/p**2
with localcontext() as ctx:
    ctx.prec = 55
    k = D(166490646)
    for a,b,s,n in ((23,16,10,7997),(23,16,14,603),(22,22,14,544),(23,23,10,6698)):
        additions = [p for r in bins for p in bins[r] if p < 1 << (a if r%3==1 else b)]
        split = D(fsum(2*log1p(-1/p) for p in fixed+additions)).exp()
        density = split*D(inert)
        ratio = D(fsum(log1p(-2/(p+1) if p%3==1 else 2*p/(p*p+1)) for p in additions)).exp()
        J = 51_950_000-47693-sum(p.bit_length() for p in additions)
        sizes = [0]*256
        q = 1 << s
        for row in range(512):
            lo = D(1)/4+D(3)*row/2048
            hi = lo+D(3)/2048
            outer = (q*min(hi,(2*hi*hi-D(1)/8).sqrt())).to_integral_value(rounding='ROUND_CEILING')
            inner = int(q*max(D(0),2*lo*lo-1).sqrt())
            sizes[row%256] += 2*((2*(int(outer)-inner)+2)//3)
        A = (1-D(2)**-256)*7*q/(4*k*D('.693147181')*density)
        U = (1+D(2)**-256)*7*q/(2*(2*k-5)*D('.693147180')*density)
        cost = D('1.197660572')*D(65537)/65536/(D('.6232')*D('.6931')/2*(J-40)*split)
        B = 2*cost**2*sum(x*(x-1) for x in sizes)/256 + D(2)**-256
        false = 7*q*D('.00006745555')/(2*(2*k-325)*D('.693147180')*density)+D(2)**-95
        def chance(r):
            base = 1-U+B/2
            return r*(A-B/2)*base**(r-1)+r*(r-1)//2*(A-B)**2*base**(r-2)-D('.002')-r*false
        assert chance(n-1) < D('.503') <= chance(n)
        print(a,b,s,n,max(sizes)*n,J, float(density), float(chance(n-1)),float(chance(n)),
              float(n*D('15877.79384889680126837')*ratio*q/16384),
              n*(2*int(k)-111490646-s-3+128))
        print("A,U,B,false", *map(float,(A,U,B,false)))
PY
~~~
