# Recovering the signed cone directly from a projected equality

## Protocol before the replay · December 21, 2026

Keep the [Farey ownership rule](gfn_theta_line_circle_unit.md#a-shared-list-of-short-projections)
but suppose only the integer equality \(2u^2-v^2=\Delta N\)
is supplied. Try to recover the owner without a table
of directions indexed by \(\Delta\). Include each sign of
v once, the zero case, both ends of the direction
interval and mediant ties. Require exact signed counts
even on the shared-divisor branch. Test whether dropping
an entire rank on a certified nontrivial divisor
retains all prime marks but can change a signed count.

Predict at most one admissible direction across both
signs for \((u,v,\Delta)=1\), and at most \(h+1\)
possible fractions per sign at common content h.
Try an interval in the Farey sequence of order
\(\lfloor\sqrt\Delta\rfloor\) using a bounded continued
fraction and adjacent fractions. Contrast the list with
direct enumeration, compare every recovered point to
the original real norm scan and use a separate sign
calculation. Include composite, repeated, imprimitive
and unattained discriminants. Try dropping the content,
the primitive check, a sign and the upper endpoint.
Reject a recovery claim on one missed or additional
point, a sign error, or a violation of the supplied
work bound. Reserve a larger order for transfer.

For \(B=2^b,\ 54580000\le b\le54582000\) including
\(b=54580611\), predict fewer than \(2^{51300000}\)
expected fraction visits across the physical panel.
Count even spurious exact equalities before imposing the
angle and heights. Condition only on necessary integer
congruences. At high binary valuation test the longer
of the content and ordinate ranges, including complete
and incomplete periods. Compare to literal roots for
small moduli and include a singularity which requires
more roots than a unit. Use one low-priority M4 thread,
aim below one CPU second, no fitting, GPU, cloud or
physical labels. Price finding the projected equalities
separately from the inverse map.

## A rational interval for each supplied equality

For each projected integer use \(\Delta,N,u>0\) and
each signed v with \(2u^2-v^2=\Delta N\), zero once.
Recover every primitive direction \(0\le c\le a\le B\),
\(a>0,\ (a,c)=1,\ 2a^2-c^2=\Delta\), with
\[
    u=ax-cy,\quad v=2ay-cx,\quad x^2-2y^2=N,
                 \qquad 0<2y<x .
\]
Require that \(c/a\) owns \(2y/x\) under the
[order-B mediant rule](gfn_theta_line_circle_unit.md#a-shared-list-of-short-projections).
This includes imprimitive points \((x,y)\).

Put \(h=\gcd(u,v,\Delta)\). For an actual owner
\[
           xu+yv=Na,\qquad 2yu-xv=Nc .
\]
Thus \(h\mid N\). Reject the equality immediately if
this fails. Otherwise divide \(u,v,\Delta,N\) by h
to obtain \(u',v',d,N'\), respectively. Then
\(2u'^2-v'^2=dN'\) and \((u',d)=1\), since any
prime dividing both must divide \(v'\) too,
contradicting the definition of h. Take the unique
\(r\in[1,d]\) with \(r u'=-v'\bmod d\). At \(d=1\)
take \(r=1\). We have \(r^2=2\bmod d\).

The two inverse coordinates are
\[
           x=(2au'+cv')/d,\qquad y=(cu'+av')/d.
\]
They are integral exactly when \(c=ra\bmod d\).
An owner therefore gives a reduced fraction in
the closed interval
\[
    \boxed{\quad\frac{r-1}{d}\le\frac ja\le\frac rd,
       \qquad j=\frac{ra-c}{d},\qquad
       1\le a\le K=\lfloor\sqrt\Delta\rfloor .\quad}
\]
Indeed a common divisor of j and a would divide c,
and \(\Delta\ge a^2\). Conversely set \(c=ra-dj\)
at each reduced fraction. Check \(a\le B\), the
discriminant and \((a,c)=1\), the two integral
coordinates, the original equality, cone and
ownership. Retain the signed weight
\(\chi_4(x)(-1)^{y/2}\) for \(N=1\bmod8\).
Upon emitting each projected integer once these
tests count every original point once. No
factorization of the projected discriminant is needed.

Distinct reduced fractions here are at least
\(1/K^2\) apart. There are at most
\(\lfloor K^2/d\rfloor+1\le h+1\) visits.
To enter the interval, find the greatest rational
at most \(r/d\) through denominator K. If the target
itself fits, use it. Otherwise take continued
fractions up to the first denominator exceeding K.
The previous convergent and the last admissible
intermediate fraction straddle the target. They
have determinant of magnitude one and denominators
summing above K, so their lower member suffices.
From a positive \(j/a\), the left neighbor has the
largest denominator \(a'\le K\) with \(ja'=1\bmod a\),
and numerator \((ja'-1)/a\). The same determinant
criterion proves adjacency. Stop below the window or
after zero. This costs polynomial bit work to enter
and per fraction, with polynomial workspace.

### When the owner is unique

At \(h=1,\ \Delta>1\), the window has length
\(1/\Delta\) and contains at most one fraction.
Equality in the spacing bound would require two
fractions both of denominator \(K=\sqrt\Delta>1\)
with determinant one, impossible. For \(\Delta=1\)
only \(a=c=1\) can have the prescribed discriminant.

Across opposite signs with \(h=1\), possible
directions \((a_1,c_1),(a_2,c_2)\) satisfy
\(a_1c_2+a_2c_1=l\Delta\) with \(l=0,1,2\),
by the opposite residues and \(a_j,c_j\le\sqrt\Delta\).
But
\[
     (2a_1a_2+c_1c_2)^2=(1+2l^2)\Delta^2,
\]
excluding one. At zero both directions equal
\(0/1\) and the cone requires \(v>0\). At two
both equal \(1/1\) and the cone requires \(v<0\).
Thus at most one owner survives both signs.
In particular, if \(N\) is prime and \(\Delta<N\)
every surviving hit is unambiguous.

For \(h>1\) even a fixed sign can give multiple
owners. At \(B=10,\ N=2285633,\ \Delta=119,\
u=11662,\ v=119\), the two outputs
\((a,c,x,y)=(8,3,1571,302),(10,9,1969,892)\)
both contribute \(+1\). At \(B=2,\ N=497,\
\Delta=7,\ u=42\) both \(v=-7,+7\) work,
giving \((x,y)=(23,4),(25,8)\) at \(c/a=1/2\).
Whenever \(1<\gcd(\Delta,N)<N\), a search interested
only in prime positions could permanently zero the
certified composite rank, discarding any earlier
partial contribution. That can change the signed
integer answer. The full window keeps it exact.

## Aggregate cost including all common contents

On the [specified progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
write
\[
   N=1+Fkw,\quad F=2^sP,\quad s=112000000,\quad
   k=1+3i,\quad 0\le i<2^{23}.
\]
Here \(w=w_0+6j\) is uniform on \(W>2^{171700000}\)
starts, \(P=\prod_{5\le p\le 2^{25}}p\) over primes,
\(2^{48402916}<P,\ \omega(P)=2063687\). The inputs
are distinct, nonsquare and free of prime divisors
through \(2^{25}\). Use \(X=2^{166096418}>\sqrt N\),
\(B=2^b,\ 54580000\le b\le54582000\), and
\[
           D=2B^2,\qquad V=4X/B.
\]
Count **every** supplied exact equality at every
\(1\le\Delta\le D\) with \(|v|\le V\), even before
testing for a direction. In particular this covers
the direction-independent window from
\(\sqrt{\Delta N/2}\) to that center plus
\(2X/(\sqrt\Delta B^2)\), by subtracting squares.
The original direction has \(|v|\le x/B<V\),
so larger projections can be rejected immediately.
One content test is charged to each supplied hit.
The additional expected total number of fraction
visits over the full panel is below \(2^{51300000}\).

### Counting by the two divided coordinates

If \(h\mid N\), then h is odd and prime to Fk.
Fix h, \(d=\Delta/h\), k and \(v'=v/h\). We need
\[
       2u'^2\equiv v'^2+d/h\bmod d Fk,\qquad
       0<u'<4X\sqrt{d/h},\qquad (u',d)=1.
\]
Here \(d/h\) in the congruence means d times the
inverse of h modulo **Fk**. It is well-defined
modulo \(d Fk\) even when h shares primes with d.
Every such \(u'\) gives at most one w by the
original equation. The divisibility in the
congruence follows by multiplying
\(N/h=1/h\bmod Fk\) by d. Extra solutions from
the enlarged start or coordinate ranges cost us
only an upper bound.

The odd part of the modulus allows at most
\[
            2^{\omega(d)+2063687}\,2^{25}
\]
roots. At odd primes of d the required unit
condition gives at most two lifts of any order.
At other odd primes there is one wheel power
plus the valuation in k. Use at most two roots
at the first power and charge every additional
digit by its prime, at most \(k<2^{25}\) combined.

For the binary part put \(m=s+v_2(k)\le s+24\).
If d is even, \(u'\) is odd and \(v'\) is even,
so \(4\nmid d\). There are at most eight roots
modulo \(2^{m+1}\) by division by two and the
unit square bound. If d is odd, \(v'\) is odd.
Put \(e=\min(m,v_2(hv'^2+d))\). Then there are
at most \(8\cdot2^{e/2}\) roots modulo \(2^m\).
Indeed after dividing by two, a nonzero right
side of valuation \(2l\) allows at most four
unit roots times \(2^l\) lifts. A zero right
side allows \(2^{\lfloor(m-1)/2\rfloor}\)
roots before restoring the free upper bit.
For even d take \(e=0\).

### Averaging the binary singularity

Partition \(h\in[H,2H),d\in[J,2J)\) into binary
blocks, \(HJ\le D\). Then \(H\le D<V\) and
\(|v'|\le V/H\). Fix d. For odd d, a requirement
\(e\ge l\) at \(1\le l\le m\) fixes h in one
class modulo \(2^l\) at a given odd \(v'\).
At a given odd h it fixes \(v'\) in at most four
classes. Counting the longer coordinate by its
periods bounds the number of pairs by
\[
 \min\{3(V/H)(H2^{-l}+1),\,4H(2(V/H)2^{-l}+1)\}
         \le 8V2^{-l}+4\sqrt V.
\]
The right side alone also covers \(l=0\) and
the even d case. Summing with weights \(2^{l/2}\),
\[
     \sum_{h,v'}2^{e/2}
              \le64\left(V+\sqrt{V2^{s+24}}\right).
\]
The constant accounts for both geometric sums.
Replacing every binary singularity by its
worst-case root count would lose this estimate.

Each residue gives at most
\(1+4X/(F\sqrt{HJ})\) values of \(u'\).
Charge \(h+1\le4H\) fraction visits per value.
The weight over d is at most
\[
 \sum_{J\le d<2J}2^{\omega(d)}
       \le\sum_{d<2J}\tau(d)
       \le 2J(1+\log(2J))<2^{28}J
\]
by the divisor sum, using natural logarithms.
There are fewer than \(2^{54}\) pairs of blocks.
Since \(HJ+4X\sqrt{HJ}/F\le 2D\), summing
also over ranks and dividing by W bounds the mean by
\[
 \frac{2^{23+54+28+2+6+3+25+2063687}}{W}
        (2D)\left(V+\sqrt{V2^{s+24}}\right)
                 <2^{51300000}.
\]
This counts a signed v in each equality and
requires no probabilistic independence. The
inequality leaves the identification of those
exact equalities and every failed square test
to the outer scan.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_recover.py
~~~

The [replay](gfn_theta_line_circle_recover.py) compared
5,191 rational intervals to literal reduced fractions.
Closing the upper edge mattered on 1,134 intervals.
At orders 2, 5, 9 and 17, holding out the last
range of \(N=1\bmod8\) from 1,033 through 3,073,
the 576 level checks covered 5,568 signed projected
equalities. Of these 1,955 failed the content test.
The 5,116 fraction visits matched all 334 true
points, including 49 imprimitive points. There
were nine repeated discriminant groups, 35 points
requiring the shared-content path, 33 at zero v,
167 requiring negative v, and nine with \(c=0\).
Three unsigned hits admitted multiple outputs.
The primitive check rejected eight direction
candidates. Resetting a certified composite
changed 46 signed answers. Both explicit ambiguity
examples above passed independent direct angle tests.
All nonsquare signed answers agreed with the
positive definite Gaussian formula.

The binary check passed 352 root counts and 1,224
valuation tails, including 91 counts exceeding the
unit-only ceiling. The physical inequality passed
all 2,001 widths. Final M4 run .13 CPU / .15
elapsed seconds. With pilots and witness searches
the total was .53 CPU / .67 wall seconds, peak
19,349,504 bytes. No training, production labels,
GPU or cloud.

The expected fraction work is a small addition to
the [outer filtration cost](gfn_theta_line_circle_auxiliary.md#work-comparison)
at \(b=54580611\). The interval scan and any
new discriminant schedule still require separate
pricing. Keep 75 days of preparation and reserves,
7,390,834.534344016 seconds each for deterministic
proof and independent replay, and 10,295,930.931
seconds for the reader and overruns. No measured
campaign saving, 0% and 1.0000×. The [matched
projection](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
remains 112,704.968230 / 113,828.111210 T4-years
nominal / .99 density for just over 50%.
