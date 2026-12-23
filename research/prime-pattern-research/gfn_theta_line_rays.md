# One arithmetic segment per residue on a narrower prime progression

## Protocol before controls · December 21, 2026

Test whether the [short lift](gfn_theta_line_lift.md)
still admits bounded work per residue when dropping
the full odd signature and reducing the common
binary exponent to 56 million or below. Let
\(C=2^t\mid J,T\), \(H=JT\), and keep
\(1\le x\le L,\ 1\le y\le U\). Predict the solution
set of the linear short equation is one arithmetic
segment when \(C>4LU\). Recover it by integer lattice
reduction and one perpendicular projection, allowing
empty and singleton intersections. Seek cases where
a longer segment occurs even with that bound. Require
the algorithm to work on both increasing and decreasing
lines. Try to falsify it when the determinant bound
is dropped.

Reserve one prime q from the wheel for T, with q
three modulo four, in the top \(1/1024\) of the
interval through \(2^{26}\). Predict that one quadratic
congruence on the segment gives at most two surviving
positions with \(q^{2b}\mid T,\ q^b>L\), regardless
of the size of the segment. Handle vanishing leading
term, repeated roots, odd discriminant valuation,
steps sharing factors and endpoint orientation.
Try to obtain more than two with insufficient exponent.
Compare against every coefficient triple modulo 49,
and two higher precisions on small primes with
exhaustive root enumeration for selected triples.

Use two tests on the prime progression itself. Compare
to direct per-digit inversions on all unit residues
for small panels, and on a separate larger common
shift. Compare all actual central pairs to independent
trial division over the same coefficients, retaining
the exact coprime-pair rule and both small and large
partners. Include a fixture with a long provisional
segment if the small screened panels have none.
Reject on any discrepancy or missing boundary.

Check physical bounds for \(t=56000000,52000000\),
then lower J by a further factor of \(2^{6000000}\)
and try \(t=49000000\). Keep total binary shift
112 million and charge proof, independent verification,
every group and all answers. No target arithmetic,
GPU, cloud, fitting or physical labels. Aim for
one low-priority M4 CPU second including controls.

### Extensions after the first pass

All small panel tests passed. The five 15-hit fixtures
left no q-filtered hits, so also test all smaller
\(3\bmod4\) primes below 500 above 15 for the same
fixture. Check a full solution with two surviving
indices at another precision if possible. Keep the
same one-second total CPU goal.

With the exact unitary marker also try smaller J
without requiring the ordinary false-mark bound.
Use \(h=137096403,\ t=87000050,\ b=1116000\) with
one rectangle, and \(h=127096403,\ t=78375050,\
b=1501000\) in 105 bands of x with ratio
\(2^{375000}\). Check symbolically that each band
has room in the determinant bound, the left and right
endpoints are covered and more than \(2^{80000}\)
starts remain. These cases use the lower wheel through
25 bits in J and the upper wheel in T. Test the band
translation against independent enumeration on small
rise and fall slopes before using it.

## One row of the short congruence

Use the [linear progression](gfn_theta_line_linear.md)
with \(M=332192808,\ n=5420000,\ K=16259998\) and
\(k=1+3j\). For a fixed J write \(H=JT,\ T=T_0w\)
and \(C=2^t\mid J,T_0\). The [earlier lift](gfn_theta_line_lift.md#the-short-and-the-unbalanced-branches)
describes a proper pair \(A<B,\ AB=1+Hk\) by
\(A=d+Jx,\ B=e+Jy\) where \(1\le d<J,\ (d,J)=1\)
and \(e=d^{-1}\bmod J\). Define
\(E=d^{-1}\bmod JC\). The necessary and sufficient
condition modulo JC is
\[
               y=ax+b_0\bmod C,\qquad
 a=-e^2\bmod C,\qquad b_0=\lfloor E/J\rfloor.
\]
Indeed \(J^2=0\bmod JC\). The calculation uses
the dyadic part alone and is common to every w.

On \(1\le x\le L,\ 1\le y\le U\), if \(C>4LU\)
the solution set is one arithmetic segment, possibly
empty. First, two differences have determinant zero
modulo C by the linear relation, and absolute determinant
below \(2LU\). Hence all solutions are collinear.
The integer lattice on a line has equal spacing.
A direct construction avoids repeated prefix searches.

Scale the points to \((Ux,Ly)\). The translate is
\((0,Lb_0)\) and a basis is \((U,La),(0,LC)\).
Reduce it by two-dimensional Gauss reduction, retaining
a shorter vector u, the other v and positive determinant
\(D=CLU\). Nearest-integer subtraction gives
\(\|v\|\ge\|u\|,\ 2|u\cdot v|\le\|u\|^2\). Hence
\[
    D\ge\sqrt{3}\|u\|^2/2,\qquad
    D^2/\|u\|^2\ge\sqrt{3}D/2>2(LU)^2 .
\]
Parallel lattice rows are separated by \(D/\|u\|\),
larger than the box diagonal. The only possible one
is nearest the center z. Its v coefficient is the
nearest integer to \(\det(u,z-(0,Lb_0))/D\).
Undo scaling and clip the u coefficient against
both coordinate intervals by signed integer division.
For a band starting at s, first translate x to
\(x-s+1\), replacing \(b_0\) by \(b_0+a(s-1)\).

Let \((u_x,u_y)\) be the step after undoing scaling.
Together with the other unscaled basis vector it has
absolute determinant C. Thus \(\gcd(u_x,u_y)\mid C\).
This last condition is important for the next filter.
No sign restriction on the slope is used.

## At most two filtered indices per row

Reserve a prime \(q=3\bmod4,\ q\nmid J\), with
\(q^{2b}\mid T_0,\ q^b>L\). For a nonempty row take
its first pair \(A_0,B_0\). On the index i test
\[
        f(i)=(A_0+Ju_x i)(B_0+Ju_y i)-1
                    =\alpha i^2+\beta i+\gamma
                    =0\bmod q^{2b}.
\]
There are at most L positions because at each x
there is at most one admissible y. At least one step
component is a q-unit since C is dyadic. If exactly
one is a unit then f modulo q is linear with unit
slope, or constant minus one. The former has a unique
simple lift. If both are units, complete the square
\[
        (2\alpha i+\beta)^2=\beta^2-4\alpha\gamma
                                    \bmod q^{2b}.
\]
For zero discriminant this gives a single class
modulo \(q^b\). An odd valuation below \(2b\) is
impossible. For valuation \(2s<2b\), divide the
discriminant by \(q^{2s}\), take a root modulo q by
the exponent \((q+1)/4\), verify and lift it with
Newton doubling to \(q^{2b-2s}\). The two signs give
two classes for i modulo \(q^{2b-s}\), with at most
one in-range index per class. The checker strips
powers by repeated division on tiny controls. A large
implementation can locate the valuation by binary
search on divisibility by powers of q. This bounds
the number of roots inspected independently of the
segment length. Arithmetic width and reduction costs
still scale with the parameters.

For each returned index restore A,B, require
\(A<B,\ (A,B)=1\), exact divisibility of \(AB-1\)
by H, and the prescribed coefficient residue and
interval. Across all starts, \((AB-1)/(JT_0)\)
could equal at most one wk by the [disjoint interval
calculation](gfn_theta_line_shared.md#which-information-can-be-reused).
The extra unbalanced case \(A=d<J\) has inverse
\(B=d^{-1}\bmod H\) when \((d,H)=1,\ d>1\), since
the full wheel forces all proper factors above K.
Retain this separate branch once per d. Include the
trivial pair per slot.

## Physical choices and supply

Write \(h=\lfloor\log_2 J\rfloor\), and use the
[smooth padding](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
just above \(2^h(1+2^{-26})\) on each \(J_0\).
Every prime in its extra multiplier is below 37,537,000.
Trial division certifies
\(q=67108859\) and the three optional primes
67,108,819, 67,108,763 and 67,108,747. They are
all three modulo four, exceed the padding limit and
satisfy \(q^{100}>2^{2599}\). The upper bound on
the wheel logarithm is 96,987,712. The odd 25-bit
wheel has 48,402,919 bits, so the upper half above
\(2^{25}\) uses fewer than 48,584,794 bits.

For the first four rows of the table put the whole
odd wheel from five through \(2^{26}\) in \(J_0\)
except q and, in the second row only, the three
optional primes. Use \(\nu_2(J_0)=112000000-t\)
and \(T_0=Cq^{2b}\) times the optional primes when
retained. For the final two rows put the wheel
through \(2^{25}\) in \(J_0\), use \(\nu_2(J_0)=t\)
and put the upper half in \(T_0\) with q at exponent
\(2b\) and all other odd primes there at exponent one.
The conservative estimates below even allow charging
the initial copy of q twice. Every \(\log_2 J_0<h-48\).

Select the odd w in the single class modulo six giving
\(H=1\bmod3\) in \([2^M,2^M(1+2^{-26}))\). The last
column uses \(W\ge2^{M-26}/(6JT_0)-1\).
Each row is a separate panel design.

| h | t | b | Bands | Strict lower bound on \(\log_2 W\) |
| ---: | ---: | ---: | ---: | ---: |
| 166,096,403 | 56,000,000 | 1 | 1 | 110,096,322 |
| 166,096,403 | 52,000,000 | 1 | 1 | 114,096,244 |
| 166,096,403 | 43,000,000 | 1 | 1 | 123,096,322 |
| 160,096,403 | 49,000,000 | 231,000 | 1 | 111,084,374 |
| 137,096,403 | 87,000,050 | 1,116,000 | 1 | 1,479,530 |
| 127,096,403 | 78,375,050 | 1,501,000 | 105 | 84,530 |

Put \(\ell=166096404-h+12,\ L=2^\ell,\ U=L^2\).
For \(A\ge J\), \(1\le x\le y\) and
\[
             xy<Tk/J<2^{M-2h}K<U,
\]
so \(x\le L,\ y\le U\). For the first five rows
\(t>2+3\ell\). For the last row split x into
\([s,2^{375000}s)\) clipped to \([1,L]\), taking
\(s=2^{375000i},\ 0\le i\le104\). The width times
the y bound \(U/s\) is at most \(2^{375000}U\).
Here \(t>2+375000+2\ell\), and all bands satisfy
the row and q conditions. There are at most 210
filtered central assignments per residue across
the entire set of starts. This reduces the raw
group width by a factor close to \(2^{39000000}\)
relative to the [shorter signature table](gfn_theta_line_signature.md#a-shorter-common-table).
The new width still exceeds \(2^{127096403}\).

## Odds, costs and controls

The exact coprime parity remains valid even for a
112-million-bit shift s. Every N is two modulo three
so excludes even powers. An odd power root would be
one modulo \(2^s\), yet below \(N^{1/3}<2^s\).
Use the [base-three proof and small discriminator](gfn_theta_line_linear.md#certificate)
as required by the shift, with independent replay.
All estimates here retain the exact marker. The
shorter supply does not automatically carry the old
ordinary false-mark estimates. Any replacement by
ordinary parity needs its own square-tail bound.

Under the [same fresh-column and concentration
assumptions](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
the conditional 25-answer floors are .504189345533
nominal and .500894710352 at .99 density. Reserve
75 days for setup, generation, retries, checkpointing
and handoff, with overruns charged to the reader.
At twice the generic 6.6899224 ms tariff, proof and
independent replay each need up to \(664385670-s\)
operations. The remaining reader budgets are
10,295,930.931 seconds on the first four rows,
11,955,034.362 seconds on the fifth, and
11,493,429.716 seconds on the sixth, rounded down.
The full sum of residue groups, including their
inverse, lattice and large-power arithmetic costs,
has no implementation near these prices. Credit
0% total saving and 1.0000× against the matched
[GFN campaign](gfn_wave_quantile.md). The projected
50% totals remain 112,729.032848 / 113,852.375993
T4-years. There are no measured target labels.

The [checker](gfn_theta_line_rays.py) gave the
following complete panels at \(J=55C,\ T=49C\),
\(k=1,4,7,10\), and \(L=3,\ U=10\). All actual
pairs matched literal trial division, including
all unbalanced cases. The independent per-digit
inversion matched every lattice point.

| t | Unit groups | Short hits | Multi-hit rows | After q | Central pairs | All proper pairs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 2,560 | 599 | 32 | 9 | 0 | 9 |
| 8 | 5,120 | 583 | 10 | 10 | 2 | 14 |
| 9 | 10,240 | 633 | 6 | 14 | 0 | 6 |

Another 248 arbitrary rows and 360 translated band
controls matched. At \(C=4,\ L=U=6\), the equation
\(y=x\bmod4\) has the noncollinear triple
\((1,1),(1,5),(2,2)\). At \(C=4096,\ J=C^2,\
d=1+5C\), the 15-hit segment yielded no q-filtered
hit in 52 tests including the five repeated pilots.
A targeted control at \(C=2^{26},\ J=C^2,\
d=1+11C,\ L=6,\ U=121,\ q=7,\ b=1\) achieved
two filtered hits \((3,117),(4,116)\).
These are provisional positions before the final
panel and orientation tests.

Among all 117,649 triples modulo 49, 343 lacked
a unit and were ineligible. The other 117,306
agreed with literal evaluation through length seven,
including 882 two-hit triples. All 153 higher
precision controls matched at \(7^4,11^4,7^6\).
On a longer segment \(i^2=0\bmod49\) accepts
0, 7 and 14, illustrating the width requirement.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_rays.py
~~~

Final M4 run .21 CPU / .21 elapsed seconds,
peak 17,629,184 bytes. All replays and the positive
fixture search took .64 CPU / .69 elapsed seconds.
No GPU, cloud or fitted model. Independent audit of
this combined construction is pending. Next compare
the dyadic alternative and investigate whether
several d share a reduced row computation without
enumerating the remaining exponential width.
