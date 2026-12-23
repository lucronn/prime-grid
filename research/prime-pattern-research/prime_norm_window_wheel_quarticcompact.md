# Can short quartic formulas repeatedly replace long powers?

## Protocol · December 20, 2026

Use the exact bases three and six of the
[quartic proof](prime_norm_window_wheel_quarticrows.md).
Call a residue compact if it or its scaled version
\(X^2 z\) is a quotient of two degree-at-most-three
integer polynomials at \(X=2^a\), each coefficient
of magnitude below \(2^{64}\), with denominator
invertible modulo \(N\). The polynomials may depend
on the individual modulus and the stage. Test the
agent's height gap from the factorization at two,
and lift a congruence between two compact states
separated by \(s\) pure squares to a field equality
for the full physical panel. Require an explicit
forbidden interval, including both scaled and
unscaled presentations, the final Euler suffix
and direct powers of the exact small bases.

Prove a density bound for compact inputs on the
actual signed chain. Check the exponent nontriviality
and segment count for the entire multiplier grid,
then compare the exact spacing extremum against
independent combinatorial counts. Test integer
norms by multiplication matrices and polynomial
resultants at all signs on small cases. Check the
local unit claim and negative examples. Include
a genuine modular alias beyond the lifting limit,
looking specifically at \(a=40\cdot2^{21}\);
check its eligible and TF17 counts, without
assigning primality to survivors. Price the best
possible single-step saving from compact inputs
on the M4 and T4 calendars. Keep this separate
from unbounded jumps or operations on dense states.
One low-priority M4 thread, no target powers, GPU,
cloud or new holdout labels.

### Refinement before the grid check

A formal power of a compact state also bounds the
discriminant of its source's primitive minimal
polynomial by the Vandermonde inequality. Compare
the squarefree part of the quartic discriminant
to that ceiling at every signed multiplier, with
exact integer powers. On the negative rows try
the additional totally-real height bound from
\(x^3-x\). Record which rows strengthen the
uniform separation. Check maximal occupancy
by a finite-state optimization independent of the
cluster argument. Use the complete prime table
through the square root of the maximum discriminant.
This small calculation concerns fixed polynomial
invariants only.

### Small-discriminant refinement after the initial run

The first bounds left only \(v=1\) at gap ten
and \(v=5,7,11\) at gap nine. A preliminary scan
of the monic norm-one case at \(v=1\) left four
polynomials meeting the upper resolvent sign, all
with impossible middle coefficient minus five.
Confirm using a full primitive quartic enumeration
for these four rows. Allow nonmonic polynomials.
At gap nine use Mahler ceiling \(3/2\) for \(v=1\)
from its smaller source height. At gap eight use
\(23/10\) for all four. Require discriminant square
class, coefficient bounds and resolvent tests for
the two conjugate pairs. Count remaining polynomials
before strengthening any density bound. Record
the prior and revised limits.

The resolvent test reduced the worst gap to nine.
Test sharpness at gap eight on that row using
the ratio of positive and negative 128th powers
of the defining quartic unit, reduced separately.
Verify the inverse and coefficient bounds at both
signs. Require a reproducible physical congruence,
without any claim that the chosen unit is reached
on a proof trajectory.

### Device price update

The [complete T4 timing](prime_norm_window_wheel_quarticdevice.md)
is now available. Recheck its archived measurements,
the revised 11-release schedule, and both the forward
and reverse clocks. Use the same independent
108-unit proof allowance. Compare the unmodified
and optimistically discounted paths on that queue.
For one year also compute an optimistic slot limit
giving the entire TF17 pool to a free ranking
method, with no later sieve or shortages. Use
the earliest exponent for every slot. Keep the
full setup, proof and reserve, and distinguish
any path that stops early on a trivial residue.

### Counting exceptional states at the one-year boundary

The initial uniform discount would just admit three
attempts, at 365.141 days including the full reserve.
The compact gap at eight on \(v=1\) is sharp for
arbitrary inputs, but only 16 primitive polynomials
survived the resolvent test there. A successful
Euler path cannot reuse a residue within one pure
squaring segment. Count distinct possible sources
separately from the spacing rule. For seven-square
pairs enumerate a superset of primitive quartics at
Mahler ceiling \(21/4\) on all rows. Require positive
discriminant with the correct square class. Compare
two independent counts, keep all matches even if
the polynomial is reducible and grant four possible
sources per match. Test whether requiring just one
successful path eliminates the third full slot, even
allowing the earlier uniform discount on two other
nontrivial paths. This leaves early-abort algorithms
and cheaper proof paths outside the bound.

## Results · December 20

### Lifting a short chain to characteristic zero

Put \(f(T)=T^4+tT^3+vT^2+1,\ X=2^a,\ N=f(X)\).
The [irreducibility check](prime_norm_window_wheel_quarticrows.md)
gives a quartic field \(K=\mathbb Q(\alpha)\) for a root
of \(f\). Modulo two the polynomial factors as
\((T+1)(T^3+T+1)\), squarefree. The Galois group
therefore contains a three-cycle, incompatible with
a system of two blocks of size two. There is no
quadratic subfield. The degree-one place embeds the
field into \(\mathbb Q_2\), so its roots of unity
are just the two signs.

Use absolute logarithmic heights in bits. Mahler's
bound gives \(4h(\alpha)\le\log_2\sqrt{v^2+3}<8\).
For a compact presentation \(U/W=P/(T^k Q)\)
with \(k=0,2\), the projective height after evaluation
at \(\alpha\) is at most
\(H=66+5\cdot2=76\). Each polynomial has coefficient
one-norm at most \(2^{66}\) and degree at most five,
and \(\alpha\) is an algebraic integer. A permitted
denominator cannot vanish identically in the field.

Write two presentations as \(U/W,P/R\), with
\(m=2^s\) relating the residues by powering. Then
\[
 N\mid\operatorname{Norm}_{K/\mathbb Q}
 (U(\alpha)^mR(\alpha)-W(\alpha)^mP(\alpha)).
\]
The integral resultant is in the ideal generated by
the two polynomials. Evaluation at \(X\) proves the
divisibility even for composite \(N\). Multiplying
the archimedean estimates from the same coefficient
bounds, the absolute norm is at most
\(2^{4(1+(m+1)H)}\). For \(s\le20\) this is less
than \(2^{4a-1}<N\) on the whole panel. Hence the
power relation holds in the field, and the first
lift \(\eta\) has \(h(\eta)\le H/m\). Equality
of lifts implies equality of the actual residues
by reducing the cleared polynomial identity.

A nonzero nonunit has height at least \(1/4\) by
the finite places applied to it or its reciprocal.
For an algebraic unit the two residue fields at
two give \(\eta^7=1\bmod2\), hence \(\eta^{14}-1\)
is divisible by four. At the degree-one place an
odd square is one modulo eight. Thus the norm is
divisible by \(2^9\) and bounded in magnitude by
\(2^{4+56h(\eta)}\). Excluding the two signs gives
\(h(\eta)\ge5/56\). This first forbids distances
10 to 20 for any source outside \(0,\pm1\).
Moreover none of the last 20 inputs leading to
a successful Euler value can be compact since a
positive even power in \(K\) cannot equal minus one.

For a direct start \(b=3,6\) replace the bound
by \(2^{4(1+H+m\log_2 b)}\) and use \(h(b)=\log_2 b\).
This forbids compact outputs after 6 through 25
initial squares of three and 5 through 24 of six.

### Stronger separation by multiplier

Every nonrational lift generates \(K\). The discriminant
of its primitive defining polynomial has the square
class of
\[
 D_v=16v^4-4v^3-128v^2+144v+229.
\]
The change of rational basis contributes a square,
as does the sixth power of the leading coefficient.
Hadamard's inequality on the four Vandermonde rows
bounds the absolute discriminant by
\(256\,\mathcal M(\eta)^6\), with
\(\mathcal M(\eta)=2^{4h(\eta)}\).
A nontrivial rational lift already has height
at least one. The negative rows are totally real
by the signs at \(-1,0,1\) and infinity. On the
real line
\[
 \frac{|x^3-x|}{\max(1,|x|)^4}\le\frac{2}{3\sqrt3}.
\]
At nonarchimedean places the corresponding bound
is one. The product formula gives
\(h(\eta)\ge\log_2(3\sqrt3/2)/4\).
Combining the bounds first gave 130, 25, 3 and 1
rows with respective forbidden intervals starting
at 7, 8, 9 and 10.

The four rows left above eight were \(1,5,7,11\),
all totally complex since \(T^2+tT+v>0\).
Write a primitive polynomial as
\(LT^4+AT^3+BT^2+CT+E\) with \(L>0\) and conjugate
pairs \(u,\bar u,w,\bar w\). Set
\(U=L|u|^2,V=L|w|^2,z=UV=LE\).
The pair-product resolvent
\[
 Y^3-BY^2+(AC-4z)Y+4Bz-EA^2-LC^2
\]
has roots \(U+V,2L\Re(uw),2L\Re(u\bar w)\).
Thus \(B\ge-2\sqrt z\), and for Mahler measure
at most \(C_0\) the largest root is at most
\(C_0+z/C_0\) since both \(U,V\le C_0\).
Require nonnegative value at that point. At gap
nine on row one use \(h(\alpha)\le1/4\), hence
\(H\le67.25\) and \(C_0=3/2\). The last sign check
removed all 16 matches. At gap eight use \(23/10\)
on all four rows. The counts went from 76, 4, 4, 0
to 16, 0, 0, 0, including nonmonics.

| First forbidden distance through 20 | Rows | Eligible raw labels |
|---:|---:|---:|
| 7 | 130 | 82,065,208 |
| 8 | 28 | 26,857,061 |
| 9 | 1 | 1,048,576 |

Both ends of the uniform interval are sharp for
arbitrary compact inputs. At \(v=1\) the unit \(X\)
maps after eight squares to \(X^{128}/X^{-128}\).
Reducing the numerator and denominator separately
gives coefficients of at most 40 and 41 bits for
either sign. At \(a=40\cdot2^{21}=83,886,080\),
the compact input \(2^{40}\) maps after 21 squares
to \(X=1/(-X^3-tX^2-vX)\bmod N\). The cleared
difference is exactly \(-N\). Of 76 eligible rows
there, 11 survive division through \(2^{17}\), namely
\(-109,-97,-67,-61,-49,7,25,55,91,113,115\).
Neither example shows that the proof chain visits
the selected state.

### Counting inputs on the signed chain

For a forbidden interval \(g,\ldots,20\) with
\(g\le10\), the maximum occupancy of \(n\) positions
is
\[
 g\lfloor n/(20+g)\rfloor+\min(g,n\bmod(20+g)).
\]
In a block of \(20+g\) positions, translate the
first hit to zero. Other hits are below \(g\)
or at least 21. Every cross difference is at least
\(22-g\ge g\), so it must exceed 20. There are at
least 20 empty positions if both groups occur.
A shorter tail cannot exceed either its length or
the full block maximum. Repeating \(g\) hits then
20 misses attains the formula.

At a prime the order of either base is divisible
by \(X^2\). Every preterminal exponent \(e\)
satisfies \(X^2\nmid 2e\). Before finishing the
odd multiplier the positive prefixes stay below
\(X^2/2\) except possibly the last proper prefix
\(X^2/2+tX/2+\operatorname{trunc}(v/2)\), which
is unequal to \(X^2/2\) and below \(X^2\).
The completed multiplier is odd and the final
doublings stop at the Euler exponent. A repeated
state in one pure stretch would require
\(X^2\mid e(2^j-1)\) for some \(j>0\), impossible.
The high correction and at most seven low signed
bits split the inputs into at most nine stretches.

For a full path with nontrivial inputs, the uniform
compact fraction is at most
\(9/29+81/(4a_{\min}-1)=.310345071421\) rounded
up. For a successful path, remove each source of a
pair at distance seven or eight. At seven the
Mahler bound is \(2^{304/128}<21/4\). Enumerate
the rectangular superset
\(1\le L,|E|\le5,\ |A|,|C|\le21,\ |B|\le31\)
and require the right square class and positive
discriminant at most 5,360,382. This includes even
imprimitive or reducible matches. The two invariant
formulas agreed on all 5,824,350 tuples. Nineteen
rows had matches, with maximum 1,268 on row one.
There are at most \(4(1268+16)=5136\) removed
sources per stretch since a field element gives
just one residue and each polynomial has at most
four roots. The remaining set forbids 7 through 20.
Hence the compact fraction on a winner is at most
\[
 7/27+\frac{9(7+5136)}{4a_{\min}-1}
 <.259398598.
\]

### Price and independent checks

The [checks](prime_norm_window_wheel_quarticcompact.py)
included 14,336 local units with 5,376 attaining
valuation nine, 18,432 nonunit controls, 954
determinant/resultant comparisons and forced modular
equalities, four finite-state maxima for every
length through 120 and 40,068 preterminal inputs
on 636 toy chains. The invariant check used
\(27D=4I^3-J^2\) independently of the cubic
resolvent discriminant.

Grant a free square per compact input, free recognition
and free conversion. At the [M4 price](prime_norm_window_wheel_quarticm4.md)
even the uniform discount leaves at least 4.5906
years for a full nontrivial primary. On the
[measured T4 schedule](prime_norm_window_wheel_quarticdevice.md)
with 2,193,248 slots the following are conditional
bounds for full nontrivial paths, keeping published
releases, screening, setup, corrections, 75 reserve
days and the 108.38-day independent proof. Forward
and reverse clocks agreed to within \(10^{-24}\)
years. The earlier assumed 5.444 ms price is retained
in the script only for historical comparison.

| M4 ns per phase | Baseline years | Optimistic floor, years | Maximum saving | Maximum speedup |
|---:|---:|---:|---:|---:|
| .8 | 524,656.39 | 430,744.77 | 17.900% | 1.219× |
| 1 | 524,663.08 | 515,267.91 | 1.791% | 1.019× |

Give a free ranker all 15,993,105 TF17 survivors
and omit deeper screening. Fixed charges are
184.940385 days. The earliest full primary costs
87.096901 days. Applying the uniform discount to
three slots would yield 365.140836 days. Requiring
even one winner raises this to **369.578115 days**
with the other two full nontrivial paths still at
the uniform discount. Two slots require conditional
success .29431027 each for .50 after the .002002
debit under the equal-rate model, about 3,228,978
times the nominal earliest TF17 rate. This comparison
omits any extra shortage or carry debit for the ranker.

A full calendar retains the [earlier assumptions](prime_norm_window_wheel_quarticramp.md)
on deep survival, variance, conditional success and
execution, with modeled score .500000134486. No
enrichment or speedup was observed. Early composite
termination, jumps across many squares, a cheaper
proof or a faster dense square can change the bounds.
The next check is whether the actual bases admit a
compact first return beyond the norm limit, using
the tiny top and bottom digits before reduction.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticcompact.py
~~~

The final run took 1.24 CPU and 1.34 wall seconds.
Including the preliminary checks and refinements
gave 5.54 CPU and 5.83 wall seconds on one M4 thread,
peak RSS 76,300,288 bytes. The script uses the
archived device report and census described in
the device study. No new GPU, cloud, labels or
target-size powers.
