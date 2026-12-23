# An ordinary parity on a wider second coordinate

## Protocol · 2026-12-19

Try to eliminate the last square dilation. Keep the five
independent starts and 24 questions of the
[conditional plan](quadratic_line_radius_strip_singular_grid_cmspinbudget.md).
Use the [two-coordinate norm](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md)
with \(W=48000000,\ B=2^{20},\ C\) the odd primorial to \(B\).
Let \(d=K-W,\ R=K-d/2\). Use \(M=W-75,\ U=R-75-2B\)
uniform bits for \(v,u\) respectively. Drop the initial
power of two in \(y\) from \(d\) to \(d/2\).
Use the selected ordinary divisor parity \(\tau(N)/2\bmod2\)
after removing primes through \(B\). Aim for a total
false-mark charge below .001 across every slot in the
five groups, including adaptive descendants.

For \(N=P b^2\) first charge prime divisors of \(b\)
above \(2^{42}\). Try root progressions, then pack
differences in the rescaled plane, then bound large
squares using representations by \(x^2+r q^2=2y^2\).
Average the number of ideals over the whole interval of
possible second coordinates. At smaller primes count
pairs and repeated factors directly, then apply the odd
ideal upper sieve to a single prime cofactor. Include
common divisors even at inert primes. Check the local
lattice identities, packing counts, ideal bounds, selection
and ordinary parity on complete tiny intervals, then test
a larger disjoint interval. Use controls dropping nonunit
roots, ignoring the final mask and treating ordinary marks
as primes. Reject an exact step on any discrepancy.

Price the actual mask, proof path, independent replay,
terminal sieve and prior acquisition and reserve charges.
Keep the new prime moment bounds explicit as hypotheses.
Charge a failed distance check against the whole schedule.
No production size powers, GPU or cloud runs.

## Population and query

Put \(K=166490646,\ H=2K+3=332981295,\ W=48000000\).
The [dense trace proof](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
uses
\[
\begin{gathered}
 d=118490646,\quad R=K-d/2=107245323,\quad B=2^{20},
 \quad C=\prod_{3\le p\le B}p,\\
 M=47999925,\qquad U=105148096,\\
 Y=2^{R+1}-Cu,\quad y=2^{d/2}Y,\quad
 x_i=1+2^{d-1}(27+90v+i2^{W-a}),\quad N_i=2y^2-x_i^2 .
\end{gathered}
\]
Independently sample \(0\le u<2^U,\ 0\le v<2^M\)
anew for each of the five lags \(22,22,21,20,20\).
Since \(C<2^{2B}\) by the
[dyadic binomial bound](quadratic_line_radius_strip_singular_grid_cmspinmaskseven.md),
\(Cu<2^{R-75}\). The position ranges, digit counts
and selection at five hold on the entire box. One
distance failure anywhere is charged as a lost run.
At a fixed \(u\) and lag, all \((i,v)\) give distinct
labels by the sign \(x_i=1\bmod4\) and disjoint
intervals. Thus \(2^M\) distinct starts are available
even without using variation in \(u\).

In fact a **prime** cannot recur at a fixed lag across
two different \(u\)'s. For a prime \(P\), the two
elements \(x+y\sqrt2\) of norm \(-P\) generate equal
or conjugate ideals, so after conjugation they differ
by a norm-one unit \(\pm(3+2\sqrt2)^j\).
For \(j\ne0\) the coefficient of \(\sqrt2\) in this
unit has valuation \(1+v_2(j)\), by the odd-power
binomial expansion and repeated squaring with odd
real part. The odd \(x\) and common factor \(2^{d/2}\)
of each \(y\) force \(2^{d/2-1}\mid j\). Yet both
absolute embeddings are below \(2^{K+3}\) and above
\(2^{H-25-K-3}\), by their product. Their ratio is
below \(2^{28}\), impossible for such a nonzero \(j\).
The signs follow from \(y>0\) and \(x=1\bmod4\).

Strike the positions with a prime divisor through \(B\).
For each addressed subset of the survivors return
\[
               \sum_i\tau(N_i)/2\bmod2 .                        \tag{1}
\]
Here \(\tau\) counts positive divisors. Each label is
seven modulo eight, so the bit is one exactly when
\(N=P b^2\) for a prime \(P\) with \(v_P(b)\) even.
Indeed the unique odd exponent must be one modulo four.
Primes are always marked. A false mark needs \(b>1\)
with all prime divisors above \(B\).

Equivalently the answer is one coefficient
\[
 [q^{2y^2}]\left(\sum_i q^{x_i^2}\right)
           \Delta_5(\Delta+\Delta_{25})^2
\]
by the [binary theta identity](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md),
where \(\Delta_j=\sum_{n>0,\ n\text{ odd}}q^{jn^2}\).
The offset sum includes the preliminary mask. The
square-dilation sums of the four- and eight-factor
versions have disappeared. The target and mask are
both part of the computation.

## Three bounds for large square divisors

Work at one fixed slot. Write \(S=2^{42}\),
\(Q=2^{U-128}\), \(Z=2^{M+U-128}\).
For any prime \(q>B\), the condition \(q^2\mid N\)
is the union of at most three additive subgroups in
the \((x,y)\) plane. They are the two lines
\(x=\rho y\bmod q^2,\ \rho^2=2\bmod q^2\) when they
exist, and \(q\mid x,y\). In particular the common
subgroup matters also for inert primes. A difference
in one subgroup has norm divisible by \(q^2\).

**From \(S\) through \(Q\).** For \(S<q\le Q\) fix
\(v\) first. In each line the slope in \(u\) is a unit,
so the probability is at most \(q^{-2}+2^{-U}\).
Charge the common subgroup by
\((q^{-1}+2^{-M})(q^{-1}+2^{-U})\).
Summing over integers and retaining the harmonic factor
in the cross terms gives at most
\[
       3/S+3\cdot2^{-128}+2(U+1)2^{-M}.
\]

**From \(Q\) through \(Z\).** On dividing a difference
by \(2^{d/2}\) we obtain the differences of coordinates
\((90\cdot2^{d/2-1}v,-Cu)\).
Put \(T=2^{R-75}\). The side lengths are bounded by
\(45T,T\), since \(M+d/2=R-75\). In any square of
side \(q/2\) two distinct points would have nonzero
norm by irrationality of \(\sqrt2\), with absolute
value below \(q^2\). Each subgroup therefore receives
at most one point in each such square. Charge
\[
  \frac3{2^{M+U}}\sum_{Q<q\le Z}
                (1+90T/q)(1+2T/q)
       \le 3\cdot2^{-128}+2^{-256}.
\]
The last two exponents before small factors are
\(R-75-M-U=-45902773\) and
\(2(R-75)-(U-128)-M-U=-43805493\). Here again an
integer sum suffices.

**Beyond \(Z\).** Write \(r=N/q^2<2^L\) with
\(L=H-2(M+U-128)=26685509\). Conditional on \(u\),
bound all solutions to \(x^2+r q^2=2y^2\).
The elements \(x+q\sqrt{-r}\) of the maximal order
of \(\mathbb Q(\sqrt{-r})\) give at most
\(6\tau(2y^2)\) possibilities. At each prime power
\(p^e\) there are at most \(e+1\) ideals of that norm,
and each principal ideal has at most six generators.
This includes square and nonsquarefree \(r\). The
coordinate \(x\) fixes \(v\) at the specified slot.

Now \(\tau(2y^2)\le(d+2)\tau_3(Y)\), because
\(2e+1\le\binom{e+2}{2}\). Average using **every**
positive \(Y\le2^{R+1}\) instead of just this progression.
Since \(\sum_{n\le X}\tau_3(n)\le X(1+\log X)^2\)
by the ordered triple count, the debit is at most
\[
 6(d+2)(R+2)^2\,2^{L-M+2B+76}<2^{-256}.
\]
The exponent is \(-19217188\). This estimate pays for
every possible residual and the entire enlargement of
the box. It bypasses the unresolved large-square range
of the [earlier fixed-center calculation](quadratic_line_radius_strip_singular_grid_cmdebris.md).

## The small primes of the square cofactor

It remains to treat \(B<q\le S\). For two distinct
such primes dividing \(b\), use the three subgroups for
each and CRT. For \(q^2\mid b\), use the five
[fourth-power subgroups](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md).
Every single subgroup at these respective moduli has
density \(1/q^2\) or \(1/q^4\) in a complete box.
The largest CRT modulus is \(2^{168}\). Relative
inflation is bounded by
\((1+2^{168-M})(1+2^{168-U})<1+2^{-254}\).
Summing over integers, the two charges per position are
bounded by this multiplier times \(9/(2B^2)\) and
\(5/(3B^3)\), respectively.

For \(b=q\) alone the quotient \(N/q^2=P\)
is larger than \(2^{H-25-84}\).
Use the [odd ideal upper sieve](quadratic_line_radius_strip_singular_grid_cmdebris.md)
up to \(2^J,\ J=\lfloor M/2\rfloor-512=23999450\).
Condition on \(u\).

* If \(q\nmid Y\), use at most two progressions
  modulo \(q^2\) in \(v\). In each the quotient has
  one simple root at \(q\), by the unit derivative.
* If \(q\mid Y\), use one progression modulo \(q\)
  in \(v\), dividing both \(x\) and \(y\) by \(q\).
  The slope of \(x/q\) is still a unit at all active
  primes. This branch is needed for inert \(q\) too.

At active primes the usual two roots can drop to one
only at primes dividing \(qY\). Since \(Y\) is a unit
at all odd primes through \(B\), there are at most
\(h=\lfloor(R+1)/20\rfloor+1\) lost factors. Bounding
by consecutive integers, their multiplier including
the inert-prime removal is at most
\[
      (4/\pi)\prod_{j=1}^h (B+j)/(B+j-1)
       =(4/\pi)(1+h/B)<8.
\]
Thus the denominator is at least \(I/8\) where
\(I=.6232\cdot.6931(J-20)/2=5183155.9371228\).
The per-class endpoint bound including rounding is
at most \(2\cdot2^{2J}(1+J\log2)^2\). At most
\(2S\) classes are needed, with total fraction below
\(2^{-920}\). Averaging the last branch costs
\(q^{-1}(q^{-1}+2^{-U})\) before the sieve,
since \(C\) is invertible at \(q\). Summing gives
\[
        \frac8I(3/B+43\cdot2^{-U})+2^{-920}.
\]

Across all 85,415,635 selected positions the single
prime costs below .000377186, two distinct primes
.000349583, a repeated prime \(1.24\cdot10^{-10}\),
and the range from \(S\) to \(Q\) .000058264.
With the packed and conic tails and the distance loss
below \(2^{-9148084}\), the total is **below .000788**.
No independent-prime or random-residue assumption is
used to obtain this union bound. It covers all dyadic
descendants at once.

## Conditional one-year allowance

The [terminal sieve transfer](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md)
still applies. Through \(B\) the normalized center
residues are unchanged. Above it the slope of \(y\)
in \(u\) is a unit, so the cross-collision average
and the order-2048 product bound apply verbatim.
The larger cutoff gives an inflation below 1.000280.
Keep the conservative 1.0023. Applied to all draws,
the prime moment assumptions are the same 5% adverse
first and second factorial moments as in the
[24-answer calculation](quadratic_line_radius_strip_singular_grid_cmspinbudget.md).
They need verification for this new population.

Striking through \(B\) on all five arrays takes at most
\(5B/4\) active prime visits, \(2.77\cdot142359399+5B/2\)
strikes and 142,359,399 index visits. At 50 microseconds,
50 ns and 10 ns respectively this fits 87 M4 seconds and
18 MB of packed masks. Allow one hour total for setup,
including mask generation, start preparation and decoding.
For the one reached bin at TF40 charge 7 and 16 chunks of
seven million bits for \(27+90v\) and \(Cu\), respectively.
The [two-input cost](quadratic_line_radius_strip_singular_grid_cmspinmaskseven.md)
is 50 microseconds per active prime including recombination
and shifts. The projected sieve takes 18.18487 M4-days.
The deterministic proof and independent replay take
**84.98235–110.12751 T4-days**.

In 365 days with 75 reserve days this leaves **6.73524–7.78296
T4-days per answer**. Debiting .002 for acquisition and
.000788 for marks and distance gives conditional floors
of **.50020447** at \(\delta=672\) and **.50224326** at
1024. The rates, prime moments and ability to extract
the masked coefficient at this price are unverified.
Journal time is outside the computation.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.py)
checked 8,880 points against the square lattices, including
81 hits and 32 missed when dropping common coordinates.
The conic bounds held for 30,192 signed representations
over 7,475 represented residuals counted by center.
Across 5,883 labels there were 2,867 selected above 13
and 970 primes, all marked. The mask through 13 removed
359 of 415 composite marks. The 56 others illustrate why
the error analysis is needed. These complete small intervals
test identities only. Independent paper review reproduced
the three large-square estimates, CRT endpoints, sieve
denominator, adverse debit and prime uniqueness argument.
Timed **.08 M4 CPU seconds**, .09 wall, peak RSS
22,020,096 bytes. No target powers, training or accelerator.
