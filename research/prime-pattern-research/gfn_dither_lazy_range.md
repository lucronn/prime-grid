# One-pass lazy carry over the entire doubled grid

The [range generator](gfn_dither_lazy_range.py) covers all 280,482,322
integers from 3,256,033,567 through 3,536,515,888 and multipliers 1
and 3. It selects at most two one-sided corrections on the input
weights and at most two quotient rows for signed recentering. All
four decisions are made when building a plan. The carry still takes
one pass. The [packed benchmark generator](gfn_dither_lazy.py) and
the full-range generator produce identical headers at both benchmarks.

## Where a signed pair can overflow

Let \(R=2^{32}, H=R/2\). The inverse must supply \(0\le x<q\)
in fields 0 and 1 and \(0\le x<2q\) in the other nine fields.
All eleven input bounds are below H. The [raw recovery formula](gfn_dither_lazy.md)
uses an interval for the signed low-word correction. Independently
evaluating the two endpoints as rationals gives

| Field | Least allowed raw weight | Greatest allowed raw weight |
| ---: | ---: | ---: |
| 0 | −1,065,353,216 | 1,223,889,422 |
| 1 | −1,056,964,608 | 1,113,770,288 |
| Remaining nine, combined envelope | −674,743,263 | 729,214,507 |

The paired product for two weights x,y and row constants u,v uses
\((x+v)(y+u)\). Every ordinary projection constant has magnitude
at most \(2^{29}+1\). The exceptional slope is multiplied separately.
In each narrow matrix row all constants have magnitude at most
506,462,208. Both cases fit even with the largest raw weight.
Likewise all narrow weights fit with every matrix constant, whose
largest possible magnitude is 1,065,353,216.

Only the first pair in matrix rows 0 and 1 needs inspection. Its
negative endpoints fit because \(2\cdot1,065,353,216 < H\).
On the positive side use these zero-based rules.

* If either wide row has column 1 above 923,594,225, subtract
  \(q_0\) whenever \(t_0>\lfloor q_0/2\rfloor\).
* If either wide row has column 0 above 1,033,713,359, subtract
  \(q_1\) whenever \(t_1>\lfloor q_1/2\rfloor\).

Both recovery multipliers are positive, so the negative endpoints
already lie in the centered interval. Each subtraction maps the
excess into that same interval, changes the unreconciled CRT sum
by exactly \(-Q\), and precedes both parity and lift estimation.

For a concrete failure choose \(D=65,681\cdot52,505=3,448,580,905\),
multiplier 1, inverse words 2,119,397,799 and 1,994,665,443 and all
others zero. The raw weights are 1,214,455,407 and 1,108,570,473.
With \(c=t_0M_0+t_1M_1-Q\), \(c/Q\) is about .09439. Row zero
would add to 2,232,368,572 and 2,150,226,194, both exceeding the
signed limit. The exact replay includes this case.

## Uniform lift and output bounds

The corrections can only reduce absolute weights. The sum of the
eleven absolute weight bounds divided by their respective primes is
below 6.832. Including lift magnitude seven gives total mass
\(W=7,925,059,522\). For \(B=(256D)^4\), the endpoint bounds
\(7864<Q/B^2<15232\) control every intermediate D. With
\(J_*=45700\cdot2^{30}\), each ordinary high slope has magnitude
below \(J_*/q_j+1\). Hence the uncorrected high slope dot is bounded
by 335,232,273,445,306, including one unit of error per weight.
This also bounds its shifted reciprocal input within signed 32 bits.
The [lift error](gfn_dither_lazy.md#bounds) stays below .003325.
The nearest integer of the required parity has magnitude at most
seven and is correct whenever \(|c|<.95Q\). The two projection
errors together are below \(W/2^{54}<2^{-19}\). The existing
independent-draw and protected-input assumptions apply.

The low projection sum is bounded by \(W2^{24}\). The high sum,
including its correction by the shifted low sum, is bounded by
4,255,412,672,437,227,838. The small integer added to the quotient
dots has magnitude at most 3,963,161,887 and uses signed 64 bits.
All dense dot partial sums, paired common products and fixed row
offsets fit signed 64 bits. The paired accumulator uses unsigned
wrap.

For a matrix row with modulus q, the absolute quotient numerator
is at most \(V=W\lfloor q/2\rfloor+3,963,161,887\), at most
8,442,987,652,717,284,639. The unrecentered Montgomery result
has magnitude at most \(\lfloor(V+Hq)/R\rfloor<1.423q\).
That bound is at most 1,440,984,609 on a narrow row. For either
wide row, evaluate both signed endpoints of the actual dot after
the input decisions. Recenter in 64 bits if the result can reach
\(\pm H\). One addition or subtraction of q suffices since
the magnitude is below \(3q/2\).

This permits negation at the wrap and bounds every final numerator by

\[
 1,223,889,422\lfloor q/2\rfloor+
 (H-1)(1+\lfloor q/2\rfloor)<Hq .
\]

The last Montgomery reduction yields a word strictly between
\(-q\) and q. One conditional addition makes it canonical.

## Controls

The proof uses endpoint and per-field inequalities. A separate
sample of 1,024 distinct D values, drawn uniformly with Python
Random seed 2026122206, exercised the decision logic on 2,048 plans.
The row and column counts below refer to the number of corrections
enabled per plan. This sample gives no timing or screened-list weights.

| One-sided input corrections | 0 quotient rows | 1 quotient row | 2 quotient rows |
| ---: | ---: | ---: | ---: |
| 0 | 1,349 | 366 | 51 |
| 1 | 142 | 91 | 27 |
| 2 | 10 | 9 | 3 |

Temporary GMP/UBSan builds passed 24,576 guarded coefficients
and 648 repeated power steps across the two closed endpoints and
the overflow example. The M4 run used 4.06 user and .32 system
seconds, 5.20 wall seconds and 175,144,960 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_lazy_range.py
~~~
