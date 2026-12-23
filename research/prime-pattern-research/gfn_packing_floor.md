# A lower bound for repacking generalized Fermat squares

## Protocol · December 21, 2026

The [deterministic carry](gfn_rns_exact.md) used 22 fields of
length \(2^{20}\). A pilot counting primes by modular powers
found that 21 fields below \(2^{31}\) could supply more than
12,348 times the squared packed radix even at the largest base.
This suggests trying the [randomized carry](gfn_dither.md)
with eight base digits per position. Compare it to the existing
four-digit layout on the same \(B^{2^{23}}+1\) inputs.

* Use the original product-half charges for all two-term folds
  and paired carry rows. Grant the same prices even for wider
  field arithmetic. Reject an improvement if the complete count
  is at least 2,198,863,872 halves per square. Count operand
  additions separately. Check the pilot with an independent
  progression sieve and the [signed root limit](gfn_rounded.md).
* Allow every divisor \(n=2^s\) of \(2^{23}\) with \(n\ge2\).
  Require a uniform lift certificate for each fixed incoming
  residue before its first square. Try to disprove the guard
  even with arbitrary integral carries on the all-half input.
  Check the bound with signed wraps on lengths 2, 4 and 8,
  including carries beyond those available to random rounding.
  Replace a negative wrap by a positive one as a control.
  Compare the count by row multiplicities and by formula.
* Keep the campaign price conditional on measured timings.
  This test uses no prime labels, predictor or search-list
  outcomes. Record the carry cost needed to reopen the case.

## A fixed input rules out undersized lifts

Let \(256\cdot3256033567\le B\le256\cdot3536515888\) be even.
Write \(n=2^s,\ u=2^{23-s},\ R=B^u,\ N=R^n+1\). Let S be
the signed shift with \(S e_i=e_{i+1}\) up to the last
coordinate and \(S e_{n-1}=-e_0\). Evaluate digits by
\(d\mapsto\sum_i d_i R^i\bmod N\). Fix the residue whose
ordinary digits x are all \(R/2\). This is a legal input
before choosing a rounding table.

Every integer representation of the same residue satisfies
\[
 d=x+(RI-S)k,\qquad k\in\mathbb Z^n .
\]
Indeed the indicated lattice is in the kernel of evaluation.
Its index \(\det(RI-S)=R^n+1\) equals that of the kernel,
since evaluation is surjective. The scalar inequality
\(|k_i|\le 2|k_i+1/2|\) holds for every integer. Since S is
orthogonal, the reverse triangle inequality therefore gives
\[
 \|d\|_2\ge \|x+Rk\|_2-\|k\|_2
 \ge (1-2/R)\|x+Rk\|_2
 \ge \sqrt n\,(R/2-1).
\]

The matrix \(C=\sum_i d_i S^i\) multiplies by d modulo
\(X^n+1\). Its transpose is a polynomial in \(S^{-1}\),
so \(CC^{\mathsf T}=C^{\mathsf T}C\). For the unfused square
coefficients \(c=Cd\), this gives
\[
 \|c\|_2^2=\|C^{\mathsf T}d\|_2^2
 =\sum_{i=0}^{n-1}\langle S^i d,d\rangle^2
 \ge\|d\|_2^4 .
\]
Here column i of C is \(S^i d\). In particular,
\[
              \max_i|c_i|\ge\sqrt n\,(R/2-1)^2.
\]
The index attaining the bound can depend on the encoding.
The maximum obeys it for **every** rounding table or other
choice of integral carries.

For comparison, under the [exact initial floor](gfn_dither.py)
the quotient on each half digit is zero or one. Its signed
incoming carry changes an ideal digit \(\pm R/2\) by at
most one. Each normalized convolution coefficient then
changes by at most
\(n(1/R+1/R^2)<2^{-16}\), using \(n\le2^{23}\) and the
minimum B. This estimate concerns that first encoding only.
Subsequent approximate floors can switch a digit by an entire
radix at a tie. The norm proof applies directly to the integer
representation and needs no perturbation or independence bound.

Both the [parity-assisted](gfn_dither.md) and
[parity-free](gfn_pair_envelope.md) guards require
\(\max_i |c_i|<Q\) before any multiplier of three, where Q
is the product of the m field primes. They actually use
\(.95Q\) and \(.495Q\), respectively. When the displayed
necessary inequality fails, the all-half input breaches the
guard with probability one. This rules out the same uniform
certificate for that packing. Actual exponent trajectories
might avoid the input. A fallback for particular inputs,
additional lift information, or another required guard
would need its own analysis.

## Counting the fields and products

Allow each field prime to be any value below \(2^{32}\).
Using \(B^5>2^{198}\) and \((R/2-1)^2>R^2/8\), we need
\[
 32m>\log_2 Q>s/2+396u/5-3,\qquad
 m>(5s+792u-30)/320 .
\]
This lower bound grants the same transform operations in all
fields even if the word ranges or roots cannot be realized.

For the [published operation count](gfn_dither.md#work-and-break-even-estimates),
a wide product costs two halves. At one position, precompute
\(\lfloor(m+1)/2\rfloor\) shared input pairs. The high slope
uses m columns before the lift is available. The other three
projections and m residue rows use \(m+1\) columns each.
A row of \(\ell\) columns costs \(\lceil \ell/2\rceil\) wide products,
charging an unmatched column individually. Add three halves
for the exceptional high slope, \(3m\) for input weights,
one for the lift, \(4m\) for output products and \(4m\) for
reductions. This gives the paired carry cost
\[
 P(m)=m^2+17m+9+
 \begin{cases}0&m\text{ odd},\\m+1&m\text{ even}.\end{cases}
\]
Charge \(3mn(s-1)\) halves for both sets of butterflies and
\(13mn/2\) for terminal pairs. These counts increase with m.
Dropping the even-m surcharge gives the relaxed column below.
The field counts are necessary minima under the bound, with
no assumption that the corresponding schedules are attainable.

| s | Fields required at least | Relaxed total divided by \(2^{20}\) | Paired halves at this field count |
| ---: | ---: | ---: | ---: |
| 23 | 3 | 2,292 | 2,403,336,192 |
| 22 | 6 | 2,256 | 2,394,947,584 |
| 21 | 11 | 2,097 | 2,198,863,872 |
| 20 | 21 | 2,140.5 | 2,244,476,928 |
| 19 | 40 | 2,354.5 | 2,490,368,000 |
| 18 | 80 | 3,092.25 | 3,263,692,800 |

For \(1\le s\le17\) write \(g=2^{17-s}\). The bound gives
\(m>158.4g+(5s-30)/320>158g\), so \(nm^2/2^{20}>3120.5g\)
from the quadratic carry term alone. Thus **eleven fields of
length \(2^{21}\)** uniquely minimize this count across all
the allowed power-of-two repackings. The conclusion fixes the
two-term fold, paired dot algorithm and product prices.

## The nearest alternative

With 21 fields at \(2^{20}\), the butterfly count drops
9.31818% and the number of field words drops 4.54545%.
The carry rises from \(2\cdot317\) to 807 halves per new
position. Paired operand additions rise from 356 to 548
before row corrections. The total product count increases
**2.07439%**, a count-based speed ratio of 0.979678×.
The transform alone costs 1,333.5 halves per new position.
A different carry needs to average below 763.5 for a gain
or at most 742.53 for a 1% reduction at these charges.

The [checker](gfn_packing_floor.py) reproduced the pilot by
sieving the complete progression \(q=1+k2^{20}<2^{31}\)
and comparing every position with the separate modular
power test in [structure.py](structure.py). The largest 21
primes give \(Q/R^2\) from 12,348.749 to 46,324.509.
For the [rounded signed roots](gfn_rounded.md) requiring
\(7q<2^{33}\), even the largest 21 admissible primes give
only 0.09614 to 0.36067. The guard requires \(Q/R^2>128\)
at this length. For the wider primes the simple absolute dot
envelope \(\sum_j\lfloor q_j/2\rfloor\cdot\max_j\lfloor
q_j/2\rfloor\) is 22,582,812,148,286,619,648 before lift
terms. This exceeds signed 64-bit capacity. A tighter bound
on actual constants or explicit partial reductions would
be needed to establish safety by that method.

The proxy omits memory movement, instruction fusion,
synchronization and boundary work. The [six-field algorithm](gfn_deferred_carry.md)
also has a separate digit conversion option outside the
paired model. No measured time or discovery-odds credit.
The next arithmetic test would need to change a charged
operation or demonstrate a lower complete device time.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u gfn_packing_floor.py
~~~

On one low-priority M4 thread, the final run took .18 CPU
and .20 wall seconds with peak RSS 17,694,720 bytes. It
checked all 23 packing bounds, 15,786 carry vectors at
radices 8 and 32 and 10,968 damaged wrap signs. The first
checker expanded the repeated row counts in memory and used
1.86 CPU seconds with peak RSS 347,635,712 bytes. Counting
equal rows by multiplicity gave the same results. The
initial prime scan used .12 CPU seconds. No cloud or GPU
computation.
