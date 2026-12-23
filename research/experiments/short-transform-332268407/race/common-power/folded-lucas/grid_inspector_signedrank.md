# How much can a linear digit scan share?

The [signed test](grid_inspector_signed.md) reduces to checking whether
\(S(N)+N-1\) vanishes. A single random 127-bit prime suffices for a
screen with error below \(2^{-69}\) across all 134,217,728 labels.
A positive result still needs independent proof.

For two finite progressions containing the grid I tested a linear scan
of the multiplier digits over this same field. The 93 explicit local
constraints in the [replay](grid_inspector_signedrank.py) give a rank
bound above \(2^{90}\) for S even when entries removed by the sieve
are arbitrary. The probability of reporting either rank bound in
error over the original field draw is below \(2^{-70}\).
This rules out a small linear state for computing the coefficients
throughout these progressions. It leaves open the 27-bit subset alone,
the yes/no decision alone, other fields and nonlinear calculations.

## Fixed field and sizes

Use the single uniform draw from primes between \(2^{126}\) and
\(2^{127}\), obtained by rejection from that interval. The replay
checks the stored result. There is no retry if its local construction
fails.

~~~text
159476849414599910153428591665244490611
~~~

Write \(\ell\) for this prime. With B from the [grid](grid_inspector_union.md)
let
\[
 X=2^m,\quad v=Xh+l,\quad 0\le h,l<X,\quad
 t=1+17\cdot2^{2220} v,\quad N(v)=1+(8Bt)^4 .
\]
Require \(3\nmid t\) and no prime divisor of N through the stated
cutoff. Each \(V_A\) is 1 modulo the step and the largest fits in
the shorter progression. The larger progression has sufficient room
to encode the entire [deeper sieve](grid_inspector_prune.md).
Both satisfy the signed theorem on all admitted entries.

| m | Trial cutoff | Max bits of D | Max bits of N | Rank of S exceeds |
|---:|---:|---:|---:|---:|
| 29,401 | 4,096 | 2,077,196 | 332,436,928 | \(2^{91}\) |
| 445,000 | 2,277,377 | 5,401,988 | 335,761,720 | \(2^{90}\) |

For every entry, including the excluded entries, S is nonzero over the integers by its
local geometric factors. Also
\[
 |S|+N\le N\left(1+\sum_{d=1}^N 1/d\right)
 \le N(2+\log N)<2^{335761750}.
\]
Hence S and every nonzero residual each have fewer than \(2^{22}\)
prime divisors in the draw interval. The Rosser–Schoenfeld inequalities
\(\pi(x)>x/\log x\) and \(\pi(x)<1.25506x/\log x\) at these endpoints
give more than \(2^{118}\) available primes.
[Bounds, Theorem 1](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)

The chance a particular nonzero value vanishes in the field is
below \(2^{-96}\). The residual union bound on the original grid
is therefore below \(2^{-69}\). For each half length the expected
fraction of all S values vanishing in the field is below
\(2^{-96}\). By Markov and a union bound, the probability that
this fraction exceeds \(1/128\) at any half length from 1 through
445,000 is below \(2^{-70}\). Both sieves below retain more than
one eighth of their inputs, so outside this event the fraction of
admissible entries vanishing is at most \(1/16\). This allows the
choice of lengths and trial cutoffs after inspecting the local primes.
It bounds
the joint event of a successful construction
and an erroneous rank report. It uses the original draw distribution,
without conditioning on finding the 93 primes.

## Off-diagonal zeros

The replay proves primality for 93 different \(q_i=1+8j\ell\)
with \(1\le j\le11234,\ q_i=2\bmod3\). All exceed both cutoffs.
Modulo \(q_i\) a primitive eighth root solves \(N(v)=0\) after
inverting the affine change of variable. The derivative is a unit,
so one linear correction produces a class \(b_i\bmod q_i^2\)
with \(N(b_i)=q_i\bmod q_i^2\). The replay also evaluates the
original product directly in each of those rings. At every such v
the local factor \(1-q_i\) forces \(S(N(v))=0\bmod\ell\).
Put \(J=\prod q_i^2\), a 26,385-bit integer.

For the trial wheel take 3 and each prime 1 modulo eight through
the cutoff except 17. No others can strike and every label is
5 modulo 17. The replay checks that B is invertible at all these
primes. The fraction of admissible residues over a complete period
is
\[
 \rho=\frac23\prod_{p\ne3}(1-4/p).
\]
It exceeds 0.313 at the first cutoff. The sum of \(4/p\) over the
extra primes is less than 0.560, giving \(\rho>0.138\) at the
second. Split the ordered primes alternately into products U and V.
The wheel has period UV. The respective bit sizes of U and V are
695 and 690, or 409,725 and 409,737. Each of \(UJ,VJ\) is below
\(2^{-1000}X\).

## A diagonal minor after the sieve

Call an entry good if admissible and S is nonzero in the field.
Outside the stated error event, there are at least
\((15/16)\rho(X^2-UV)\) good entries, by counting complete periods
in the interval of v. Write \(x=Xh,\ y=l\).

Choose one uniform residue for x modulo U, and one for y modulo V,
common to all addresses. This split pays for each trial prime on
just one side. If two good entries meet these fixed residues then
both cross entries are admissible. At a prime in U the row contribution
is fixed, so the column keeps its original sum. At a prime in V
the column contribution is fixed instead.

Independently at each \(q_i^2\), choose a uniform ordered pair of
distinct residues \(x_0,x_1\), and set
\(y_0=b_i-x_1,\ y_1=b_i-x_0\). Each 93-bit address selects its own
bit in the row and column at each prime. The Chinese remainder theorem
gives one row class modulo UJ and one column class modulo VJ, since
X is a unit. Distinct addresses force both cross sums to \(b_i\)
at a differing bit. Thus any choice of one good entry from each
occupied address gives a diagonal minor with nonzero diagonal and
zero off-diagonal, entirely among admissible entries.

For a fixed address a particular good entry occurs with probability
\[
 \frac1{UV}\prod_i\frac1{q_i^2(q_i^2-1)}\ \ge\ \frac1{UVJ^2}.
\]
Indeed its sum differs from every \(b_i\), so the required pair is
distinct. Each address holds at most
\(\lceil X/(UJ)\rceil\lceil X/(VJ)\rceil\) entries. Taking expectations
gives a simultaneous choice with at least
\[
 2^{93}\frac{15\rho}{16}
 \frac{X^2-UV}{(X+UJ)(X+VJ)}
\]
occupied addresses. The replay verifies the two bounds by integer
inequalities. This argument needs neither independence between
addresses nor a conjecture on prime frequencies.

A width-w linear scan across the cut factors its output matrix into
prefix rows and suffix columns with common dimension w. The minor
therefore bounds w from below in either scan direction. The residual
\(S+N-1\) loses at most five in rank since \(N-1\) is a quartic
in \(x+y\). A test that computes only whether the residual vanishes
can have a different rank.

## Fully evaluated small case

At \(\ell=5,\ X=2^{40}\) the replay uses
\(N=1+(2(1+3v))^4,\ q_1=41,\ q_2=281\).
A gap of one also strikes a different root modulo 41 on a diagonal,
so the example uses row residues zero and two. The diagonal primes
are certified by FLINT. All twelve off-diagonals have a checked
prime divisor to exactly the first power. The resulting four-by-four
matrix is \(4I\) modulo five. This example verifies the mechanism.
The full-size result uses the counting argument.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_signedrank.py
~~~
