# Overlapping windows of powers and their inverses

The small experiment looked promising. With two bits of each value
and two of its inverse, overlapping 3 by 3 windows rejected **all
eight small composites** and retained both primes. Yet on every
[surviving grid position](grid_parallel_pelldiskmiddenserectstar.md), every combination of readings
in a 3 by 3 window is attainable, even with **799,000 bits per value
and another 799,000 per inverse**. Joining windows on those readings
cannot reject a single candidate.

This extends the [single-transition result](grid_parallel_pelldiskmiddenserectbucket.md) to keeping
multiple steps together, including both orders of squaring and cubing.
The proof also covers affine mixtures of the readings subject to the
rank condition below. It leaves open methods that preserve additional
dependencies between the exact integer values across windows.

[One-thread replay](grid_parallel_pelldiskmiddenserectwindows.py) ·
[Known terminal residue](grid_parallel_pelldiskmiddenserecttwist.md#choosing-the-two-marked-residues)

## The experiment

For \(n=1+2^a3^b h^2=1+3t^2\) start at \(5^{h^2}\) and form a grid
with a columns and b rows. A horizontal step squares, a vertical
step cubes. The final value must be
\[
 w=(1+\epsilon 3t)/2\bmod n,\qquad
 \epsilon=1\text{ for }t=3\bmod5,\quad -1\text{ for }t=2\bmod5 .
\]
This follows at primes by the same quadratic and cubic reciprocity
as for \(h=1\). Conversely a pass forces the order of five at each
prime divisor to be divisible by \(2^a3^b\). With \(h^2<2^a3^b\),
the square of such a divisor exceeds n. The reduced panel takes all
n through 250,000 with a even at least four, b odd at least three,
h positive coprime to six, the stated size restriction and the two
permitted classes of t.

Read \(\lfloor 2^k x/n\rfloor\) and the low k bits of the least positive
inverse of x. The first window uses the exact seed. Each later window
considers all possible units as starting values. For every unit keep
its readings if each preceding window, to the left and above when
present, can match the entire shared rectangle. The final window must
match the target's two readings. The true computation supplies a
consistent path at any prime.

| Window | Composites rejected at k = 1 | At k = 2 |
|---|---:|---:|
| 2 × 2 | 0 | 0 |
| 3 × 2 | 0 | 4 |
| 3 × 3 | 0 | 8 |
| 4 × 3 | 5 | 8 |

FLINT agreed with the full power at each label. The primes were
433 and 84,673. Direct tuple comparisons independently reproduced
the number of terminal matches for three settings on each of the
three labels up to 16,000. Enumerating the eight compressed settings
took 2.73 CPU seconds in one run. A full direct power check on all
ten labels took about six microseconds per panel.

## How much can be kept together?

Take a unit x chosen uniformly modulo a surviving n. A window
observes \(x^{2^i3^j}\) for the indicated positions, starting at
\((0,0)\). A mirrored window includes the corresponding negative
powers. Let m count the distinct signed exponents, and let D be the
difference between the largest and smallest exponents after adjoining
zero. A triangle of depth h includes every \(i+j\le h\).
The last column gives a lower bound on minus the base-two logarithm
of the relative error from independent uniform residues in the
specified cells. It measures the distribution over possible x.

| Window | Mirror | m | D | Bits k per reading | Error exponent |
|---|---|---:|---:|---:|---:|
| 2 × 2 | Yes | 8 | 12 | 4,525,000 | 7,091 |
| 3 × 3 | Yes | 18 | 72 | 799,000 | 5,836 |
| 4 × 3 | Yes | 24 | 144 | 428,000 | 24,236 |
| 8 × 5 | Yes | 80 | 20,736 | 9,300 | 1,470 |
| Triangle of depth 8 | Yes | 90 | 13,122 | 20,900 | 4,097 |
| Triangle of depth 9 | No | 55 | 19,683 | 19,900 | 3,159 |
| Fourteen squarings | No | 15 | 16,384 | 155,000 | 10,985 |

More generally take up to m affine linear forms in the m powers.
Require full row rank modulo every prime dividing n. Each reading
prescribes membership in an arithmetic progression modulo n of
invertible stride, without repetitions, containing at least
\(n/2^{k+1}\) terms. This includes k high bits of the fraction or
k low bits of the integer, or a split between them. Each particular
choice of cells satisfying the conditions has positive probability.

For instance one can fix the correct first window and the desired last
cell, then fill all other readings arbitrarily. Every other window
individually has a unit realizing its prescribed readings. Even a
global consistency check on these overlapping readings therefore
accepts. This argument requires the fixed portions to be disjoint.
It concerns agreement on the compressed observations. Requiring the
same underlying residue at each shared position is a stronger problem.

## A bound for joint sums at prime powers

Let \(m\ge2\), \(D<p\), with all exponents distinct and nonzero.
Consider an integer Laurent polynomial f supported on the listed powers,
at least one coefficient nonzero modulo p. Write \(e_q(z)=\exp(2\pi i z/q)\).
For a uniform unit x modulo \(p^a\),
\[
 \left|\mathbb E e_{p^a}(f(x))\right|\le B_a=
 \min\left(1,\frac{D}{1-1/p}\,p^{-g(a)}\right),\qquad
 g(1)=1/2,\quad g(a)=\max(1,a/m)\quad(a\ge2).
\]
For \(a=1\) use the Weil bound for an additive rational function sum.
With both signs present the poles are zero and infinity, of total
order at most D, with neither order divisible by p. This gives
\(D\sqrt p\) on the punctured line. With a single sign, invert x
if needed and use \((D-1)\sqrt p+1\) after dropping zero.

For \(a\ge2\) only residues v with \(f'(v)=0\bmod p\) contribute,
by summing over the last digit. Their multiplicities s sum to at
most D after clearing negative powers in \(xf'(x)\). Each is at
most \(m-1\). Otherwise applying \((x\,d/dx)^j\) to \(xf'(x)\)
for \(0\le j<m\) and evaluating at v gives a Vandermonde system at
the m distinct exponents modulo p. It forces every coefficient to
vanish, since v and all exponents are units.

In each critical class write
\[
 f(v+py)-f(v)=p^\ell F(y),\qquad 2\le\ell\le s+1.
\]
Here \(\ell\) is the least valuation among nonconstant Taylor
coefficients after substitution. The degree \(s+1\) term before
substituting py is a unit, since \(s+1<p\). For negative exponents
the expansion at a unit has integral coefficients. After substitution
the degree-j coefficient has valuation at least j. Thus F reduces
to a nonconstant polynomial of degree at most \(\ell\), with higher
terms converging to zero p-adically.

For any such integral restricted power series of reduction degree
\(1\le d\le m<p\), the normalized **all-residue** sum at precision r
is bounded by \((d-1)p^{-r/m}\). At \(r=1\) this follows from Weil.
For \(r\ge2\), repeat the critical-class argument. For \(r\le\ell\)
the class contributes at most \(p^{-1}\le s p^{-r/m}\).
For \(r>\ell\), induction on precision gives at most
\(p^{-1}(\ell-1)p^{-(r-\ell)/m}\le s p^{-r/m}\).
The multiplicities sum to at most \(d-1\), proving the assertion.

At the original unit sum the same argument gives \(D p^{-a/m}\)
before division by \(1-1/p\). Bounding each critical class trivially
also gives \(D/p\). The replay checked 2,766 complete sums numerically,
including repeated critical points and moduli up to \(5^5\).

## From complete sums to arbitrary cells

Group nonzero Fourier vectors by joint conductor
\(q=n/\gcd(n,h_1,\ldots,h_s)\), where s now counts the readings.
After dividing by \(n/q\), at every prime of q at least one frequency
is a unit. The row rank condition therefore leaves a nonzero power
coefficient at that prime. Chinese remaindering bounds the complete
average by \(\prod_{p^a\parallel q}B_a\). Affine offsets affect only
a constant phase.

Normalize Fourier coefficients by n. On nonzero frequencies divisible
by \(n/q\) a progression has absolute sum at most
\((q/n)(1+\log n)\). Multiplying by the stride permutes the frequencies,
and the geometric sum bound for frequency j modulo q is
\(q/(2n\min(j,q-j))\). Including zero gives at most \(2+\log n\).
Choose one of the s coordinates as nonzero and bound the others by
the inclusive sum. Divide by the product of cell densities, each at
least \(2^{-k-1}\). Since \(2+\log n<2^{28}\), the relative error is
at most
\[
 m2^{m(k+29)}\prod_{p^e\parallel n} S_e,\qquad
 S_e=p^{-e}+\sum_{a=1}^e p^{a-e} B_a .
\]
Extending the divisor sum to \(q=1\) only increases this bound.

By the [complete sieve](grid_parallel_pelldiskmiddenserectshear.md), \(p>2^{28}\).
Put \(g(0)=0\). We have \(g(e)-g(a)\le(e-a)/2\), so the geometric
sum gives \(S_e\le C p^{-g(e)}\) with
\(C=D(1-2^{-14})^{-2}\). Set \(u=\log_2 C\). For repeated factors
the saving per bit of \(p^e\) is at least \((1-u/28)/m\), using
the larger of one and \(e/m\) in g. At single factors it is at
least \(1/2-u/28\).

For \(D\ge2^{14}\) replace 28 in the single-factor estimate by
29 and discard prime factors of multiplicity one below \(2^{29}\).
Every prime divisor is one modulo six. The [count of eligible
primes](grid_parallel_pelldiskmiddenserectstar.md#using-the-same-offsets-to-screen-nine-positions-together)
in the discarded interval is 6,780,428, independently recomputed.
Their total width is less than \(29\cdot6780428\) bits.
The bound \(S_1\le1+1/p\) costs less than one additional bit in
total. Applying the smaller saving to the remaining width starting
from \(332192809<\log_2 n\) gives the table by interval arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectwindows.py
~~~
