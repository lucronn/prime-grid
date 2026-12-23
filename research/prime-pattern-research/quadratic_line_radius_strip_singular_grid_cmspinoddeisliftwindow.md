# Predicting one signed slot with an unseen lift window

## Protocol · 2026-12-19

For the [386 independent starts and 18 lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
keep every wheel digit and the entire height. In the
free address lift hide a block of consecutive binary
digits anywhere in the word. Expose the residue modulo
three as well as every bit of every other start. Seek
a uniform upper below .01 for selecting a prime at one
signed index when the block has 10,000 bits. Account
for every split prime dividing the fixed coordinate,
arbitrary location of the hidden block, any visible
features and a short answer depending on the missing
bits. Compare a block of physical address bits, the
height coordinate, a single missing bit and a truncated
end bin.

Use a Selberg upper square on the resulting interval.
Start at the current 3,352-prime wheel, then use the
prior directed census through \(2^{26}\) and the
split-class Chebyshev estimate through \(2^{28}\).
For the numerical check sieve only through \(2^{16}\).
Use outward rational bounds at missing widths 10,000,
100,000, one million, ten million and the entire
54,952,291-bit free address. Report the first width
certified below .01 by this formula, the minimum
number of proposals or binary answers for .50 and the
debit for replacing a prime by the reflected mark
at the same position.

Test the local polynomial root counts at split and
inert primes through 97, both choices of moving
coordinate and all fixed residues. Require failures
if two roots are always assumed at split primes.
On three small odd moduli check every contiguous
block of a nine-bit free lift, before and after
exposing the class modulo three. Compare to hiding
physical bits with the odd residues visible. Require
singleton fibers at one hidden lift bit and examples
where replacing the free bits by physical bits gives
a different count. Reject a formula on a single
counterexample. Use one small local process with no
prime labels or training.

## What can be predicted from the visible digits?

Take the [whole positive row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
with \(K=166490646,\ d=111490646,\ D=2^d\), the
3,352-prime odd wheel \(M\) of bit length \(\ell=47693\),
\(T'=M2^{K-\ell},\ q=2^{16}\) and \(R'=T'/q\).
Conditional on \(y\) and the wheel pair, write
\[
 x_0=x_*+DM z,\quad 0<x_*<DM,\qquad
 0\le z<2^w,\quad w=K-d-\ell-16=54952291.
\]
Here \(x_*\) is the oriented root reduced by CRT and
\(z\) is uniform. At signed position \(i\), let
\(x_i=x_0+iR'\), \(N_i=2y^2-x_i^2\).
Only \(-2q\le i<2q\) need be considered.

Hide bits \(u,\ldots,u+b-1\) of **\(z\)**,
\(0\le u\le w-b\). Reveal \(x_0\bmod3M\), every other
bit of \(z\), the full height and every other start.
Condition on any feasible visible data. Before learning
anything further from the hidden bits, any choice of
one index in this row has
\[
 \boxed{\displaystyle
 \Pr(N_i\text{ prime}\mid\text{visible data})
 \le U(b)=\frac{C}{\lfloor(b-160)/2\rfloor-20}+2^{-106},
 \qquad C<37.720642 .}                                         \tag{1}
\]
Use the smaller of this upper and one for \(202\le b\le w\).
Outside the cone a position simply fails. A prime
contributing to an eligible discovery must pass this
test as well. The bound is unconditional on prime
distribution. It permits arbitrary computation and
training on visible data.

The location can be anywhere, including a position
selected from visible information. More precisely the
choice and everything revealed must be constant on
each resulting set of possible completions. Choosing
the window after seeing its contents can signal extra
information. For example, once \(x_0\bmod3\) is exposed,
one missing lift bit is determined exactly, because
its two values differ by a unit modulo three. No
uncertainty remains in that case.

### The interval and the sieve

Write \(z=z_{\rm out}+2^u a\), \(0\le a<2^b\).
The class at three fixes \(a=a_0\bmod3\). Hence the
remaining possibilities are equally likely and
consecutive in a parameter \(t\) with \(a=a_0+3t\).
Their number \(L\) is at least \(\lfloor 2^b/3\rfloor
\ge2^b/4\). The slope in \(x_i\) is \(3DM2^u\).
At each split prime \(p=\pm1\bmod8,\ p>2^{16}\),
the number of forbidden classes for a prime is
\(\nu_p=2-[p\mid y]\). Indeed the roots \(x_i=\pm\rho y\),
\(\rho^2=2\bmod p\), coincide precisely at zero.
Every positive \(N_i\) is at least \(D-1\) by the
dyadic progression and exceeds \(Z=2^J\) for
\(J=\lfloor(b-160)/2\rfloor\).

Use squarefree divisors supported by these split primes
through \(Z\). Put \(g(p)=\nu_p/p,\ h(p)=g(p)/(1-g(p))\)
and extend multiplicatively on this support. Write
\(G=\sum_{j\le Z}h(j)\). The [Selberg square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
with \(\lambda_1=1\) has coefficients
\[
 \lambda_j=\frac{\mu(j)h(j)}{g(j)G}
        \sum_{\substack{k\le Z/j\\(j,k)=1}} h(k).
\]
Their absolute values are at most one since
\(h(j)/g(j)=\sum_{a\mid j}h(a)\) and all products
\(ak\) in that comparison are distinct and at most
\(Z\). Expanding the square of \(\sum_{j\mid N_i}\lambda_j\)
gives complete main term \(1/G\). Indeed
\(g([j,k])=g(j)g(k)\sum_{a\mid(j,k)}1/h(a)\)
and for each fixed \(a\) on this support Möbius
inversion gives
\(\sum_{j\le Z,\ a\mid j}g(j)\lambda_j=\mu(a)h(a)/G\).
Each CRT class contributes at most one in interval
error. Since \(\nu([j,k])\le\tau(j)\tau(k)\),
the total error in the probability is at most
\[
 \frac{Z^2(1+\log Z)^2}{L}
 \le4\cdot2^{-160}b^2<2^{-106}\qquad(b<2^{26}).
\]

For the denominator use the [odd ideal harmonic sum](quadratic_line_radius_strip_singular_grid_cmfinite.md)
in \(\mathbb Q(\sqrt2)\). With
\(\gamma=.6232\cdot .6931/2\), its value through
\(Z\) is at least \(\gamma(J-20)\). This follows
by summing \(\chi_8(m)/m\) first in
\(\sum_{nm\le Z,\ n\ {\rm odd}}\chi_8(m)/(nm)\).
All inner sums are positive, and through \(2^{20}\)
or later they exceed \(.6232\). The odd harmonic
sum through \(Z/2^{20}\) is at least half the
corresponding logarithm.

Remove all odd inert factors at cost at most
\(I=1.197660572\), using the [inert product bound](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md).
Remove both degree-one factors at split wheel primes
at cost \(\delta_s^{-1}\), where
\(\delta_s=\prod_{p\le2^{16},\ {\rm split}}(1-1/p)^2\).
At the larger split primes dividing \(y\), remove
just one factor at cost
\[
 P(y)=\prod_{\substack{p\mid y,\ p>2^{16}\\p\ {\rm split}}}
                          (1-1/p)^{-1}.
\]
The complete removed product times the truncated
remaining sum bounds the original sum from above by
positivity. Collapse every surviving positive prime
power to one copy. The resulting local weight is
\((1-1/p)^{-\nu_p}-1\le\nu_p/(p-\nu_p)\).
This gives \(1/G\le I P(y)/(\gamma(J-20)\delta_s)\).

### Charging coincident roots

The following bound works for any fixed nonzero
integer \(|v|<2^{K+2}\). It also covers a fixed
signed address when the height varies. Define
\(P_j=\prod_{p\le2^j,\ {\rm split}}(1-2/p)\) over
odd split primes only. The total log cost of all
split primes \(2^{16}<p\le2^{28}\) exceeds
\((K+2)\log2\). The [two residue classes modulo eight](quadratic_line_triple_sum.md)
have individual Chebyshev errors at most
\(2.072\sqrt x\) here. Thus their combined cost is at least
\[
 2^{27}-2\cdot2.072\cdot2^{14}-16\cdot2^{16}\cdot .694
                         >(K+2)\cdot .694 .
\]
The last subtraction even allows every integer up to
\(2^{16}\) as a smaller prime. The ratio
\(-\log(1-1/p)/\log p\) decreases with \(p\).
Any primes of \(v\) beyond \(2^{28}\) therefore
cost at least as much per unit of log product gain
as every omitted prime below that cutoff. This gives
\[
 P(v)^2\le\prod_{\substack{2^{16}<p\le2^{28}\\p\ {\rm split}}}
               (1-1/p)^{-2}\le P_{16}/P_{28}.
\]
The [directed census](quadratic_line_radius_strip_singular_grid_shortscan.md)
has \(P_{26}\ge265801708855961769/2^{61}\).
On the remaining interval partial summation of the
same two Chebyshev estimates gives an upper
\(\log(28/26)+12(2.072)/(8192\cdot26\log2)\)
on \(\sum 2/p\). For each class the endpoint
and integral error for weight \(1/(x\log x)\)
together cost at most \(3(2.072)/(\sqrt A\log A)\)
starting at \(A=2^{26}\), by integration by parts
against \(\sqrt x\). The higher logarithmic terms
cost at most \(2/(2^{26}-2)\) by summing
\(2/(p(p-2))\) over all larger integers.
Using \(\exp(-e)\ge1-e\) on the combined error,
\[
 P_{28}\ge P_{26}\frac{26}{28}
 \left(1-\frac{12(2.072)}{8192\cdot26\cdot .6931}
            -\frac2{2^{26}-2}\right)>.1070212905.
\]
The replay bounds \(P_{16}<.187179080\) and
\(\delta_s>.194426250\). Taking the upward square
root in \(P(v)\) gives a factor at most \(1.322494\).
The constant \(C\) in (1) uses all the unrounded
outward bounds in \(I\sqrt{P_{16}/P_{28}}/(\gamma\delta_s)\).

## Other input encodings

For **physical bits of \(x_0\)** above the \(d\) low
bits, the exposed residue modulo \(3M\) fixes the
unknown block value modulo \(3M\), since the shift
is a power of two. Thus a physical block with
\(2^b\le3M\) is completely determined. In a full
bin of \(b\) bits the count is at least
\(\lfloor 2^b/(3M)\rfloor\). Equation (1) applies
with \(b-\ell\) in place of \(b\) whenever this
effective width is in range. For instance 57,693
physical bits suffice for the 10,000-bit bound.
Full bins are automatic if the top of the block
ends at or below \(K-\ell-16\) bits from the
bottom, since this power of two divides \(R'\).

For **physical bits of \(y\)** with \(x_0\) fixed,
a block starting at bit \(d\) or higher preserves
the dyadic norm and orientation. The full-bin
calculation is the same with the two roles
interchanged. The slope after the residue condition
is \(3M\) times a power of two. The split root
loss now uses \(v=x_i\ne0\) with \(|x_i|<3T'\).
Both height boundaries are multiples of
\(2^{K-\ell-10}\). Alternatively, conditional on
\(y\bmod3DM\), the height has
\(283\cdot2^{K-d-\ell-10}\) consecutive lifts in
steps of \(3DM\). A block inside the lowest
\(K-d-\ell-10\) bits of the lift index, counted
from zero at its first legal value, needs no
\(\ell\)-bit reduction.

No alignment to a fixed block partition is needed.
For a bin clipped by either endpoint use the
actual number \(L\) of equally likely values in
the resulting progression. An effective width up
to \(\lfloor\log_2 L\rfloor+2\), capped at \(w\),
suffices because the proof only requires
\(L\ge2^b/4\). A very short final bin can reveal
the whole index. A block extending below bit \(d\)
in the physical coordinates requires a separate
analysis of the nonlinear root restriction.

## Proposals, answer bits and independent starts

In the table, proposals are distinct possible outputs
chosen from the visible information, before revealing
any additional data. One proof can follow a selection
using \(a\) further binary replies depending on the hidden
bits. For fixed visible data and fixed randomness, every
successful selection must belong to the union of at most
\(2^a\) possible proposed indices. The chance is at
most \(2^aU(b)\), including adaptive replies. In
particular one additional bit can at most double this
upper on average over its answers. An individual rare
answer can identify a prime with certainty.

| Hidden free bits | One-index upper, up | Proposals needed for .50 | Further bits needed for one choice |
|---:|---:|---:|---:|
| 10,000 | .00769809004 | 65 | 7 |
| 100,000 | .00075592468 | 662 | 10 |
| 1,000,000 | .00007545638 | 6,627 | 13 |
| 10,000,000 | .00000754428 | 66,276 | 17 |
| 54,952,291 | .000001372856 | 364,205 | 19 |

These are necessary counts from the union bound.
For the entire hidden lift, even the list of all
indices that can be active on one row has size at
most 123,576. Indeed \(-\lceil\sqrt2q\rceil\le i<
\lceil\sqrt2q\rceil\) gives 185,364 consecutive
indices, and the exposed class modulo three drops
one in three. On that one row the prime probability
is therefore below .170 even with a perfect selector.

The one-index bound concerns the row with the
erasure. If a block is hidden in **each** independent
start, one can also choose the row from all visible
data. Condition on those data and apply (1) to the
chosen slot, or to each leaf's proposed slot before
learning the replies. With unrestricted values of the
other starts exposed, only a proposal in the designated
hidden row has this guarantee. The sum of the widths
of unrelated hidden blocks cannot in general be used
as one contiguous width.

For the marginal bit at one signed slot, use the
[whole-row debit](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md). Under the same
Dirichlet GRH assumption as that debit, the
probability of any false reflected mark, tiny mark
or proof exception over all 386 starts is below
\(.000030747\). Thus for one selected slot the
chance over the random starts of seeing a one is at most
\(U(b)+.000030747\) when the selected row has a
hidden block. The debit is a population average.
It gives no uniform error estimate for every
particular visible prefix. The parity of an entire
row combines many marginal bits and is outside the
one-slot estimate.

These bounds quantify the information needed to
choose a proof position. They give no runtime for
obtaining the answers. The [404-request plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
still requires acquisition within 180.70372–203.84772
T4-days, 75 reserve days, two setup and decoding hours
and 86.06894–109.21294 modeled T4-days for deterministic
proof and independent replay. There is no acquisition
speedup or new qualifying prime here.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisliftwindow.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisliftwindow.py) uses rational arithmetic
after rounding wheel products in units of \(2^{-96}\)
and the final square root upward at that precision.
The first certified width is 7,746 bits, with upper
.009997520 after .0100001699 at 7,745 bits. All
2,110 local root counts agreed. Using two roots
at every split prime failed 22 times.

At odd moduli 5, 7 and 35, all 276,480 counts for
the nine-bit lifts agreed, including 13,824 singleton
checks after exposing the class at three. Substituting
physical bits for lift bits changed 118,272 counts.
The run used .30 M4 CPU seconds, .74 wall and
18,694,144 bytes peak RSS. The checks used local
residue counts and interval sizes without fitting
a predictor or generating production candidates.
