# Local feasibility leaves at least two slots in every long block

## Question and scope · 2026-12-19

Can an interval reader for the [two positive forms](prime_norm_joint.md)
quickly certify empty or singleton blocks by rejecting locally
impossible labels? Give it every power of every prime through
\(z=2^{1024}\), including adaptive choices, and require primitive
solutions of both congruences on the **same** slot. For a prime
modulus, primitive means that the two coordinates of each form
are not both zero. At a prime power impose the same requirement
after reduction modulo the prime. This allows a stronger screen
than mere solvability.

Under the [reverse two-band law](prime_scalar_bands.md), with
probability greater than \(1-.0000036\) across six fresh reads,
**every sliding window of 4,096 slots has at least two locally
feasible slots**. The same bound holds for six reads at a
shared random slope. For up to twelve reads the exceptional
probability is less than .0000072. This statement needs no
prime-density hypothesis.

Here local feasibility allows separate witnesses at each prime
power. CRT gives simultaneous integer representatives for any
finite set of powers. It gives no simultaneous representatives
in the required real coordinate ranges. In particular, choosing
a combined modulus above the label and demanding that the same
bounded coordinates work throughout would be a different test.
The result concerns rejection by local infeasibility alone.

## Unit labels pass every local test

Consider \(N=31\bmod96\) and the two equations
\[
             4x^2+3y^2=N,\qquad u^2+6v^2=N.
\]
At two set \(x=v=1\). The right sides for \(y^2\) and
\(u^2\) are \((N-4)/3\) and \(N-6\), both one modulo
eight, so odd roots exist at every power. At three set
\(y=v=1\), leaving \((N-3)/4\) and \(N-6\) for the two
squares. Both are one modulo three and lift at every power.
For \(p\ge5\) with \(p\nmid N\), the number of solutions to
\(X^2+dY^2=N\bmod p\) is \(p-(-d/p)>0\) for \(d=3,6\).
Indeed \(\sum_Y ( (Y^2-a)/p )=-1\) for \(p\nmid a\)
by counting factorizations of \(Y^2-Z^2=a\) over the field.
Here \(X=2x\) in the first equation. Every such solution
has a nonzero derivative in some coordinate and lifts
successively. Thus it suffices to count slots whose labels
have no prime divisor through \(z\). This even credits the
screen with rejecting **every** divisible label.

## Strikes on a short interval

Use \(l=2^{21}-1,\ K=2^{166096820},\ R=2^{166096785}\).
A raw read chooses \(\Delta\) uniformly
among \(R\) elements spaced by seven, and \(a\) uniformly
from \(0\le a<K\) independently. Put
\[
 s=m\Delta-t,\qquad A=A_0+ma,\qquad N_i=A+is,\quad 0\le i<l .
\]
Every interior label is a unit at every wheel prime, including
all primes through \(y=2^{21}\). Let \(\mathcal P\) consist
of primes through \(z\) off the wheel. The elementary estimate
\(\log x-2\le\sum_{n\le x}\Lambda(n)/n\le\log x+4\)
from [the fourfold cutoff](prime_norm_joint.md) gives by partial
summation
\[
 S=\sum_{p\in\mathcal P}\frac1p
 \le\sum_{y<n\le z}\frac{\Lambda(n)}{n\log n}
 \le\log(1024/21)+\frac6{\log y}<4.31 .
\]
The boundary terms use the upper bound at \(z\), the lower
bound at \(y\) and the upper bound in the integral. Hence
\[
 \delta=\prod_{p\in\mathcal P}(1-1/p)
 \ge \exp(-S-1/y)>1/80 ,
\]
using \(-\log(1-u)\le u+u^2\) for \(0\le u\le1/2\).

Charge once for the entire raw read the event that some
\(p\in\mathcal P\) divides both \(s\) and \(A\). Both
parameter steps are units modulo \(p\). Independence of the
raw parameters gives the bound
\[
 \sum_{p\in\mathcal P}(1/p+1/R)(1/p+1/K)
 \le 1/y + S(1/R+1/K) + z/(RK) < 2^{-21}+2^{-100}.           \tag{1}
\]
Discard primes dividing \(s\) from the remaining calculation.
Except on (1) they strike no slot. The following bounds on
the other primes use the original raw law, avoiding any
conditioning on the exceptional event.

Fix a slope and a sliding window of \(b=4096\) slots. Each
remaining prime \(p\) strikes at most one slot, since \(b<p\)
and \(p\nmid s\). In a comparison model let the primes act
independently. Each strikes any particular slot with probability
\(1/p\), and strikes none with probability \(1-b/p\).

For any set of \(j\) prescribed slots the probability they
are all struck in this model is at most \((1-\delta)^j\).
To see this, condition the last slot to be missed. Independently
redraw any strike there from the other outcomes with their
conditional probabilities. This can only increase coverage of
the previous slots. Their complete coverage therefore has
conditional probability at least its original value when the
last slot is missed. Subtract this case, and use induction
with the marginal hit probability at most \(1-\delta\).

## Finite anchor interval

For a subset \(J\) of the window, compare the probabilities
that all its slots escape all strikes. At a given prime there
are \(|J|\) forbidden classes for \(a\). For an intersection
at \(k\) distinct primes, CRT gives \(|J|^k\) residue classes,
each contributing its complete-period probability with absolute
error at most \(1/K\). Use Bonferroni through the even order
\(q=2^{17}\) and the odd order \(q-1\). The gap between the
two comparison sums is at most \((bS)^q/q!\). Summing the
endpoint errors through \(q\) bounds the difference between
the actual and comparison avoidance probabilities by
\[
 \frac{(bS)^q}{q!}+\frac{2(zb)^q}{K}<2^{1-q}.               \tag{2}
\]
Indeed \(e b S/q<1/2\) and \(1036q=135790592\). The bound
is uniform in \(J\), including the empty set.

Apply inclusion and exclusion over slots to require every
member of a prescribed set to be struck. By (2) this costs
at most \(2^{b+1-q}\) in absolute error. If at most one slot
survives, some choice of \(b-1\) slots is entirely struck.
The raw probability for this window from the primes retained
at the fixed slope is thus at most
\[
              b\big((79/80)^{b-1}+2^{b+1-q}\big).           \tag{3}
\]
Union over fewer than \(2^{21}\) sliding windows and add
(1) once after averaging slopes. The actual accepted anchor
law divides the raw passing probability at each slope by an
acceptance fraction above .803. For \(r\) reads the total
exceptional probability is at most
\[
 \frac r{.803}\left[
 2^{-21}+2^{-100}
 +2^{21}b\big((79/80)^{b-1}+2^{b+1-q}\big)\right].
\]
This gives both claims. One may presample all reads under
the ideal accepted law. A stopped or exhausted sampler uses
a prefix of these reads, and the earlier sampler failure debit
still applies. The union bound also covers a shared slope.

For a read containing a prime, event (1) is impossible:
it would give every slot a common divisor between two and
\(2^{1024}\), far below the smallest label. Thus the **joint**
probability that some read contains a prime and that same read
has a window with at most one local survivor is below \(2^{-36}\)
across six reads. This uses the preceding bound with (1)
removed and \((79/80)^{4095}<2^{-73}\).

## Calendar consequence

At width 24,967 there are 84 blocks per read, the last of
width 24,890. At width 12,484 there are 168, the last of
width 12,323. All contain a full window. The six-fresh-read
schedule has at most \(6\cdot84+15=519\) requests including
one descent. The [proof and replay calendar](prime_norm_budget.md)
leaves 16,092,986–17,641,911 seconds, or about **8.61–9.44
hours per request** at the cap. Counting locally feasible
slots up to two in place of true witnesses would skip every
root on the high-probability event just proved. As a prefilter
for exact evaluation, local infeasibility alone would resolve
none of those roots.

In contrast, by the [joint occupancy upper bound](prime_norm_joint.md)
the expected number of truly occupied slots in one accepted
read is below \(2097151\cdot.000018<37.749\). Thus over
46 of the 84 blocks are empty in expectation. The discrepancy
persists even if all local checks and CRT operations are free.
An interval method exploiting a common bounded lift or a
global count needs a separate cost analysis.
