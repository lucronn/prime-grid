# Complete deep cells in the binary representation tree

## Protocol · 2026-12-19

Use the [tree](quadratic_line_radius_strip_singular_grid_tree.md)
at \(n=2k+1,\ A=2^{2k+3}\). Test a nonlinear
selection on **all** paths at each label \(N=A-w^2\).
Require \((x,y)=1\) in the representation
\(x^2+6y^2=N\), and separately require
\(N=-1\bmod2^s\). The [primitive Pell](pell.md)
analogue suggests a prime-power indicator. Test the
following predictions:

* At \(s=k,\ldots,k+3\), \(k\ge5\), the lists
  have exactly 7, 3, 2, 1 complete labels, respectively.
  The primitive parity at each label is its prime
  indicator. Test every label and all representations
  at \(k=5,\ldots,10\), then fresh 11 through 15.
  Compare direct primality, raw parity and primitive
  parity before and after a common trial screen
  through 31, retaining small primes themselves.
  Include the incorrect use of a single terminal
  sign. Check a proper prime power below these
  precisions as a control.
* Test whether the [paired trace](quadratic_line_radius_strip_singular_grid_order.md)
  construction can give an odd source on the same
  primitive counts. Check all proper lifts through
  odd height 31 and the valuation bound on the
  Lucas quotient at each. Seek a counterexample
  to a general claim of zero primitive contribution.
  At the six \(59q,61q\) heights require zero
  primitive contribution at **every** proper lift
  regardless of the target cell. Sieve the seven
  positions of each through \(2^{25}\), computing
  only modular residues. Certify off-size losses
  or their absence. Count every retained position.
* Test a lower bound on state dimension for
  carrying **all** possible dyadic residue answers
  across a cut of the tree before the last sign,
  allowing arbitrary nonlinear maps on the prefix.
  Keep specific single-answer algorithms separate.
  No production labels or individual large powers.
  One low-priority local thread.

The initial screen left 7, 3, 2 and 1 positions
over the six rows. Intersect each with the physical
sign of the previously forced odd coarse pair.
Predict only two surviving labels at depth \(k\)
and none deeper. Cross-check the physical sign by
the trace recurrence modulo 12. For an excluded
candidate also seek a simple divisor and an
independent nonsquare witness against the ordinary
marker. Check the exponent of the surviving
Mersenne position and price testing the two
signed survivors, charging the second proof run
on success. This follow-up is conditional on the
same six heights, with no holdout enrichment claim.

### Follow-up on the two surviving tests

Both candidates have \(N=c2^{2k-2}-t2^k-1\) with
small \(c,t\). Test the sum of the two shifted
Lucas traces instead of forming a ladder on the
long difference. Both sign choices at an individual
prime divisor should force the same power of two
in its group order. Include every nonzero offset
of the seven-member list, removing powers of two
from the offset first. Require the opposite-trace
criterion to agree with proved primality at every
\(k=6,\ldots,30\) and fresh \(k=31,\ldots,65\).
Use a separate direct quadratic-ring power on
both exponents, and a second short-polynomial
evaluation. Include a wrong-sign comparison and
check the size gap. Reprice one failure and one
success with independently computed proof traces.

## Two short lists and the missing parity

With the physical signs of the [odd coarse pairs](quadratic_line_radius_strip_singular_grid_fiber.md),
trial division through \(2^{25}\) leaves **two**
eligible positions across all six heights at
\(s=k\). Both occur at \(q=11260877\). Their
labels are
\[
 \begin{array}{c|c|c}
 n& M& N\\ \hline
 664391743&2^{332195870}&31M^2-2M-1\\
 686913497&2^{343456747}&23M^2-6M-1
 \end{array}
\]
All six signed lists at \(s\ge k+1\) are
**empty of marks**, even using the ordinary
marker before trial division. Neither surviving
label at \(s=k\) has a known mark. A shorter
deterministic test is available for both.

### Complete address sets

Take \(k\ge5\). For \(s=k+j,\ 0\le j\le3\),
\(N=-1\bmod2^s\) means \(w=\pm1\bmod2^{s-1}\).
At \(j=0\) write
\[
       M=2^{k-1},\qquad w=tM+\epsilon,\quad
       0\le t\le5,\quad\epsilon\in\{-1,1\}.
\]
Indeed \(\sqrt A=\sqrt{32}M\), so even \(5M+1\)
is inside and \(6M-1\) outside. At \(t=0\) keep
only the positive position. At \(t=3\) keep
both choices. At the other four indices take
the unique sign with \(3\nmid w\). At depth
\(k+j\) keep exactly \(2^j\mid t\). Every
label exceeds \(M^2\), so all the target labels
are in band. The address \(w=1\) is the only
one from depth \(k+3\) onward while \(s\le2k+3\).

The physical sign \(\chi\) is positive exactly
when \(3\mid t\). Indeed \(w=\epsilon\bmod4\),
and its value modulo three is \(\epsilon\) at the
multiples of three and \(-\epsilon\) otherwise.
The sign transport is checked again by computing
the seed trace \(V_q(1,2^{59})\bmod12\), then
the two transport signs from \(V_d(1,2^q)\)
at \(d=59,61\). Each depth here uses the
individual height's \(k\). The original coarse
answer is at depth 31.

| \(n\) | Selected \(\chi\) | All surviving \((t,\epsilon)\) at \(s=k\) |
| ---: | ---: | --- |
| 664390799 | −1 | \((0,+)\) |
| 686912521 | +1 | none |
| 664391743 | −1 | \((1,+),(3,-)\) |
| 686913497 | +1 | \((1,-),(3,+),(4,-)\) |
| 664392451 | +1 | \((2,-)\) |
| 686914229 | −1 | none |

| \(s-k\) | Positions | After TF25 | Signed positions | Signed after TF25 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 42 | 7 | 21 | 2 |
| 1 | 18 | 3 | 9 | 0 |
| 2 | 12 | 2 | 6 | 0 |
| 3 | 6 | 1 | 3 | 0 |

The surviving Mersenne exponent 664390801 is prime.
This only checks the necessary exponent condition.
For every one of the 35 excluded labels the replay
finds a divisor \(p\) of valuation exactly one
and a prime \(l\le257\) at which \(Np\) is a
nonsquare. A marked number with such a divisor
would be \(p\) times a square, contradicting
the second check. For the sieve itself an odd
prime divisor must split or ramify in
\(\mathbb Q(\sqrt2)\), since \(A=2(2^{k+1})^2\).
The residue computation only needs
\(2^{k-1}\bmod p\). A second scalar check confirms
the divisibilities and nonsquare witnesses.

## What primitive paths retain

For each \(w\), use **every** tree path at this
label in the weighted sum with weight
\([\,\gcd(x,y)=1\,]\). On \(N=7\bmod24\) this gives
\[
 \begin{aligned}
 \#\{x,y>0:x^2+6y^2=N,\ (x,y)=1\}
 &\equiv\sum_{g^2\mid N}\mu(g)\frac{\tau(N/g^2)}{2}\\
 &=2^{\omega(N)-1}\pmod2 .
 \end{aligned}
\]
The first step uses the ordinary marker after
dividing the two coordinates by \(g\), which is
prime to six. For each prime exponent \(e\ge2\)
the difference of divisor counts in the multiplicative
sum is \((e+1)-(e-1)=2\), also the value at \(e=1\).
Thus the bit is precisely the prime-power indicator.
For \(N=-1\bmod2^s\), a power \(P^h\) with odd
\(h\) requires \(P=-1\bmod2^s\) since odd powering
permutes the group. An even power is impossible.
For \(s\ge k\ge5\), \((2^s-1)^3>8\cdot4^k\),
so the bit is exactly primality.

### Every proper trace correction disappears

For the [trace lift](quadratic_line_radius_strip_singular_grid_order.md)
from height \(d\) by \(r=n/d>1\) write
\[
 Q=2^d,\quad N_d=4Q-W^2,\qquad
 N_n=N_d U_r(W,Q)^2,\quad
 U_0=0,\ U_1=1,\ U_{i+1}=W U_i-Q U_{i-1}.
\]
If the lifted label is a prime power \(P^e\),
the starting label must be a power of the same
prime \(P=7\bmod24\). In the field of the two
roots of \(X^2-WX+Q\), reduction at the ramified
prime above \(P\) gives \(U_r=r\alpha^{r-1}\)
there, with \(\alpha\) a unit. Each factor \(P\)
in the multiplier increases the valuation of
the quotient by exactly one at \(P\), by the
binomial argument in the trace proof. Hence
\(|U_r|=P^{v_P(r)}\mid r\).

In particular a proper lift contributing to
primitive parity satisfies
\[
                N_n < 2^{n/3+2} n^2.
\]
For \(n\le687000000\) this is less than
\(X=2^{332192807}\). This rules out every
in-band contribution regardless of how the
dyadic classes, high words or signs are selected.

At these six heights there is a stronger
unconditional exclusion, even before the size
cut. It suffices to take \(d,r\) as the two
prime factors in either order, since those
lifts cover the height-one intersection. Neither
multiplier is seven modulo 24, so the only
possibility is \(|U_r|=1\). Modulo \(2^d\),
\(U_r=W^{r-1}\), which is one modulo eight
and hence excludes \(-1\). For \(W>1\),
\(W<2^{d/2+1}\) implies
\[
 v_2(W^{r-1}-1)
  =v_2(W^2-1)+v_2(r-1)-1
  \le (d+1)/2+v_2(r-1)<d,
\]
where the last step uses \(d>2v_2(r-1)+1\),
checked in all twelve ordered cases. At \(W=1\)
the recurrence gives
\(U_r=1-(r-2)2^d\bmod2^{d+1}\), again excluding
one. Thus every proper trace source has **even**
primitive parity individually. The old argument
obtained its forced odd answer from ordinary
markers of the deleted lifts. Replacing those
markers by primitive counts removes its source.
It would still take a separate evaluation of
the primitive raw rows to infer any positive
answer from them.

## A shorter proof by comparing opposite traces

For \(1\le t\le5\) and \(k\ge6\) let
\[
 v=v_2(t),\quad d=k+v,\quad D=2^d,\quad
 a=(32-t^2)/4^v,\quad b=t/2^v.
\]
The pairs \((a,b)\) are
\((31,1),(7,1),(23,3),(1,1),(7,5)\) in order.
Every admitted label is
\(N=aD^2/4-\epsilon bD-1=7\bmod24\).
Put \(u=2+\sqrt3\), \(V_i=u^i+u^{-i}\).
Then
\[
 \boxed{\displaystyle
 N\text{ prime}\quad\Longleftrightarrow\quad
 V_{a\,2^{2d-3}}+V_{b\,2^{d-1}}=0\bmod N .}
\]
At a prime \(N\), three is a nonsquare and two
is a square. From \(u=(1+\sqrt3)^2/2\), Frobenius
gives \(u^{(N+1)/2}=-1\). The two indices
\(h,l\) above have \(h-\epsilon l=(N+1)/2\),
so their traces are opposite.

Conversely, for any prime divisor \(p\) of \(N\)
work in \(\mathbb F_{p^2}\) and multiply the
congruence by \(u^h\). It factors as
\((u^{h+l}+1)(u^{h-l}+1)=0\).
The branch can depend on \(p\). Both exponents
have valuation \(d-1\) at two since \(b\) is odd.
Thus the order of \(u\) is divisible by \(D\)
and divides \(p-1\) or \(p+1\) by Frobenius.
Every divisor of \(N\) is therefore \(\pm1\bmod D\).

If composite, write \(N=(Df-1)(Dg+1)\) with
\(f,g>0\). Since \(N<8D^2<D^3/4\), each of
\(f,g\) is below \(D/2\). The centered remainder
of \((N+1)/D\) modulo \(D\) is \(f-g\), and the
quotient is \(fg\). The displayed formula for
\(N\) gives quotient at most eight and remainder
of magnitude at least \(D/4-b>7\), impossible
for two positive integers with product at most
eight. This proves sufficiency even when different
divisors choose different signs in the trace test.

An independent review shortens this last step.
Since \((D-1)(9D+1)>8D^2\) at \(D\ge64\),
both \(f,g\le8\). Their difference has magnitude
at most seven, whereas the distance from
\((N+1)/D\) to \(D\mathbb Z\) is at least
\(D/4-b>7\). The eighteen cases at \(k=3,4,5\)
can be checked directly. The criterion thus holds
for **all \(k\ge4\)**. At \(k=3,t=3,\epsilon=1\),
\(343=7^3\) passes. Here \(u^4=97+56\sqrt3=-1\bmod7\),
so \(u^{196}=-1\bmod343\) by raising twice to
the seventh power. The two indices sum to 196.

Start at \(V_1=4\), take \(d-1\) doublings to
get \(B=V_{2^{d-1}}\), and use the short trace
polynomials \(P_a(B),P_b(B)\). Take \(d-2\)
more doublings on \(P_a(B)\) and add \(P_b(B)\).
Each doubling is a square minus two. The short
stage uses at most four squares and four products
by \(P_{2i}=P_i^2-2,\ P_{2i+1}=P_iP_{i+1}-B\).
An independent replay can use
\(P_{i+1}=B P_i-P_{i-1}\) from \(2,B\).

### Pricing and residual search gap

The two survivors have \(d=k\). Charge \(2k+1\)
squares, four products and \(2k+6\) linear
operations for the first test. For the separate
polynomial path charge \(2k-2\) squares, \(a-2\)
products and \(2k+a-3\) linear operations. Take
the earlier [projected rate](quadratic_line_radius_strip_singular_grid_shift.md)
of 6.6899224 ms per square, twice that for a
product and 0–1 ms per linear operation, including
at over twice the baseline bit size. This last
assumption is optimistic and unmeasured.

| Work | Earlier ladder, T4-days | Opposite traces, T4-days |
| --- | ---: | ---: |
| First label, proof and replay | 154.33–196.62 | 102.89–118.27 |
| Second label, proof and replay | 159.56–203.29 | 106.37–122.28 |
| First fails, second proved and replayed | 236.73–303.52 | 157.82–181.41 |

The last schedule leaves 108.59–132.18 days
after a 75-day reserve. This prices only two
attempts. Even granting each an independent,
identical probability would require at least
\(1-1/\sqrt2=29.29\%\) per candidate for half
odds. The surviving addresses have no measured
enrichment. Their primality is unresolved.

The conservative schedule charges 2,038,218,792
square equivalents and 2,038,218,766 linear operations.
With the reserve the break-even square times are
12.2931 ms at zero linear cost and 11.2931 ms at
1 ms per linear operation. Doubling the assumed
square time alone gives 390.64–414.23 total days
including reserve. These are sensitivity calculations.

### Exponent progressions

Two independent reviews obtained the same obstruction
to an algebraic filter. For either survivor, put
\(t=1,3,\ c=32-t^2\), so \(c=31,23\) is prime.
On any exponent progression \(k-1=r+ej\),
\(r\ge0,\ e\ge1\), write \(X=2^j\). The polynomial
\[
 c4^r X^{2e}-2t\epsilon 2^r X^e-1
\]
is irreducible over the rationals. Its negative
reciprocal is \((X^e+t\epsilon 2^r)^2-32\cdot4^r\).
In \(\mathbb Q(\sqrt2)\) the element
\(4\sqrt2-t\epsilon\) has norm \(-c\).
The binomial \(X^e-2^r(4\sqrt2-t\epsilon)\)
is Eisenstein at that principal prime, and its
root recovers \(\sqrt2\). Thus the degree over
the rationals is \(2e\). This rules out factoring
the displayed polynomial after such substitutions.
It does not decide individual integer values.

## A state bound for all residue queries

At a cut just before the terminal sign, give
each prefix an arbitrary state and require that
linear functionals of the state recover all
indicators of \(w^2\bmod2^s\) for either last
sign. Fix the positive final sign. Its output
matrix has one-hot rows, so its rank is the
number of distinct tags attained by \(2^{k-1}\)
paths. Each residue covers at most
\(4\lceil\sqrt8\,2^{k-s}\rceil\le12\cdot2^{k-s}\)
positions when \(s\le k\), by the four odd roots.
Each position has at most \(\tau(N)\)
representations, because positive \(x+y\sqrt{-6}\)
give distinct ideals in the maximal order,
whose total norm-\(N\) count is bounded by
the divisor count.

At all six heights each prime through \(2^{16}\)
contributes a divisor-count factor below \(2^{30}\).
The remaining prime exponents sum to at most
\((2k+3)/16\) and \(e+1\le2^e\).
Thus \(\log_2\tau(N)<43128400\) using 6,542
small primes. The state dimension exceeds
\(2^{s-5-43128400}\), in particular
\(2^{178335748}\) at the lower proof precision
221,464,153. This concerns simultaneous linear
readout of all path tags before the gcd test.
The single desired projected sum can have a
different complexity.

## Replay

| \(k\) | Labels | Primes | Ordinary extras | Through 31 | Extras through 31 | Errors from one terminal sign |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5–10 | 1,901 | 518 | 62 | 1,025 | 6 | 603 |
| 11–15 | 59,857 | 10,500 | 988 | 32,217 | 97 | 14,472 |

The [controls](quadratic_line_radius_strip_singular_grid_deeppath.py)
found zero primitive extras over those two
ranges and retained all primes under the common
sieve. At \(s=k\) on the fresh rows, the 35
positions contained three primes and one ordinary
extra. Using just one terminal sign changed six
prime bits there. The positive-terminal tag ranks
at \(k=10,15\) were 124 and 3,930.
The first replay selected the first branch via
the low index bit. The corrected control selects
the first half of the array and verifies the last
sign from \(w-x=4\delta(a/2)\) and \(a/2=c\bmod4\).
An independent sign loop reproduced all four totals
and both ranks.
Of the 53 small proper lifts, four reached
prime powers, all from height one at multipliers
3, 5, 7 and 13. The third gives \(343=7^3\)
and the others give seven.

The opposite-trace calculation agreed with proved
primality, a linear polynomial replay and direct
quadratic-ring powering on all 150 initial and
210 fresh tests, containing 26 and ten primes
respectively. Subtracting the traces missed all
36 primes. The price comparison follows from
operation counts. Full-size validation of the
throughput and independent production code is
pending.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_deeppath.py
~~~

Three M4 replays used .55, .61 and .61 CPU
seconds and .61, .63 and .63 wall seconds.
The corrected small rows and order count used .33
CPU and .35 wall seconds, and the boundary and price
replay .19 CPU and .20 wall seconds. Total 2.29 CPU,
2.42 summed wall seconds, peak RSS 53,788,672 bytes.
An independent V8 check took 69 ms wall for the
terminal and trace controls, including the exception
at 343. No target powers, GPU, cloud
or model training. The [direct comparison](quadratic_line_deep.md)
remains 252,934–253,125 T4-years for half odds.
The decisive missing input is a method to force
odd **primitive** parity within a deep list at
less cost than testing those labels directly.
