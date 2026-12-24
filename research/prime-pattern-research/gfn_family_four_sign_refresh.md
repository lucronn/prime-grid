# A 4,200-byte seed for the independent quadratic signs

## Result · December 23, 2026

The [resident carry](gfn_family_four_sign_resident.md) already reuses
one table during an attempt. For two independent sign computations
at fixed inputs and bit schedules, a single **1,600-wise independent**
table suffices. The [width 5,413 bound](gfn_family_four_sign_range.md)
then costs less than $1.988573\cdot10^{-11}$ in escape probability
across both signs and $2^{20}+683$ states. This extends the
[earlier scalar draw work](gfn_grouped_draw.md) to three overlapping
quadratic matchings with ambiguous rounding choices.

### Reuse

For each sign the true quotient trajectory is fixed before sampling.
Changing the representative by $(\Delta-J)z$ changes the exact
reciprocal by the integer vector z. Its fractional part at each
step is therefore fixed. The same holds for the rotated division
after accounting for its fixed scale. Bound the event of first
failure at each state separately, allowing the worst legal choice
at every ambiguous midpoint. The sum of these unconditional bounds
requires independence within a state only. The two signs may also
reuse the same draws. A new attempt can sample a new seed after
its input and schedule are fixed.

### Polynomial tail comparison

Fix the coefficient, sign of the tail and state. Charge the fixed
orbits $4K$ with $K=2\sqrt3$. For every remaining two-group orbit
take its largest permitted signed contribution, a function of at
most eight midpoint words. Let S sum these maxima. Under full
independence the earlier Gaussian comparison bounds
$E\exp(tS)$ by $\exp(M(t))$ with

$$
M(t)=np(B-1)+(n/8)G(t),
\quad p=2^{-16},\quad B=2/(1+e^{-tK}),
$$

where G is the [per-orbit bound](gfn_family_four_sign_range.md#exponential-moment).
The same estimate holds for $-S$ since negating each maximum
gives at most the maximum for the opposite tail.

Let $P(x)=\sum_{i=0}^{200}x^i/i!$. Every monomial in $P(tS)$
depends on at most 1,600 words. Its expectation under limited
independence equals that under full independence. For $x\ge0$,
P is increasing and bounded by $\exp(x)$. For $x<0$ the Taylor
remainder gives

$$
0<e^x\le P(x)\le e^x+|x|^{201}/201!
\le e^x+(4/5)^{201}e^{-5x/4}.
$$

At $t=.0204$ the total probability is therefore at most

$$
4n(2^{20}+683)
\frac{e^{M(t)}+(4/5)^{201}e^{M(5t/4)}}{P(t(5413-4K))}.
$$

The [rational check](gfn_family_four_sign_refresh.py) takes
$K\le3.465$ and $B\le1+tK/2$. It bounds the two exponents
by 55.695 and 86.685, and the denominator argument from below
by 110.142. Positive series through 320 and a geometric remainder
bound the numerator exponentials.

### Seed and cost

Sample 1,600 independent uniform elements of the binary field with
modulus $X^{21}+X^2+1$. The replay checks irreducibility by Frobenius
and the degree-three and degree-seven gcd tests. Evaluate their
polynomial of degree at most 1,599 at each of the $2^{21}$ field
points and retain 16 fixed bits. Vandermonde interpolation gives
the required independence. Fresh randomness falls from 4 MiB for
one fully independent table to 4,200 bytes. The expanded table
still takes 4 MiB and direct Horner expansion costs about 3.35
billion field multiplications. The result gives a randomness bound.
Any time benefit needs a measured expansion and memory schedule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/python3 -B gfn_family_four_sign_refresh.py
~~~

One low-priority M4 thread used .08 CPU / .13 wall seconds and
14,663,680 bytes peak RSS. The check used no candidate outcomes.
