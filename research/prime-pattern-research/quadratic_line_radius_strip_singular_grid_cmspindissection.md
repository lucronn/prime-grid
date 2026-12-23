# The low-square dissection at the scheduled signed address

## Protocol · 2026-12-19

Use the [second form at five](quadratic_line_radius_strip_singular_grid_cmspinselector.md)
\(2u^2+5v^2=N=2^{2K+3}-z^2\), \(u,v>0\), \((u,v)=1\).
Choose signs congruent to one modulo four when doing the local
dissection. This experiment uses the squares themselves. The
[even palindrome](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
and [long run test](quadratic_line_radius_strip_singular_grid_cmspinlong.md)
concern the same integer representations in different coordinates.

With \(Q=2^m\) and \(N=-1\bmod 2Q^2\), separate each variable
into its low \(m\) bits and the remaining high part. Predict one
line modulo \(Q\) in the two high parts for each normalized low
head \(t=u\bmod Q\). For \(d>0\) of valuation \(j\) the slope
difference should have valuation \(j+1\) up to truncation.
Predict the scaled root difference for a fixed \(d\) is an
isometry on the heads. Use this to bound the average number
of colliding pairs of lines by \(Q/8-1-Q/128\) for \(m\ge5\).
Seek one common high part of \(u\) with at least \(Q/64+2\)
singleton output residues. Require a binary identity submatrix
of order at least \(17Q/128+1\).

First test \(m=5,6,7\), then \(8,9,10\). For every low head
and every next input check the line against the integer equation,
and check the fixed-step image and total collisions. As controls
drop the root carry or use the unscaled derivative. At small
heights also lift the distinct columns into a thin real strip
at a prescribed signed square, enforcing coprimality. Check the
full matrix on those columns, including the sum over several
signed positions, against direct integer congruences. Reject
each prediction on one failure. Price filters separately from
exact equality. No production powers, accelerator, cloud or
new candidate labels.

## Carry lines for the actual low target

Let \(z=1\bmod 2^D\), \(H=2K+3\), \(N_z=2^H-z^2>0\).
For \(m\ge5,\ 2m\le D,\ H>2m\), all these targets are
\(-1\bmod 2Q^2\) with \(Q=2^m\). The variables in
\(2u^2+5v^2=N_z\) must both be odd by reduction modulo eight.
Give each its unique sign congruent to one modulo four, allowing
negative signed integers. In the witnesses below both are positive.

For \(t=1\bmod4\) define the two-adic function
\[
 f(t)^2=(-1-2t^2)/5,\qquad f(t)=1\bmod4.
\]
The right side is one modulo eight. Starting at one modulo four,
adding \(2^j\) to the root toggles precisely the next square bit
at \(j+1\) for \(j\ge2\), giving existence and uniqueness.
Take \(0<t<Q\) and \(v_t=f(t)\bmod Q\) in \([0,Q)\).
Write \(u=t+Q A,\ v=v_t+Q B\). The low norm condition is exactly
\[
 B=L_t(A)\bmod Q,\qquad
 L_t(A)=\frac{f(t)-v_t}{Q}-\frac{2t}{5v_t}A .                   \tag{1}
\]
Indeed the condition is \(v=f(u)\bmod Q^2\) by the sign
convention. Substitution of \(f(t)-2tQA/(5f(t))\) into the
square equation leaves an error divisible by \(2Q^2\):
the quadratic terms are \(2Q^2A^2\) and a multiple of
\(4Q^2\). Only \(v_t\) is needed in the derivative.

## The distribution of finite carries

For \(d>0,\ 4\mid d,\ j=v_2(d)\), subtraction of squares gives
\[
 v_2(f(t+d)-f(t))=j+1,\qquad
 P_d(t)=\frac{f(t+d)-f(t)}{2^{j+1}}
   =-\frac{(d/2^j)(t+d/2)}
                {5(f(t+d)+f(t))/2}.
\]
The last denominator is odd. When the argument changes by
\(h\in4\mathbb Z_2\), both root differences in its numerator
before division by two have order \(1+v_2(h)\). Their sum
gains at least one more bit. Thus the denominator changes
at order at least \(1+v_2(h)\) and the numerator at exactly
\(v_2(h)\). In particular \(P_d\) is an isometry on the
normalized inputs. Its \(Q/4\) values modulo \(Q\) run over
one entire odd class modulo four. Likewise the slope difference
in (1) has order \(j+1\), since \(t/f(t)\) is an isometry.

For \(t,t+d\) in the low interval put \(J=2^{j+1}\le Q\).
The two lines collide at either zero or \(J\) values of
\(A\bmod Q\). For the latter, their intercepts must agree
modulo \(J\), so
\[
        P_d(t)=(v_{t+d}-v_t)/J\bmod Q .
\]
The integer on the right lies strictly between \(-Q/J\)
and \(Q/J\). If \(J=Q\) it cannot be odd. Otherwise this
interval contains exactly \(Q/(2J)\) integers in the fixed
odd class modulo four. The isometry therefore allows at most
\(\min(Q/(2J),(Q-d)/4)\) compatible heads at this step.

Let \(C(A)\) count unordered pairs of coincident lines. There
are \(Q/J\) positive steps below \(Q\) at this order. Using
just the first bound on compatible heads gives
\[
 \frac1Q\sum_A C(A)\le
   \sum_{j=2}^{m-2}\frac{Q}{2^{j+2}}=Q/8-1 .
\]
At \(j=2\), take \(d=Q-4-8i,\ 0\le i<Q/32\). For each
such step the interval bound improves \(Q/16\) to \(1+2i\).
The total saving is
\((8/Q)\sum_i(Q/16-1-2i)=Q/128\). Consequently some \(A_0\)
has \(C(A_0)\le15Q/128-1\). A bucket of size \(r\ge2\)
uses \(\binom r2\ge r-1\) collisions and at least \(r/2\).
At this single input the \(Q/4\) lines therefore give
\[
   \boxed{\#\{\text{distinct outputs}\}\ge17Q/128+1,\qquad
          \#\{\text{singleton outputs}\}\ge Q/64+2.}            \tag{2}
\]
The second count already takes account of summing the heads
modulo two. The finite carries are essential even though
the right side of the norm is always minus one locally.

## A simultaneous real and dyadic filter

Use the [scheduled groups](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
with \(K=166490646,\ W=2753536\) or \(1180672,\ D=K-W-1\).
At a fixed start let \(\mathcal Z\) be any nonempty requested
subset of its admitted positions. Take
\[
     2m=D-3701,\qquad E=2^{K+2m+3605}.
\]
For each \(t,A,B\) above, put \(S=2u^2+5v^2\). Use the binary
matrix of the following filtered sum, with rows \(t\) and
columns \((A,B)\):
\[
   [\gcd(u,v)=1]\sum_{z\in\mathcal Z}
       [0\le N_z-S<E]\,[S=N_z\bmod 2Q^2]\pmod2 .               \tag{3}
\]
In particular \(N_z>2^{2K-22}\) gives \(E/N_z<2^{-W-75}\).
This filter checks nearly half of the low binary digits and
a further narrow real interval. Exact equality is stronger.

To lift (2), choose one \(A=A_0\bmod Q\) for which every
\(u=t+QA\) lies between \(2^{K-14}\) and \(2^{K-13}\).
Consecutive choices shift the interval by \(Q^2\), much
smaller than its length. For each distinct output \(b\) choose
one representative head \(t\), and fix any \(z_0\in\mathcal Z\).
Consider the positive integers
\[
    v=v_t+Qb+Q^2 i\le R,\qquad
    R=\sqrt{(N_{z_0}-2u^2)/5}.
\]
There are at least \(2^{3600}\) choices, since \(2u^2<N_{z_0}/8\)
and \(2m+3600=K-W-102\).

Among the last \(2^{3600}\) choices at least one is coprime
to \(u\). To prove this let \(s\) be the number of distinct
prime divisors of \(u\). They are odd and \(s+1<2^{28}\).
Each forbids just one class of \(i\). In increasing order
the primes are at least \(2,3,\ldots,s+1\). Thus
\(\prod_{p\mid u}(1-1/p)\ge1/(s+1)\) and
\(\sum_{p\mid u}1/p\le\log(s+1)<20\).
The Bonferroni lower bound through order 127 differs from
the complete density by at most the order-128 term
\(20^{128}/128!<2^{-128}\), using \(128!\ge(128/e)^{128}\).
Over the finite interval the total rounding error is at most
\(\sum_{j=0}^{127}\binom sj\le(s+1)^{127}<2^{3556}\).
Hence the count exceeds \(2^{3600-29}-2^{3556}>0\).
This argument proves existence without supplying any factors.

For such a choice \(R-v<2^{3600}Q^2\) and \(R<2^{K+1}\),
so the resulting norm misses \(N_{z_0}\) from below by less
than \(10R\,2^{3600}Q^2<E\). It cannot meet a second target.
Indeed \(z=w+j2^{K-a-1}\) at lag \(a\le22\), with
\(27\cdot2^D<w<2^{K-60}\). Two distinct positions have
\(|z-z'|\ge2^{K-23}\) and \(|z+z'|\ge2w>2^{D+5}\).
Thus \(|N_z-N_{z'}|>2^{K+D-18}>E\).

The high column now has \(B=b\bmod Q\). Every other chosen
head misses it by (1), at every \(z\). This gives an identity
minor of the first size in (2) in the matrix (3). Each
singleton column misses **all** other heads, so even after
summing the rows at this fixed \(A\), at least \(Q/64+2\)
distinct \(B\)'s have odd parity over all requested positions.
This conclusion uses actual positive primitive lifts within
the strip. It makes no prediction of the parity after changing
the strip condition to equality.

## Verification and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspindissection.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspindissection.py)
checked all 349,440 line slots and the images at 498 fixed
steps against the integer congruence. Omitting the carry
changed all 349,440 slots in this range. Dropping the factor
two from the derivative changed 348,936. The measured means
and one common input with the fewest collisions were

| \(m\) | Mean pairs | Input \(A_0\) | Distinct outputs | Singleton outputs |
|---:|---:|---:|---:|---:|
| 5 | .5 | 0 | 8 | 8 |
| 6 | 1.5 | 0 | 16 | 16 |
| 7 | 3.75 | 13 | 32 | 32 |
| 8 | 8.03125 | 14 | 61 | 58 |
| 9 | 16.625 | 22 | 119 | 110 |
| 10 | 30.9375 | 4 | 237 | 218 |

For \(m=5,\ldots,8\) use \(D=4\lceil(2m+18)/4\rceil+1\),
\(K=D+15,\ w=1+27\cdot2^D,\ a=2\). Take all 27 selected
positions and a strip \(E=2^{K+2m+12}\), checking the nearest
128 possible lifts instead of the asymptotic interval. Direct
integer tests passed all 5,065 identity entries for 117 lifted
columns, including 114 singleton sums. The timed M4 cost was
.14 CPU seconds, .16 wall and 16,531,456 bytes peak RSS.
The arithmetic checks have no sampling uncertainty.

For TF40 and TF42 respectively, \(m=81866704,82653136\).
At a single high input, explicitly listing the nonzero filtered
parities thus requires more than \(2^{81866698}\) or
\(2^{82653130}\) columns. The identity minor also excludes a
smaller binary linear factorization of the full relation (3).
Neither result bounds computing the final scalar by an implicit
operation using the exact remaining digits. One next test is
to incorporate these digits before separating heads and tails.
There was no search, sieve, model fitting, proof calculation
or change to the 24-answer price.
