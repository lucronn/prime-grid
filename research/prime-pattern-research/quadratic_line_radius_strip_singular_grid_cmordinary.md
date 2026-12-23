# The ordinary mark as an infinite binary modular series

## Protocol · 2026-12-19

The [finite Hecke system](quadratic_line_radius_strip_singular_grid_cmhecke.md)
computes all positive odd moments of the CM classes.
Use the zeroth moment instead. With \(H_N=\tau(N)/2\bmod2\)
for \(N=7\bmod8\), let
\(\mathcal H=\sum H_N q^N\) on that progression.
Predict
\[
 \Delta\mathcal H=A(q)^8,\qquad
 A(q)=\sum_{d>0\ {\rm odd}}\frac{q^{d(d+1)/2}}{1+q^d}.
\]
The degree of the fixed-point product suggested this
identity. Seek an independent elementary proof by pairing
the boundary forms. In the new variables \(a,b>0\)
test the exact trace mask, retain the exceptional zero
case and price the uncancelled work. Compare with taking
only the surviving fixed points of the unrestricted sum.

Test \(\mathcal H\) by integer divisor counts through
\(8\cdot1024\), then \(8\cdot4096\), including all
square contents. Check the entire change of variables
on \(m=1,\ldots,128\), then \(129,\ldots,512\).
Check every height \(n=3,5,7,9,11\), all signed
residue parents at each depth, against direct marks.
Require an actual error when the residue condition is
imposed only after cancelling the unrestricted pairs.
Record the count on which the congruence survives.

For \(U\) extracting even coefficients predict
\[
 \operatorname{ord}_q\left(U^r A+\sum_{b>0}q^{b^2}\right)
                              = 2^{r+1}+1.
\]
Use this to derive infinitely many exact coefficients
of the expansion in powers of \(\Delta\), controlling
the intervening zero regions. Test all available orders
and every predicted coefficient through degree 4096.
Compare the original power-of-two targets with a finite
polynomial replacement. Reject each identity at the
first failure. Use a tiny one-thread replay only.

### Correction after the first replay

At index two the proposed limiting series already fails.
The count is controlled by the odd part being square.
The corrected limit is \(V=\sum_{h\ge0}\Delta^{2^h}\),
with support at squares **and twice squares**. Keep the
square-only check as a negative control. The proposed
order and coordinate tests use this corrected \(V\).

## An elementary pairing, retaining the trace

The [boundary form count](quadratic_line_radius_strip_singular_grid_blocktheta.md)
identifies \(\mathcal H\) with the all-content ordinary
mark. The coefficient of \(q^{8m}\) in
\(\Delta\mathcal H\) is the parity of triples
\[
              x>0\text{ odd},\quad 0<r<s,\quad
                            x^2+rs=8m .
\]
All other exponents vanish. Because \(rs=7\bmod8\),
\(r+s=0\bmod8\). Write \(r=4b-u,\ s=4b+u\)
with \(b>0,\ 0<u<4b\) odd in the second coordinate.
Choose the sign \(y=\pm x\) giving \(y+u=0\bmod4\).
Set \(a=(y+u)/4,\ c=(y-u)/2\). Then
\[
                  m=2b^2+ac,\qquad y=2a+c,\qquad u=2a-c .
\]
If \(a=0\), then \(m=2b^2\) and the possible \(x\)
are the \(2b\) positive odd integers below \(4b\).
They contribute even total parity. Keep their actual
values when imposing a mask.

Otherwise reverse both \(a,c\) if \(a<0\). The result
is a bijection to
\[
  a,b>0,\quad c=(m-2b^2)/a\text{ an odd integer},\quad
                   |2a-c|<4b,\qquad x=|2a+c| .
\]
For the inverse use \(u=|2a-c|\) and reverse the two
signs precisely if \(2a-c<0\). Neither \(x\) nor \(u\)
can vanish. With \(B=\sqrt{m/2}\) the inequality reduces
to
\[
                    |a-B|<b<a+B.
\]
For fixed \(a\), the odd quotient condition
\(2b^2=m-a\bmod 2a\) is periodic in \(b\) modulo \(a\).

* If \(a<B\), pair \(b<B\) with \(b+a\).
  The midpoint \(b=B\), if integral, gives \(c=0\).
  The signed trace \(2a+c\) changes by \(-4b-2a\).
* If \(a>B\), reflect \(b\) to \(2a-b\).
  The signed trace changes by \(8(b-a)\).
  The fixed point \(b=a\) occurs exactly when \(d=m/a\)
  is odd, and has \(x=d\).
* For \(a=B\) reflection still pairs the open interval
  and the potential fixed point has quotient zero.

This proves
\[
 [q^{8m}]\Delta\mathcal H
   =\#\{d\mid m:\ d\ {\rm odd},\ d^2<2m\}\bmod2
   =[q^m]\sum_{d>0\ {\rm odd}}\frac{q^{d(d+1)/2}}{1+q^d}.
\]
The last equality writes \(m=dk,\ k\ge(d+1)/2\).
It is independent of the [isogeny product](quadratic_line_radius_strip_singular_grid_cmfixed.md).
At \(m=2^{n-1}\) for odd \(n\) the exceptional boundary
is empty and the sole fixed trace is one.

For an alternative enumeration put \(j=b-a\). Then
\[
 |j|<B,\qquad d=(m-2j^2)/a>0\text{ odd},\qquad
                 2a+j>B,\qquad x=|d-4j|.
\]
Conversely these conditions give \(b=a+j>0\) and all
the inequalities above. This is the enumeration in the
[replay](quadratic_line_radius_strip_singular_grid_cmordinary.py).
Keep both members of a pair precisely when they give
different addresses, assigning each to its own address.
In this rule the address of \(x\) at depth \(h\) is its
unique sign equal to one modulo four, reduced modulo
\(2^{h+2}\). A reflected pair with \(j\ne0\) first splits
at \(h=2+v_2(j)\), because the signed difference is
\(8j\) and the two signs already agree modulo four.

### A split on every production position

Write \(y=1+(9+18u)2^{d_0-1}+j_0 2^{k-22}\) as in the
[lag-21 group](quadratic_line_radius_strip_singular_grid_allproof.md), with
\(d_0=k-2112,\ k=166096422,\ n=2k+1\).
For the trivial divisor pair \(r=1,\ s=8m-y^2\),
the transformed parameters are
\[
       b=m-(y^2-1)/8,\quad a=m-(y-1)^2/8,\quad
                          j=(1-y)/4.
\]
Here \(a>B\). Indeed \(8a=N+2y-1\), the whole-group
lower bound on \(N\) exceeds \(2^{332192806}\), and
\(|y|<2^{166096424}\). The reflection exchanges
\(y\) and \(2-y\). Since \(v_2(j)=d_0-3\), the pair
first splits at \(h=d_0-1\), before the required
\(h=166096398\). Thus each of the 23,726,567 positions
has a split contribution, even with no assumption on the
prime distribution. The partners all lie in the single
reflected residue class. These particular contributions
are known in advance and can be collected by counting
positions. This observation gives no bound on the cost
of the other contributions. Literal iteration over the
\(j\) in the displayed alternative enumeration already
visits more than \(2^{166096422}\) positions at this height.

## The infinite expansion in the binary discriminant

Let \(U\) retain even exponents and halve them. The
coefficients of \(V=\sum_{h\ge0}\Delta^{2^h}\) are
one exactly at integers with square odd part. This is
the parity of the number of odd divisors. The omitted
odd divisors at index \(2^r m\) in the formula for \(A\)
are precisely \(d\mid m\) with \(d>2^{r+1}m/d\).
Equality is impossible by parity. Consequently
\[
 U^r A+V=\sum_{k\ge1}\frac{q^{k(2^{r+1}k+1)}}{1+q^{2k}},
 \qquad \operatorname{ord}_q(U^r A+V)=2^{r+1}+1.
\]
The first term comes from \(k=1\) alone. In particular
the incorrect square-only limit disagrees already at two
for every \(r\).

Since \(X=\Delta(q)=q+O(q^9)\) gives an invertible
formal coordinate, write \(A=\sum_{j\ge1} a_j X^j\).
Every odd power has only odd exponents and \(U\) halves
even powers. Triangularity and the exact order above give
\[
 a_{2^r j}=[j\text{ a power of two}]+[j=2^{r+1}+1]
      \pmod2,\qquad 1\le j\le 2^{r+1}+1 .
\]
It follows that \(\mathcal H=\sum_{j\ge1}a_j X^{8j-1}\)
has infinitely many known nonzero coefficients as well
as long exact gaps along each sufficiently sparse
dyadic subsequence. In particular \(a_{2^r}=1\) for
every \(r\). Any polynomial in \(X\) matching the
ordinary series through \(q^{2^{n+2}-1}\) must have
degree at least \(2^{n+2}-1\), by triangularity.
The expansion itself attains this bound after truncation.

Even matching just the complete partition of traces at
height \(n\) by a series \(P(\Delta)\) supported at
seven modulo eight needs this degree. The total across
the partition is \([q^{2^{n+2}}]\Delta P(\Delta)=1\).
For every \(0<i<2^{n+2}\), the coefficient of \(q^{2^{n+2}}\)
in \(\Delta^i\) vanishes by iterating \(U\) until the
odd part is reached. The single term \(X^{2^{n+2}-1}\)
by itself contributes only at \(x=1\). By the
[exact moment degree](quadratic_line_radius_strip_singular_grid_cmtrace.md),
a linear combination of positive moments on every bin
needs an index at least \(2^n-1\), which suffices since
every nonzero field parameter to that power is one.
The latter obstruction also follows by summing the
powers over the field. It leaves open any method for
one prescribed proper subset of bins.

For a particular residue \(w=1\bmod4\), let
\(P_{h,w}(t)=\sum_{y=w\bmod2^{h+2}}t^{(y^2-1)/8}\)
over signed integers, and \(L(t)=\sum_{j\ge0}t^{j(j+1)/2}\).
The required answer is exactly
\[
              [t^{2^{n-1}}]\,P_{h,w}(t) A(t)/L(t).
\]
Indeed \(q L(q^8)=\Delta(q)\). The constant of \(L\)
is one and the ordinary series starts at positive degree
in the shifted variable. This reduces the unweighted
problem to one masked coefficient of a Lambert series
divided by a triangular series. The unrestricted limit
above alone does not price that coefficient.

## Checks and costs

The two windows through \(m=1024,4096\) matched direct
divisor counts on all \(8m-1\). On the larger window
\(A\) has 2,257 ones and its \(X\)-expansion has 1,997.
All 259 specified coordinate checks passed, with six
attained first differences and 8,191 section coefficients
visited. The full bijection recovered 2,831 initial and
23,372 later terms on \(1\le m\le512\), comprising
1,085 fixed points, 272 exceptional terms and 12,423
pairs. At odd heights 3–11 there were 572 pair visits
across the depths. Only 179 cancelled within an address.
The corrected sums matched all 396 occupied parents,
196 odd. Using just the fixed contribution gave 182 errors.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmordinary.py
~~~

The final replay also checked all 396 addresses by forming
\(A/L\) via the successive Frobenius powers of \(L\).
The failed square-only limit, corrected replay and this
extension used .03, .07 and .07 M4 CPU seconds, .23 summed
wall seconds, peak RSS 23,330,816 bytes. No training, cloud, accelerator
or production powers. No measured enrichment or new price
for the 28 answers. The next calculation is to extract
only the relevant dyadic section of \(A/L\) while tracking
the nonconstant mask, and test cancellations on actual
restricted parents.
