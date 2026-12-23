# Moving powers of two across the signed dot product

## Protocol · 2026-12-19

Combine the [odd row formula](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
with the [two-branch shell](quadratic_line_radius_strip_singular_grid_cmspinoddstart.md).
Try moving any positive number \(k\) of binary steps
from the input shell to its dual rows. Predict a single
ternary equation at norm \(4(2^km)^2\), with all three
row coordinates odd and one congruence on the last two.
Test whether branches coalesce and whether one can choose
a useful split without knowing the odd factors.

Compare forward products and their unique inverses to
direct enumeration of the proposed ternary equation.
Use odd multipliers \(1,3,7,9\) then \(11,13,17,21\),
\(k=1,\ldots,4\), both dyadic types and two additional
odd bases coprime to the multiplier where possible.
Include the signed selector, a strike mask, repeated
factors, incorrect boundary signs, no row congruence
and a missing-branch control. Reject the formula at
the first mismatch and price the largest literal loop
even with factor and setup costs removed. Use one
low-priority thread and small integers.

## Protocol extension · repeated odd primes

Allow \(\gcd(m,y)>1\) away from two and five. Test
whether the sign-normalized row transfer is a sum of
corrections indexed by \(j\mid\gcd(m,y)^2\), with
the coordinate multiplied by \(\widehat j\) at center
\(2^kmy/j\). Check the corresponding polynomial product
for the neighbor operators via an independent recurrence.
Predict that striking just the common primes on output
removes every correction. Check whole signed histograms,
the actual selector, and omission of the corrections.
Require the first discrepancy to reject the formula.

## A single signed equation on either side

Use the [normalized shells](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
\(S_y\) in physical order \((z,x,w)\), with all three
coordinates one modulo four. For the moment let \(y\)
be even, \(m\) odd and \((m,10y)=1\). Put \(k\ge1\),
\(n=2^k m\) and
\[
      v_0(y)=
 \begin{cases}
       (1,1,1)&y/2\text{ odd},\\
       (1,5,1)&y/2\text{ even}.
 \end{cases}
\]
Use all the **odd** triples \(r=(a,b,c)\) satisfying
\[
  2a^2+b^2+5c^2=4n^2,\qquad
  D(r,v_0(y))=1\bmod4,\qquad
  D(r,v)=az+(bx+5cw)/2.                                       \tag{1}
\]
Call the row set \(R_n(y)\). Then for every signed
output test \(F\),
\[
 \boxed{\displaystyle
    \sum_{v'\in S_{ny}}F(x')\equiv
    \sum_{r\in R_n(y)}\sum_{v\in S_y} F(D(r,v))\pmod2,
    \qquad |R_n(y)|=2^k|\mathcal R_m|.}                       \tag{2}
\]
For \(k=0\) use the even triples
\((2t,2b,2s)\) from the [odd row formula](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md).
The last equality in (2) is an exact integer count.

For \(k\ge1\) the required orientation in (1) already
forces \(b+c=0\bmod4\). Moreover the norm modulo
sixteen forces \(b+c=4\bmod8\), since \(b=-c\bmod8\)
would give norm eight modulo sixteen. On \(S_y\) one
has \(x-w=0\bmod8\) at \(y/2\) odd and \(4\bmod8\)
otherwise by the norm modulo sixteen. Therefore the
orientation at \(v_0(y)\) applies everywhere on the
shell. Changing the dyadic type reverses all the
oriented odd rows.

### Bijection of the dual steps

In the [two-branch recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddstart.md)
flip the sign of its \(w\), and flip \(z\) at height
one. Starting from \(S_y\) the resulting steps to
\(S_{2y}\) have \(e=\pm1,\ \sigma=-1\) if \(y/2\)
is odd and \(\sigma=1\) otherwise. They read
\[
 \begin{aligned}
 z'&=\sigma z+e(-x+5w)/2,\\
 x'&=-\sigma z+e(3x+5w)/2,\\
 w'&=-\sigma z+e(-x+w)/2.
 \end{aligned}                                                \tag{3}
\]
Together they give the entire next shell once.
Pulling a row back across (3) gives
\[
 \begin{aligned}
 A&=\sigma(a-(b+5c)/2),\\
 B&=e(-a+(3b-5c)/2),\\
 C&=e(a+(b+c)/2).
 \end{aligned}                                                \tag{4}
\]
This quadruples the row norm. The new entries are
odd, with \(B+C=2e(b-c)=4\bmod8\) both for the
initial even row and later odd rows. The output
orientation follows from (3) and evaluation on the
source shell. For a total of \(k\) steps only the
last pullback can have \(\sigma=-1\).

Conversely \(B-5C=\pm2\bmod8\) gives exactly one
choice \(e\) with \(e(B-5C)=2\sigma A\bmod8\).
Recover the old row by
\[
 \begin{aligned}
 8a&=2\sigma A-e(B-5C),\\
 8b&=-2\sigma A+e(3B+5C),\\
 8c&=-2\sigma A+e(C-B).
 \end{aligned}
\]
The other two numerators vanish modulo eight by
\(B+C=0\bmod4\). Now \(b-c=2\bmod4\);
the norm modulo four forces all three entries to
have the same parity. At the first level an odd
parent would give zero modulo eight instead of four.
Dividing the even parent by two gives precisely
the odd-multiplier row equation. At later levels
an even parent would have \(b/2,c/2\) of opposite
parity, impossible since the divided norm is even.
Thus this parent is odd and \(b+c=0\bmod4\).
The sign is correct by evaluation on the image of
any source vector under (3). This proves bijectivity.
No two row branches merge at this step. Pull (3)
back \(k\) times in the odd row formula to get (2).

## When the base and multiplier have primes in common

A version for arbitrary even \(y\) and \((m,10)=1\)
uses the same set (1). Put \(g=\gcd(m,y)\) and
\(\widehat j=(-1)^{(j-1)/2}j\) for odd \(j\).
Then the full right-hand sum in (2) equals
\[
          \boxed{\displaystyle
            \sum_{j\mid g^2}\ \sum_{v'\in S_{ny/j}}
                         F(\widehat j x')\pmod2.}               \tag{5}
\]
All terms with \(j>1\) vanish if the output mask
strikes \(p\mid x'\) on the **rescaled coordinate**
for each \(p\mid g\). Such a prime divides the center,
so those labels have \(p^2\mid N\). This also works
for a known supplied prime before knowing the
remaining center's divisibility by that prime.

To prove (5), work modulo two with the full normalized
matrix sums \(T_{p^a}\) of the [row proof](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md).
The signed scalar \(s=\widehat p I\) commutes with
all actions. Writing \(T_{p^a}=s^a P_a(X)\) formally
with \(X=T_p/s\), the matrix multiplication rule gives
\[
  P_0=1,\quad P_1=X,\quad
       P_{a+1}=(X+1)P_a+P_{a-1}\quad(a\ge1).
\]
No actual division on the shell is needed. Substituting
\(X=1+t+t^{-1}\) gives
\(P_a=\sum_{i=-a}^a t^i\). This substitution is injective
on polynomials by the leading term. Multiplication of
the two symmetric intervals gives
\[
 P_aP_b=\sum_{j=0}^{2\min(a,b)}P_{a+b-j}.
\]
The count at each exponent on either side is the
length of the intersection of two integer intervals.
Restoring the scalars, the \(j\)-term has multiplier
\(s^j T_{p^{a+b-j}}\).
At coprime indices the matrix sums multiply exactly,
by the unique left prime decomposition and the
scalar branch. Factor out of \(2^ky\) just the full
powers of primes also dividing \(m\). Apply the
coprime formula to that product, then the polynomial
rule to each shared prime. The independent scalars
give precisely \(\widehat j\) over divisors of \(g^2\).
Projecting the resulting vector equality to \(x\)
and pulling the powers of two back gives (5).

## Price and replay

This permits one to move a block of powers of two
to either side of the dot product. For ordinary starts
write the center as \(2^h m\) with \(m\) odd and
prime to five. Moving \(k\le h-1\) levels gives
\(2^k|\mathcal R_m|\) rows and \(2^{h-k-1}\) base
points. The literal pair count is the **same at every
split**, at least \(2^{h-1}m>2^{166490645}\). Even
the larger of the two lists must have more than
\(2^{83245322}\) entries. For the
[forced 23-million-bit factor](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md),
striking the supplied prime permits (5) without
the extra terms. Its list alone has at least
\(2^{23000000}\) rows before the other side is
evaluated. These counts already exceed the
\(2^{70}\) idealized visits available at 6.7352
T4-days. A computation exploiting the address before
enumerating points could still avoid these loops.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddfold.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'import quadratic_line_radius_strip_singular_grid_cmspinoddfold as t
t.polynomial_check()
t.repeated()'
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddfold.py)
checked 11,232 forward and inverse edges, 6,480 final
rows, 114 splits, 8,474 signed coordinates and 12,117
bins. The orientation alone removed the unwanted
congruence classes. Omitting the boundary sign changed
all 3,240 height-one row orientations. Dropping one
branch changed 4,459 coordinate bits. Independent
paper review checked the inverse and both parity cases.
The second check verified 289 polynomial products,
38 transfers with repeated factors and 112 corrections.
Omitting the corrections changed 852 of 5,710 coordinate
bits. All 4,024 selected comparisons after the common
strike passed directly. Timed **1.30 M4 CPU seconds**
together, 1.32 summed wall, peak RSS 20,807,680 bytes.
No production powers, GPU or cloud.

## Final check · remove the split entirely

At base \(y=2\) the only normalized point is \((1,1,1)\).
Independent review suggested that the dual rows now
give the [older five shell](quadratic_line_radius_strip_singular_grid_cmappell.md)
by a direct bijection. Test **integer** multiplicities
at each signed coordinate, including all multiples of
five in the raw shell. Compare the raw counts on
\(4\mid R,\ 4\le R\le128\), then through 256,
to positive pairs of the earlier binary norm.
Check that the alternative ternary shell can differ
as integers before the identical parity and masks.
Reject the bijection at the first unequal multiplicity.

Write \(R=2^{k+1}m\), \(k\ge1,\ m\) odd.
The signed row and the single input point give
\[
  X=a+(b+5c)/2,\quad u=a+(3b-5c)/2,\quad v=a-(b+c)/2.
\]
Then \(2X^2+u^2+5v^2=4R^2\), with \(u,v\) odd,
and the inverse is
\[
              (a,b,c)=(2X+u+5v,\ 2X+3u-5v,\ 2X-u-v)/8 .
\]
For the proof put \(r=(a-c)/2,\ s=(b-c)/2\).
Then \(u=2r+3s,\ v=2r-s,\ X=4c+2r+s\), and
\[
        N=2R^2-X^2=12r^2-4rs+7s^2 .
\]
Conversely given \(X=1\bmod4\) and a positive pair
\(u^2+5v^2=2N\), choose signs to get \(u=v\bmod4\),
unique up to joint sign. Since \(2N=14\bmod16\)
their squares differ modulo sixteen, so \(u-v=4\bmod8\).
Thus \(s=(u-v)/4\) is odd and \(r=(u+3v)/8\) integral.
Now \(N+(2r+s)^2=16r^2+8s^2=8\bmod16\).
The squares of \(X\) and \(2r+s\) differ modulo sixteen,
so exactly one joint sign gives
\(X-(2r+s)=4\bmod8\). This yields odd \(c\) and recovers
\(a,b\) uniquely. This last identity works also on
multiples of five before selection.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'import quadratic_line_radius_strip_singular_grid_cmspinoddfold as t
t.unsplit()'
~~~

The integer bijection passed for all 4,448 triples
over 64 radii. The two ternary shells differed in
multiplicity at 325 of 2,258 occupied coordinates.
At all 2,156 coordinates prime to five the parities
agreed. This identifies the fully moved formula with
an existing binary norm query. Additional cost **.19
M4 CPU seconds**, .20 wall, 19,087,360 bytes peak.
Total **1.49 M4 CPU seconds**, 1.52 summed wall.
