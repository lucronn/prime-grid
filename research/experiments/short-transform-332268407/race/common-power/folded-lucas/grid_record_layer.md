# Exact cancellation groups on the 100-million-digit grid

At each of the **316,736** [surviving midpoints](grid_record_extension.md)
one divisor parity can be evaluated for a group of **256 residue
classes** at once. The answer is one for 158,730 midpoints and zero
for 158,006. It takes only the last three bits of the midpoint.
Every translate of the group gives the same answer.

The central position still needs its own test. At the resolution
where each class has at most one position, the smallest nonzero
constant parity from such translated groups combines
\(2^{166096415}\) classes on the parity-one inputs. A scaled prime
and composite pass the same trial cutoff and give identical group
answers despite opposite central bits. [Replay](grid_record_layer.py)

## Which bit is being read?

For \(n=31\bmod32\) define
\[
 B(n)=\#\{d>0:d\mid n,\ d=9\bmod16\}\pmod2.
\]
Set \(B(n)=0\) for other or nonpositive integers. A one rules out a
prime. On the [shifted family](grid_record_neighbor.md) every divisor
is \(\pm1\bmod8\). In each proper factor pair take the member \(d\)
that is 1 modulo 8. The first possible departure from \(d=1\) in
the next bit is \(d=9\bmod16\). This is the first layer of the
[diagonal cancellation test](grid_record_fold.md).

The replay read the two mirrored rays of the actual viewer at
\(32768r^2-1,\ r=1,3,\ldots,127\). The bit rejected 14 of 48
composites and admitted all 16 primes. These are small controls.

For an odd \(r\) and a power \(2^s\), put \(M=2^sr^2\).
At resolution \(j\) the cyclic strip has \(L_j=2^{j-4}\) positions
\[
  g_j(k)=\sum_{z\equiv5^{4k}\bmod2^j} B(M-z^2)
              \pmod2,\qquad k\bmod L_j .
\]
Here \(z\) runs over signed integers. The residues run through
all classes equal to one modulo 16. This counts at most one sign
of each absolute value. Use \(Dg(k)=g(k+1)+g(k)\) over the binary
field. For \(s=111062969,\ j\ge29\), the result is
\[
 \boxed{\quad D^{L_j-27765742}g_j(k)
                =[r=1\text{ or }7\bmod8]\quad\text{for every }k.\quad} \tag{1}
\]
At \(j=29\) the exponent is 5,788,690. A shift appears in the XOR
if and only if its set bits form a subset of the set bits of that
exponent. There are eight set bits, so the group contains 256 classes.
The first six residues \(z\bmod 2^{29}\) at \(k=0\) are
1, 390625, 527048449, 116798689, 174571521 and 267761121.

At the prize exponent \(r=a(2^{110564921}-1)\), so (1) is one
exactly at \(a=\pm1\bmod8\). The SHA-256 on increasing little-endian
uint32 values of these 158,730 midpoints is
**5e754d68c19e597785d5644f5f13276ea8a5aa00206b62fbc0c1549838ee2447**.
Taking starts with the eight selected bits clear partitions each
strip into 131,072 disjoint groups. There are 20,805,058,560
odd groups across the list. These count group parities, with many
possible values of \(z\) per group.

## The divisor series

Work in binary power series. Write
\[
 T=\sum_{x>0\ {\rm odd}}q^{x^2},\quad
 Y_{i,u}=\sum_{z\equiv u\bmod2^i}q^{z^2},\quad
 K=\sum_{n\ge1}B(n)q^n .
\]
Then
\[
                            K Y_{4,1}=T^{64}.                 \tag{2}
\]
For a proof, the two ordered factor classes \((7,9),(25,23)\)
modulo 32 count the required divisors. Indeed \(9\) pairs with
7 and 25 pairs with 23, and exactly one member is 9 modulo 16.
Write \((x;t)_\infty=\prod_{i\ge0}(1-xt^i)\) and
\([x;t]=(x;t)_\infty(t/x;t)_\infty\).
With \(t=q^{1024}, x=q^{288}, y=q^{224}\), the
[Kronecker double Lambert identity](proth_diffusion_fareycomplete.md)
gives
\[
  K=q^{63}\sum_{h\in\mathbb Z}\frac{x^h}{1-y t^h}
   =q^{63}(t;t)_\infty^2\frac{[xy;t]}{[x;t][y;t]}\pmod2 .
\]
Negative indices use the inverse geometric expansion. The numerator
product reduces to \((q^{512};q^{512})_\infty^2\), and the denominator
to \([q^{224};q^{512}]\). Jacobi's triple product gives
\(Y_{4,1}=q(q^{512};q^{512})_\infty[q^{224};q^{512}]\) and
\(T^{64}=q^{64}(q^{512};q^{512})_\infty^3\). This proves (2).
The replay also multiplies the two series directly through degree
524,287 and checks all 45 surviving coefficients.

## An exact stopping depth

Let \(U\) keep even exponents and halve them. Fix an odd \(u\),
write \(Y_i=Y_{i,u}\) and \(Y_2=T\), and define
\[
  1+X_i=(Y_i/Y_{i-1})^{1/2^i},\quad w_i=2^{i-3},\quad
  Z_3=1,\quad Z_i=X_{i-1}\prod_{k=3}^{i-2}(1+X_k)\quad(i>3).
\]
The quotient has nonnegative exponents divisible by \(2^i\)
because the two children divide their parent as power series
after its first monomial is removed, and all the squares in the
parent are equal modulo \(2^i\). In these coordinates
\[
                       X_i^2+X_i=T Z_i^2.                       \tag{3}
\]
Indeed the change to half-sum and half-difference in the
[theta tower](proth_eta_field.md) gives
\[
   Y_i(Y_{i-1}+Y_i)
       =T^{2^{2i-3}}(Y_{i-1}+Y_{i-2})^2
\]
with \(Y_1=0\). Divide by \(Y_{i-1}^2\) and take a \(2^i\)-th root.
For \(i=3\) the result is \(T\), and thereafter it is
\(T^{w_i}X_{i-1}/(1+X_{i-1})\). Formula (3) follows by induction
using \(Z_i\prod_{k=3}^{i-1}(1+X_k)=T^{w_i-1}\).

Use \(X(n)\) for the product of the variables whose weights are
the set bits of \(n\), with \(X(0)=1\). Give \(T^d X(n)\) weight
\(d+n\). Replacing a repeated variable by (3) strictly decreases
weight, since \(Z_i\) has weight at most \(w_i-1\). Reducing
higher variables first gives multilinear expressions.

For \(S\) the bit indices of \(n\), the complete update is
\[
 U(T^d X(n))=
 \sum_{\substack{J\subseteq S\\d+|J|\ {\rm even}}}
 T^{(d+|J|)/2}\prod_{i\in J}Z_i\prod_{i\in S\setminus J}X_i.        \tag{4}
\]
This uses \(X_i=X_i^2+TZ_i^2\), the odd support of \(T\) and
\(U(F^2G)=F U(G)\). Every term loses at least \((d+|J|)/2\)
weight units. For \(d=1,\ n>0\), the unique highest term becomes
\(T X(n-1)\). It comes from replacing the lowest set bit with
all the lower bits. Replacing a higher one would duplicate a
lower variable. When \(d=0\), the empty selection keeps the
top term, and all nonempty selections lower its weight.

For integers \(t\ge2,\ j\ge t+1\) put
\[
                 F_{j,t}=T^{4^t}Y_j/Y_{t+1}.
\]
The first zero under repeated \(U\) is exactly at
\[
                    h(j,t)=2^{j-2}-2^{t-1}+2t+1 .               \tag{5}
\]
The preceding section is \(T\). To see this, introduce each new
factor \((1+X_i)^{2^i}\) at its own step \(i\), using
\(U^i F_{i,t}=(1+X_i)U^i F_{i-1,t}\). Until step \(2t\) pull
out the remaining pure power \(T^{2^{2t-k}}\) at step \(k\).
On the other factor \(U\) preserves the leading monomial by
the \(d=0\) rule. Introducing \(1+X_i\) adds \(w_i\) to its
weight, as there is no previous \(X_i\). From step \(2t\) onward
the leading term is \(T X(n)\), each further step decreases \(n\)
by one, and each new level adds \(w_i\). All terms retain a
factor \(T\). The next level always arrives before vanishing
because \(h(i-1,t)>i\) for \(i\ge2t+1\). Summing the weights gives
(5), including the base \(j=t+1\). In particular all strips
with \(4\le j\le28\) using (2) have zero parity at the target
even before the grouping in (1).

## Reading the second coefficient

Take \(t=3\). Equation (2) gives \(F_{j,3}=K Y_j\) for
\(u=1\bmod16\). At step six and level six the state is exactly
\(T(1+X_5)(1+X_6)\). Its leading index is \(n=12\). In a state
with leading term \(T X(n)\) track the two coefficients
\[
           c_n=[T X(n-1)],\qquad b_n=[T^2 X(n-2)]
\]
of weight \(n\). They begin at zero. For an update with \(n\ge3\),
\[
 c_{n-1}=c_n+b_n+[n=0,3\bmod4],\qquad b_{n-1}=[n\ {\rm odd}].    \tag{6}
\]
Here the brackets name monomials in the reduced expressions
computed by (4).

* The previous \(c_n,b_n\) feed \(c_{n-1}\) by their leading
  terms. All other terms below the top lose too much weight.
* Starting with the top, choosing three factors in (4) forces
  overlaps in their leading \(Z\)'s. Two of them contain the
  weight-one variable. Larger choices lose too much weight.
* With one factor selected, omitting just the weight-one bit
  in \(Z_i\) loses one extra unit. This is possible exactly once
  when \(n=0,1\bmod4\), by selecting the lowest bit of weight
  at least four with no other lower bit except possibly one.
  A single duplicated weight-one bit occurs exactly once for
  odd \(n\ge3\), by selecting the second lowest bit. The relation
  \(X_3^2=X_3+T\) then contributes to both coefficients. Any
  higher duplicate loses at least two units because its leading
  \(Z_i^2\) must itself be reduced. Combining gives (6).

Introducing level \(i\ge7\) adds \(w_i\) to \(n\) while keeping
both coefficients. Since \(4\mid w_i\), it preserves the cycle
of \((n\bmod4,c_n,b_n)\). The first step enters
\((3,1,0),(2,0,1),(1,1,0),(0,1,1)\) in order. At \(s=111062969\),
\(j=29\), the result has \(n=2^{27}+2-s=23154761\) and
\(c_n=1\).

Evaluate each expression as a function of the odd residue \(u\).
Let \(\sigma\) replace \(u\) by \(5u\). The difference
\((1+\sigma)^{w_i}\) sends \(X_i\) to 1, since
\(5^{w_i}=1+2^{i-1}\bmod2^i\) interchanges the two children.
The shift fixes all lower variables. Applying the set bits of
\(n-1\) from largest to smallest therefore maps \(X(n)\) to
\(X_3\), maps \(X(n-1)\) to 1 and kills every lower index.
The weight bounds leave only
\[
             (1+\sigma)^{n-1} U^s F_{29,3}=T(1+X_3).
\]
Since \(4\mid n-1\), the shifts are all multiples of four and
on the requested classes this is \(D^{5788690}\). At \(u=1\bmod16\),
\(X_3=\sum_{i\ge0}T^{2^i}\) by (3) and the zero constant term.

At any odd index \(m\), the coefficient of \(T(1+X_3)\) counts
divisors \(d=\pm1\bmod8\) modulo two. Indeed the positive even
and odd powers of two in \(2^i\) sort the representations into
\(x^2+y^2\) and \(x^2+2y^2\) with \(x>0\) odd and \(y>0\)
(the \(i=0\) term \(T^2\) has even support). Including the square
axis \(T\), the two classical representation formulas give
\(\tfrac12\sum_{d\mid m}(\chi_{-4}(d)+\chi_{-8}(d))\) before
reducing modulo two. At \(m=r^2\), complementary divisors
cancel except \(d=r\). This proves (1) at level 29.

## Resolution and limits

For higher levels, adding the two children gives the previous
level. In shift notation \(D^{L_j-L_{29}}g_j=g_{29}\) periodically
extended, since the power expands into shifts by all multiples of
\(L_{29}\) in one period. This proves (1) for every higher level.

When \(r=\pm1\bmod8\), write \(d=L_j-27765742\). Then \(D^d g_j\)
is the all-ones vector and \(D^{d+1}g_j=0\). The exact shortest
linear recurrence for this cyclic vector has degree \(d+1\):
the shift \(S\) satisfies \(S^{L_j}-1=(1+S)^{L_j}\), so every
annihilator must be divisible by \((1+S)^{d+1}\). In particular,
a binary filter returning a constant one for every start must
have order exactly \(d\) at 1.

A polynomial of degree below \(2^h\) with order \(d\) at 1 has
at least \(2^{\operatorname{popcount}(d)}\) nonzero coefficients.
Split at \(H=2^{h-1}\) as \(A+X^H B\). If \(d<H\), then
\(A+B\) has order \(d\) and no greater weight. Otherwise
\(A=B\) and the weight is twice that for order \(d-H\).
Induction proves the claim, with equality at \((1+X)^d\).
Here the exponent has \(j-21\) set bits.

At \(j=166096436\) one has \(2\sqrt M<2^j\) for every midpoint,
so there is at most one signed \(z\) per position. Position zero
contains exactly \(z=1\). The minimum constant-one group has
\(2^{166096415}\) positions. This is a bound for translated
linear filters. The value of one individual coefficient could
in principle be found another way. In fact, flipping the two
formal entries corresponding to \(z=1\) and \(1+2^{29}\) preserves
all the group equations at every resolution. Both map to the
same residue at level 29.

For an arithmetic control take \(s=57,\ r=a(2^{29}-1)\).
At \(a=225\) the central input is prime. At \(a=153\) it equals
\(1644350613070663\cdot591340925676038302263689\). Both factors
are prime and exceed 1,073,676,289. Their classes modulo 16
are 7 and 9, so the central bit is one for this composite and
zero for the prime. The same derivation at \(j=8\) gives
\(n=9\) and \(D^2 g_8=1\) in both cases. All lifts agree on
these grouped answers.

The replay also checked the exact first zero in (5) for 21
small pairs by a separate symbolic section implementation and
compared direct divisor enumeration against both subset shifts
and repeated adjacent differences at 2,464 cyclic starts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_layer.py
~~~
