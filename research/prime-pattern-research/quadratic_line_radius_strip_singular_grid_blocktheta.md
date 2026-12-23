# A trace count for the whole signed block

## Protocol · 2026-12-19

For odd \(n=2k+1,\ q=2^n\), compare the ordinary marked
parity at \(N=4q-x^2\) with the number of nonzero \(a\) in
\(\mathbb F_q\) having binary Kloosterman sum \(-x\). Normalize
\(x=1\bmod4\), allowing negative \(x\). Predict exact equality
of the trace multiplicity with the number of all reduced
positive forms of discriminant \(-N\). Predict that counting
only primitive forms gives the prime-power bit, hence the true
prime bit at the [whole-block depths](quadratic_line_radius_strip_singular_grid_wholeblock.md).
The desired price is 8.24–8.52 T4-days per query.

* Use all traces at \(n=3,5,7\), then fresh \(9,11\), including
  every \(x=1\bmod36\) cell and its children at depths three
  through \(k+1\). Compare direct field sums, reduced-form
  counts and elementary divisor pairs. Count every prime,
  square impostor and prime-power exception. Check that
  dropping forms divisible by seven is the correction from
  \(N/49\). Require a failure on incorrectly dropping all
  multiples of seven without first excluding the core seven.
* Independently test the first two bits after division by four
  in the trace expression. Predict simultaneous zero exactly
  at zero absolute trace and zero subtrace. Compare the full
  count against a binomial expression and require a failure
  when the second condition is omitted. Reject a proposed
  identity at one discrepancy. Use elementary counting, tiny
  finite fields and a single low-priority thread.

## Exact alternate count

Let \(n\ge3\) be odd and \(q=2^n\). For \(a\ne0\) in this
field put
\[
 m(a)=\#\{v\ne0:\operatorname{Tr}(1/v)=0,\,
                         \operatorname{Tr}(av)=1\}.
\]
Here \(\operatorname{Tr}\) is the absolute field trace. For a
signed origin \(x_*=1\bmod36\) and depth \(s\ge3\), the complete
raw parity in the question is
\[
 \boxed{\displaystyle
 \#\left\{a\in\mathbb F_q^*:
     m(a)=\frac{x_*+q-1}{4}\pmod{9\cdot2^{s-3}}\right\}\pmod2.}
\]
The new count has neither a sign tree nor a square-cofactor
exception to add back. It also applies to a deeper child by
changing the modulus and origin. The unweighted count in this
box computes the **ordinary** mark. A primitive version below
gives exact prime parity on the stated production labels.

### Two elementary changes of variables

Write \(\psi(v)=(-1)^{\operatorname{Tr}(v)}\) and
\(K(a)=\sum_{y\ne0}\psi(y+a/y)\). Squaring the summation
variable gives \(K(a^2)=K(a)\). In the former sum put
\(y=az\). The map \(z\mapsto z+1/z\) has one inverse image
at zero, and two at each \(v\ne0\) with
\(\operatorname{Tr}(1/v)=0\). Indeed the quadratic reduces to
\(r^2+r=1/v^2\). Thus
\[
                     -K(a)=1-q+4m(a).
\]
This also identifies the count as a weight enumerator of
binary traces on the reciprocal trace-zero set.

For the trace multiplicity, the elliptic curve
\(E_a:y^2+xy=x^3+a\) has \(j=1/a\) and trace \(-K(a)\).
At \(x=0\) there is a single affine point, and dividing by
\(x^2\) at \(x\ne0\) gives \(1+\psi(x+\sqrt a/x)\) points.
Each nonzero \(j\) has two rational twists with opposite odd
traces, and the displayed model picks the trace equal to one
modulo four. Every ordinary class of that trace therefore
occurs exactly once. For a fixed \(x=1\bmod4\),
\(|x|<2\sqrt q\), put \(N=4q-x^2\). The ordinary elliptic
curve class count gives
\[
             \#\{a\ne0:-K(a)=x\}
       = H(-N)=\sum_{g^2\mid N}h(-N/g^2).
\]
Use \(h\) for the number of primitive reduced positive binary
quadratic forms and \(H\) for all reduced forms. In the ordinary
isogeny class the orders containing Frobenius have the indicated
discriminants, with \(h\) isomorphism classes for each order.
All discriminants are one modulo eight, so the extra-unit cases
do not arise. [Waterhouse, Abelian varieties over finite fields,
§4](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0/)

### Parity directly from the boundary of the reduced region

For forms \((A,B,C)\) use \(|B|\le A\le C\), with \(B\ge0\)
on either equality. The two signs of \(B\) cancel in the
interior since the discriminant is odd. The surviving boundary
forms correspond bijectively to all positive divisor pairs
\(r<s,\ rs=N\):
\[
 \begin{cases}
 (r,r,(r+s)/4),&s\ge3r,\\
 ((r+s)/4,(s-r)/2,(r+s)/4),&s<3r.
 \end{cases}
\]
The two residues modulo four are opposite. For the inverse
use \(r=A,\ s=4C-A\) when \(B=A\), or \(r=2A-B,\ s=2A+B\)
when \(A=C\). Primitivity in both cases is \((r,s)=1\).
Consequently
\[
       H(-N)=\tau(N)/2\bmod2,\qquad
       h(-N)=2^{\omega(N)-1}\bmod2.
\]
This proves the boxed identity, since \(x=1-q+4m(a)\) and
the signed color asks for \(x=x_*\bmod9\cdot2^{s-1}\).

For the [whole block](quadratic_line_radius_strip_singular_grid_wholeblock.md)
take \(n=332192845\), \(d=166094310\), and \(s=k-24\) or
any deeper child. Each \(N\) is minus one modulo \(2^d\).
An odd prime power \(P^e\) with this residue has odd \(e\),
and hence \(P=-1\bmod2^d\) by invertibility of odd powering
on the unit group. Already \(3(d-1)>n+2\), excluding \(e\ge3\).
Thus replacing \(H\) by \(h\) on each trace gives **exact
prime parity** here. In the curve count this requires the
order generated by Frobenius itself. Obtaining that restricted
count economically remains open.

One intermediate restriction is particularly simple. Discarding
forms with all three entries divisible by seven subtracts
\([49\mid N]H(-N/49)\) from the raw count, by scaling.
The parity left is \([7\nmid N]\tau(N)/2\bmod2\) whenever
the squarefree core differs from seven. This follows by pairing
the two divisor counts for \(v_7(N)\ge2\), whose half-difference
is the divisor count of the part prime to seven. For valuation
one the same divisor count gives the original bit.
The [height-one exclusion](quadratic_line_radius_strip_singular_grid_order.md)
removes the exceptional core on the whole block. This describes
the removal of all ordinary impostors with cofactor divisible
by seven there. The correction would need its own evaluation.

## Two low trace bits and their exact population

Let \(U=\{v\ne0:\operatorname{Tr}(1/v)=0\}\) and put
\[
 F(Z)=\prod_{v\in U}(1+vZ)
        =\operatorname{Tr}(Z)/Z=1+Z+Z^3+\cdots+Z^{2^{n-1}-1},
\]
where the trace is written as a polynomial. The roots and
constant coefficients agree. Its power sums satisfy
\[
 \sum_{j\ge1}\left(\sum_{v\in U}v^j\right)Z^j
   = ZF'/F=1+1/F=ZF\bmod Z^{q-1}.
\]
Here \(F+1+ZF^2=Z^{q-1}\). Thus through \(j=q-2\) the
power sums are one precisely at powers of two. Also
\(\sum_{v<w}vw=0\) for any ordering of \(U\), from the absent
quadratic term.

The low bit of \(m(a)\) is \(\operatorname{Tr}(a)\). The next
bit is \(\binom{m(a)}2\bmod2\). Expand this as the sum of
\(\operatorname{Tr}(av)\operatorname{Tr}(aw)\) over \(v<w\).
Terms with repeated Frobenius exponent vanish by the absent
quadratic term. For distinct exponents \(i<j\) the coefficient of
\(a^{2^i+2^j}\) is the product of the two power sums plus
the power sum at \(2^i+2^j\), hence one. This gives
\[
          m(a)=\operatorname{Tr}(a)+2\,\operatorname{SubTr}(a)
             \pmod4,\qquad
 \operatorname{SubTr}(a)=\sum_{0\le i<j<n}a^{2^i+2^j}.
\]

For odd \(n\) one can take a self-dual normal basis. To see
this start with any normal basis. Its trace Gram matrix is
invertible, circulant and symmetric. Squaring a binary circulant
permutes its coefficients by doubling the indices modulo odd
\(n\). The unique circulant square root of the inverse Gram
matrix is symmetric, and the corresponding change preserves
normality and gives the identity Gram matrix.

Each basis vector has trace one, and all have the same subtrace.
The polar form of the subtrace is
\(\operatorname{Tr}(a)\operatorname{Tr}(b)+\operatorname{Tr}(ab)\).
Thus on a sum of an even number \(r\) of distinct basis vectors,
the subtrace is \(\binom r2\bmod2\). The number of nonzero
parameters with both bits zero is exactly
\[
 \sum_{4\mid r}\binom nr-1
     =2^{n-2}+\left(\frac2n\right)2^{(n-3)/2}-1,
\]
by the fourth roots of unity. Both bits must vanish at the
production depth since the origin equals one modulo 16.
This leaves \(2^{332192843}-2^{166096421}-1\) parameters.
Grouping by Frobenius still leaves more than
\(2^{332192813}\) orbits because a single orbit has size at
most \(n<2^{29}\). This prices only an approach visiting
each remaining orbit. The entire per-query budget at even
320 GB/s permits fewer than \(2^{61}\) bits of traffic.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_blocktheta.py
~~~

The [elementary replay](quadratic_line_radius_strip_singular_grid_blocktheta.py)
matched all 2,723 nonzero field parameters and 88 trace
multiplicities, including 26 complete signed cells. Initial
heights had 15 primes at 20 traces and fresh heights 30 at
68. Four ordinary composite marks appeared on the fresh
heights. The primitive composite \(343\) occurs at \(n=7\)
outside the deep bound. Omitting the second bit failed on
689 parameters. Dropping all multiples of seven unconditionally
failed at five core-seven traces. These are exact identity
checks, with no estimated prime uplift. One local M4 run
used .12 CPU seconds and .13 wall seconds, peak RSS
16,187,392 bytes. No target powers, GPU, cloud or fitting.
The [28-answer plan](quadratic_line_radius_strip_singular_grid_wholeblock.md)
still needs a way to evaluate a full class within the budget.
