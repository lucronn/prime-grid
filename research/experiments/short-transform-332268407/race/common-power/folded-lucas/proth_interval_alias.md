# How much do modular point evaluations preserve?

The [factored evaluator](proth_interval_nodes.md) can handle a full
batch at a single modular point. A point table can nevertheless lose
the requested coefficient, even if it contains every point and very
large matrix evaluations. On a scaled two-prime example the same
numerator and denominator values at 2 accompanied four distinct
52-bit answers. [Replay](proth_interval_alias.py)

## What the evaluator is given

Keep the [interval parameters](proth_binary_interval.md)
\(K=2^{23}, A_i=6i+5,\ d_i=Y+A_i=A_i n_i,\ E=Y/2,\ B=3^E\).
For index \(YB+r\) with \(0<r<B\), use the low \(k\) ternary digits
to select one subsequence of the original rational series.
Once \(r<3^k\) the individual streams, including their weights, are
\[
 \frac{(d_i+6)t^{u_i}x^{b_i}}{1-t^{3^k}x^{d_i}},
 \quad b_i=[-r\,3^{-k}]_{d_i},\qquad u_i=(r+3^k b_i)/d_i .
\]
They follow directly by keeping multiples of \(d_i\) congruent to
\(r\bmod 3^k\). The desired coefficient at \(k=E\) is at degree \(Y\).
Since \(Y<d_i\), a stream contributes exactly when \(b_i=Y\).
At the true input \(r=Y\) this is equivalent to primality.

Consider recovering the coefficient from evaluations of the final
section's numerator and denominator. Allow every commuting pair
\(x,t\) of matrices of dimension at most 4,096 over
\(\mathbb Z/Q^{300}\), with \(Q=50331707\). A separate pair can be
used for every evaluation. Also allow such evaluations on every
section \(k=E-l\) with \(0\le l\le126000000\), and the **formal**
sections through \(k=E-2^{51}\).

Whenever the genuine batch contains a prime, changing the index
can remove that single hit while preserving all this information.
The modified index is a control for the recovery procedure.
An algorithm using the known expression \(r=Y\), intervening digits,
other moduli or symbolic information beyond these evaluations can
exploit additional data. This is a limitation of reconstructing from
point values, without a general lower bound for the fixed input.

## A common exponent period for the evaluations

Let \(s=300\), \(D=4096\), and take
\[
 H=\prod_{a=1}^D\Phi_a(Q),\qquad T=Q^s H ,
\]
where \(\Phi_a\) is the cyclotomic polynomial. For every matrix \(X\)
of dimension at most \(D\) over the indicated ring,
\[
 X^{v+T}=X^v\qquad (v\ge Ds).
\]
Indeed, reduce modulo \(Q\). The order of each nonzero eigenvalue
divides some \(Q^a-1\) for \(a\le D\), hence divides \(H\).
All Jordan block sizes are less than \(Q\), so \(X^D(X^{QH}-I)=0\)
modulo \(Q\), including the zero eigenvalue. Put \(J=X^{QH}-I\).
In the expansion of \(X^{Ds}((I+J)^{Q^{s-1}}-I)\), a term with
\(j\ge s\) carries \(s\) factors \(X^D J\). For \(1\le j<s\),
there are \(j\) such factors, and the binomial coefficient is divisible
by \(Q^{s-1}\) since \(j<Q\). All terms vanish modulo \(Q^s\).

The replay sums Euler totients and uses
\(\Phi_a(Q)\le(Q+1)^{\varphi(a)}\) and \((Q+1)^{200}<2^{5117}\).
Two verified choices follow.

| Maximum dimension | Sum of totients | Strict upper bound on \(T\) | Trailing ternary steps \(w\) |
|---:|---:|---:|---:|
| 4,096 | 5,100,020 | \(2^{130491688}\) | 126,000,000 |
| 6,535 | 12,983,578 | \(2^{332192519}\) | 160 |

In both cases \((1+T)3^w<2^{332192810}\), using \(3^5<2^8\).
All \(n_i>2^{332192815}\).

## Changing an actual hit

Write \(g=2^{51},\ P=\prod_i n_i\). The \(n_i\) are pairwise
coprime. Given a subset of the true hits to remove, choose
\(0\le c<P\) by the Chinese remainder theorem:
\[
 c\equiv-3^g\pmod{n_i}\quad\text{at removed hits},\qquad
 c\equiv0\pmod{n_i}\quad\text{elsewhere}.
\]
Set \(r'=Y+YT3^{E-g}c\). The first \(E-g\) ternary digits from
the low end agree with those of \(Y\). Also \(r'<3^{E-w}\),
since \(Y(1+(1+T)P)<3^{g-w}\). The latter inequality follows
from \(P<2^{332192842K}\), the table and \(3^2>2^3\).

For \(k=E-l\) in the allowed range, divide the congruence for \(b_i\)
by \(A_i\) using \(Y/A_i=n_i-1\). At a hit,
\(B=-1\bmod n_i\), so \(b_i=d_i-A_i3^l\). Substitution of \(r'\) gives
\[
 b_i'=d_i-A_i(1+T)3^l
\]
at each removed hit, and leaves every other shift fixed. The size
bound ensures these are the correct representatives. The changed
shifts exceed \(Ds\) and differ by multiples of \(T\).
The corresponding change in \(u_i\) at a removed hit is
\[
 T3^{E-g}\frac{(n_i-1)c-3^g}{n_i}.
\]
The quotient is an integer by construction. At other indices omit
the \(3^g\) in the numerator, which again gives a multiple of \(T\).
All \(u_i,u_i'\) exceed \(Ds\) since the shifts are positive and
\(3^k/d_i>Ds\). Thus every monomial evaluation agrees, including
at singular matrices. The common polynomial denominator is independent
of the retained residue. Even access to individual stream numerators
in this evaluation model gives identical answers.

At the final section a removed hit has shift \(Y-A_iT\) and contributes
nothing to degree \(Y\). Removing one prime changes the 52-bit value
by a unit since \(d_i+6\) and \(1+Q\) are units modulo \(Q\).
Several weights could cancel. The unweighted integer count distinguishes
the sizes of any removed sets.

## A whole family of controls

To avoid any assumption about the existence of primes, first make
an artificial residue
\(r_0=Y+Y3^{E-g}c_0\) with
\(c_0\equiv(-B-1)3^{-(E-g)}\bmod n_i\) for every \(i\),
\(0\le c_0<P\). All \(K\) shifts now equal \(Y\) at the final step.
Starting from this residue, add \(YT3^{E-g}c\) as above.
Every subset of contributing positions occurs among the controls
with the same evaluation table. The formal coefficient in \(t\) can
therefore have many different values. The indices in these controls
have been changed deliberately and supply no primality information.

For a deterministic adaptive procedure there is another bound on
the transcript itself. Record all input matrices it uses on the original
index and suppose their dimensions sum to at most 5,100,020 across all
calls, including both operands. Replace \(H\) by a product of \(Q^a-1\)
for the degrees \(a\) of the distinct nonzero irreducible factors of the
characteristic polynomials modulo \(Q\). The degree sum is at most
5,100,020, still below \(Q\). With the corresponding nilpotent bound,
the first row's period estimate suffices. The same construction then
matches this transcript. Here the control can depend on the recorded
queries, whereas the dimension bounds in the table apply simultaneously
to all possible probes.

## Experimental checks

The replay exhausts the 6,561 matrices of size two over the integers
modulo nine, checking the common period 72 from exponent four onward.
For \(Y=7040\), both labels are prime. Four masks and two section
depths gave 648 scalar comparisons over all \(x,t\bmod9\), with
matching numerator evaluations. At \(Y=450560\) it checked both the
actual single hit and a synthetic two-hit starting index.

Finally \(Y=18865\cdot2^{97}\) gives two FLINT-certified prime labels
at \(A=5,11\). In the actual ring modulo \(Q^2\) the scalar test used
period \(Q(Q-1)\) and \(x=2,\ t=1+Q\). All four sections gave
numerator 2,253,489,053,965,848 and denominator 1,439,594,279,643,142.
The requested coefficients were 1,105,057,313,954,502,
2,228,494,422,331,417, 1,409,843,621,156,934 and zero.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_alias.py
~~~
