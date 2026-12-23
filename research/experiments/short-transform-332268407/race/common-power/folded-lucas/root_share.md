# Sharing one root calculation across candidate moduli

On the [sieved Riesel list](paired_band.md), a single short ratio can
answer a common 128-bit prime challenge at **at most 44 candidates**,
even if it gets a different rational correction at each candidate.
Without corrections the limit is eight. For independent random
challenges the probability that *any* such ratio gets 36 matches with
128-bit corrections is below \(2^{-197}\).
[Code](root_share.py) · [Certificates and controls](root_share.json)

These are bounds on the number of verified roots supplied by this
particular form. A procedure capable of selecting just the actual primes
could succeed with very few matches. The estimates give no bound on
its ability to choose those positions.

## Model

Write \(Q=2^m,\ m=332192808,\ n_i=k_iQ-1,\ 2^{30}<k_i<2^{31}\).
The survivors are pairwise coprime. A common rational \(P/D\) may
depend on the entire list and all challenges. A match means
\[
 |P|,|D|<2^{2m+222},\qquad r_i=P/D+c_i,\qquad
 c_i=u_i/v_i,\qquad r_i^2=d_i\bmod n_i,
\]
where \(d_i=\pm s_i\), each \(s_i\) is a positive 128-bit prime,
\(|u_i|,v_i<2^b,\ v_i>0\), and both denominators are units at the
match. Corrections may also depend on all inputs. For the
[shared square generator](crt_draw.md), the projected value
\(k_i^2 2^{m/2}A\) equals the common ratio \(A/2^{3m/2}\) modulo \(n_i\).
This generator efficiently supplies questions with known answers.
The issue here is using the same construction for independent target
values supplied by the [checked-root test](root_budget.md).

More generally substituting \(k_i=1/Q\bmod n_i\) in a shared quotient
of two polynomials of degree at most two with integer coefficients
below \(2^{221}\) in magnitude gives this model after multiplying
numerator and denominator by \(Q^2\).

## Common challenge

Let every \(s_i=s\). With zero corrections every matching modulus divides
the nonzero integer \(P^4-s^2D^4\), whose absolute value is below
\(2^{8m+1146}\). Nine matching moduli have larger product.

Now allow arbitrary corrections of up to **3,600,000 bits** each.
Fix one sign \(d=\pm s\) and suppose there are 23 matches. Interpolate
a nonzero integer polynomial
\[
 F(x,y)=A(x)y^2+B(x)y+C(x),\qquad
 \deg_x F\le7,\qquad F(k_i,c_i)=0
\]
at their 23 points. There are 24 unknowns. Clear each row by \(v_i^2\),
so the entries have absolute value below \(2^{217+2b}\). Choose as many
independent columns as the rank and one extra column. Expanding the
resulting relation by maximal minors on independent rows gives
coefficients of absolute value below \(2^L\), where
\(L=23(217+2b)+75\), using \(23!<2^{75}\).

In \(\mathbb Z[\sqrt d]\) form the algebraic integer
\[
              W=Q^7D^2 F(1/Q,\sqrt d-P/D).
\]
Reduction sending \(\sqrt d\) to \(r_i\) kills \(W\) modulo each match,
since \(1/Q\) goes to \(k_i\) and the second argument goes to \(c_i\).
The product of the moduli divides the integer norm. For either embedding
the 24 terms each have magnitude below \(2^L Q^7 2^{2(2m+287)}\),
using \(|D\sqrt d-P|<2^{2m+287}\). Hence
\[
  |W\overline W|<2^{22m+2(L+579)}<Q^{23}.
\]
The norm, and consequently \(W\), must be zero.

Because \(d\) is nonsquare, \(F(1/Q,y)\) vanishes identically or is
a multiple of \((y+P/D)^2-d\). Thus
\(E=B^2-4AC-4dA^2\) vanishes at \(1/Q\). Its coefficients have absolute
value below \(2^{2L+135}<Q\). The highest nonzero coefficient would be
divisible by \(Q\) by the rational root theorem, so \(E\) is identically
zero. If \(A(k_i)\ne0\), the discriminant \(4dA(k_i)^2\) precludes the
rational root \(c_i\). Hence \(A(k_i)=0\), then \(B(k_i)=0\) by the
identity and \(C(k_i)=0\) by interpolation. Each coefficient polynomial
has 23 distinct roots, contradicting the choice of \(F\). This gives
22 matches per sign.

## Independent challenges

Set \(b=128\). Choose each \(s_i\) independently and uniformly over the
128-bit primes, optionally omitting divisors of \(n_i\). The
[unconditional population estimate](root_lookup.md#counting-tables-and-independent-checks)
leaves more than \(2^{120}\) choices. The required sign at each anchor
is determined by its challenge and modulus, as for the Jacobi sign.

**One choice per ratio and position.** Suppose the same ratio works
at one position with two corrections \(c,c'\) and two signed values
\(d,d'\). Write \(c'-c=a/b_0\), with \(|a|<2^{257},\
0<b_0<2^{256}\). Subtract the square equations and square again.
The modulus divides
\[
        ((d'-d)b_0^2-a^2)^2-4da^2b_0^2 .
\]
Its absolute value is below \(2^{1285}<n_i\), so this is an integer
equality to zero. A nonzero \(a\) would make \(d\) a rational square.
Thus \(a=0\) and \(d'=d\). This avoids division by the difference
in a ring with zero divisors.

**Nine positions give at most ten ratios.** Fix the nine challenges,
signs and corrections. Suppose 11 distinct rational numbers \(P_j/D_j\)
match them. Form the Vandermonde matrix of degrees 0 through 10 on these
ratios. Clearing each row by \(D_j^{10}\) gives an integer determinant
of absolute value
\[
       \prod_{j<l}|P_jD_l-P_lD_j|<2^{55(4m+445)} .
\]
At position \(i\), replace the column polynomial \(Y^j\) by
\(Y^{j\bmod 2}((Y+c_i)^2-d_i)^{\lfloor j/2\rfloor}\). This monic triangular
change preserves the determinant. Its denominators are units at \(n_i\).
Factoring the powers out of the columns gives divisibility by \(n_i^{25}\)
since the exponents sum to 25. Equivalently clear all remaining
denominators by integers coprime to \(n_i\). The product over nine
positions exceeds \(2^{225m}\), forcing a zero determinant, a contradiction.

For any subset of \(t\) distinct successes use its nine lowest indices
as anchors. Expose the anchor challenges and allow fewer than \(2^{257}\)
possible corrections per anchor. For each choice the ten possible
ratios are now fixed independently of the other challenges. Each
remaining position has conditional success probability below \(2^{-120}\)
for a given ratio, even allowing adaptive corrections. With \(M<2^{24}\)
positions, a union bound gives
\[
   \Pr(\text{some ratio reaches }t)
     \le \frac{10\cdot2^{24t+257\cdot9-120(t-9)}}{t!}.
\]
This is below \(2^{-96}\) for 35 and \(2^{-197}\) for 36. Allowing
both anchor signs freely adds a factor at most \(2^9\).

## Controls

Four small CRT constructions forced 23 matches each with deliberately
oversized numerators. Both signs and interpolation matrices of rank
23 and 10 were used. Every norm was nonzero and divisible by the
corresponding product, illustrating the role of the height test.
An independent construction forced 11 ratios to match nine anchors.
The explicit 20,350-bit determinant matched the product of differences
and was divisible by the 9,086-bit required divisor. All size inequalities
for the target block use integer exponent arithmetic.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B root_share.py
