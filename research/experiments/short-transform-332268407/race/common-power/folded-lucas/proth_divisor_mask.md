# Can shifted residue symbols reveal a masked gcd?

For the [implicit gcd](proth_divisor_gcd.md), one possible way to
avoid its zero-symbol test is to multiply its numerator by a random
unit and query higher residue symbols at **nonzero** shifts. Even
160 million bits from such queries have distinguishing advantage
below \(2^{-6096458}\) for the two gcd cases below, with equal prior
probabilities. The result covers simultaneous queries on the full
family and all 27 families obtained by deleting a single prime.

The proof uses the actual prize exponent and 28 small arithmetic
certificates. [Replay and independent certificate checks](proth_divisor_mask.py)

## Input and allowed queries

Set \(m=332192808,\ B=2^m\), and let \(W\) be the product of the
first 27 primes congruent to one modulo six. Use
\[
 \mathcal G=\{W\}\cup\{W/r:r\mid W,\ r\text{ prime}\},\qquad
 A_g=(3^{Bg/2}+1)/2,\qquad A=A_W.
\]
All \(A_g\) divide \(A\). Given an integer \(L\), take \(Y=RL\bmod A\)
with \(R\) uniform on the units modulo \(A\). Only the symbol answers
are visible. This has the same distribution as choosing \(Y\)
uniformly among residues with gcd \(\gcd(A,L)\), by prime-power CRT.
The unit mask is an ideal distribution. Generating it by sampling a
dense residue would itself cost an exponential number of bits.

A query chooses \(g\in\mathcal G\), an integer shift \(0<|c|\le B/2\),
and \(d=2^s,\ 1\le s\le m\). For each \(q\mid A_g\) prime, the root
\(3^{Bg/d}\bmod q\) has order \(d\) because its \(d/2\) power is
minus one. For \(z=Y-c\) a unit modulo \(A_g\), define the answer
in \(\mathbb Z/d\mathbb Z\) by
\[
 z^{(q-1)/d}\equiv(3^{Bg/d})^{e_q}\pmod q,\qquad
 E_{g,d}(z)=\sum_{q\mid A_g} v_q(A_g)e_q\pmod d .
\]
A nonunit returns a separate zero-symbol response. For \(d=2\),
the sign is the Jacobi symbol. Larger \(d\) give oriented power
residue symbols. Lower orders read the low bits of higher orders.

The queries can adapt to earlier answers. Budget the **maximum**
\(s\) requested at each distinct pair \((g,c)\) along a path and
sum these maxima. Let the total be at most \(b=160000000\) on
every path. For example, 20 million order-256 queries fit. Repeats
and lower-order readings reveal no additional bits. The procedure
can have arbitrary coins and advice independent of the hidden input.

## What the symbols reveal

Define the block \(C_g=\Phi_{2g}(3^{B/2})\), with \(\Phi\) the
cyclotomic polynomial. The statement applies whenever
\(\gcd(L,C_g)=1\) for every \(g\in\mathcal G\), and more generally
whenever each \(C_g\) has at least one prime of odd multiplicity
that does not divide \(L\). This includes both

* \(\gcd(A,L)=1\), and
* \(\gcd(A,L)=D\), the product of all prime candidates \(1+Bh\)
  for \(h\mid W\), on the success event of the implicit gcd.

For a fixed distinct pair \((g,c)\), replace all its answers by
the corresponding low bits of one independent uniform \(m\)-bit
integer, never returning a zero symbol. The total variation
distance from this ideal transcript is below \(2^{-6096458}\) for
**each** permitted \(L\). Thus the distance between the two cases
is at most twice this, giving the stated equal-prior advantage.
An explicit pair with different gcds is \(L=1\) and
\(L=(3^{B/2}+1)/2\), since that latter block is coprime to the 28
selected ones.

This addresses an arbitrary gcd input under a uniform unit mask.
It leaves the special unmasked power sum, shorter masks, other
families, and direct evaluation at shift zero open. Shift zero at
\(g=W,d=2\) would give exactly the desired gcd test.

## Certifying a spare prime in every selected block

The factorization of \(X^w+1\) for odd \(w\) gives the blocks of
\(A_w\), removing the factor two in the block for 1. Every odd prime
\(q\mid A\) has \(\operatorname{ord}_q(3)\) divisible by \(B\), so
\(q>B>W\). Consequently \(q\nmid BW\), and the roots of each
cyclotomic polynomial modulo \(q\) have their exact indicated order.
In particular \(q\mid C_g\) implies \(\operatorname{ord}_q(3)=Bg\).
Indeed the order of \(3^{B/2}\) is \(2g\). Thus these blocks are
pairwise coprime and occur with their full valuations in \(A\).

If \(q=1+Bh\) is a target in \(C_g\), then \(g\mid h\mid W\).
The candidate \(1+BW\) is divisible by 113, since
\(2^m\equiv106,\ W\equiv97\bmod113\). This leaves at most one
possible target per block. As \(g>1\), \(C_g\equiv1\bmod3\) by
the constant term of \(\Phi_{2g}\). All targets are \(2\bmod3\).
Therefore, provided \(C_g\) is nonsquare, some **nontarget** prime
\(q_g\mid C_g\) occurs to odd multiplicity. Otherwise the odd
part of the factorization modulo squares would be a single target,
contradicting \(C_g\equiv1\bmod3\). We have
\[
             q_g>Bg>2^{m+168}=2^{332192976}=:Q.
\]

For the full block, \(x=3^{B/2}\equiv47\bmod173\) has order 43.
Starting with \(\Phi_2(X)=X+1\), use
\(\Phi_{2vr}(X)=\Phi_{2v}(X^r)/\Phi_{2v}(X)\) at each new prime
\(r\). Tracking the 43 values at \(x^i\) gives \(C_W\equiv72\bmod173\),
a nonsquare. The denominators here are units because all \(x^i\)
have odd order and each polynomial is a quotient of products of
\(1+X^j\). The following primes certify every other block by the
same calculation with the odd order of \(3^{B/2}\) at that prime.

| Modulus with nonsquare residue | Removed prime \(r\) in \(g=W/r\) |
|---:|---|
| 173 | 7, 43, 61, 79, 127, 139, 157, 163, 181, 199, 211, 229 |
| 179 | 19, 37, 73, 97, 193, 223, 271, 277 |
| 233 | 67, 151, 241 |
| 239 | 13, 103 |
| 251 | 109 |
| 263 | 31 |

An independent check uses the product over \(j\mid g\) of
\((1+x^j)^{\mu(g/j)}\). Both Möbius signs act identically on
quadratic characters. Split the primes into two lists and count
products modulo the order of \(x\) on each side. Combining the
counts against a table of squares verifies all 28 signs. For
\(g=W\), exactly 105,456,793 of the 134,217,728 terms are nonsquares.

## Bounding adaptive observations

Fix the procedure's coins and one regular leaf of the ideal
tree. Each pair contributes just one constraint at the largest
requested order along this path. The number of ideal leaves is
at most \(2^b\), by viewing each new bit as a binary branch.
Write \(u_g\) for the number of distinct shifts in family \(g\)
on this leaf, so \(\sum u_g\le b\).

At a selected \(q_g\nmid L\) the value of \(Y\bmod q_g\) is uniform
nonzero. These values are independent over the selected primes.
First replace each zero *local* symbol by the identity phase.
Condition on the values of \(Y\) at all prime factors outside the
selected 28. A lower family \(g=W/r\) contains just its own selected
prime. All other factors rotate its local phase by fixed amounts.

For \(u=u_g>0\), the joint probability at \(q=q_g\) of its prescribed
answers is at least their ideal probability minus
\[
         \epsilon_g=\frac{(u-1)\sqrt q+u+1}{q-1}
                   <\frac{2u}{\sqrt Q}.
\]
Indeed we may omit \(Y=0\) and all shifted zeros. Expand the
indicators by character orthogonality using the largest order \(d\)
in this family on the leaf. The sum of the absolute coefficients
is one. Every nontrivial term is a character of order \(d\) applied
to a product of powers of the distinct \(Y-c\). At some root the
exponent is nonzero modulo \(d\). Different shifts remain distinct
modulo \(q\), and odd multiplicity preserves the character orders.
The multiplicative Weil bound gives \((u-1)\sqrt q\) for the complete
sum and omissions cost at most \(u+1\). The trivial term loses at
most \(u\) out of the \(q-1\) units. For \(u_g=0\) take zero error.

The lower-family constraints are now independent. Condition next
on all their selected residues. For \(g=W\) the only fresh selected
prime is \(q_W\), so exactly the same estimate holds with the other
contributions fixed. This order of conditioning is valid even if
the procedure queried the full family first, since the leaf is
fixed. Multiplying conditional lower bounds clipped at zero loses
at most \(\sum_g\epsilon_g\) in probability for that leaf.

Restore zero-symbol answers. A fixed nonzero shift on the path
has zero probability of a collision at a prime dividing \(L\),
since \(|c|<q\), and probability \(1/(q-1)\) at any other prime.
For \(U=m+178\) there are fewer than \(2^U\) prime divisors of
\(A\), by its bit size. Write \(q=1+Bj\) with distinct positive
\(j\). Thus
\[
 \sum_{q\mid A}\frac1{q-1}
  \le 2^{-m}(1+U\log 2)<2^{29-m}.
\]
The collision cost for a fixed path is at most \(b\,2^{29-m}\).
Total variation is the sum of positive deficits against ideal
leaf probabilities, including all missing mass due to exceptional
paths. It is bounded by
\[
  2^b\left(\frac{2b}{\sqrt Q}+b\,2^{29-m}\right)
       < 2^{-6096458}.
\]

## Small controls

At \(m=4,w=1\), the two prime factors of \(A=3281\) are the target
17 and the extra factor 193. Exhausting the masks gave 3,072 distinct
inputs at gcd 1 and 192 at gcd 17. A repeated shift refined an
order-two answer to order four and then selected a new shift.
The measured distances from ideal were \(137/1024\) and \(5/96\).
A shift-zero control always distinguished these gcds.

At \(m=4,w=13\), the top block contains 1249 to multiplicity one.
The replay checked 128 regular leaf counts against the local bound.
A separate two-family calculation queried the top symbol first,
using its answer to choose the lower shift. Across all 239,616
pairs of nonzero residues at 193 and 1249 with remaining phases fixed
to the identity, its distance from ideal was \(1343/119808\).

    rtk proxy nice -n 19 python3 -B proth_divisor_mask.py
