# Filtering the palindrome counts by the order of an ideal

For odd \(d\ge5\), take the [word reversal count](proof.md) at
\(h=(d-1)/2\), \(p=d+2\). Write \(S_d\) for the signed indices
\(X\equiv5\bmod8,\ |X|<2^{(d+2)/2}\) with odd count. Such a hit has
\[
 2^{d+2}-X^2=P v^2,\qquad
 P\text{ prime},\quad P\equiv7\bmod16,\quad v>0,\quad v_P(v)\text{ even}.
\]
These conditions are sufficient by the same factor-count formula.
The prime \(P\) is the squarefree part of the number on the left.

A subtraction of two projections can guarantee the size of **the prime
itself**, even though the multiplier \(v\) is unknown. The construction
below proves that 134,217,728 disjoint groups each contain a different
prime above \(10^{100000000}\). The trace indices are still unknown.
The separate [recovery experiment](#recovering-individual-values)
finds explicit primes on small inputs. At the prize scale, the group
size prevents the same extraction. EFF requires a particular prime
and a deterministic proof. [Award rules](https://www.eff.org/awards/coop/rules)

## Subtracting the shorter periods

Fix \(P\) and write \(K_P=\mathbf Q(\sqrt{-P})\). Its discriminant is
\(-P\) and 2 splits. Let \(r(P)\) denote the order in the ideal class
group of either prime above 2. The two classes are inverses, hence
have the same order.

For a hit, \(\alpha=(X+v\sqrt{-P})/2\) has norm \(2^d\) and odd trace.
Its ideal is the \(d\)-th power of one of the primes over 2, since
divisibility by both would make the trace even. Hence \(r(P)\mid d\).
Conversely, if \(r(P)\mid e\), a generator of this ideal power has
the form \((x+w\sqrt{-P})/2\), with
\(x^2+P w^2=2^{e+2}\). Here \(x,w\) are odd. If both were even, their
halves would have the same parity since the norm is even, making
the generator divisible by 2. For a given exponent there is at most
one admissible pair \(X,v\), since the only units are \(\pm1\) and
the two prime powers are conjugate. In particular distinct hits at a
fixed exponent give distinct primes.

Let \(d=3e\), \(e\ge5\) odd. Define
\[
 C_e(x)=x^3-3\cdot2^e x,\qquad S_d^*=S_d\setminus C_e(S_e).
\]
Cubing a generator gives the identity
\[
 2^{3e+2}-C_e(x)^2=(2^{e+2}-x^2)(x^2-2^e)^2.
\]
The trace \(C_e(x)\equiv x\bmod8\) has the required sign.
At \(P\mid2^{e+2}-x^2\), the new multiplier \(x^2-2^e\)
is \(3\cdot2^e\bmod P\), a unit. Thus the odd-count criterion
passes in both directions. For a hit at \(d\) with \(r(P)\mid e\),
choose the generator at \(e\) with the appropriate sign, and
cube it. The resulting pair is the original pair up to conjugation,
which proves it comes from \(S_e\).
Consequently \(C_e\) injects \(S_e\) into \(S_d\), with image
precisely the hits having \(r(P)\mid e\). Taking an XOR removes them.
Every remaining prime satisfies
\[
  3^{v_3(d)}\mid r(P)\mid h(-P),
\]
where \(h(-P)\) is the ideal class number. If \(d\) is a pure
power of 3, the remaining order equals \(d\).

## A rigorous size bound

By Minkowski's theorem each ideal class has an integral representative
of norm at most \(2\sqrt P/\pi\). At most \(\tau(n)\) ideals have
norm \(n\), by the possibilities for prime ideal valuations. Thus
\[
 h(-P)\le\sum_{n\le\sqrt P}\tau(n)
        \le\sqrt P(1+\log\sqrt P).
\]
The second inequality counts ordered factor pairs and uses the harmonic
sum bound. Set \(k=104795184\). If \(P\le10^{100000000}\), this upper
bound is below \(10^{50000009}<3^k\). The [integer check](orders.py)
uses rational lower and upper bounds for logarithms from 20 positive
terms of the atanh series with a geometric tail. Hence for **any**
odd \(d\) divisible by \(3^k\), each prime behind \(S_d^*\) has
at least 100,000,001 decimal digits.

The price of this guarantee is the exponent. Even at \(d=3^k\),
the exponent itself has over 50 million decimal digits. The numbers
\(2^{d+2}-X^2\) can be far larger than the lower bound on \(P\).
Nothing here bounds the cost of writing out an individual solution.

## Computing actual prime-class parities

At \(d=3^k\) we computed the trace counts at both heights modulo
5, 7, 9, 11, 13 and 15. In the signed calculation the word lengths
are \(d-1\) and \(d/3-1\). The complete signed subset of states
modulo 15 repeats after 16 steps from step 10, so only a modular
power of 3 is needed to choose the step. An independent calculation
uses the normalized palindrome transformation of [the original
projection](proof.md) and its exact polynomial relation on all states.
The degree at modulus 15 is 9. The two agree at both levels for
every tested modulus.

Push each shorter trace through \(C_e\bmod15\) and XOR. The odd
trace residues of \(S_d^*\) are
\[
 1,2,4,6,8,10,11,12,13,14\bmod15 .
\]
Since \(d+2\) is odd, neither 3 nor 5 can divide \(2^{d+2}-X^2\).
Its residue thus gives \(P\bmod3\) and its Legendre symbol modulo 5.
Using \(P\equiv7\bmod16\), each of the following four groups of
distinct primes has odd cardinality.
\[
 (P\bmod48,(P/5))\in
 \{(7,1),(7,-1),(23,1),(23,-1)\}.
\]
These groups refer to the primes of the filtered family, with order
exactly \(3^k\). [Both calculations](orders.py) · [Evidence](orders.json)

## Forcing a hit in every low-bit trace class

Let \(J=(X-5)/8\). The [finite-difference identity](../pal-dyadic/proof.md)
gives
\[
 \operatorname{ord}_z\sum_{X\in S_d}(1+z)^J=(d-1)/2
 \quad\text{over }\mathbf F_2.
\]
The map \(x\mapsto C_e(x)\) preserves this order for the shorter
sum. Indeed its difference quotient \(x^2+xy+y^2-3\cdot2^e\) is
odd for odd \(x,y\). In the \(J\) coordinate it permutes each
power-of-two residue system compatibly. Bit \(i\) is therefore
changed only by adding a function of lower bits. The Lucas products
giving \(\binom Ji\bmod2\) undergo a unit triangular change in \(i\).
As the orders of the two component sums differ, we obtain exactly
\[
 \operatorname{ord}_z\sum_{X\in S_d^*}(1+z)^J=(e-1)/2 .
\]

Choose \(b=130531645,\ d=b\,3^k,\ e=d/3,\ s=27\). The multiplier
is coprime to 3 and \(e\equiv-1\bmod 2^{s+1}\), checked by modular
exponentiation. Write \((e-1)/2=2^s L+2^s-1\). For each \(a\bmod2^s\)
the weighted parity
\[
 \bigoplus_{\substack{X\in S_d^*\\ J\equiv a\bmod 2^s}}
       \binom{\lfloor J/2^s\rfloor}{L}=1\bmod2 .
\]
Indeed, applying the binary Pascal matrix to these parities gives
the coefficients of degrees \(2^sL\) through \(2^sL+2^s-1\), by
Lucas' theorem, including negative \(J\) via their low binary digits.
Only the last coefficient is one, whose inverse transform is the
all-ones vector. Thus there is a distinct prime of the proved size
in each of \(2^{27}\) trace classes. These are weighted parities.
The unweighted trace class totals have even parity at this modulus.

## Recovering individual values

[The decoder](recover.py) uses the signed half-word transitions modulo
successive small odd integers. It produces a parity for every residue
at both heights and removes the lower hits by the cubic pushforward.
It drops every possible inherited index, since any hit with a preimage
under \(C_e\) also has a hit as preimage by the same norm identity.
It also removes positions where a trial prime through 31 of odd
multiplicity violates the hit criterion. It solves for the remaining
bits by Gaussian elimination over \(\mathbf F_2\). The first trial
candidate is chosen from the solved bits before complete factorization.
Independent integer factorization then checks every recovered bit.

| \(d\) | Indices | Unknown after filtering | Largest modulus | Residue equations | Recovered hits | Prime values |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 90 | 50 | 17 | 80 | 30 | 27 |
| 21 | 724 | 413 | 45 | 528 | 192 | 174 |
| 27 | 5,792 | 3,313 | 129 | 4,224 | 1,172 | 1,077 |

The first recovered hits without a trial factor were respectively
10,663, 30,727 and 1,827,751. All three were prime. These small
experiments do not establish the prime probability at larger heights.
[Results](recover.json)

An additional [check](orders.py) compared the palindrome count with
integer factorization at 11,582 indices across 12 heights. For each
smaller possible order \(t\mid d\), it tested directly whether
\(x^2+P w^2=2^{t+2}\) had an odd solution, independently of the
cubic formula. It recovered the same inherited sets and verified the
leading coefficient and every weighted cell at \(d=15,21,27\).

## A lower bound for this decoder at the original prize height

At \(p=332192807\), \(d=332192805\), \(e=110730935\), the shorter
trace range contains fewer than \(2^{55365467}\) possible lifts,
using \(x\equiv5\bmod8\) and \(|x|<2^{(e+2)/2}\). Even after dropping
every lift and sieving through \(2^{20}\), consider any surviving
position without trial factors in the interior \(|X|<2^{166096402}\).
Each member of the progression through it with step
\(8\prod_{3\le q\le2^{20},\ q\text{ prime}}q\) remains free of trial
factors. The interior contains at least \(2^{155610639}\) consecutive
members by the [step bound](proof.md).

To force a single unknown by the linear equations, the unit vector
of its position on the unknown set must be in their row span.
Otherwise a null vector can toggle that bit. On the full progression
the corresponding combination of residue tests is annihilated by
\(\prod_i(E^{\ell_i}+1)\), where \(E\) is the forward shift and
\(\ell_i\) the queried moduli. Its constant and leading coefficients
are 1. Every consecutive block of length \(\sum_i\ell_i\) therefore
contains a nonzero weight, or the whole sequence is zero. All such
weights must be at the selected position or deleted lifts, fewer
than \(2^{55365468}\) possibilities. This forces
\[
 \sum_i\ell_i>2^{100245171}.
\]
This bound applies to this residue-only linear reconstruction with
the specified side information. The screening identities remain
available to a method that computes more informative measurements.

Run both scripts from this directory using Python 3.

~~~sh
nice -n 19 python3 -B orders.py
nice -n 19 python3 -B recover.py
~~~
