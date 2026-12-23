# A second palindrome at the same index

A new involution supplies two different primitive words for an entire
family of indices. Every candidate in this family is composite.
Separately, a batched extension of the trial sieve for the
[82 selected candidates](../pal-unique/pell.json) rejects **20** and
leaves **62** through \(2^{27}=134217728\). Each rejection also has
a second primitive word given by a compact arithmetic formula.

The sieve found the factors in the 20 large examples. The involution
below excludes a different family directly. Primality of the 62
survivors is open.

## The word pair

For \(j\ge1\), write \(+^j\) for a run of \(j\) plus signs.
The following **half**-words have length \(h=j+2\).
\[
 w_j=(+,-,+^j),\qquad v_j=(-,-,+^{j-1},-).
\]
At \(j=0\) take \(w_0=(+,-)\), \(v_0=(-,+)\).
To form the full palindrome append the reversal of the half-word.
The index \(X\) is the first coordinate of the full word.

For \(w_j\), the [prefix determinant](../pal-unique/proof.md) is
\(-64\), proving primitivity for every \(j\).
The indices satisfy \(X_{j+3}=-X_{j+2}+2X_{j+1}+8X_j\).
For \(v_j,\ j\ge1\), the state immediately before the last minus
has the form \((a,-a-2d,-a,d)\). It starts at \((-3,1,3,1)\),
then each extra plus sends \((a,d)\) to \((a+2d,-a)\).
After the final minus the state is
\((a-2d,a+2d,-a-2d,-a)\) and its index equals \(-a^2-2d^2\).
The same order-three recurrence follows by taking squares and
products of the two-coordinate transition. The first three indices
at \(j=1,2,3\) for both words are \(-11,-19,-27\).
At \(j=0\) both give \(-3\).

For primitivity of \(v_j,\ j\ge1\), use the
[decoder](../pal-isolate/proof.md) with
\(\tau=X/2^{h+1}\bmod N\) so \(\tau^2=2\). A prime dividing the
trailing gcd would force
\[
 -2d+\tau a=0,\qquad -a-2d-\tau(a+d)=0.
\]
The first gives \(\tau d=a\), so the second gives \(a=-2d\).
Then \(a=d=0\) since \(\tau=-1\) contradicts \(\tau^2=2\).
This would annihilate a vector of power-of-two norm modulo an
odd prime. The case \(j=0\) is checked directly.

Two distinct primitive words at one index give two roots of
\(\ell^2=-2+\tau\bmod N\) that differ even up to sign. Their
sum and difference split \(N\) by gcd. The pair therefore proves
compositeness for all \(j\).

## Explicit factors

Put \(s=\sqrt{-7},\ \lambda=(1+s)/2,\ L_n=\lambda^n+\bar\lambda^n\),
\(U_n=(\lambda^n-\bar\lambda^n)/s\). Both sequences obey
\(u_{n+2}=u_{n+1}-2u_n\), with initial pairs \((2,1)\) and \((0,1)\).
Set \(Y=2^j,\ k=2j+5,\ e=(-1)^j,\ b=j\bmod2\).
The [spectral formula](../plus-spectrum/proof.md) or the first
three values and the recurrence give
\[
 X_j=(L_k-32Y)/7,\qquad N=128Y^2-X_j^2 .
\]
Define
\[
 M=32Y-e U_k,\qquad V=16 e\,2^{\lfloor j/2\rfloor} U_{j+2+b}.
\]
Then
\[
 \boxed{N=\frac{M+V}{7}\,(M-V).}
\]
Indeed \(L_k^2+7U_k^2=128Y^2\), and
\(7U_n^2=2^{n+1}-L_{2n}\).
The identities \(4L_{k-1}=L_k+7U_k\) and
\(2L_{k+1}=L_k-7U_k\) give
\(7V^2=2048Y^2-64Y(L_k+7eU_k)\). Substitution proves the product.
Since \(U_n\equiv n2^{1-n}\bmod7\), we have
\((M+V)/Y\equiv0\bmod7\) for both parities of \(j\).
Finally \(|U_n|\le 2^{1+n/2}/\sqrt7\) gives
\[
 M-|V|\ge (32-8\sqrt{2/7}-64/\sqrt7)Y>3Y .
\]
Both factors exceed 1 for \(j\ge2\). At \(j=0,1\) they are
\(7\cdot17\) and \(17\cdot23\).

The second root that led to the involution is
\(\ell_2=(2-\tau)U_k/(32Y)\bmod N\). Its square follows from
the displayed norm identities. [Checks](collision.py) verify the
factor formula and root collisions at 256 consecutive heights.
The exact rank-four decoder independently recovers the word
partner from this root at the first twelve heights. The program
also checks polynomial divisibilities for the roots of \(w_j\)
in the two parity cases by substituting homogeneous variables
\(1,z\) for \(L_{\lfloor j/2\rfloor},U_{\lfloor j/2\rfloor}\).
All are polynomial identities after clearing powers of two and 7.

## Extended sieve on the selected numbers

The 82 inputs use a common \(j=166096348\) and \(p=332192811\).
The [batch program](batch.cpp) sieves primes in
\((2^{20},2^{27}]\). A primitive word restricts them to
\(1,7\bmod16\), leaving 1,880,460 primes to evaluate.
For each it computes the coefficients of
\(z^j\bmod(z^3+z^2-2z-8)\) once and takes their dot product
with each active initial triple modulo that prime.
This costs \(O(\log j+B)\) modular operations per eligible prime
for \(B\) active candidates.

[The independent verifier](batch.py) recomputes each of the
20 hits by the original four-coordinate matrix modulo \(q^2\),
and checks primality of the factor \(q\) by direct division.
Every reported \(q\) divides the candidate exactly once.
For example, row 3, the short \(++++-\) prefix in the previous
calculation, has the factor **2,829,889**.

[The record](batch.json) uses one-based row numbers and hashes
the input file. For a rejected row, let \(\ell\) be the root
of its original primitive word from the decoder. Write \(m=N/q\).
The saved coefficient \(k=-2\ell/m\bmod q\) gives the second
root \(\ell'=\ell+km\bmod N\). This changes the sign modulo \(q\)
and preserves every other component. Since \(q,m>1\) are coprime
and the roots are units, the two roots differ up to sign.

## A compact second word for each of the 20 rejections

Use \(t=\sqrt2,\ \mu^2=-2-t,\ T=-\tau\bmod N\), and
\(\alpha=C+td+\mu(c+tD)\) of the original half-word.
The code uses 4-tuples in the basis \(1,t,\mu,t\mu\).
First find a positive generator \(\pi=a+tb\) of norm \(q\)
with \(a+Tb=0\bmod q\). One can search \(|b|\le\sqrt q\).
In fact multiplication by powers of the totally positive unit
\(3+2t\) puts the positive embedding of a generator of norm \(q\)
between \(\sqrt q/(1+t)\) and \((1+t)\sqrt q\).
For each example the program verifies the exact norm and residue.

Find a small \(\delta\) with relative norm \(\pi\) vanishing
at \(t=T,\ \mu=\ell\bmod q\). For these factors it suffices to
match two tables of pairs in the relative norm formula
\[
 C^2+2d^2+2(c+D)^2+2D^2=a,\qquad 2Cd+c^2+2D^2+4cD=b.
\]
Each table has \(O(a)=O(\sqrt q)\) pairs. The recorded
\(\delta\) generates the same prime ideal above \(q\) that divides
\(\alpha\), by its absolute norm and the residue test.
Let the bar negate \(\mu\) and fix \(t\). Then
\[
 \boxed{\alpha'=\alpha\,\frac{\bar\delta}{\delta}
        =\alpha\,\frac{\bar\delta^2(a-tb)}q .}
\]
This is integral. It preserves the relative norm and exchanges
the prime ideal with its conjugate at \(q\) alone. Since
\(q\parallel N\), the new word is primitive. As usual select
the prescribed signs of \(c,d\) by overall sign and conjugation.
This can interchange the two choices of representative of the
same root pair.

The recorded multiplier is \(\bar\delta^2(a-tb)\).
The verifier checks its norm, integrality of the transformed
coordinates at \(q\), and the sign change of the root there.
This describes the alternate terminal vector without expanding
the enormous word. It uses the factor found by the sieve.

## Replay

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B collision.py
nice -n 19 python3 -B batch.py
~~~
