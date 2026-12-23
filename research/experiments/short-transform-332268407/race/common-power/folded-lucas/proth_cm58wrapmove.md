# Moving the missing factor to the half-product endpoint

Take \(n\equiv17\bmod48,\ n\ge17\), including
\(n=1+58(2^us)^2\) for \(u\ge2,\ s\) odd and prime to three.
Put \(K=(n-1)/16,\ N=8K\). All coefficient sums are in
\(\mathbf F_2\). In the [cyclic subset calculation](proth_cm58wrap.md)
one can use the ordinary product
\[
                 D_{N-1}(X)=\prod_{j=1}^{N-1}(1+X^j).
\]
Deleting the final factor of the half product removes one
summation variable. The [earlier diagonal count](proth_cm58wrapbatch.md)
drops from \(4K\) to \(2K-1\), still more than
\(2^{332\,192\,832}\) at the smallest prize input.
An alternative formula below sums all diagonals geometrically
and introduces one long period.

There are two parts to the answer, a triangular-number sum and a
rational-series sum. At the width that tests primality, the entire
triangular part is
\[
           1+\sum_{\substack{p^e\parallel n\\p=7\bmod12}}
                    \lceil e/2\rceil\pmod2.                   \tag{1}
\]
Here \(p^e\parallel n\) denotes maximal prime powers.
The rational part alone has an exact ambiguity even if given
at **every admissible width**. It is identically zero precisely
for primes and products of two distinct primes both 3 modulo 4.
A pair of actual multipliers at a reduced exponent exhibits this
ambiguity. [Arithmetic replay](proth_cm58wrapmove.py)

## Varying the width

For odd \(1\le h\le4K-1\), put
\[
    \rho_\pm=(10K+1\pm h)/2,\qquad
    B(h)=\sum_{w=0}^{K-1}\ \sum_{\rho=\rho_\pm}
                      [X^{wn+\rho}]D_{N-1}.
\]
This is one cyclic coefficient, at \(\rho_-\), by reflection
in the degree \((2K-1)n+10K+1\). In fact
\[
   B(h)=\sum_{\substack{0<d<2h\\ d\ {\rm odd}}}
             [\gcd(d,n)=n/\operatorname{rad}(n)] .             \tag{2}
\]

To prove this use the [half-product identity](cyclic_sign.md).
At a primitive \(n\)-th root \(z\),
\(D_N(z)^2=z^{N(N+1)/2}\), hence \(D_N(z)=z^K\).
At roots of smaller order \(D_{N-1}\) already vanishes since
each proper divisor is at most \(n/5\). Put \(y=z^N\), so
\(y^2=z^{-1}\). The primitive-root contribution to the cyclic
coefficient is
\[
       z^{K-\rho_-}/(1+y)=y^{1/2-h}/(1+y)
\]
where \(1/2\) in an exponent is taken modulo \(n\).
Pairing inverses gives
\(y^{1/2-h}(1+y^{2h})/(1+y)\). The resulting powers have
exponents \(\pm d/2\) for the odd \(d\) in (2). Summing over
inverse pairs therefore gives the primitive-root sum at each
\(d/2\). Inclusion-exclusion on root orders gives one exactly
under the gcd condition in (2).

The prime-test width is \(h_0=(n+1)/6\), which is odd.
Set \(g=n/\operatorname{rad}(n)\) and write \(d=gx\).
Then (2) counts odd units \(x<\operatorname{rad}(n)/3\).
By Möbius inversion its parity is the sum over squarefree
divisors \(a\mid n\) of the number of positive odd integers
below \(a/3\). This number is odd exactly at \(a=5,7\bmod12\),
or \((3/a)=-1\). Exactly \(2^{\omega(n)-1}\) divisors have
that sign since \((3/n)=-1\). Thus \(B(h_0)=[\omega(n)=1]\).
The [prize family](proth_diffusion_fareypool.md) excludes proper
prime powers.

## A shorter diagonal expansion

Let \(E(X)=D_\infty(X),\ F_b=E/D_b\). Partitioning by the number
of parts at least \(N\) in the reciprocal of the remaining
product gives
\[
               D_{N-1}=\sum_{b\ge0} X^{bN} F_b(X).
\]
In the coefficient \(wn+\rho\) take \(m=2w-b\). Since
\(w+\rho\le8K-1<N\), only \(0\le m\le2K-2\) occurs.
For fixed \(m\) put \(l=2K-2-m\) and \(\beta=mn+2\rho\).
The contribution is
\[
                 [Y^\beta]\sum_{b=0}^l Y^{-b}F_b(Y^2).
\]
Parity of the index already forces \(b\equiv m\bmod2\).

The positive coefficients allow subtracting one from every
\(F_b\). The infinite extension is
\[
 \sum_{b\ge0}Y^{-b}\big(F_b(Y^2)+1\big)
              =\frac{Y}{1+Y}\big(E(Y)^3+1\big).
\]
Indeed multiply the ordinary generating series in \(b\) by
\(1+z\), using
\(\sum_{b\ge0}z^bF_b(X)=E(X)/\prod_{j\ge0}(1+zX^j)\).
After subtracting the constant terms the substitution
\(X=Y^2,\ z=Y^{-1}\) is well defined. The quotient of the
even product by the odd product is \(E(Y)^3\) by Frobenius.
Jacobi's identity gives \(E(Y)^3=\sum_{j\ge0}Y^{j(j+1)/2}\).
The extra one contributes equally at both residues and cancels.

For the tail \(b>l\), use
\[
 F_b(Y^2)+1=\sum_{r\ge1}Y^{2rb+r(r+1)}/D_r(Y^2).
\]
Sum \(Y^{(2r-1)b}\) geometrically. The index left after
subtracting \((2r-1)(l+1)+r(r+1)\) from \(\beta\) is odd.
Hence only odd multiples from the reciprocal of \(1+Y^{2r-1}\)
contribute. Subtract one such step and halve all exponents.
Writing \(T_j=j(j+1)/2\), we obtain \(B(h)=A(h)+R(h)\) with
\[
\begin{aligned}
 A(h)&=\sum_{m=0}^{2K-2}
        \#\{j\ge0:mn+2\rho_-\le T_j<mn+2\rho_+\},\\
 R(h)&=\sum_{m=0}^{2K-2}\ \sum_{r=1}^{4m+3}\ \sum_{\rho=\rho_\pm}
       [X^{m(N+r)+\rho-(2r-1)K-T_r}]
                 \frac1{(1+X^{2r-1})D_r(X)} .                 \tag{3}
\end{aligned}
\]
Negative indices vanish. At \(r=4m+4\) the index is at most
\(\rho-7K+r(m-(r+1)/2)<0\), and decreases thereafter.

For fixed \(r\) the first negative \(m=-1\) already gives a
negative index. So the sum over \(m\) can be removed entirely.
With \(L=(2K-2)N+K+\rho_+\), this gives
\[
 R(h)=\sum_{\substack{r\ge1\\r(r+5)/2\le L}}
     [X^{L-r(r+5)/2}]
     \frac{1+X^h}{(1+X^{N+r})(1+X^{2r-1})D_r(X)}.             \tag{4}
\]
The short-period table method would now face the factor
\(1+X^{N+r}\), and the number of possible \(r\)'s is
asymptotic to \(n/\sqrt8\).

## The complete triangular sum

The interval of residues in (3) is
\([10K+1-h,10K+1+h)\). Extend the triangular numbers to all
\(j=0,\ldots,8K\), taking residues modulo \(n\).
This adds exactly one hit. Indeed \(T_{8K-3}<(2K-1)n\),
and the last three residues in order are \(2K+2,10K+1,2K\).
Only the middle one belongs to the interval.
For a residue \(10K+1+b\) we have
\[
                 ((2j+1)/2)^2\equiv 1+2b\bmod n.
\]
The nonzero \(2j+1\) over this range represent one element per
opposite pair. As \(b\) runs from \(-h\) through \(h-1\), the
right sides are exactly \(\pm d\) for positive odd \(d<2h\).

For either sign of \(d\), the local square-root count at
\(p^e\parallel n\) is odd if \(p^e\mid d\). When \(v=v_p(d)<e\),
the count is \(2p^{v/2}\) if \(v\) is even and the signed unit
part is a square modulo \(p\), and zero otherwise. There is at
least one block with \(v<e\) since \(d<n\). After dividing the CRT count by
two for opposite roots, an odd result requires exactly one
such block. Summing over the two signs of \(d\) gives one
exactly when this active prime is 3 modulo 4 and its valuation
is even. In particular
\[
 A(h)=1+
   \sum_{\substack{p^e\parallel n\\p=3\bmod4}}
   \#\{d\text{ odd}:0<d<2h,\ n/p^e\mid d,\ v_p(d)\text{ even}\}
            \pmod2 .                                           \tag{5}
\]
No factorization-free evaluator of this sum at prize size is
known here.

At \(h=h_0\), divide \(d\) by \(n/p^e\). The resulting upper
bound is \(p^e/3\), since \(2h_0\) is the first integer above
\(n/3\). Separating even valuations gives modulo two the sum
over \(a=1,\ldots,e\) of the odd counts below \(p^a/3\), by
taking consecutive differences. The missing \(a=0\) count is
zero. Among primes 3 modulo 4 only \(p=7\bmod12\) with \(a\)
odd contributes. This proves (1).

At \(h=1\), (5) gives \(A(1)=1\). At \(h=4K-1\) the odd list
omits only \(8K-1=(n-3)/2\) from the odd numbers below \(n/2\).
This omitted number is a unit and contributes nothing to (5),
since \(n\) cannot be a power of a prime 3 modulo 4. Repeating
the valuation argument with denominator two gives
\[
              A(4K-1)=1+
                  \sum_{\substack{p^e\parallel n\\p=3\bmod8}}
                  \lceil e/2\rceil\pmod2 .
\]
Also \(B(1)=B(4K-1)=[n\text{ squarefree}]\).
For the latter identity, the complete odd count below \(n/2\)
in (2) reduces to odd units below half of \(\operatorname{rad}(n)\).
For odd modulus \(v\), the map \(x\mapsto v-2x\) identifies
these units with units \(v/4<x<v/2\). Their parity is the
[permutation sign for doubling](proth_unit.md), written as a bit.
It vanishes at a product of two or more distinct primes, and at
a single prime here since the odd-power condition forces
\(p=1\bmod8\). Removing the final unit gives the stated result.
Thus \(R(1)+R(4K-1)\) also isolates one additive prime statistic.

## Exactly when every rational sum is zero

Suppose \(R(h)=0\) at every allowed width. At \(h=1\) this
forces squarefreeness. A prime has \(B(h)=A(h)=1\) for every
width. At \(n=pq\) with both primes 3 modulo 4, (2) and (5)
also agree. Each odd \(d<2h\) divisible by either prime toggles
both bits, and \(h\) itself is odd.

Conversely take a squarefree composite, with smallest prime \(p\).
If \(p=1\bmod4\), use \(h=(p+1)/2\). The only nonunit through
\(p\) is \(p\) itself. It toggles (2) but contributes nothing
to (5), since either at least two primes remain or the other
prime is also 1 modulo 4. Thus \(R(h)=1\).

The remaining case has \(p=3\bmod4\) and at least three factors.
Among \(1\le j\le2K-1\) require
\[
                 (4j-1,n)=p,\qquad (4j+1,n)=1 .
\]
The first prime fixes one class modulo \(p\). Each other prime
\(q\) excludes two classes. Inclusion-exclusion gives at least
\[
  \frac{2K-1}{p}\prod_{q\mid n,\ q\ne p}(1-2/q)
          -3^{\omega(n)-1}
    \ \ge\ \frac19\prod_{q\mid n,\ q\ne p}(q-2)-3^{\omega(n)-1}>0 .
\]
Here \(p\ge7\), so the first two other primes are at least
11 and 13, and \(2K-1=(n-9)/8\ge n/9\).
Increasing the width from \(2j-1\) to \(2j+1\) adds just these
two odd numbers. The unit sum toggles, and (5) is unchanged
since at least two active primes remain for each. At least
one rational sum is one. This completes the classification.

For \(u=147,\ s=3073+6i\), two 356-bit examples give identically
zero rational sums throughout their allowed widths. At
\(i=41\,398\,581\), \(n=pq\) with \(p=33\,556\,111\) and
prime \(q=n/p>p\), both 3 modulo 4. At \(i=41\,398\,654\) the
input is prime. Both survive trial division through \(2^{25}\).
The missing triangular information distinguishes them.
These identities address whole rational sums. Individual
coefficients and other truncations can contain further data.

## Controls and cost

Literal ordinary multiplication, the Euler expansion and both
rational forms agreed on 8,010 diagonals in 234 folded sums for
the nine admissible \(n\) from 17 through 401. The replay also
tested 44,244 widths at 105 moduli, including eight nonsquarefree
ones and \(95\,201=31\cdot37\cdot83\), by directly counting
opposite square roots and checking the prime-factor formulas.
Sixty-six profiles were identically zero. FLINT primality
and independent Proth decisions checked both 356-bit cases.

The single-thread nice-19 M4 replay used 0.449542 CPU seconds,
0.54 elapsed and 30,244,864 peak resident bytes. Exploratory
checks were additional. GPU and Colab usage was zero. The
shorter index ranges give no measured prize-size speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapmove.py
~~~
