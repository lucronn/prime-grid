# An exact cubic test after identifying reciprocal roots

A characteristic-three version of the [binary orbit test](proth_eta_artin.md)
detects primality exactly in the Proth family. Identifying \(X\) with
\(1/X\) cuts the quotient dimension in half. The remaining condition
is a point with prescribed second coordinate on **one fixed elliptic
curve over the field of three elements**. The condition still uses an
exponentially large algebra. A simpler rational substitution allowed
seven composites through in 118 tests. [Replay](proth_eta_elliptic.py)

## An additive equation

Take \(n=1+v2^M=17\bmod24\), \(v\) odd and \(v<2^M\). These include
the [eligible numbers](proth_eta.md) with \(M\ge332192807\).
Write \(G_n=1+X+\cdots+X^{n-1}\). In
\(R=\mathbf F_3[X]/G_n\), define \(A=X-X^{-1}\) and \(Z=X+X^{-1}\).
Then
\[
            Y^3-Y=A \text{ has a solution in }R
                    \quad\Longleftrightarrow\quad n\text{ is prime}.
\]
The missing component at 1 has right side zero, so we can work
modulo \(X^n-1\). Cubing multiplies exponent positions by 3.
Every cycle must have sum zero on the right, which suffices by
integrating differences around each cycle. Here this is exactly
the condition \(-1\in\langle3\rangle\bmod n\).

For completeness, the [signed cycle argument](proth_divisor_signed.md)
uses \((3/n)=-1\). If \(n\) is prime the order is even and its halfway
power is minus one. Conversely a common minus-one power gives the same
valuation \(j=v_2(\operatorname{ord}_q(3))>0\) at every \(q\mid n\)
prime. Write \(q=1+2^j b_q\). Euler's criterion gives
\((3/q)=(-1)^{b_q}\), so \(\sum v_q(n)b_q\) is odd. Expanding the
product modulo \(2^{j+1}\) forces \(j=M\). Two factors counting
multiplicities would give \(n\ge(1+2^M)^2\), a contradiction.

## The cubic after folding

Let \(D=(n-1)/2\) and put
\[
       F_D(Z)=1+\sum_{i=1}^D(X^i+X^{-i}).
\]
As a polynomial in \(Z\) this is monic of degree \(D\), with initial
values \(1,Z+1\) and recurrence \(F_i=ZF_{i-1}-F_{i-2}\). Its roots
are the distinct reciprocal pairs of nontrivial \(n\)-th roots, since
3 is coprime to \(n\) and \(n\) is odd. Hence the fixed algebra of
inversion is \(S=\mathbf F_3[Z]/F_D\). For example, after extending
scalars it consists of one value on each pair.

A solution \(Y\) can be replaced by \((Y(X)-Y(1/X))/2\). Then
\(U=Y^2\) lies in \(S\) and
\[
           U(U-1)^2=A^2=Z^2-1,\qquad
           Z^2=U^3+U^2+U+1=(U+1)(U^2+1).
\]
The cubic is squarefree. Conversely \(A\) is a unit in \(R\) because
neither 1 nor minus one is a root of \(G_n\). Thus \(U-1\) is a unit
and \(Y=A/(U-1)\) has square \(U\) and \(Y^3-Y=A\). This establishes
the exact criterion on the elliptic curve.

A rational witness \(U=B/C\) of maximum degree \(d\), with denominator
a unit, must have \(3d+2\ge D\). Indeed
\[
         B(B-C)^2-(Z^2-1)C^3=0\bmod F_D .
\]
The left side is a nonzero polynomial. As a rational function of
\(Z\), a pole of \(U(U-1)^2\) at infinity has order divisible by 3,
whereas \(Z^2-1\) has pole order 2. Even at the smallest eligible
size \(D\ge2^{332192807}\). The bound concerns degree. A small circuit
could represent a high-degree rational function.

## Testing the cubic by factorization

The replay builds \(F_D\) by binary powering of \(z^D=a+bz\) with
\(z^2=Zz-1\), giving \(F_D=a+(Z+1)b\). For each irreducible factor
\(f(Z)=E(Z^2)+ZO(Z^2)\) of degree \(k\), set \(g(U)=U^3+U^2+U+1\).
The product \(f(Z)f(-Z)\) evaluated at \(Z^2=g(U)\) is
\[
                   E(g(U))^2-g(U)O(g(U))^2 .
\]
A root of this polynomial over \(\mathbf F_{3^k}\) is equivalent to
a point for that component. Its value of \(g(U)\) is the square of
a root of \(f\), and all roots of \(f\) are conjugate over the base.
Such a root exists exactly when a factor degree divides \(k\).
The tests require this for every component.

All 13 distinct controls below 1,024 agreed with independent trial
division. Seven primes also passed a second verification constructing
\(Y\) by integrating the signed orbit, squaring, folding the coefficients
and substituting the resulting \(U\) in the cubic. Six composites failed
the component test. On one low-priority M4 thread the combined checks
at primes 257, 353, 641 and 929 took 0.0038, 0.0072, 0.0209 and 0.0476 CPU
seconds in one run. Direct factorization requires the full degree-\(D\)
polynomial.

## Trying a simpler rational substitution

Replace \(A\) by \((X+1)/(X-1)\), still odd under inversion. This has
a single pole, and \(Y^3-Y=(X+1)/(X-1)\) can be solved rationally for
\(X\) in terms of \(Y\) on the curve. In the quotient modulo \(G_n\)
the right side has coefficients \(a_0=0,\ a_i=(2i-n)/n\) for
\(1\le i<n\). Indeed multiplying by \(X-1\) modulo \(X^n-1\) gives
\(X+1-(2/n)G_n\). Also \(\sum_i a_i=0\). At a prime all orbits pair
opposite positions and hence have zero sums.

The replay generated the distinct inputs \(1+h2^m=17\bmod24\) with
\(4\le m\le11\) and \(1\le h<\min(100,2^m)\). All 43 primes passed,
68 composites failed, and the following seven composites passed the
single-pole equation.
\[
        161,\ 2369,\ 3521,\ 6785,\ 20225,\ 33281,\ 157697 .
\]
For each, the replay constructs \(Y\) and verifies the polynomial
congruence by multiplication. The original two-pole equation agreed
with trial division on all 118 inputs. The test sizes measure the
identities and direct costs. The prize-size evaluation remains open.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_elliptic.py
~~~
