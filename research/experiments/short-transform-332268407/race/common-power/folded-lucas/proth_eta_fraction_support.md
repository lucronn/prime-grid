# How many terms can an exact fraction save?

The [elliptic test](proth_eta_elliptic.md) equates primality to the existence
of a point in a finite polynomial algebra. High degree alone allows very
short formulas such as \(1+X^j\). I tried fractions with **arbitrary
exponent positions**, including sums of distant terms that can cancel
after division. The following bound rules out an explicit short list.

For any prime \(p=1+(2+3t)2^{332192807}\) in the target interval, let
\(G_p=1+X+\dots+X^{p-1}\). In \(\mathbf F_3[X]/G_p\), neither
\[
            Y^3-Y=X-X^{-1}
      \qquad\text{nor}\qquad
            U(U-1)^2=(X-X^{-1})^2
\]
has a rational witness using at most **\(2^{55365464}\) distinct powers
of \(X\)** across numerator and denominator. Count positions after
reducing exponents modulo \(p\), allowing negative exponents and any
representative. The denominator must be invertible modulo \(G_p\).
This applies to every solution of either equation. A procedure computing
the decision directly, or a circuit generating a very large expansion,
could avoid listing these powers. [Replay](proth_eta_fraction_support.py)

## Numerical trials

The [signed orbit](proth_divisor_signed.md) gives the solution \(Y\)
odd under inversion. Write 1 at the successive powers of 3 up to the
first minus-one return and \(-1\) at the opposite positions. Square that
polynomial modulo \(X^p-1\) for the inversion-invariant solution \(U\).
Trial division agreed with the signed return criterion on all 33 Proth
inputs congruent to 17 modulo 24 below 5,000, including 15 primes.

For each chosen \(Y,U\), minimize the size of the union of numerator
and denominator positions over fractions with a one- or two-term
denominator. After a common monomial shift and scaling the possibilities
are 1 and \(1\pm X^j,\ 1\le j\le(p-1)/2\). All are units modulo \(G_p\).
For a fixed denominator, multiply by the solution modulo \(X^p-1\)
and try adding each of \(0,G_p,-G_p\). This exhausts the possibilities.
The table shows minima for these denominators and timings for the
two searches together after generating the solution vectors.

| \(p\) | \(Y\) positions | \(U\) positions | Three correlations per vector, CPU s | Direct scan, CPU s |
|---:|---:|---:|---:|---:|
| 17 | 6 | 7 | 0.00029 | 0.00005 |
| 41 | 9 | 15 | 0.00020 | 0.00019 |
| 113 | 46 | 58 | 0.00045 | 0.00136 |
| 257 | 110 | 135 | 0.00102 | 0.00691 |
| 353 | 152 | 192 | 0.00144 | 0.01353 |
| 641 | 292 | 378 | 0.00262 | 0.04700 |
| 929 | 410 | 552 | 0.00372 | 0.10209 |
| 1,601 | 746 | 977 | 0.00633 | 0.39151 |
| 2,753 | 1,324 | 1,705 | 0.01365 | 0.94765 |
| 65,537 | 32,461 | 42,955 | 0.31084 | — |

At 17, solving linear systems for each possible support containing
zero gives unrestricted minima of 6 and 5 for these two vectors.
A common shift puts zero in any nonempty support. On the complement,
the coefficients of the denominator times the vector must be constant.
This gives a homogeneous linear system on the denominator coefficients.
Here \(G_{17}\) is irreducible, so a nonzero denominator on a proper
support is a unit. The replay reached the minima after testing 2,556
and 1,265 supports. It verifies every returned fraction in the original
equation by polynomial arithmetic.

I also reconstructed fractions in \(Z=X+X^{-1}\) by the extended
Euclidean algorithm at the crossover of remainder and denominator
degrees. At \(p=2753\) the folded modulus has degree 1,376 and the
resulting numerator and denominator have degrees 684 and 687. This
experiment sought small degree. The support bound concerns expansion
in \(X\).

### All two-term denominators by convolution

For a coefficient vector \(v\), the count for shift \(j\), sign
\(s=\pm1\) and cancellation trit \(c\) is the number of \(i\) with
\(v_i+s v_{i-j}=c\bmod3\). Discard \(i=0,j\) when measuring savings
because the denominator occupies those positions. Use a primitive
cube root \(\omega\) modulo \(2013265921\). The three circular
correlations have inputs
\[
 (\omega^v,\omega^v),\quad(\omega^{-v},\omega^{-v}),\quad
 (\omega^v,\omega^{-v}).
\]
For a given sign obtain \(C=\sum_i\omega^{v_i+s v_{i-j}}\) and
its conjugate from the first two correlations or the last one at
opposite shifts. The count is \((p+\omega^{-c}C+\omega^c\bar C)/3\).
All counts in the replay fit in the field. The direct and convolution
searches agreed at every shared size. The acceleration applies to
compressing vectors that have already been computed.

## A lower bound allowing arbitrary denominators

Let \(N=p-1,\ d=\operatorname{ord}_p(3),\ I=N/d\). Since
\(p=17\bmod24\), 3 is a nonsquare and \(d\) contains the entire
2-part of \(N\), so \(I<2^{28}\). Suppose \(Y=A/B\) solves the
first equation, with \(a,b\) nonzero terms in the cyclic representatives
of \(A,B\) respectively. I obtain
\[
  b\le2^{55365464}\quad\Longrightarrow\quad
  a>\frac{Nb}{40J},\qquad J=\max(I,b^2).                          \tag{1}
\]
This forces \(a>2^{276827338}\), using \(N\ge2^{332192808}\).
For the second equation write \(U=P/Q\). Since \(X-X^{-1}\) is a
unit, so is \(U-1\), and
\[
             Y=\frac{(X-X^{-1})Q}{P-Q}.
\]
If the union of the two supports has size at most \(2^{55365464}\),
then \(b\) is at most that bound and \(a\) at most twice that bound,
contradicting (1).

A further consequence concerns sums of runs with arbitrary start,
length, multiplier and nonzero stride modulo \(p\). Each run is of
the form \(cX^j(1-X^{rs})/(1-X^s)\). The denominator is a unit.
If a fraction uses \(k\) runs in total, clearing all their denominators
uses at most \(k2^k\) positions in the two expansions combined.
Thus \(k\le55365438\) is impossible. A common stride would permit
clearing a single binomial instead.

### Iteration and distinct positions

Set \(M=\lfloor N/(16J)\rfloor,\ K=2M,\ L=\lfloor M/8\rfloor+1\).
Write \(C\) for the support of \(B\) in \(\mathbf F_p\). For
\(1\le t\le M\) put \(r=3^t\bmod p\) and
\[
     S_t=\sum_{i=0}^{t-1}(X^{3^i}-X^{-3^i}),\qquad
     D_t=\{\pm3^i:0\le i<t\}\subset\mathbf F_p .
\]
The \(2t\) positions are distinct since \(M\le d/16\). Telescoping
the cubed equations gives the identity
\[
        A(X^r)B(X)-A(X)B(X^r)=S_t B(X)B(X^r)\pmod{X^p-1}.         \tag{2}
\]
Initially it holds modulo \(G_p\). Both sides vanish at 1 and
\(G_p(1)\ne0\), proving the stronger congruence. The left has at most
\(2ab\) nonzero terms. On the right, a value with exactly one
representation \(s+x+ry,\ s\in D_t,\ x,y\in C\) must survive.

Use the larger set \(D=D_M\) for all \(t\). Let \(E_r\) count ordered
pairs of triples from \(D\times C\times C\) giving equal values.
The \(Kb^2\) diagonal pairs always count. If we find a \(t\ge3M/4\)
with \(E_r<1.3Kb^2\), then restricting to \(D_t\) leaves at least
\(0.75Kb^2\) triples. Fewer than \(0.3Kb^2\) can share their value
with another triple. Hence \(2ab>0.45Kb^2\). Since \(N/J>2^{11}\),
\(K\ge N/(8J)-2>8N/(65J)\), proving (1).

### Averaging the number of collisions

For a subset \(V\) use the unnormalized additive transform
\(\widehat V(\xi)=\sum_{x\in V}\exp(2\pi i x\xi/p)\).
Orthogonality gives
\[
 E_r=p^{-1}\sum_\xi|\widehat D(\xi)|^2|\widehat C(\xi)|^2
                                    |\widehat C(r\xi)|^2 .
\]
For multiplicative characters use coefficients normalized by the
group size. Two estimates control the average.

1. For any nonzero \(u\),
\[
             |D\cap(D+u)|\le4K^2/N+4\sqrt p .
\]
On the cyclic group \(\langle3\rangle/\{\pm1\}\), of order \(d/2\),
the set is an interval of length \(M\). Majorize its indicator by
the cyclic autocorrelation of an interval of length \(M\), centered
on the nearest integer to its midpoint and scaled by \(2/M\).
Indeed the displacement is at most \(M/2\) on the interval.
Its mean on this group is \(4M/d\). The sum of absolute Fourier
coefficients is 2, by positivity before translation. Lift to
\(\langle3\rangle\) and extend by zero to \(\mathbf F_p^\times\).
Splitting each coefficient among its \(I\) extensions preserves
the norm and gives mean \(2K/N\). The principal pair of characters
in the shifted product contributes at most \(4K^2/N\). Every other
sum has magnitude at most \(\sqrt p\) by the Jacobi sum estimate.
For one principal or two inverse nonprincipal characters it is at
most one. In the remaining case use the quotient of the two Gauss
sums by that of the product character.

2. Choose \(i,j\) independently uniformly from \(0,\ldots,L-1\) and
put \(t=M-L+1+i-j\). Then \(3M/4\le t\le M\), and for \(\xi\ne0\)
\[
          \mathbb E |\widehat C(3^t\xi)|^2
               \le b+b(b-1)\sqrt p/L .
\]
The probability mass on \(r\) is a translated cyclic autocorrelation
of a length-\(L\) interval on \(\langle3\rangle\), divided by \(L^2\).
Its multiplicative Fourier norm is \(1/L\), again preserved by
extension. In the square, the \(b\) diagonal terms each give one.
Each other term has nonzero additive frequency and contributes at
most \(\sqrt p/L\) by the Gauss sum bound. For a nonprincipal
multiplicative character that bound follows by squaring the sum and
grouping the nonzero arguments by their ratio. The principal sum
has magnitude one.

For the first two Fourier factors, another application of
orthogonality and estimate 1 gives
\[
 p^{-1}\sum_\xi |\widehat D(\xi)|^2|\widehat C(\xi)|^2
 \le Kb+b(b-1)(4K^2/N+4\sqrt p).
\]
Charge frequency zero in the three-factor expression separately
and apply estimate 2 elsewhere. Thus
\[
 \frac{\mathbb E E_r}{Kb^2}
 \le\frac{Kb^2}p+
   \left(1+\frac{(b-1)\sqrt p}L\right)
   \left(1+(b-1)(4K/N+4\sqrt p/K)\right).                          \tag{3}
\]
Write \(\delta=b\sqrt p/K\). Since \(bJ\le2^{166096392}\) and
\(K>8N/(65J)\), we have \(\delta<1/500\). Also
\(4K(b-1)/N\le1/8\) by \(4(b-1)\le b^2\), and \(L>K/16\).
The right side is below
\(1/8+(1+16/500)(9/8+4/500)=1.294256<1.3\). Some \(t\) works.

## Checks of the counting argument

At \(p=65537\) the replay computes the pair counts for the entire
averaging distribution by cyclic autocorrelation. It compares the
endpoints and center with explicit triple counts, then checks (2)
at the best shift by polynomial operations. The third denominator
deliberately makes two different pairs coincide at the central shift.

| Positions in \(B\) | Mean \(E_r/(Kb^2)\) | Best \(t\) | Unique triples in prefix | Nonzero output positions |
|---|---:|---:|---:|---:|
| 0, 17 | 1.09507 | 989 | 7,254 | 7,394 |
| 0, 19, 173 | 1.10835 | 389 | 6,411 | 6,547 |
| 0, 1, 13847 | 1.12264 | 448 | 7,274 | 7,500 |
| 0, 1, 2, 3 | 1.11028 | 220 | 6,668 | 6,744 |

At \(p=3604481=1+55\cdot2^{16}\), 3 is primitive. For \(b=2\)
the right side of (3) is below 1.638947. Using the mean prefix
length \(2(M-L+1)\), the average number of unique triples is at
least \(b^2(2(M-L+1)-0.638947K)\). Keeping the full precision
of (3) forces **at least 26,590 numerator terms** for every
two-term denominator, since \(2ab\) bounds that count for each \(t\).
For \(B=1+X^{17}\) the odd solution requires 1,800,544 positions
after minimizing over the three representatives. The central shift
had 362,348 unique triples. The replay verified (2) at all 3,604,481
positions, including zeros. The complete set of experiments took
3.31 seconds elapsed, 3.15 user CPU seconds and 72,089,600 bytes
peak resident memory on one low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_fraction_support.py
~~~
