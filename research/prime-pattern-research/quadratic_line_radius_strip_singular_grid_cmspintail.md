# Large common divisors in a prescribed signed slice

## Protocol · 2026-12-19

In the [even palindrome](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
write \(c=\gcd(t,b)\). Fix any suffix of \(s\) signs and any
[signed log](quadratic_line_radius_strip_singular_grid_cmspinbands.md)
\(Y=y\bmod 2^m\). Seek an upper bound for the mean **number**
of divisors of \(c\) above \(2^B\), counting squarefree and nonsquarefree
divisors. This prices absolute error in a truncated Möbius sum.
It does not require the events at different primes to be independent.

Predict the conditional bound (1) below. In the smallest divisor
range, test the weighted short-divisor inequality on all integers
through 4,096, including prime powers, and the character majorants
on that interval. Check the reduced-norm injection, CRT count and
representation bound first at \(K=3,\ldots,8\), then \(9,\ldots,12\).
Enumerate the words and separately enumerate common divisors by
roots of the square congruence on the signed progression. Check the
individual records, all occurrences in prescribed suffixes through
three signs, and the summed counts. Test dropping the squared
modulus and counting primes alone as controls. Reject each exact
claim at one failure. Use integer inequalities to check the physical
parameters without forming any production powers.

## Tail at production height

Let \(K=166490646,\ 1\le s\le128,\ 2\le m\le K/3-300\).
For **every** such suffix, every \(y\) and every \(B\ge0\), on
uniform words in that slice,
\[
 \boxed{\displaystyle
  \mathbb E\!\left[\sum_{\substack{q\mid c\\q>2^B}}1\right]
       <2^{s+C-B}+2^{s+58+m-K/3}+2^{-1000000},\quad
  C=\begin{cases}
       41 & m\le K/16,\\
       74 & m>K/16 .
     \end{cases}}                                                   \tag{1}
\]
Taking \(B=s+C+65\) gives error below \(2^{-64}\), in particular
**234 bits** through \(m=10405665\) and **267 bits** through
\(m=55496582\) for the longest suffix. Taking \(B=s+C+9\)
gives error below \(1/256\). The same bounds apply to the mean
absolute error in \(\sum_{q\mid c,\ q\le 2^B}\mu(q)\) as an
indicator of primitive content.

## Counting by the signed coordinate

Put \(H=2K+3,\ R=2^{H/2},\ X=2^{K-m}\). The completion bound
in [equation (1) of the free-interval note](quadratic_line_radius_strip_singular_grid_cmspinbands.md)
gives more than \(X/2^{s+1}\) words in the slice, since
\(K-s\ge 3m+7\). To bound the numerator discard only the
suffix restriction. Every incidence of a word and a divisor
\(q\mid c\) gives
\[
 |z|<R,\quad z=5^y\bmod 2^{m+2},\qquad
 n=(2^H-z^2)/q^2=2u^2+5v^2,\quad
 u=|t|/q,\quad v=|b|/q.
\]
The [integer bijection](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
counts each positive pair once. Here \(n=7\bmod8\) and \(n\ge7\).
Every prime dividing \(qn\) is odd and has
\(\chi_8(p)=(2/p)=1\), since \(H\) is odd and \(z^2=2^H\bmod p\).
Call positive integers with this prime support admissible.

The number of positive representations is at most
\[
 D(n)=\prod_{\substack{p^e\parallel n\\\chi_{-40}(p)=1}}(e+1)
       \le\tau(n).
\]
Indeed \(2u+v\sqrt{-10}\) generates an ideal of norm \(2n\)
in the full ring \(\mathbb Z[\sqrt{-10}]\). Its only units
are \(\pm1\), so distinct positive pairs give distinct ideals.
Each split prime contributes \(e+1\) possible ideals, while
inert and ramified primes contribute at most one, including
the ramified two. Here \(\chi_D\) denotes the quadratic
character of fundamental discriminant \(D\).

Set \(g=1*\chi_8\), using Dirichlet convolution. Its coefficients
are nonnegative, and \(g(a)=\tau(a)\) on admissible integers.
All partial sums of \(\chi_8\) are at most one, so
\[
 \sum_{a\le L}g(a)=\sum_{j\le L}\sum_{d\le L/j}\chi_8(d)\le L,
 \quad \sum_{a\le L}g(a)/a\le1+\log L,\quad
 \sum_{a>Q}g(a)/a^2\le 2/Q .                                     \tag{2}
\]
The last two inequalities follow by partial summation, with
natural logarithms. In particular \(2^{\omega(q)}\le g(q)\)
on the required support. This controls **all** common divisors.

For admissible \(q,d\), counting \(z\) with \(q^2d\mid 2^H-z^2\)
on the prescribed dyadic progression gives at most
\[
 2^{\omega(q)+\omega(d)}\left(1+\frac{3X}{2q^2d}\right).          \tag{3}
\]
Each odd prime power gives two roots by simple lifting.
The CRT also applies when \(q,d\) share primes, counting each
root of the combined odd modulus only once before using the
upper bound. The interval has length \(2R<6\cdot2^K\).
If \(q^2d\le X/2\), the parentheses are at most \(2X/(q^2d)\).

## Short weighted divisors

The following argument avoids paying the maximum representation
multiplicity on the longest progressions. Let \(a\ge1\) and take
one row of the table.

| Range | \(\theta\) | \(w\) | \(\alpha\) | \(\delta\) |
|---|---:|---:|---:|---:|
| \(m\le K/16\) | \(4/5\) | 2 | \(9/20\) | \(1/9\) |
| Full range | \(5/8\) | 4 | \(8/25\) | \(3/128\) |

Then
\[
 \delta^2\tau(a)\ \le\
       \sum_{\substack{d\mid a\\d\le a^\alpha}} w^{\omega(d)}.      \tag{4}
\]
For each \(p^e\parallel a\) choose \(j\) uniformly from
\(0,\ldots,e\), then keep \(i\) of its \(j\) copies by independent
coin tosses of probability \(\theta\). Do this independently at
each prime to form \(d\), with mass function \(P\). Its mean
\(\log d\) is \((\theta/2)\log a\), giving probability at least
\(\delta=1-\theta/(2\alpha)\) of \(d\le a^\alpha\) by Markov
for \(a>1\). The case \(a=1\) is immediate.

Write \(P_i\) for the local probabilities. Summing the binomial
probabilities over \(j=i,\ldots,\infty\) before dividing by
\(e+1\) gives \(P_i\le1/(\theta(e+1))\) by the negative
binomial series. Thus
\[
 (e+1)\left(P_0^2+\frac1w\sum_{i\ge1}P_i^2\right)
 \le\frac1{w\theta}+(1-1/w)(e+1)P_0^2 .
\]
For \(e=1\) use the exact left side
\(2((1-\theta/2)^2+(\theta/2)^2/w)\le1\).
For \(e\ge2\) use \((e+1)P_0^2\le1/(\theta^2(e+1))\),
which suffices except in the second row at \(e=2\).
There \(P_0=(1+3/8+9/64)/3=97/192\) also gives a bound
below one. Multiplying proves
\(\sum_{d\mid a}P(d)^2/w^{\omega(d)}\le1/\tau(a)\).
Cauchy–Schwarz on the short divisors proves (4).

Apply (4) to the part of \(n\) supported on split primes of
\(\mathbb Q(\sqrt{-10})\). Then \(\tau(a)=D(n)\) and all
counted \(d\) have \(\chi_8(p)=\chi_{-40}(p)=1\) at every
prime factor. Denote this narrower support by a star. Put
\(Z=2^{\alpha H}\). The needed harmonic sum is
\[
 \sum_{d\le Z}^{*} \frac{(2w)^{\omega(d)}}d
 \ <\ 2^{29k+2},\qquad k=w/2.                                    \tag{5}
\]
For a proof let \(h=1*\chi_8*\chi_{-20}*\chi_{-40}\).
Away from two and five, \(\chi_{-20}=\chi_8\chi_{-40}\).
The local generating functions of \(h\) are \((1-x)^{-4}\)
on the starred primes and \((1-x^2)^{-2}\) on the other
unramified primes. At two and five they are respectively
\((1-x)^{-1}\) and \((1-x^2)^{-1}\). Thus the \(k\)-fold
convolution of \(h\) has nonnegative coefficients and
majorizes \((4k)^{\omega(d)}\) on the starred support.

Take \(\sigma=1+1/\log Z\). The sum in (5) is at most
\[
 e\,\big(\zeta(\sigma)L(\sigma,\chi_8)L(\sigma,\chi_{-20})
                   L(\sigma,\chi_{-40})\big)^k.
\]
Here \(\zeta(\sigma)\le1+\log Z<2^{27}\) and
\(L(\sigma,\chi_8)\le1\). For each of the remaining two
characters, the partial sums are at most the number of
positive terms in one period, four and eight respectively.
They are also at most the number of odd integers coprime
to five seen so far. By partial summation both \(L\)-values
are bounded by the reciprocal sum over \(1,3,7,9,11,13,17,19\),
which is below two. This gives (5).

## Four divisor ranges

1. **\(2^B<q\le2^{K/100}\).** In both rows \(q^2Z\le X/2\).
   Use (4), (3), (2) and (5) in that order. The count is at most
   \[
       2X\delta^{-2}\,\frac{2}{2^B}\,2^{29k+2}.
   \]
   Since \(\delta^{-2}<2^7\) or \(2^{11}\), division by the
   slice size gives the first term of (1).

2. **\(2^{K/100}<q\le2^{K/6}\).** There are at most 32 prime
   factors of \(n\), counted with multiplicity, above \(2^{K/16}\).
   Assign each smaller factor to the lightest of eight bins
   by logarithmic size. Every bin product is at most
   \(Z'=2^{5K/16+2}\), since its weight immediately before
   its final addition is at most \(H/8\) in bits. Hence
   \[
       \tau(n)\le 2^{32}\sum_{\substack{d\mid n\\d\le Z'}}\tau(d)^8 .
   \]
   Indeed the product of the eight divisor counts is at most
   the eighth power of their maximum. With \(q^2Z'\le X/2\),
   (3) adds \(2^{\omega(d)}\), and
   \(2^{\omega(d)}\tau(d)^8\le\tau(d)^9\le\tau_{512}(d)\),
   where \(\tau_j\) counts ordered factorizations into \(j\) parts.
   For the last inequality encode nine exponents in \([0,e]\)
   by the multiset of \(e\) nine-bit vectors whose \(i\)-th bit
   at level \(j\) is one if the \(i\)-th exponent is at least
   \(j\). The counts of the 512 possible vectors recover all
   exponents. The harmonic sum is at most
   \((1+\log Z')^{512}<2^{26\cdot512}\). By (2) this range costs
   at most \(2^{34+26\cdot512-K/100} X\).

3. **\(2^{K/6}<q\le2^{K/2}\).** The at most \(32768\) odd primes
   below \(2^{16}\) contribute fewer than \(29\cdot32768\)
   bits to \(\log_2\tau(n)\), since every exponent is below
   \(H\). Larger primes contribute at most \(H/16\) bits.
   Thus \(\tau(n)<2^{K/7}\). Apply (3) at \(d=1\) and (2),
   giving at most
   \(2^{K/7}(2^{K/2}+3X2^{-K/6})\le4X2^{-K/42}\).
   Together ranges 2 and 3 cost less than \(2^{-1000000}\)
   after normalization.

4. **\(q>2^{K/2}\).** Each reduced \(n\) occurs for at most
   one pair \((z,q)\). Indeed \(z/q\) is an odd square root
   of \(-n\bmod 2^H\). Any two roots are equal up to sign
   modulo \(2^{H-1}\) by taking their difference of squares.
   Thus \(z_1q_2\pm z_2q_1\) is divisible by \(2^{H-1}\)
   for one sign. Cauchy–Schwarz, applied to vectors with
   components \(z_i,\sqrt n\,q_i\), bounds its magnitude
   by \(2^H/\sqrt n<2^{H-1}\). It vanishes. The two norms
   are equal, \(q>0\) and \(z=1\bmod4\), proving uniqueness.

   At each such \(q\) there is at most one \(z\) per root
   on the dyadic progression since \(2^{m+2}q^2>2R\).
   Over the resulting pairs, (2) gives
   \[
   \sum\sqrt n\ \le R\sum_{q\le R}g(q)/q < R\,2^{27}.
   \]
   Also \(\tau(n)^3\le\tau_8(n)\) by the three-bit version
   of the encoding above. On admissible \(n\), \(\tau_8\)
   equals the fourfold convolution of \(g\). By uniqueness
   and (2), \(\sum \tau(n)^3/n\le(1+\log(2^H))^4<2^{112}\).
   Hölder bounds the incidence count by
   \[
     \sum\tau(n)\ \le\
     \left(\sum \tau(n)^3/n\right)^{1/3}
     \left(\sum\sqrt n\right)^{2/3}
        < 2^{2K/3+57}.
   \]
   Normalizing gives the second term in (1). The use of the
   third moment avoids a maximum-divisor loss near \(K/3\).

## Verification and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspintail.py
~~~

The [integer replay](quadratic_line_radius_strip_singular_grid_cmspintail.py)
checked 8,192 weighted inequalities and 4,096 character prefixes.
At the two groups of heights the 8,184 words gave 439 divisor
incidences above one, matching the independent enumeration through
702 distinct reduced norms. All 351 occupied CRT counts satisfied
the root bound. The 2,378 nonempty records further partitioned
by suffix and low signed residue obeyed the unrestricted bound.
Using \(q\) in place of \(q^2\) in the short progressions admitted
7,989 false hits. Counting primes alone missed 11 incidences,
including five squarefree composite divisors.
Cost **.08 M4 CPU seconds**, .10 wall, 20,873,216 bytes peak RSS.

This deterministic bound has no sampling uncertainty. The two
enumerations test the counting identities at small heights.
Independent paper review checked the thinning inequalities,
character bounds, root count, four ranges and endpoint
exponents. The event of a
large common prime is included in (1), but its use for Möbius
inversion also controls products of several small primes. It
does not evaluate the smaller-divisor terms or the signed
parity. No model, candidate search, production sieve, accelerator
or cloud was used. The cost per exact answer is still open.
