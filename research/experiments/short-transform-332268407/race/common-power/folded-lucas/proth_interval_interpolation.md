# Interpolating the interval at the requested ternary coefficient

The [ternary screen](proth_interval_trits.md) asks for a coefficient at
\(J=(3^s-1)3^E\). On the actual \(K=2^{23}\) labels, a binary screen
with one or two matches has interpolation degree at least **4,782,968**
modulo three. Only **1,295** Newton coefficients enter its sum. Computing
these by differences still touches every label. A procedure for evaluating
the selected coefficients *directly* would be needed for a saving.

## What can be inferred on the finite interval

Write \(f(j)\) for the zero or one at label \(j\), and
\(a_r=\Delta^r f(0)\) for its Newton coefficients modulo three.
The values at \(0\le j<K\) uniquely specify \(a_0,\ldots,a_{K-1}\),
by the unit triangular evaluation matrix \(\binom jr\).
Put \(H=3^{14}=4782969\), so \(H<K<2H\). For every complete window
of length \(H\),
\[
 \Delta^{H-1}f(t)=\sum_{j=0}^{H-1}f(t+j)\pmod3 .
\]
Indeed \((T-1)^{H-1}=1+T+\cdots+T^{H-1}\) in characteristic three.
If the whole list contains one or two matches, a window containing
a match has nonzero sum. A polynomial over \(\mathbb Q_3\) of degree
below \(H-1\) has zero difference of that order. This excludes even
polynomials required to agree modulo three only at the listed labels.

The bound is sharp for abstract masks of both weights. By Lucas,
\(\binom{j}{H-1}\) detects the residue \(H-1\bmod H\), occurring
once. Replacing \(j\) by \(j+H-1\) detects residue zero, occurring
twice. A generic degree-\(d\) interpolation plan based on \(d+1\)
samples could therefore gain at most \(K/H=1.75385\) in this case.
The hit count concerns the screen, including any false matches. The
long exact version gives the analogous conditional statement for primes.

There is a separate sparse formula for the count, valid for every mask,
\[
  \sum_{j=0}^{K-1} f(j)=
       \sum_{r=0}^{K-1}\binom K{r+1}a_r \pmod3 .
\]
Since \(K=(120210012000012)_3\), Lucas leaves
\(\prod_i(1+K_i)-1=1295\) nonzero weights. Expanding each \(a_r\)
uses \(\prod_i(1+r_i)\) nonzero samples, totaling 37,979,442 before
reuse. Their union includes all \(K\) labels because every input has
coefficient one in the sum.

## Translating the aggregate at fixed index

Keep \(Y,E,s\) fixed as in the screen. For each label freeze its
chosen \(u\equiv2\bmod3\). For \(x\in\mathbb Z_3\) extend the formula by
\[
 A=6x+5,\quad R(x)=uA/(Y+A),\quad
 \alpha(x)=R(x)-[R(x)-1]_{3^s}/(3^{s+1}-1),\qquad
 f_u(x)=\binom{\alpha(x)}J\bmod3.
\]
The bracket denotes the least nonnegative residue. The Newton degree
of \(f_u\) on all translations is **exactly \(J/3\)**, with leading
coefficient one. Consequently
\(\sum_{j<K}f_{u_j}(t+j)\) as a function of \(t\) also has degree
\(J/3\), since \(K\ne0\bmod3\). This extension agrees with the
chosen seeds at \(t=0\). The degree on all translations alone gives
no bound for an algorithm evaluating just that one value.

To prove it, set \(x=a+3^{s-1}z\) with \(0\le a<3^{s-1}\).
The correction is constant on this residue class. For
\(d=Y+6a+5\) the high trits above the first \(s\) have value
\[
 H_a(z)=\frac{\alpha(x)-[\alpha(a)]_{3^s}}{3^s}
       =h_a+\frac{v z}{1+bz},\qquad
       v=2uY/d^2,\quad b=2\cdot3^s/d .
\]
Here \(v\) is a unit and \(b\) is divisible by three. Lucas gives
\(f_u(x)=\binom{H_a(z)}M\bmod3\), with \(M=J/3^s\) even.

Expand \(\prod_{i=0}^{M-1}(H_a(z)-i)=\sum_k c_k z^k\).
The coefficient \(c_M\equiv v^M=1\bmod3\), and every \(k>M\)
has \(c_k\) divisible by \(3^{s(k-M)}\) from the geometric expansions.
Using Stirling numbers of the second kind, for \(r\ge M\) the
Newton coefficient in \(z\) is
\[
  \frac{r!}{M!}\sum_{k\ge r}c_k\,S(k,r).
\]
The sum converges 3-adically. This is one modulo three at \(r=M\)
and zero above. The leading coefficient is independent of \(a\).
Each lower coefficient, as a function of \(a\), expands in
\(\binom ai\) for \(0\le i<3^{s-1}\). Lucas combines
\(\binom ai\binom zr\) into \(\binom{x}{i+3^{s-1}r}\) modulo three.
The highest index is thus \(3^{s-1}M=J/3\). Translating by an
integer preserves the top coefficient by Vandermonde's identity.

## High precision before reading the word

For \(s=24,49\), take the compact seed or \(u=2\) from the screen.
Consider any \(g\ge2\) distinct labels and any section depth \(k\).
Let \(\beta_j=(\alpha_j-[\alpha_j]_{3^k})/3^k\). A polynomial over
\(\mathbb Q_3\) approximating these \(g\) values modulo \(3^p\)
at their own labels needs degree at least \(g-1\) whenever
\(p\ge2^{51}\). This precision is much less than \(E+s\) for
reconstructing the full initial prefix, but much more than the
short word alone requires at the final section.

Write \(c=3^{s+1}-1\). The denominator of \(c\beta_j\) in lowest
terms is \(n_j/\gcd(cu_j,n_j)\), because taking a section divides
by a power of three and subtracts an integer before division.
For the compact seed, \(P u_j-3U n_j=2P-3[n_jU]_P\) is nonzero
and has absolute value at most \(2P\). Thus \(\gcd(u_j,n_j)\le2P\)
and \(c\gcd(u_j,n_j)<n_j\). The surviving denominators exceed one,
are pairwise coprime and have only prime divisors larger than \(K\).

For a set \(I\) of these labels consider
\[
 D=(K-1)!\sum_{j\in I}\frac{c\beta_j}{\prod_{i\in I,\ i\ne j}(j-i)} .
\]
The scalar multipliers of \(c\beta_j\) are integers since the
absolute difference product divides \(j!(K-1-j)!\). All their
prime divisors are below \(K\). A denominator prime of each summand
is unique to that term, so \(D\ne0\). Clearing by \(\prod_{j\in I}n_j\)
gives an integer of magnitude below
\[
 2Kc(K-1)!\prod_{j\in I} n_j < 2^{2786635724882024}<3^{2^{51}},
\]
using \(|\beta_j|<2\) and \(3^2>2^3\). The clearing factor is a
3-adic unit. Any polynomial of degree below \(g-1\) would give zero
in this divided difference and hence force \(D=0\bmod 3^p\), a
contradiction. Rational representations and direct word extraction
remain possible.

## Replay

[The numerical check](proth_interval_interpolation.py) compares
56 translated functions and seven sums on full small periods, with
720 ordinary binomial checks. It enumerates 3,575 masks with one
or two matches and checks 1,125 scaled candidates against FLINT.
Of 45 scaled batches, 16 had no matches, 18 had one, 10 had two
and one had three. Every sparse count formula agreed modulo three.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_interpolation.py
~~~
