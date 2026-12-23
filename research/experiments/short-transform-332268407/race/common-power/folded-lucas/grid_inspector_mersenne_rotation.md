# A positive binary count for prime exponents congruent to three modulo four

Let \(p>3\) be prime, \(p=3\bmod4\), and \(M=2^p-1\).
The [three-series parity](grid_inspector_mersenne_total.md)
equals the parity of a count using only
\[
                       X^2+pY^2=4aM,\qquad X,Y>0 .
\]
The binary count itself equals \(\tau(M)/2\). Thus exactly one point
proves primality. The leading indices a and the permitted congruences
below are computed from p alone. For the archived candidate
\(p=332237683\) there are **936 distinct a** and two progressions
for X at each one. Enumerating those progressions would still require
more than \(2^{166118830}\) integer square tests.

[Replay](grid_inspector_mersenne_rotation.py) ·
[Effort archive](grid_inspector.md) ·
[An indefinite form for the full family](grid_inspector_cube_four.md)

## The two counts

In the all-ones-index identity, replace \(E(q)^3\) by
\(\sum_{j\ge0}q^{j(j+1)/2}\) and \(E(q^3)^5\) by \(E(q^3)E(q^{12})\).
Completing squares at index \((M-3)/4\) gives the positive odd triples
\[
                x^2+y^2+4z^2=2M,\qquad 3\mid x,\quad 3\nmid yz .
\]
Indeed \(x=2j+1\), and the other coordinates are the absolute values
of \(6k-1\) and \(6l-1\). The congruence on x then follows modulo
three. The previous identity gives the parity of this count.

For the binary count, form the following table without using M.
For each odd \(1\le b\le\sqrt{p/3}\), set \(v=(p+b^2)/4\). For every
divisor \(b\le a\le\sqrt v\) of v put b in the list for a.
For each such a, count the positive solutions above satisfying
\[
              X=\pm bY\bmod 2a
              \quad\text{for some b in the list for a}.
\]
Count a point just once, even when both signs work.

## Why the binary count is exact

At every prime divisor q of M the order of two is p, so
\(q=1\bmod p\). In particular q exceeds p and quadratic reciprocity
gives \((-p/q)=(q/p)=1\). All these primes split in the imaginary
quadratic field of fundamental discriminant \(-p\). Thus the number
of integral ideals of norm M is \(\prod_{q^e\parallel M}(e+1)=\tau(M)\).
The assumption \(p=3\bmod4\) is essential to this splitting argument.
For \(p=1\bmod4\) the reciprocity calculation at \(-p\) instead gives
\((-1/q)\), negative at every \(q=7\bmod8\).

The reduced positive binary forms of discriminant \(-p\) are
\[
             a u^2+b u y+c y^2,\qquad c=(p+b^2)/(4a).
\]
Take \(|b|\le a\le c\), keeping positive b at equality. The table
lists one form per inverse pair. Only \(a=b=1\) is self-inverse.
Indeed \(a=|b|\) forces \(a(4c-a)=p\), and \(a=c\) forces
\((2a-b)(2a+b)=p\), impossible here. The coefficient b cannot vanish.

For clarity, the ideal attached to a form can be taken as
\(I=\langle a,(b+\sqrt{-p})/2\rangle\), of norm a. An element
\(\alpha=au+(b+\sqrt{-p})y/2\) representing M has norm aM.
Then \((\alpha)I^{-1}\) is integral of norm M. Conversely every ideal
of norm M in the inverse class arises in this way, with exactly two
generators differing by sign since \(p>3\). This uses the usual
bijection between proper ideal classes and reduced forms.
The equation \(y=0\) is impossible since \(a<p\) and M is nonsquare
and coprime to a. Taking \(y>0\) therefore counts every ideal once
across all signed forms.

Opposite middle coefficients give identical counts by \(u\mapsto-u\).
To obtain half the ideal count use just positive b and halve the
principal contribution. Completing the square gives
\(X=|2au+by|,\ Y=y\). The coordinate X is nonzero since \(p\nmid M\).
For a solution, \(\gcd(a,Y)=1\) follows from the original form and
\(\gcd(a,M)=1\). Thus the signs and b are unique for \(a>1\).
To see this, \(bY=\pm b'Y\bmod2a\) implies \(b=\pm b'\bmod a\),
and modulo \(2a\) as well since both b are odd and either a is odd
or Y is odd. With \(0<b,b'\le a\) the only sign collision occurs
at \(a=b=b'=1\). There the two signs make exactly the pair removed
by halving. This proves the count and justifies merging the lists.

## Progressions and measurements

Fermat gives \(M=1\bmod p\), while \(b^2=-p\bmod 4a\) and
reciprocity give \((a/p)=1\). For the factor two of a this uses
\(p=7\bmod8\) whenever a is even. Therefore X lies in the two
nonzero classes \(\pm(4a)^{(p+1)/4}\bmod p\). They are disjoint
across the distinct a. The number of candidate X values differs by
at most twice the list count from
\[
               \sqrt M\,\frac{4}{p}\sum_{\text{distinct }a}\sqrt a .
\]
The replay evaluated these widths by interval arithmetic on the
three actual exponents below.

| p | Class number | Forms up to inverse | Distinct a | Multiplier of \(\sqrt M\) |
|---:|---:|---:|---:|---:|
| 332,192,831 | 23,909 | 11,955 | 4,162 | 0.00323312978314 |
| 332,237,683 | 2,515 | 1,258 | 936 | 0.000720570023335 |
| 334,424,399 | 22,217 | 11,109 | 3,984 | 0.00307874934615 |

Ninety reduced nonsquare controls used split primes at 15 distinct
discriminants. The replay compared the grouped count to their known
divisor counts and also enumerated unreduced signs and separate
forms for the inputs below \(10^8\). All seven prime exponents
\(7\le p\le47,\ p=3\bmod4\) agreed with independent divisor counts
and direct FLINT primality checks.

| p | Ternary count | Binary count | Candidate X values |
|---:|---:|---:|---:|
| 7 | 3 | 1 | 6 |
| 11 | 16 | 2 | 17 |
| 19 | 163 | 1 | 153 |
| 23 | 888 | 2 | 1,215 |

At \(p=23\) the two points are
\((a,b,X,Y)=(1,1,320,1206)\) and \((2,1,4659,1405)\).
The second, nonprincipal form is necessary to reject this composite.
The three full-size tables and all small checks together took
0.83 CPU seconds in one low-priority run. Only the tables and width
estimates were calculated at full size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_rotation.py
~~~
