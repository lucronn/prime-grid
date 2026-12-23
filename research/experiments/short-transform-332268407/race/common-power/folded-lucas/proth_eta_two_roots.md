# Two actual primes obstruct a grouped small-root certificate

For the first two primes beyond the [34-bit sieve](proth_eta_band34.md),
one polynomial cannot meet both the Taylor divisibility and real
size tests below, **at any degree or lifting depth**. The conclusion
uses the fixed exponent \(332192807\). Requiring the size bound only
at integer labels still gives the obstruction through degree 4,096.
Requiring it only at the 4,798,678 eligible labels gives the
obstruction through degree 295.

This rules out one way to combine interval tests into a single
small-root calculation. It still permits direct modular powering,
separate certificates for subintervals of labels, and methods
using extra constraints on which primes can hit. [Exact checks](proth_eta_two_roots.py)

## The two roots and the proposed certificate

Write \(m=332192807,\ W=2^m,\ B=2^{25}\) and
\(n_t=1+W(2+3t)\) for \(0\le t<2B\). Trial division gives the first
two primes above \(2^{34}\) and the following label residues.

| Prime | Unique \(t\bmod p\) giving a factor |
|---:|---:|
| 17,179,869,209 | 12,676,490,262 |
| 17,179,869,263 | 1,205,569,378 |

Both roots are outside the label interval. Let \(p<q\) be these
primes, \(D=pq\), and center the label by \(x=t-B\). Their common
root is
\[
 R=(-2-W^{-1})/3-B\bmod D=14580828427939697065 .
\]
For an integer \(k\ge1\), seek a nonzero \(f\in\mathbb Z[X]\)
satisfying
\[
 D^{k-i}\mid [X^i]f(R+X)\quad(0\le i<k),                 \tag{1}
\]
\[
                 |f(x)|<p^k\quad(-B\le x\le B).          \tag{2}
\]
At any hit by either prime, (1) makes \(f(x)\) divisible by that
prime to the \(k\)th power. The size test would force an exact
integer root. The same obstruction applies to a larger group
containing these primes if it uses (1) with a multiple of \(D\)
and a compatible common root. Changing the representative of \(R\)
by a multiple of \(D\) preserves (1) by binomial expansion.

For degree \(d<p\), (1) already follows if \(f\) is required
to vanish modulo \(p^k\) on the entire class \(R\bmod p\) and
modulo \(q^k\) on the class \(R\bmod q\).
Evaluate \(f(R+pX)\) at \(0,\ldots,d\). The Vandermonde determinant
is a unit modulo \(p^k\), forcing each coefficient to vanish
modulo \(p^k\). Repeat at \(q\). This argument uses a guarantee
on the residue classes, stronger than testing only actual hits in
a bounded set.

## A change of variables with small coefficients

The following vectors \((r,s),(u,v)\) satisfy
\(r=Rs,\ u=Rv\bmod D\) and \(rv-us=-D\).
\[
 (r,s)=(-60162069092703,1257121),\qquad
 (u,v)=(56806538327602,3718875).
\]
Homogenizing the degree-\(d\) polynomial along these two directions gives
\[
 F(z)=(s+vz)^d f\left(\frac{r+uz}{s+vz}\right).
\]
The determinant is nonzero, so \(F\) is nonzero. Expanding about \(R\)
gives terms
\[
 [X^i]f(R+X)\,\big((r-Rs)+(u-Rv)z\big)^i(s+vz)^{d-i}.
\]
Each coefficient of \(F\) is divisible by \(D^k\), using (1)
for \(i<k\) and the middle factor alone for \(i\ge k\).

## A bound on the unit circle

In fact (1) is impossible under the weaker condition
\(M=\max_{[-B,B]}|f|<2p^k\). Put
\[
     J(w)=w^d f\big(B(w+w^{-1})/2\big).
\]
This is a polynomial with magnitude at most \(M\) on the unit
circle, hence throughout the closed disc. At zero it equals the
leading coefficient of \(f\) times \((B/2)^d\), giving
\(2^{24d}\le M\).

For any complex \(y\), take a root \(w\) of
\(w+w^{-1}=2y/B\) with \(|w|\ge1\). Evaluating \(J(1/w)\) gives
\[
 |f(y)|\le M|w|^d,\qquad
 |w|\le |y|/B+\sqrt{(|y|/B)^2+1}.
\]
Set \(y=(r+uz)/(s+vz)\) with \(|z|=1\). The denominator is
nonzero since \(0<s<v\). Thus
\[
 |F(z)|\le M\big(A+\sqrt{A^2+C^2}\big)^d,\qquad
 A=\frac{|r|+|u|}{B},\qquad C=|s|+|v|.
\]
The parenthesis is below \(9600000<2^{93/4}\) by squaring.
Also \(p<2^{2177/64}\) and \(D>2^{68}\).
Consequently \(24d<1+2177k/64\) and
\[
        \log_2\max_{|z|=1}|F(z)|<1+2177k/64+(93/4)d<68k.
\]
For \(k=1\) use \(d\le1\). For \(k\ge2\) substitute the bound on
\(24d\). The margin below \(68k\) is \(97/1024\) at \(k=2\)
and grows linearly. Cauchy's coefficient estimate makes every
integer coefficient of \(F\) smaller in magnitude than \(D^k\).
Divisibility forces all of them to be zero, a contradiction.

## Bounds only on discrete positions

If every point of \([-B,B]\) is within \(\delta\) of a tested
position and the latter satisfy (2), Markov's polynomial inequality
gives
\[
 \max_{[-B,B]}|f'|\le d^2 M/B,\qquad M<p^k+\delta d^2 M/B .
\]
Thus \(2\delta d^2\le B\) supplies \(M<2p^k\) as needed.
Testing every integer label allows \(\delta=1\), including the
right endpoint, for \(d\le4096\).

The [verified eligible bitmap](proth_eta_band34.md) has at most
22 consecutive zero bytes. The gap between consecutive eligible
positions and the distances to the two endpoints are all at most
\(8(22+2)=192\). Taking \(\delta=192\) works for \(d\le295\).
The replay rebuilds the mask from the prior archives, checks its
digest, verifies the prime interval by trial division, checks the
two roots by positive powering, and uses exact arithmetic for
all scale comparisons.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_two_roots.py
~~~
