# One primitive theta coefficient and a rank bound after the sieve

For an [octic candidate](grid_octic.md) \(N=F(2^R v)\), the prime bit is
\[
   [q^N]\sum_{\substack{x,y>0\\\gcd(x,y)=1}}q^{x^2+3y^2}
   \pmod 2 .
\]
This avoids listing [divisor classes](grid_octic_theta.md). A linear
digit reader for this coefficient across a broader progression faces
a density constraint even if its answers are required **only at
positions passing the eight-layer sieve**. If the progression has
at least one prime per \(2^{40}\) positions, the reader needs width at
least \(2^{2299950}\). The density is unknown. This result leaves
algorithms specialized to the 5,504,563 octic survivors open.
[Replay](grid_octic_primitive.py)

## Why the bit is exact

Write \(k=3R+3=124572225\). The octic has
\(\nu_2(N-1)=k\), \(N=1\bmod3\) and \(N=5\bmod7\), since
\(R=0\bmod3\), \(v=4\bmod7\) and \(F(4)=5\bmod7\).
The last congruence excludes squares. An odd power \(N=p^e\)
would have \(\nu_2(p-1)=k\). Since \(N<2^{3k}\), this forces \(e=1\).

In the Eisenstein integers an inert prime dividing the norm forces
both coordinates divisible by it. If all primes split, a primitive
representation assigns each prime's entire exponent to one of two
conjugate prime ideals. There are \(2^{\omega(N)}\) choices.
The ring is principal, and exactly two of the six unit multiples
of a generator have integer coordinates in \(1,\sqrt{-3}\), since
the odd norm makes the generator invertible modulo two and the units
cover the three nonzero residues twice. These two generators differ
by sign. Conjugation pairs the choices, and neither coordinate can
be zero. Thus the positive primitive count is \(2^{\omega(N)-1}\).
All prime candidates split since \(N=1\bmod3\). The bit follows.
For example 52,897 has three positive pairs, of which only two are
primitive.

## A window with the same congruences

Take \(w=103810293,\ L=2^w,\ A=1+39\cdot2^k,\ Q=42\cdot2^k\).
Index a matrix by \(0\le a<L,\ L/2\le b<L\) and put
\[
    N_{ab}=A+Q(a+Lb),\qquad X=QL^2 .
\]
The three congruences above hold throughout, since \(2^k=1\bmod7\)
and \(39=4\bmod7\). The window \(X/2<N_{ab}<X<2^{3k}\)
lies between the extreme octic values by
\(28\cdot{\rm FIRST}^8< X/(2\cdot2^{8R})\) and
\(16\cdot{\rm LAST}^8>X/2^{8R}\). The base-ten log endpoints are
100000001.77715 and 100000002.07819 to within 0.00001.
The matrix covers a progression of integers, with no polynomial
shape condition.

Let \(S\) be the \(s=25313518\) primes used by the
[eight-layer sieve](grid_octic_layers.md), namely \(7<p\le4278059520\),
\(p=1,7\bmod48\). Let \(H\) count the primes in the whole matrix and
\(\delta=2H/L^2\). Take a matrix over any field agreeing with the
binary answer whenever no \(p\in S\) divides \(N_{ab}\). Allow
arbitrary entries elsewhere. Its rank satisfies
\[
                      r\ge \delta\,2^{2299990}.
\]
A linear reader multiplying a state by a digit-dependent matrix
through the \(2w\) bits of \(a+Lb\), in either contiguous direction,
factors the result through its state at the middle cut. Its width
therefore bounds rank from above.

## Keeping all crossed entries inside the sieve

Choose \(d=2300000\) distinct primes \(\ell=1\bmod48\) in
\((Y/2,Y]\), \(Y=2^{34}\), and let \(P\) be their product.
Both endpoints exceed \(8\cdot10^9\). The log-weighted prime
estimate with \(\varphi(48)=16\), weakening \(1/840\) to \(1/160\),
gives more than
\[
 \frac{Y}{\log Y}
 \left(\frac1{32}-\frac1{160\log Y}-\frac1{320\log(Y/2)}\right)
 >20000000
\]
such primes. This estimate is used only for the auxiliary primes.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

At each prime use the row residue \(U=Qa\) and column residue
\(V=-A-QLb\), so equality means divisibility. Make independent choices.

* At every \(p\in S\), color every residue independently red or blue
  with equal probabilities. Keep red rows and blue columns.
* At every \(\ell\mid P\), choose a uniform unordered pair of distinct
  residues. Keep rows and columns using those two residues.

All retained intersections pass the sieve. A surviving prime uses
opposite members of every auxiliary pair. Choose one prime entry for
each distinct row word of \(d\) such choices. They give an identity
submatrix, since crossing different words makes some \(U=V\bmod\ell\)
and \(\ell<N_{ab}\).

A fixed prime entry survives with probability
\(4^{-s}\prod_{\ell\mid P}\binom\ell2^{-1}
 \ge 4^{-s}2^d/P^2\).
Condition on this event. Another row of the same word has index
\(a+Pj\). For \(j\ne0\) its conditional retention probability is at most
\(2^{-s}2^{\omega_S(j)}\), with \(\omega_S\) counting distinct primes
from \(S\). At primes dividing \(j\) it shares the original red
residue. Elsewhere it either meets the forced blue residue or has
a fair color. The same argument works for columns since \(QL\) is
invertible at all these primes.

For \(u\ge0\), summing over squarefree divisors supported on \(S\)
gives
\[
 \sum_{1\le j\le u} 2^{\omega_S(j)}
 \le u\prod_{p\in S}(1+1/p)<3u\quad (u>0).
\]
Indeed the logarithm of the product is bounded by
\((1+\log(4278059520/48))/24<1\) from the two progressions.
The positive and negative ranges of \(j\) have combined length at most
\(L/P\). Put \(D=L/(P2^s)>2^{296775}\), since \(P<2^{34d}\).
The conditional expected row and column multiplicities are each
at most \(1+3D\le4D\). With probability at least half both are at
most \(16D\), by Markov's inequality and a union bound.

Thus some choice keeps at least \(H4^{-s}2^{d-1}/P^2\) prime
entries meeting these multiplicity bounds. Each word accounts for
at most \(256D^2\) of them. Dividing gives at least
\(H2^{d-9}/L^2=\delta 2^{d-10}\) distinct words, as claimed.

## Scaled checks

The replay enumerated primitive theta terms first, then independently
tested every entry for primality. The binary ranks use the full
truth tables with the composite entries zero. The sieve column
uses 97 and 103.

| \(k\) | \(w\) | Entries | Passing sieve | Prime bits | Binary rank |
|---:|---:|---:|---:|---:|---:|
| 9 | 5 | 512 | 502 | 114 | 16 |
| 12 | 7 | 8,192 | 8,029 | 1,325 | 64 |
| 12 | 9 | 131,072 | 128,460 | 19,105 | 256 |

On the last window, 256 trials with auxiliary primes 5 and 11
reached an identity of size four. Another 256 with sieve prime 97
and auxiliary 103 reached size two. All 13,600 retained intersections
passed the corresponding sieve. Only coprimality with \(QL\),
separation from the sieve and size below the entries matter for these
auxiliaries. Direct counts for \(F(4),F(-24),F(32)\) were 1, 4, 1.
One low-priority thread took 0.60 CPU seconds including checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_primitive.py
~~~
