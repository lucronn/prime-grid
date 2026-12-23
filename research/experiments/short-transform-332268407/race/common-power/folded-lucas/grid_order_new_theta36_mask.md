# Which parity does the fast square test measure?

On a constructed group of **20,480,000 numbers with 100,000,001
digits each**, screening through \(2^{24}\) retained **4,040,253**.
Using the fast square test in the [fixed-stride locator](grid_order_new_theta36_stride.md)
took 22 parity queries to select the first position. It was composite.
The prime **16,777,679** divides it exactly once, so the desired bit at
that position is zero. The square test gave one.

For fresh random starts the chance the same test finds even one
positive position in the entire 23-query schedule is below
\(2^{-55147489}\). Even combining the shifted sums with the
small-prime recurrences leaves the requested parity undetermined
in the equation model below. [Replay](grid_order_new_theta36_mask.py)

## The identity and the omitted terms

Use \(E(t)=\prod_{j\ge1}(1-t^j)\) over the binary field, \(P=E^{13}\)
and \(D=P/(1+t^d)\) for a fixed integer \(d>0\). At index k associate
the integer \(n=24k+13\). The [raw bit](grid_order_new_theta36_line.md#which-coefficient-to-read)
\(P_k\) detects primes and certain products of a prime and a square.
The prefix \(D_k\) sums the raw bits at stride d back to zero.

Jacobi's identity makes \(E^3\) the series supported on triangular
numbers. By Frobenius and Euler's pentagonal theorem,
\[
 C=D E^3=\frac{E(t^{16})}{1+t^d},\qquad
 [t^k]P E^3=[24k+16=16x^2\text{ for some }x>0,\ (x,6)=1].
\]
To see the last equality use \(24j(3j-1)/2+1=(6j-1)^2\).
A square alone would also admit spurious even x. Differencing C at
two endpoints gives the XOR of these tests across the interval. The
desired D differs from C by all the terms with positive triangular
shift. In 65,536 consecutive positions the raw product and square
criterion agreed everywhere. Replacing P with that product changed
17,242 bits and lost 17,176 of the 17,215 positive bits.

Let \(N=332192810,\ X=2^N,\ S=4Wq,\ W=9699690,\ K=\lceil X/S\rceil\),
\(r=1+2Wq\). On a fresh window with uniform start \(K\le A<2K\),
\(n_i=r+S(A+iB)\) with \(d=SB/24\). Fix q, i and B. Different A
give different values of n. Since \(n_i<3X\), fewer than \(2^{N/2}\)
possible x can satisfy the test. Across all 124 windows of 320,000
positions, using \(K>2^{221243920}\), the union bound is
\[
             124\cdot320000\cdot2^{N/2}/K<2^{-55147489}.
\]
This includes every position before any screen. The bound also
explains the need for a deliberately constructed positive control.

## A full-size false match after screening

Use the [saved certified q](grid_radial_seed.md) and put
\(Q=Wq/2,\ B=2^{166096410},\ U=\prod_{19<p\le2^{24}}p\) over primes p.
Let \(p_*=16777679,\ w=13837766\), so
\(w^2-3=11413007\,p_*\). Choose a positive m satisfying
\[
 QU m=1\bmod4,\qquad 2(QU m+1)=w\bmod p_*^2.
\]
The replay estimates \(3\sqrt X/(5QU)\) using the leading 96 bits of
QU, then rounds its integer estimate upward into this class. Set
\[
 x=(QU m+1)/2,\qquad n_0=16x^2-3,\qquad n_i=n_0+8QB i.
\]
Here x is odd and coprime to three. Writing \(t=Um\) gives
\(n_0=1+4Q t(2+Qt)\), so \(A=(t(2+Qt)-1)/2\) is integral.
The replay found \(\lfloor1024n_0/X\rfloor=1474\). The total increase
over the group is less than \(X/1024\). Thus the 64 starts
\(A+320000j B,\ 0\le j<64\), are in the allowed range. The starts
are arranged consecutively for this test. The fresh probability
estimate above uses independent starts.

The initial position is one modulo every prime through \(2^{24}\).
At the larger prime, \(n_0\bmod p_*^2=191483767870753\).
Since \(p_*=23\bmod24\), its exponent one rules out the raw bit.
For any other index with a square-test match \(x'\),
\[
           2^{166096409}\mid(x'-x)(x'+x).
\]
As x and \(x'\) are odd, one factor has 2-adic valuation one, and
the other has magnitude below \(\sqrt X=2^{166096405}\). Thus
\(x'=x\). This proves the uniqueness of the square-test match on the
whole progression below \(3X\), including earlier positive labels.
The prefix C therefore jumps at index zero. Every bisection by survivor
rank keeps the first survivor, giving 22 queries including the group
test. The genuine group parity remains unknown.

The sieve used a remainder tree for the shared step and struck indices
\(-(8QB)^{-1}\bmod p\) for each of 1,077,863 primes above 19 through
the cutoff. Seven positions also passed direct gcd checks against U.
The SHA-256 digest of the survivor mask, packed low bit first, was
~~~text
e7904bcb593bb36ca198396c6a2ced51d94c708480c537423288fbf2342d4586
~~~
The full run used 33.63 CPU seconds on a low-priority thread, including
construction and screening. The 22 decisions used the proven position
of the unique jump.

## How many shifted equations could recover a raw bit?

The following statement concerns inference from a specified set of
equations. Other identities of the fixed Euler product can supply
additional information. Allow a solver the following data about a
binary sequence supported on numbers \(n=13\bmod24\), with compressed
coefficients \(P_{(n-13)/24}\).

* All raw bits below \(X/2\), and all raw bits up to \(12X\) at
  numbers divisible by a prime through \(Y=2^{24}\).
* All the [unshifted Hecke equations](grid_order_new_theta36_fast.md#the-bit-and-its-multiplicative-sections)
  at primes \(3<p\le Y\), at every height.
* Any \(2^{145072000}\) individual coefficients of the products
  \(D E^a\), where \(a=2^j\) or \(3\cdot 2^j\), \(j\ge0,\ a\le2^{128}\).
  Give the values for free, even when computing them would be hard.

These data leave **every assignment** possible on any designated
set of at most \(2^{26}\) integers between X and \(3X\) in the
supported class with no prime divisor through Y. This includes
adaptive requests. One raw product coefficient of \(P E^a\) costs
at most two such rows since \(P=(1+t^d)D\). Several strides dividing
a common d also work after charging \(d/d'\) rows at stride d for
one prefix row at stride \(d'\), by the geometric sum.

### Changing one prefix coefficient

For a supported m with no prime divisor through Y, toggle the bits
at \(mu^2\) for every positive u coprime to six. This preserves all
the specified Hecke equations. At a prime \(3<p\le Y\) the bits at
\(pn\) and \(n/p\) change together, with nonintegral indices read
as zero. Other than m the changes begin at \(25m\).

For a requested row at degree H write \(L=24H+13+a\). Its terms
are the prefix coefficients at integers
\[
                 m=L-az^2>0
\]
for positive z coprime to six when \(a=2^j\), or positive odd z when
\(a=3\cdot2^j\). This is Euler or Jacobi followed by Frobenius.
Use a term with \(L/2\le m\le3L/4\), and require both m and
\(m+24d\) to avoid all primes through Y and the designated targets.
Toggle the square multiples of **both** integers. At heights through
L this changes just the prefix entry m, since the two leading
changes cancel in the prefix from \(m+24d\) onward. All higher
changes are at least \(25m>L\) and exceed \(12X\) when \(L\ge X\).

### Finding a term private to one row

For \(L\ge X\) the real interval of z has length
\((1/\sqrt2-1/2)\sqrt{L/a}>0.2\cdot2^{-64}\sqrt L\).
Require z coprime to six in either type. Each prime from 5 through
Y rules out at most four residues for the pair. By CRT the remaining
density is at least
\[
 \frac13\prod_{\substack{5\le j<Y\\ j\ \mathrm{odd}}}
      (1-4/j)=\frac1{(Y-3)(Y-1)}>2^{-48}.
\]
There are at most \(Y/3+1\) primes larger than three through Y by
their residues modulo six. The period \(6\prod_{5\le p\le Y}p\)
has binary logarithm below \(3+24(Y/3+1)\). Complete periods cover
more than half the interval. This gives over \(2^{-116}\sqrt L\)
terms before excluding up to \(2^{27}\) for the targets.

Two different rows of the same height L have disjoint terms. Equality
would require equal powers of two in a since z is odd, then a ratio
of 3 or \(1/3\) between squares unless the rows coincide. For any row
of smaller height \(L'\) and multiplier b, a shared term satisfies
\[
                (az)^2-ab w^2=a(L-L')=M>0 .
\]
For square ab there are at most \(\tau(M)\) possibilities by the
difference of squares. Otherwise work in the full ring of integers of
\(\mathbb Q(\sqrt{ab})\). There are at most \(\tau(M)\) ideals of
norm M by prime splitting. Positive generators \(az+w\sqrt{ab}\)
with this signed norm lie between 1 and \(2\sqrt{aL}\). In a fixed
ideal the ratio of successive generators is a unit of norm one with
integer trace at least three, hence exceeds two.

Put \(t=\log_2 L\). For each smaller row the overlap is therefore
at most \((66+t)2^{262148}L^{1/16}\). Indeed
\(\tau(M)\le2^{262144} M^{1/16}\) by \(e+1\le p^{e/16}\) at
primes \(p\ge65536\) and \(e+1\le16\cdot2^{e/16}\) at every
smaller prime. Also \(M\le2^{128}L\). Even after multiplying by
the entire row budget, this is less than \(2^{-61}\) times the
term count above. At \(t=N\) use \(\log_2(66+N)<29\), and for
larger t the margin increases.

First toggle the desired target entries using their square multiples.
Then repair any altered rows in order of increasing L. Rows below X
are already correct. Each later repair uses a term private relative
to all preceding rows. It preserves the targets, earlier answers
and all other supplied information. This also works on the list of
queries made along an adaptive transcript.

The replay verified 32,768 product entries across 16 types of mask.
It checked paired prefix changes on 19 of 317 admissible small pairs,
including the effect of square multiples on the Hecke equations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_mask.py --full
~~~
Omit the optional flag for the reduced checks alone.
