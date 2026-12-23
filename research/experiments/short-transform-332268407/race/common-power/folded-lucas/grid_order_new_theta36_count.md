# Can a five-bit count screen the quartic grid?

For \(z\ge7\) coprime to six, let \(N=z^4-z^2+1\). Count positive
integer solutions of \(x^2+3y^2=N\) and keep \(N\) if the count is
one modulo 30. All primes pass. A composite pass needs **at least 19
prime factors with multiplicity**. An 830-bit composite attains 19.

On the [randomized quartic window](grid_order_new_theta36.md#a-shared-random-window)
the chance of any composite passing among \(2^{26}\) positions is
less than **\(4.61\times10^{-62}\)**. The probability of a prime
occurring there remains unknown. The bound depends on the sampling rule.
It cannot be applied to a fixed candidate or the saved Eisenstein grid.

Computing the count is the bottleneck. The shared polynomial product
took 29.6 ms on 21 small inputs, versus 3.16 µs for direct primality
tests on all 21. [Replay](grid_order_new_theta36_count.py)

## What the count measures

Every prime divisor of \(N\) is one modulo 12 by the order of z.
Also \((z^2-1)^2<N<(z^2)^2\) and \(N=1\bmod24\).
Each prime splits in the Eisenstein integers. A prime of exponent e
has \(e+1\) allocations between conjugate factors. The
[unit normalization](grid_order_new_theta36.md#from-weights-to-the-exponent-restriction)
gives one positive pair per conjugate pair of ideals. Neither axis is
possible. Consequently the count is
\[
 C=\tau(N)/2
  =[t^h]\left(\sum_{k\in\mathbb Z}t^{k(3k-1)/2}\right)
        \left(\sum_{j\ge1}t^{2j^2}\right),\qquad h=(N-1)/24.
\]
Indeed the norm modulo four makes x odd, and modulo eight forces
\(4\mid y\). Exactly one of the signs of x is \(-1\bmod6\).
Substitute that sign as \(6k-1\) and set \(y=4j\).
The Gaussian integers give a second count using \(x^2+y^2=N\)
with x odd and both coordinates positive. All primes split there too.

There are also divisor-sum expressions. Every divisor d is one
modulo 12, and \(5\nmid N\), so \(d^4=1\bmod60\).
Thus \(\sigma_4(N)\bmod60\) gives \(2C\bmod60\). When
\(z=67\bmod90\), we have \(N=3\bmod5\), so each divisor pair has
exactly one member \(d=\pm1\bmod5\). Each such d has
\(d^2=1\bmod30\). This gives a direct expression without halving,
\[
 C=[t^N]\sum_{\substack{d\ge1\\d=\pm1\bmod5}}
          \frac{d^2 t^d}{1-t^d}\pmod{30}.
\]
The code checks both identities on five supplied examples with repeated
prime powers. These identities still require coefficient extraction.

## How a composite can pass

A pass implies \(\prod(e_i+1)=2\bmod60\). Exactly one exponent is
odd, it is 1 modulo four, and no exponent can be 2 modulo three or
4 modulo five. The only positive exponents below ten are 1 and 6.
Enumerating the partitions of totals 2 through 19 leaves only
\((1,6,12)\), giving \(C=91\). Every modulus from 2 through 29 admits
a nonsquare composite exponent pattern of total at most 15 with
\(C=1\) modulo that modulus. The latest first example among those
moduli occurs at 18 with \((1,4,10)\). This minimality statement
concerns exponent patterns alone.

I constructed a quartic with that first mod-30 pattern. For
\[
 z=245785696377532918086812711078471555712444355694855425806459067
\]
we have \(z=67\bmod90\), \(11^{32}\mid z\), and \(11^{64}>z+1\).
I lifted the least positive quartic roots at 13 and 73 to powers 12
and 6, combined the two with the class modulo 90, then tried successive
multipliers of \(11^{32}\) in the resulting progression. At zero-based
index 366,
\[
 N=13^{12}73^6 p,
\]
with p a 748-bit prime certified by FLINT. Independent enumeration
in both norm forms gave 91 positive pairs. The weighted test rejects
this example. The earlier 938-bit composite passes the weighted test
but has \(C=625=25\bmod30\). Both deliberately use small primes
excluded by the full sampling rule. A selected candidate still needs
a [primality proof](grid_order_new_theta36.md#deterministic-certificate-and-checks).

## Probability for a fresh window

Use exactly the [original distribution](grid_order_new_theta36.md#a-shared-random-window).
Set \(Z=2^{83048205}, W=2^{25}, J=2^{26}, R=2^{28000000}\),
\(X=2^{10000000}, Y=2^{27682736}\). All prime divisors exceed W.
Since \(Y^{12}>(2Z)^4>N\), at most eleven prime copies exceed Y.
A composite pass needs at least one of these events.

* A prime \(X<p\le Y\) appears at least six times.
* A prime \(p\le X\) appears at least ten times.
* Two different primes at most X each appear at least six times.

Otherwise below or at Y there is at most one repeated prime with
exponent six, and at most one singleton. Together with the eleven
larger copies this gives at most 18.

For any fixed position the shared random offset ranges over R consecutive
integers. The step \(90L\) is invertible modulo each prime power of
interest. The quartic has at most four simple roots at these primes,
hence at most four classes at any power and at most 16 at a product
of two powers. A class modulo m costs at most \(1/m+1/R\).
The reciprocal power sum over integers above W that are one modulo
12 is bounded by \(S_e=W^{-e}+W^{1-e}/(12(e-1))\). Summing over
unordered pairs and then over all positions gives
\[
 J\left(\frac4{5X^5}+4S_{10}+8S_6^2+
              \frac{4Y+4X+8X^2}{R}\right)
 <4.61\times10^{-62}<2^{-203}.
\]
The terms involving X, Y and R, including J, total less than
\(2^{-256}\). The replay bounds the rest by exact rational arithmetic.
This union bound allows dependence between all positions.

## Measured cost and limits of sharing

The two independent counts agreed on all 168 inputs from 7 to 509
coprime to six. The test accepted all 32 primes and rejected all 136
composites. The largest count there was 12, so the constructed
counterexample above tests a case beyond this range.

The table gives **CPU microseconds per complete batch** on one
low-priority thread, taking the median of five trials. Each input list
was supplied to all methods. The shared method constructs both
polynomials, multiplies with FLINT modulo 30 and reads the selected
indices. The square loop tests \(N-48j^2\) in Python by integer square
root. Direct checks use FLINT's primality test. Each trial timed
one product, 20 square-loop batches or 2,000 direct batches, dividing
by the respective repetition count.

| Largest z | Inputs | Largest h | Shared product | Square loop | Direct tests |
|---:|---:|---:|---:|---:|---:|
| 31 | 9 | 38,440 | 1,097 | 52.4 | 1.073 |
| 47 | 14 | 203,228 | 6,383 | 162.85 | 1.800 |
| 67 | 21 | 839,443 | 29,577 | 488.8 | 3.162 |

These timings cover small integers only. At prize size the dense degree
\(h>2^{332192815}\). The direct square loop has at least
\(2^{166096407}\) iterations per position.

For fixed weights \(a_i\) modulo 30, put \(H=\max h_i\) and
\(M(t)=\sum a_i t^{H-h_i}\). The coefficient at H of M times both
series is the weighted sum of the counts. For the 14-input batch with
weights 1 through 14, both multiplication orders gave 9 modulo 30.

Even forming M times just one series through degree H has a size
obstruction. Choose a nonzero weight after combining equal addresses.
In either series use positive indices through \(2^{166096407}\).
Their exponents lie below the selected \(h_i\) and are distinct.
For another position at nonzero difference \(\delta\), a collision
requires \(2(j-l)(j+l)=\delta\) for squares or
\((k-l)(3(k+l)-1)=2\delta\) for pentagonal numbers.
Each signed first factor determines the second index pair uniquely.
There are at most \(2\tau(2|\delta|)\) possibilities per position.
Using the [elementary divisor bound](grid_reciprocal_series.md#coverage-and-costs)
\(\tau(m)\le4^6 m^{1/4}\), \(|\delta|<2^{332192820}\) and at most
\(2^{26}\) positions, fewer than \(2^{83048245}\) selected terms
can collide. More than \(2^{166096406}\) terms survive in that
intermediate product. This limit applies to explicit expansion.
Implicit algorithms could avoid the intermediate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_count.py
~~~
