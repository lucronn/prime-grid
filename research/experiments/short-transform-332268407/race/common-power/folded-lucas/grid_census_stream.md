# Reading early Pell signs for the full Mersenne search

A single pass over all **2,329,806 archived exponents** produced 64
binary measurements. The calculation used a 3,212-bit modulus and
took **6.83 CPU seconds** after loading the exponents. An independent
implementation reproduced all 64 bits. This computes a prefix of the
sequence whose pole detects a prime. Finding the pole remains open.

Two batches of **766 exponents each** reproduce the measured 64 signs.
One includes the known prime at exponent 136,279,841. The other consists
of composites. The batches have identical endpoints and agree through
time **1,041**. A rank calculation shows that every possible continuation
of the 64 bits to that length has a pair of such examples, with the two
sizes equal to each other for each continuation.

[Offline replay](grid_census_stream.py) · [GMP calculation](grid_census_stream.c) · [Census](grid_census.md)

Two follow-ups tested the [full residue and its local signs](grid_census_raw.md)
and a [filter four squares before the Lucas endpoint](grid_census_mirror.md).
Every binary multiplicative character of the measured residue matched
two 192-member controls with opposite outcomes. The late filter rejected
200 of 201 composites but cost more than the four remaining squarings.

The [interleaved trace](grid_census_conference.md) adds 64 measurements
and an exact primality criterion from a polynomial identity. Two
334-member examples agree on all 128 measured signs. The full integer
identity allows every doubling sign pattern as the starting trace varies.

## Reading the pole without an initial stride

Use a nonempty list S of distinct prime exponents with
\(13\le a=\min S\), \(t=\max S\le4a\). Write
\(P=\prod_{p\in S}(2^p-1)\), \(L=\lfloor(t-1)/4\rfloor\),
\(\alpha=2+\sqrt3\), and
\[
 T_n=\alpha^n+\alpha^{-n},\qquad
 f_n=[(T_n/P)=-1],\qquad F(X)=\sum_{n\ge0} f_n X^n
 \quad\text{over }\mathbf F_2.
\]
A zero Jacobi symbol gives bit zero. Directly use
\(T_0=2,\ T_1=4,\ T_{n+2}=4T_{n+1}-T_n\). This removes the
249,999,937 shared squarings used to initialize the previous sign
sequence on this archive. The new test uses a different threshold.

* If all candidates are composite, the pole order at 1 is at most
  \(2^L\), counting a regular point as order zero.
* If w is the largest exponent giving a prime, the order is
  **exactly \(2^w\)**. This exceeds \(2^L\) since \(L<a\).

Indeed let N be the order of \(\alpha\) modulo P in the quadratic
ring. At composite components the 2-adic valuation of the order is
at most L by the [divisor bound and lifting argument](grid_census_pole.md#one-sign-per-time-step).
At a prime component it is the exponent p, with order \(2^p\).
Consequently the denominator \(1+X^N\) of the period expansion has
multiplicity at most \(2^L\) at 1 on a miss and exactly \(2^w\) on a hit.
On a hit the numerator evaluated at 1 is the XOR of the cycle.
Reflection pairs n with \(N-n\), leaving 0 and \(N/2\).
The first bit is zero. At \(N/2\), the trace is −2 at the largest
prime and 2 elsewhere. Since that prime is 7 modulo 8, the second
bit is one. Thus there is no cancellation on a hit.

The replay computes the full cycle and expands the numerator at 1
for three small examples.

| Exponents | Period used | Pole order |
|---|---:|---:|
| 13 | 8,192 | 8,192 |
| 13, 17, 19 | 524,288 | 524,288 |
| 23 | 4,105,086 | 0 |

## A single small modulus for an initial interval

Let \(d_n\) be the odd part of \(T_n\). The recurrence modulo eight
gives \(v_2(T_n)=1+[n\text{ odd}]\). Each Mersenne candidate is 7
modulo 8, so powers of two have Jacobi symbol one. Reciprocity gives
\[
 (T_n/P)=(-1)^{|S|(d_n-1)/2}\,(P\bmod d_n\,/\,d_n).
\]
This includes zero symbols. For \(1\le n\le K\), keep only P modulo
\(D(K)=\operatorname{lcm}(d_1,\ldots,d_K)\). Go through exponents
in increasing order. Starting at \(z=1,\ R=1,\ p_0=0\), update
\[
 z\gets z\,2^{p_i-p_{i-1}}\bmod D,\qquad R\gets R(z-1)\bmod D.
\]
At the end \(R=P\bmod D\). Compute each requested symbol from R.
The 3,212-bit figure is the width of D for \(K=64\). The implementation
also uses a few modular temporaries and the sorted exponent array.

The full archive gave **0xd4a5d100b9e50d70** with time 1 in bit zero
and one for a negative sign. Every symbol was a unit. The final odd
trace part and corresponding residue were
\[
 d_{64}=2011930833870518011412817828051050497,\qquad
 R\bmod d_{64}=111276054889649253353279344886423578.
\]
The 6.83 seconds cover the sweep and symbol extraction. The full
replay with the controls and small cycles took 33.32 CPU seconds.
A separate FLINT calculation with a Euclidean Jacobi implementation
took 14.03 CPU seconds for the sweep. Computing the first 34 positions
with separate unsigned 128-bit products also gave the same bits.
The replay checks five small groups directly against full moduli.

## What information is lost

For a single prime exponent \(p\ge13\), \(f_1=0\). The signs at
2 and 3 have odd trace parts 7 and 13. Reducing \(2^p-1\) modulo 7
and 13 for \(p=1,5,7,11\bmod12\) gives
\[
 f_2=[p=1\bmod3],\qquad f_3=[p=2\bmod3].
\]
Therefore \(f_2\oplus f_3=|S|\bmod2\). At all unit positions,
the batch bits are the XOR of the individual columns.

The controls use 2,091 distinct prime exponents from the December 19
archive. They have verified base-three type-1 results, zero or blank
error fields and normalized low words greater than one. A prime would
give one. The negative classifications rely on those recorded results.
The positive control comes from the archived GIMPS prime list.
[Result selection](../../cofactor/reuse/refresh-20261217/catalogue.py) · [Archive manifest](grid_census_20261219/manifest.json) · [GIMPS list](https://www.mersenne.org/primes/)

### Fixed size at prize scale

Keep the endpoints 332,192,831 and 1,000,000,007. Reserve 999,999,937
as a spare and pair the remaining 2,088 controls consecutively.
Choosing one label per pair gives 1,046 labels including both endpoints.
A switch within a pair adds the XOR of the two columns. Through
1,024 positions all symbols were units. The 1,044 switch columns had
binary rank **1,022**, with only times 1 and 3 missing as pivots.
The rank attains the maximum allowed by the two relations above.

Thus these 1,046-label negative batches generate every admissible
even-size prefix. Adding the spare gives the same conclusion for
1,047-label odd-size batches. Replacing the spare by any prime hit
from the actual census would give exactly the same set of possible
prefixes. A prime at that size exceeds every \(T_n\) used here, so
its symbols are units. The replay separately tested the open candidate
at exponent 332,211,157 for matching unit signs. Its status stays open.

### Matching both outcomes with the measured bits

Using the first 1,040 controls, prepend a one for size parity and
eliminate binary columns from the earliest bit. Reducing the known
prime at 136,279,841 selected 525 controls with first unmatched time
1,042. Split them 262 and 263 and add the prime to the smaller side.
Give both sides the same two composite endpoints. The lower endpoint
100,000,223 is a prime exponent and \(2^{100000223}\equiv1\bmod
200000447\). The upper endpoint 400,000,283 is an archived control.

Among the remaining controls inside these endpoints, the augmented
columns through time 1,041 have rank **1,040**. This spans all allowed
changes, including size parity, since the augmented space has 1,042
coordinates with two independent relations. Adding the same subset
of these controls to both sides can set every allowed prefix while
preserving equality of their sizes and their first difference.

To reproduce the 64 observed signs I set bits 65 through 1,041 to
zero in the example. The later bits of the full archive are unknown.
The solution added 501 common labels to the 265 on each side.
I recomputed both complete prefixes by reducing each batch product
directly at every odd trace part, independently of the column XORs.
Time 1,042 gave −1 on the side with the prime and +1 on the other.

This rules out a universal exact decision using just this sign prefix,
batch size and endpoints. The examples differ in their interior
exponents. Other arithmetic on those exponents, the full residue R,
different sampling times and multiple subset queries can expose
additional information.

## How far does the single modulus scale?

The size of D has an exact summatory formula. With
\(M_o(x)=\sum_{j\le x,\ j\ \mathrm{odd}}\mu(j)\) and
\(b=\log_2\alpha\), it is
\[
 \log_2 D(K)=b\sum_{j=1}^K\varphi(2j)-\lfloor\log_2K\rfloor-2
 +\sum_{i=1}^K M_o(\lfloor K/i\rfloor)\log_2(1+\alpha^{-2i}).
\]
For an odd prime power \(q^e\), divisibility of \(T_n\) by \(q^e\)
is equivalent to \(\alpha^{2n}=-1\) in the quadratic ring modulo
\(q^e\). If it occurs, −1 is the unique involution of the cyclic
subgroup generated by \(\alpha\). Thus n runs through odd multiples
of a first index. Assign one factor q at that first index for each e.
Writing \(c_r=D(r)/D(r-1)\) with \(D(0)=1\) gives
\(d_n=\prod_{r\mid n,\ n/r\ \mathrm{odd}} c_r\).
Invert over the odd divisors and sum logs. The linear term in
\(\log_2 d_n\) contributes \(b\varphi(2n)\) after inversion, since
\(\sum_{j\mid n,\ j\ \mathrm{odd}}\mu(j)n/j=\varphi(2n)\).
The power-of-two removal contributes two at 1 and one at each higher
power of two. The last sum accounts for the reciprocal term in the trace.

The leading growth is \((4b/\pi^2)K^2\), about \(0.77003K^2\) bits,
from \(\sum_{j\ \mathrm{odd}}\mu(j)/j^2=8/\pi^2\).
For exact widths the replay groups equal floor quotients. The sum of
\(\varphi(2j)\) through K and \(M_o(K)\) have sums over odd quotient
arguments equal to \(K(K+1)/2\) and 1 respectively. The replay uses
160-bit interval arithmetic, bounding the correction tail past 64 by
\(K\,3^{-128}/(8\log 2)\). Direct LCMs agreed through K = 256.
An independent rational interval implementation confirmed both crossings.

| Bit budget | First K exceeding it | Bits at K−1 | Bits at K |
|---|---:|---:|---:|
| 16 GB decimal | 407,710 | 127,999,433,115 | 128,000,052,808 |
| Full archive product | 34,412,167 | 911,865,330,823,400 | 911,865,396,034,002 |

These crossings apply to one LCM storing all the indicated residues.
The calculation can process smaller windows separately. A direct
cycle still requires at least \(2^w\) terms on a hit. An ordinary
binary linear recurrence representing the full signal also needs
degree at least \(2^w\) because its denominator must support that pole.
Finding the pole from the arithmetic of the input without enumerating
the cycle remains the unresolved step. The [discovery projection](grid_census.md)
therefore retains its previous cost.

## Offline replay

Run in this directory with a C compiler, GMP and the cached Python packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_stream.py
~~~
