# Two powers on the affine line

The [38-query search](grid_affine_support.md) can sum a different
bit while keeping the **57.12%** success bound on fresh random lines.
Two base-three powers and a tree of alternating positions give all
the bits on one line. Both powers can share a single squaring stream.
The direct product implementation still needs over **174 TB per
residue**. Writing one such residue for each streamed squaring takes
over **5,733 device-years** at 320 GB/s.

A specially aligned line needs just one common power with a
**435,593,392-bit exponent**. Every alignment in the odd-multiple
model below needs at least 432,101,637 bits. This special draw
changes the sampling distribution. Its prime odds are unknown.
[Arithmetic, interval bounds and reduced examples](grid_affine_power_share.py)

## A replacement bit for the same locator

Let \(X=2^N,\ N=332192810,\ m=256,\ L=2^{22}\) and keep q,
\(W=9699690,\ K,\ D,\ A,\ B\) from the affine construction.
With \(\rho=W/6,\ H=q\rho,\ S=3mH\) the labels are
\[
 n_i=1+m e_i,\qquad e_i=H(a+b i),\quad
 a=c_0+3A,\quad b=3B,\quad c_0=(mH)^{-1}\bmod3\in\{1,2\}.
\]
Indeed the original offset coefficient is a multiple of every
prime dividing \(\rho\). The one remaining condition is \(n_i=2\bmod3\).

For each i allow any positive odd multiple \(f_i\) of \(e_i\).
Use the bit
\[
                    [3^{128 f_i}=-1\bmod n_i].
\]
Every prime passes by quadratic reciprocity because \(n_i=5\bmod12\).
Every passing position has the required root \(x=3^{f_i}\bmod n_i\).
Consequently this subset contains all primes and only positions
admitting a root. On any line with 1 to 126 primes and zero
composite marks the sum is still nonzero modulo 127. The earlier
[probability calculation](grid_affine_support.md#from-one-line-to-a-selected-label)
therefore applies on the original draws. At most 16 line sums and
22 binary splits select a candidate, followed by the independent
[order certificate](grid_radial_order_tree.md#certificate).
This substitution can drop marked composites. Finding the actual
root-count sums would require more information.

## Two shared powers on any draw

Take \(f_i=e_i,\ P=\prod_i n_i\) and compute
\[
       U=3^{128Ha}\bmod P,\qquad V=3^{128Hb}\bmod P.
\]
The target at i is \(UV^i\bmod n_i\). At every node send
\((U,V^2)\) to the even-indexed child and \((UV,V^2)\) to the odd
child, reducing modulo the product of the child labels. This follows
from substituting \(2j\) and \(2j+1\). The recursion works with shared
divisors too. At the leaves compare against minus one. Subsequent
subset queries use the stored bits.

Both initial powers can use the [shared radix buckets](grid_radial_order_tree.md#one-stream-for-several-powers).
The two exponents have at most \(N+1,N-39\) bits since \(n_0<3X\)
and \(SB/2<X/2^{40}\). The slot count covers only bucket storage.
Each full product residue has at least \(LN\) bits.

| Digit bits | Bucket slots | Squarings | Other products, upper |
|---:|---:|---:|---:|
| 4 | 30 | 332,192,808 | 166,096,422 |
| 8 | 510 | 332,192,808 | 83,048,705 |
| 20 | 2,097,150 | 332,192,800 | 35,316,426 |

The write estimate above uses the four-bit schedule and one full
external write per squaring. Extra products, input reads, setup and
the tree are additional. The estimate pertains to this implementation.

## The cost of one common exponent on the original draws

Set \(g=\gcd(a,b)=\gcd(a,B),\ u=a/g,\ v=b/g,\ t_i=u+vi\).
For a common exponent E to be an odd multiple of every \(e_i\),
their two-adic valuations must coincide. This is equivalent to v
even, with u odd. Then the smallest E is \(Hg\Lambda\) where
\(\Lambda=\operatorname{lcm}_i t_i\). With differing valuations,
partition by valuation and use the LCM in each part. The product
of all the part exponents is still divisible by \(Hg\Lambda\).

For any prime power \(p^j\), when \(p\nmid v\), one index class
modulo \(p^j\) makes \(p^j\mid t_i\). If \(p\mid v\), there is none.
The multiplicity beyond the first at this level is therefore at most
\(\lfloor(L-1)/p^j\rfloor\). Summing over levels proves
\[
       \prod_i t_i/\Lambda\mid (L-1)!,
       \qquad (L-1)!\le (L/2)^{L-1}=2^{21(L-1)}.
\]
The second inequality is arithmetic mean versus geometric mean.

For \(d\le D\) coprime to three, independence gives
\(\Pr(d\mid g)\le(1/d+1/K)/d\le(1+2^{-40})/d^2\).
The other d have probability zero. Over all 16 lines the probability
of any \(g\ge2^{64}\) is below
\(16(1+2^{-40})/(2^{64}-1)<2^{-59}\). Outside this event,
\(2^{110732187}<H<2^{110948885}\) gives
\[
  2^{221243853}<t_i<2^{221460617},\qquad
  \log_2\Lambda>927963889532949,\quad
  \log_2(Hg\Lambda)>927964000265136.
\]
These are exponent sizes. The integer base-three power itself would
be much larger.

**Multiplicative corrections.** Suppose one reusable power \(3^E\)
with \(E<2^N\) is followed by separate positive exponents \(d_i\)
so that \(E d_i\) is an odd multiple of \(e_i\). Then \(Hg\Lambda\)
divides \(E\prod_i d_i\). Hence
\[
 \frac1L\sum_i\log_2 d_i
 \ge\frac1L\sum_i\log_2 t_i
      -\frac{21(L-1)+N-110732187}{L}
 >\frac1L\sum_i\log_2 t_i-74.
\]
The simple choice \(E=Hg,\ d_i=t_i\) is within 74 bits per position
of the best average correction log in this model.

**Polynomial shifts.** Let a polynomial f of degree d take positive
integer values below \(2^N\) at the L positions, each an odd multiple
of \(e_i\). For \(d\le4190196\), it must have factor \(u+vZ\).
Indeed \(d!f\) has integer coefficients by consecutive-point
interpolation. Thus
\[
 C=d!v^d f(-u/v)=
 \sum_{i=0}^d(-1)^i\binom di f(i)
             \prod_{\substack{0\le j\le d\\j\ne i}}t_j
\]
is divisible by every \(t_i\), including \(i>d\) by substituting
\(-u\equiv vi\bmod t_i\) in the homogenized polynomial.
But \(|C|<2^{N+221460618d}<\Lambda\), forcing \(C=0\).
For \(d\le32768\) the quotient \(f(Z)/(Hg(u+vZ))\) must be constant.
It takes only 128 possible odd values between 1 and 255 since
\(e_i>2^{N-8}\). A nonconstant polynomial of degree at most \(d-1\)
would cover at most \(128(d-1)<L\) points. This includes all
affine exponent shifts in the stated range. These arguments use
the sufficient odd-multiple requirement. A method exploiting the
actual order of the chosen base has a different condition.

## Choosing the best reduced slope for an aligned line

On a legal aligned draw v is a positive multiple of six.
Since \(B\le K/2^{40}\), \(u/v=a/(3B)>2^{40}\).
Put \(z_0=6\cdot2^{40}\). The factorial loss now omits two and
three. In base-two logarithms the maximum loss is
\[
 T=\sum_{p>3}\sum_{p^j<L}\lfloor(L-1)/p^j\rfloor\log_2 p
   <78705401.147 .
\]
Thus
\(\log_2 E>N-8+(L-1)\log_2 z_0-T>432101636.825\).
For \(v\ge12\) this increases by at least \(L-1\) to over
436,295,939 bits in binary logarithm.

For the construction set \(z=z_0+1\). Take the largest g at most
\(D/2\) with \(g=c_0\bmod3\), and set
\[
                  B=2g,\qquad A=(gz-c_0)/3.
\]
As \(K/2^{41}-3<g\le K/2^{41}\) and \(D>2^{221243867}\),
we have \(K\le A<2K\). The selected \(t_i=z+6i\) are all odd,
and \(z\) is coprime to six, so the reduced slope is six.

To obtain the exact loss, at each power \(p^j<L\) of a prime
greater than three take \(s=-z/6\bmod p^j\) in the least
nonnegative range. Replace the floor in T by
\(\lfloor(L-1-s)/p^j\rfloor\). This counts precisely the repeats.
The result is between 75,213,658.11856 and 75,213,658.11857.
Also \(|\log_2(Hg)-(N-8-\log_2 z_0)|<2^{-100}\) by the same
bounds on g and \(K=\lceil X/S\rceil\).
For the log product of the \(t_i\) use
\(x-x^2/2\le\log(1+x)\le x\) with \(x=6i/z\).
The replay encloses \(\log_2 E\) between 435,593,391.39463 and
435,593,391.39466. Consequently every minimizing aligned line has
reduced slope six. One full-residue write per binary squaring on this
constructed line takes over 7,517 device-years under the model above.

## Reduced checks

The replay used wheel six and eight positions per line. A random
control used \(q=2357,\ X=2^{31}\). For the alignment it used every
prime q from 65,537 through 67,000, \(X=2^{46}\), and shrink factor
four. Both screens agreed with FLINT primality on these examples.
At every position the two-power tree agreed with direct Euler
powering. The selected positions also passed a separate order check.

| Sample | Positions | Primes | Actual support marks | Two-power hits | Odd-multiple hits |
|---|---:|---:|---:|---:|---:|
| 256 random lines | 2,048 | 332 | 337 | 332 | 332 |
| 133 aligned lines | 1,064 | 102 | 102 | 102 | 102 |

The exact loss formula also matched the explicit small LCM.
There were 560 interpolation checks including schedules with a
nonzero offset. The combined run took 0.412 low-priority single-thread
CPU seconds after imports. Full-size work used only the exponent
bounds and prime powers below L.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_power_share.py
~~~
