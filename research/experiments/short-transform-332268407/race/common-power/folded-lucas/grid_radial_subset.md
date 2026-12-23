# A single 512-bit factor detects whole batches

Choose one prime factor r of the [216,697-factor step q](grid_radial_seed.md).
For fresh completions of the recorded screen residues, the following
shared-power test returns the prime products of all 62 batches and
supplies full-order witnesses for their primes with failure probability
below \(2^{-458}\). This bound holds even conditional on the saved
step and screen. The probability that a prime is present is a separate
question. Every returned candidate goes through a deterministic proof.

On 16 labels built from two of the saved factors, the signed batch
calculation took 17.19 ms and separate tests took 3.64 ms. The batch
calculation still needs a large modular power. Its residue can save
**258,370,859 modular products** in the subsequent certificate.
[Arithmetic and timed replay](grid_radial_subset.py)

## Signed products

In a batch, let \(P\) be the product of any of its surviving labels
\(n_a=1+2qka\), where \(a\mid W=\operatorname{lcm}(1,\ldots,70)\).
The integer base b is the **next batch’s k**, wrapping from batch
62 to batch 1. It is positive and below every label. Evaluate
\[
 v=b^{kW}\bmod P,\qquad x=v^{q/r}\bmod P,\qquad y=x^r\bmod P,
 \qquad G_\epsilon=\frac{\gcd(P,y-\epsilon)}{\gcd(P,x-\epsilon)}
 \quad(\epsilon=\pm1).
\]
The denominators divide the numerators since r is odd. As P is odd,
the product of these two quotients equals
\[
 G=G_+G_-=\frac{\gcd(P,x^{2r}-1)}{\gcd(P,x^2-1)}.
\]
The unsigned variant powers directly to \(x^2\). Either way a label
is selected when \(n_a\mid G\).

For a prime label p, \(y^2=1\bmod p\) by Fermat. Its sign is
\((b/p)^{W/a}\), using the Legendre symbol. It survives in that
sign’s quotient unless \(x^2=1\bmod p\), equivalently
\(b^{(p-1)/r}=1\bmod p\) since \(r\nmid W/a\).
A prime label cannot divide another label in the batch. A shared
divisor would divide the difference of their scales, since the
labels are coprime to \(2qk\).

For any prime power \(\ell^e\) dividing a composite label,
\(\ell\ne r\). If \(\ell\ne1\bmod r\), raising to r is an
automorphism of the units modulo every \(\ell^j\) for \(1\le j\le e\)
and fixes both signs. A nonunit maps to neither sign. Thus this
prime power cancels in both quotients, even at higher multiplicity
in P. We bound the chance of any exception below.

## A base-free trace

Let \(T_r(P)\) count fixed points of
\(z\mapsto z+z^r-1\bmod P\). If t distinct prime divisors of P are
one modulo r, then
\[
 T_r(P)=\#\{z\bmod P:z^r=1\}=r^t .
\]
Indeed each local unit group at an odd prime power is cyclic and
r is coprime to P. Apply the Chinese remainder theorem, taking
\(T_r(1)=1\). The trace is zero modulo r exactly when a contributing
divisor exists. Outside the composite exception this answers whether
any label is prime, including on subsets or the union of batches.
A whole-list test followed by bisection needs at most 27 such
answers for 57,074,844 positions. Computing the trace by literal
enumeration already loses on the small controls.

## Conditioning on the saved screen

Use \(N=332192810,\ H=2^{N+44},\ F=216697,\ u=512F\), so
\(q<2^u\). Let \(P_0\) be the product of primes through 65,536 and
\(M=P_0/2<2^{94026}\). The [recorded draws](grid_radial_seed.md#distribution-of-the-product)
fix \(2qk\bmod P_0\), or equivalently \(k\bmod M\), independently
in each batch. In the shortened sampling interval, the remaining
progression has length L divisible by q before conditioning on
\(\gcd(k,q)=1\). In fact
\[
 L\ \ge\ \frac{255\lceil 2^N/(2q)\rceil-qP_0}{M}
       >2^{N-u+6-94026}=2^{221149926}.
\]
Unit conditioning increases any upper bound by at most
\(c=q/\varphi(q)\le(1-F/2^{511})^{-1}\).

**Composite exception.** If a composite label has a prime divisor
one modulo r, its cofactor also equals one modulo r. The smaller
factor is some \(d=1+jr\le\sqrt H,\ j\ge1\). A surviving label is
coprime to \(2qaM\), so d must be too. At fixed d the divisibility
condition takes one progression class modulo d, with probability
at most \(1/d+1/L\) before conditioning. Summing even over composite
d gives the per-position bound
\[
 c\left(\frac{1+\log\sqrt H}{r}+\frac{\sqrt H}{rL}\right).
\]

**Witness exception.** For a prime label p in one batch, the next
multiplier b is independent given q and the screen. For any prime
\(s\mid q\), the elements with \(b^{(p-1)/s}=1\bmod p\) form the
index-s subgroup. The probability of membership is at most
\[
 c\left(\frac1s+\frac{\sqrt p(1+\log p)}{L}\right).
\]
To see this, average the s powers of a character of order s.
The trivial term supplies \(1/s\). For each nontrivial term,
the progression step M is invertible modulo p, so a change of
variables gives a consecutive character sum up to a unit factor.
By finite Fourier inversion the nonzero frequencies of the character
have magnitude \(\sqrt p\) by the Gauss sum identity. The interval
at frequencies \(\pm j\), \(1\le j\le(p-1)/2\), contributes at most
\(p/(2j)\) per frequency by the geometric sum formula. Dividing by p
and summing yields the stated bound. The argument uses each pair
of neighboring draws separately.

Across 57,074,844 positions the composite bound is below \(2^{-458}\).
Across all F witness factors at every position the second bound is
below \(2^{-467}\). Their **sum** is below \(2^{-458}\), as checked
with rational upper bounds in the replay. No independence between
positions is required.

## Reusing the intermediate residue

For a proposed label n supply \(w=v^2\bmod n\). At a prime p its
order divides q and is exactly q unless one of the witness exceptions
occurs. The verifier takes w directly, checks \(w^q=1\), checks the
gcd of the product of \(w^{q/s}-1\) for \(s\mid q\) prime, and applies
the cubic discriminant test with \(1<n<q^3\) and \(q\mid n-1\).

For the [four-way six-bit schedule](grid_radial_order_tree.md), starting
with v replaces the initial 221,460,687-bit exponent by one square.
The remaining bound is \(1510882765-258370860+1=1252511906\)
modular products. The detector has already paid for computing v.
Across the 11,220,215 survivors, one dense P-residue per batch would
average over 7.51 decimal TB. The trace and detector both leave the
cost of searching this list unresolved.

## Scaled controls

* Twelve subsets checked the literal trace against independent
  local counts. A separate product \(121\cdot451\) checked a repeated
  factor. With \(q=15,r=5,k=1,W=4\), the composite 121 contributed
  a factor 11 at base 2. The prime 31 was missed at base 5.
* At \(q=35,r=7\), the progression \(k=3+3j,\ 0\le j<35\)
  has 24 allowed draws. Crossing all 24 with all 24 allowed bases
  and four scales gave 2,304 checks, 266 composite contributions
  and 144 prime misses. The signed and unsigned products agreed
  throughout. At \(P=71\cdot141\) the literal trace took 0.779 ms
  on average and the signed calculation took 0.00090 ms.
* For the [leading pair](grid_radial_seed.md) \(q=859\cdot919\),
  use \(k=18,\ldots,79\) cyclically and \(a=1,\ldots,12\).
  For the larger control the first two [saved factors](grid_radial_seed.cert)
  have their seed primality and chains checked again. Use
  \(k=116,117\) cyclically and \(a=1,\ldots,8\). The one hit at
  \(k=116,a=1\) has 1,031 bits. These examples use chosen multipliers.
  Full order witnesses verified every prime appearance, and the other
  labels all failed a separate base-two Fermat test.

| Label appearances | Maximum P bits | Positive, negative hits | Signed ms | Unsigned ms | Separate ms |
|---:|---:|---:|---:|---:|---:|
| 744 | 352 | 113, 5 | 0.428 | 0.309 | 0.273 |
| 16 | 8,263 | 1, 0 | 17.187 | 16.892 | 3.636 |

The table gives median CPU milliseconds over five runs of all rows.
It includes label extraction and the batch products where used.
The separate method applies the single-r test at each label.
Label construction and independent proof checks are outside the timings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_subset.py
~~~
