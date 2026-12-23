# A fixed base-two screen on the certified-step grid

For any certified step q of the [flat progression](grid_reciprocal_flat.md),
one base-two Euler test per position retains every prime. Across **all
250 million raw positions** of a fresh sampler draw, the probability
of even one composite passing is **below \(2^{-438}\)**. This applies
to the direct test and to the common 64-bit multiplier version taken
separately. The bound averages over the random shifts with q fixed.
The [full order certificate](grid_radial_order_tree.md) still proves
each nominated prime. [Executable checks](grid_sphere_liftorder.py)

The screen avoids the initial random base, factor-order test and gcd.
At full size a standalone test still takes about 332 million squarings.
Even the read and write traffic of screening a complete 957-row prefix
would take over 13,072 T4-years under the dense model below.

## Direct and shared tests

Take \(N=332192810,\ X=2^N,\ H=2^{N+44}\). The step q is the product
of \(K=216697\) distinct certified 512-bit primes. The primorial W
satisfies \(W>2^{221243946}\). Each label has the form
\[
    X<n=1+qh<H,\qquad h=c+Wd,\qquad 1\le d\le5000 .
\]
There are at most 50,000 proposed rows. For an odd label require
\[
           2^{v(n-1)/2}=(-1)^{(n^2-1)/8}\bmod n .                 \tag{1}
\]
The standalone test uses \(v=1\). Any fixed positive odd \(v<2^{64}\)
works. Every odd prime passes by quadratic reciprocity and Euler's
criterion. Squaring (1) gives the necessary Fermat condition
\(2^{v(n-1)}=1\bmod n\). The error proof below even covers this
weaker condition.

For the shared test take the sampler's 64-bit prime v, with
\(vc=z+t+\ell W\), common z, offset \(0\le t<v\) and
\(-1\le\ell\le v-1\). An accepted row has even c, so z and t have
the same parity. On any common multiple of the chosen labels form
\[
        U=2^q,\qquad A=U^{\lfloor z/2\rfloor},\qquad B=U^{W/2}.
\]
The test residue on each position is
\[
          A U^{\lceil t/2\rceil} B^{vd+\ell}\bmod n .
\]
The correction exponents use at most 64 and 77 bits respectively.
This version shares the large powers. The cost of a modular operation
increases with the common modulus.

## Uniform error bound for a fresh draw

Condition on q, the sampler denominator and every offset. Before
checking acceptance, a uniform z modulo W makes each individual c
uniform modulo W. Thus h is uniform in an interval of W integers.
Each residue class modulo m has probability at most \(1/m+1/W\).
We count all raw positions, so neither the acceptance rule nor
dependence between rows requires an independence assumption.

Put
\[
 S=\sqrt H=2^{166096427},\quad B_0=2^{22},\quad
 D=2^{B_0},\quad J=2^{576},\quad L=1+\log S .
\]
Consider a composite passing the Fermat condition. First suppose it
has a divisor \(D\le b\le S\), and write \(r=\operatorname{ord}_b(2)\).
Then \(r\mid vqh\). There are three possibilities.

**Shared order.** If a factor f of q divides r, then
\(f\mid\varphi(b)\). Since \((q,n)=1\), some prime \(p\mid b\)
has \(p=1\bmod f\). For every such p, divisibility of n gives one
residue of h modulo p. Summing even over all \(1+if\le S,\ i\ge1\)
that are coprime to q and then over f gives the upper bound
\[
               E_1=K(L+S/W)2^{-511}.
\]

**Large order.** Otherwise \(r\mid vh\). For \(r\ge J\), put
\(u=r/\gcd(r,v)\ge2^{512}\). We need both \(u\mid h\) and
\(qh=-1\bmod b\). This is impossible if \((u,b)>1\) and otherwise
gives one class modulo bu. The sum of \(1/(bu)\) over all possible
b is at most \(E_2=L2^{-512}\).

**Small order.** When \(r<J\) we have \(b\mid 2^r-1\). It suffices
to bound the contribution of \(1/b\) from all such divisors. Put
\(\sigma=127/128\). For each r,
\[
 \sum_{\substack{b\ge D\\ b\mid 2^r-1}}\frac1b
 \le 2^{-B_0/128}
      \prod_{p\mid 2^r-1}(1-p^{-\sigma})^{-1}.
\]
All primes in the product are odd, and there are fewer than \(J\)
of them since \(2^r-1<2^J\). The natural logarithm of the product
is at most
\[
   2\sum_{m=2}^{J}m^{-\sigma}
     \le 256(J^{1/128}-1)<8000\log 2 .
\]
This uses \(-\log(1-u)\le2u\) for \(0\le u\le1/2\) and an integral
bound. Summing over r gives \(E_3=2^{576+8000-B_0/128}\).
For both the large and small order cases together the interval
rounding contribution is at most \(S/W\), charged once per b.

**No divisor in the interval.** If every prime factor were at most S,
all would be below D. Multiplying them until first crossing D gives
a divisor in \([D,D^2)\), and \(D^2<S\). Hence \(n=ap\) with p prime
above S and \(1<a<D\). Reducing the Fermat exponent modulo \(p-1\)
shows \(p\mid 2^{v(a-1)}-1\). For each a there are fewer than va
possible primes p by bit length. Thus fewer than \(2^{64}D^2\)
integers n arise, each covering at most one h. This contributes
\(E_4=2^{64}D^2/W\).

Putting the four cases together, the probability of any false hit is
at most
\[
  250000000\, (E_1+E_2+E_3+S/W+E_4)<2^{-438.5986}.
\]
The estimate concerns composites passing the test on the specified
draw. The chance that the sampler contains a prime is governed by the
separate [row probability calculation](grid_reciprocal_flat.md).

## Checks and cost

For the 480 admissible shifts with \(q=29\cdot31,\ W=2310\) and four
columns, the old single-factor test at base two and \(v=13\) returned
606 primes and the composite 2,184,571. The ordinary base-two Fermat
test retained that same composite. Both versions of (1) returned
**all 626 primes and no composites** among 1,920 labels. Five-run
median CPU times for the previous one-factor test and standalone (1)
were 1.353 and 1.104 ms using Python modular powering.

For \(q=7,\ 4096<n<500000,\ H=2^{24},\ D=J=64\), the replay classified
all 50 base-two Fermat pseudoprimes of the progression using the
smallest available b. There were 21 shared, three large and 25 small
orders and one example outside the interval. The first examples
were 5,461, 91,001, 4,369 and 233,017 respectively.

For the standalone screen parse \((n-1)/2\) in 16-bit digits.
Initialize the residue to two raised to the leading digit. For each
following digit e, square 16 times modulo n, then shift left by e.
The next square reduces this value, at most 65,535 extra bits wide.
Reduce once at the end. This gives at most **332,192,848 modular
squares and 20,762,053 shifts**, with no full mixed products. The
replay checks block boundaries against independent modular powers.

Writing and reading a dense \(\lceil N/8\rceil\)-byte residue at each
of at least \(16\lfloor(N-1)/16\rfloor\) squarings on every one of
4,785,000 positions takes 13,072.19 years at 320 GB/s and 365.25 days
per year. This model charges only the dense residue transfers in one
complete standalone pass. Early stopping and compact representations
have different traffic costs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftorder.py
~~~
