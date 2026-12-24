# Can known powers and small offsets shorten the base-three chain?

## Protocol before the extension

The pilot covered offsets through 32 on the even fourth-power grid.
Test all 256 nonzero signed offsets through **128** together. Use
$P=C^n+1$ with $n=2^{21}$ on the entire strip $2^{158}\le C<2^{159}$,
even $C$ coprime to three. This includes the
[production bases](gfn_discovery_parity_grid.md) $C=dS$. Also test the
[even fourth-power grid](gfn_family_four_even.md) with $C=4z^4$ on
$589412950000\le z\le640079089663$ and $3\nmid z$.

* Allow formal rational products, squaring and division with free
  sign, powers of the prime divisors of C, and every identity
  $P+j\equiv j\pmod P$ for $0<|j|\le128$. Seek an additive weight on
  rational monomials invariant under all these rewrites, with weight
  one on three. Bound product depth for expressing $3^E$, for any
  positive E, starting from individual primes or arbitrary nonzero
  integers of absolute value below P. Check bounded-height fractions
  too. Distinguish these formal rewrites from general modular circuits.
* For $j\ne-1$ bound the valuations of $P+j$ at every prime through
  256. Use moduli $p^k$ reaching at least 180 bits of precision on
  the full strip and 50 on the fourth powers. Test whether the
  complete small-prime part stays below $2^{11000}$ and the weight
  of every prime stays below 128 and 32, respectively. Require
  depth losses of at most seven and five levels from prime inputs,
  and at most 28 from full-sized integer or rational inputs, relative
  to $\lceil\log_2 E\rceil$.
* Compare a doubling-precision derivative lift to a separate direct
  power on principal units. Require identical full root lists at
  the final moduli and verify every lifted value by substitution.
  Retain a failure if even a single unit class in either interval
  survives at the prescribed cutoff. Verify the method exhaustively
  on small prime powers. One low-priority CPU thread, no full-size
  primality runs. Credit zero discovery savings from a lower bound.

## Result

Even with all 256 offset identities, free rotation by every prime
dividing the radix and free rational starting values of height below P,
the formal method can save **at most 27 rounds** of the binary
base-three loop. With only individual primes as starting values the
ceiling is **six rounds** on the full strip and **four rounds** on
the fourth-power interval. These bounds allow a factor of three or
its reciprocal fused into each binary operation.

For the [production proof](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold),
the main power is $3^E$ with $E=C^n/(2W)$, where W accounts for the
separate order checks. Its binary loop has at least 332,192,429 rounds.
The generous 27-round ceiling is below 0.00000813% of that minimum.
This is a bound on depth in the specified model. It gives no timing
credit and makes no assumption about the frequency of primes.

### Why the radix power alone cannot certify the candidate

For every such P, even a composite one, $C^n=-1\bmod P$.
The exact order is $2n$ since this is a power of two. On the
fourth powers $U=2z^2$ similarly has exact order $4n$ because
$U^{2n}=-1$. A check that only re-derives these identities from the
formula for P accepts all candidates. Moreover every prime dividing C
has Jacobi symbol $+1$ at P. For two use $P\equiv1\bmod8$ and for
odd primes use reciprocity and $P\equiv1\bmod C$. In contrast
$P\equiv5\bmod12$ implies $(3/P)=-1$. The production certificate
depends on computing the witness power and its additional order checks.

## Proof of the depth bound

Represent a nonzero rational quantity by its signed prime monomial.
Inputs are individual primes, or more generously any fraction $A/B$
with $0<|A|,|B|<P$. Require units for modular division. A level
may multiply or divide any two previously available quantities and
multiply that answer by $3^\epsilon$, $\epsilon\in\{-1,0,1\}$.
Allow unlimited parallelism, reuse and inversions. At any time one
may change signs, multiply by arbitrary powers of primes dividing C
and apply the multiplicative identities $(P+j)/j\equiv1\bmod P$
in either direction with any integral multiplicity. The factors of C
are a deliberate relaxation of the work charge. The target is a
formal expression for $3^E$ modulo the listed relations.

### A separate set of large primes for every offset

Temporarily omit $j=-1$, since $P-1=C^n$ is already free. The
[valuation check](gfn_discovery_offset_depth.py) below shows that
the part of $P+j$ supported on primes at most 256 is below $2^{11000}$.
Write $R_j$ for the remaining part. Since $P+j>2^{158n-1}$,

$$
\log_2 R_j>158n-11001=331339015.
$$

The primes dividing $R_j$ are disjoint across offsets. A common
prime would divide a nonzero difference at most 256. They are
coprime to C since $\gcd(P+j,C)=\gcd(1+j,C)$ and $0<|1+j|\le129$.
They also exceed every $|j|$. The proof uses existence only.

For each of these primes q put $h_q=\lfloor\log_2 q\rfloor$.
Use $v_q$ for the ordinary additive valuation on nonzero rationals,
ignoring signs. Define

$$
H_j=\sum_{q\mid R_j}v_q(R_j)h_q,\qquad
\delta_j=v_3(P+j)-v_3(j),\qquad
L(x)=v_3(x)-\sum_j\frac{\delta_j}{H_j}
                      \sum_{q\mid R_j}h_q v_q(x).
$$

The disjointness gives $L(P+j)=v_3(P+j)-\delta_j=L(j)$.
Every prime of C has weight zero because $3\nmid C$. This also
handles $j=-1$. Thus all free moves preserve L, and $L(3)=1$.
Multiplication adds weights and division subtracts them.

### Starting weights and charged depth

The interval checks give $v_3(P+j)\le113$ on the full strip
and at most 31 for the fourth powers. As $v_3(j)\le4$ and
$h_q\le H_j$, each prime input has absolute weight at most
113 or 31 respectively. To cover large starting values, use
$h_q\ge(8/9)\log_2 q$ for $q>256$, hence
$H_j>(8/9)(158n-11001)$. Each positive integer $a<P$ satisfies
$\sum_j\sum_{q\mid R_j} h_q v_q(a)\le\log_2 a<159n$.
Using even the looser bound $|\delta_j|\le127$, the contribution
of both weighted tails of $A/B$ is less than

$$
\frac{2\cdot127\cdot159n\cdot9}{8(158n-11001)}<288.
$$

The remaining term $|v_3(A)-v_3(B)|$ is at most the larger
valuation, below $2\cdot159n/3$ by $3^2>2^3$. Thus even a
fraction supplied at zero depth has $|L(A/B)|<222298400$.

If $M_d$ bounds the maximum absolute weight at depth d, the
fused rule allows $M_{d+1}=2M_d+1$. At the target,
$E+1\le 2^d(M_0+1)$. Use $M_0+1\le2^b$ with $b=7,5,28$
respectively. Since E is a positive integer,

$$
d\ge\lceil\log_2(E+1)\rceil-b=\lfloor\log_2 E\rfloor+1-b.
$$

The binary loop starts at three and uses $\lfloor\log_2 E\rfloor$
fused rounds. This proves the stated ceilings. Sparsity may still
affect how often a round needs its extra multiplication.

The 27-round ceiling is sharp when arbitrary integer starts are
free. For $E=2^h$ and $h\ge27$, start with the exact integer
$3^{2^{27}}<2^{2^{28}}<P$ and square $h-27$ times. For any
$h=\lfloor\log_2 E\rfloor\ge26$, the leading 27 bits of E form an
integer $a<2^{27}$. Starting with $3^a$ and reading the remaining
bits removes 26 rounds. Neither construction uses an offset.
Producing, storing and importing such a large starting value would
need to be charged in a real implementation.

The weight is defined on formal monomials. It need not survive
an arbitrary numerical reduction modulo P, an additive identity,
a different witness, or a test that only recognizes a set of
residues. Applying the result to one of those operations would
require an additional proof. The argument applies to primes and
composites alike. Using Fermat's congruence to simplify E before
establishing primality would risk a circular certificate.

## Interval checks

For $j\ne-1$ write $P+j=A x^D+1+j$ with $(x,A,D)=(C,1,2^{21})$
or $(z,2^{2^{22}},2^{23})$. If $p\mid2C$, the positive valuation
of $C^n$ is at least n, so $v_p(P+j)=v_p(1+j)\le7$. This uses
the even-radix restriction at two. For odd p and a unit x, the
derivative $D A x^{D-1}$ is invertible. For each odd prime through
256 choose the least k with $p^k\ge2^{180}$ on the full strip or
$p^k\ge2^{50}$ for the fourth powers. Check every possible unit
root modulo $p^k$ by two constructions.

* Enumerate initial roots modulo p for each j. At successive
  moduli $p^r$ doubling the precision up to k, use the Newton
  correction $x\gets x(1-(V+1+j)/(DV))$, $V=C^n$ evaluated
  modulo the new precision.
* Independently start with each unit residue r modulo p, enumerate
  matching offsets by progression and set $u=-(1+j)/(A r^D)$
  modulo $p^k$. Then $u\equiv1\bmod p$. The group of principal
  units has order $p^{k-1}$, so $r u^{D^{-1}\bmod p^{k-1}}$
  is the unique lift reducing to r.

Both constructions produced the same complete lists. Each root
passed direct substitution. For a root x and interval $[a,b]$,
the first possible integer was $a+((x-a)\bmod p^k)>b$ in
every case. Thus $v_p(P+j)\le k-1$ everywhere on the strip,
including nonunits since $p^{k-1}>129$. The product
$2^7\prod_{3\le p\le256}p^{k_p-1}$ over odd primes gives the
simultaneous small-part bound for each offset.

| Parameter | Unit roots over 255 offsets and 53 primes | Largest modulus bits | Small part below | Maximum allowed $v_3$ |
| --- | ---: | ---: | ---: | ---: |
| Full C strip | 13,246 | 188 | $2^{9380}$ | 113 |
| Fourth-power z interval | 13,246 | 57 | $2^{2502}$ | 31 |

The script also compared both algorithms with direct enumeration
of 7,968 unit rows at exponents two and three for the primes
3, 5, 7, 11 and 13 across both parameterizations. These are
exhaustive small checks and exact interval bounds.

## Reproduction

Run from the research directory with Python 3. The script
uses the standard library and the project's fixed radix endpoints.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_offset_depth.py
~~~

The root records use ASCII decimal p, k, j and x separated by one
space and terminated by a newline, in increasing p, j and x order.
Their SHA-256 digests in table order are

~~~text
5a53082c6c44f094b08edb507ac9321562e56a699f9acff1c416ab33062a2719
3fc6a7394d4b91bc7b724408fe82d04ef37f5726bf83cbe2c9c3db9f71521cbc
~~~

The protocol prefix through the sentence on discovery savings,
including its trailing newline, had SHA-256
4c6ad3745180b104ca90dced6e0d6924e3ebc7476f5f2b02057ddb9e3fb7ecbb.
One low-priority M4 thread took 1.27 CPU seconds and 1.30 elapsed
seconds, peak resident memory 22,364,160 bytes. The earlier ±32
pilot and development are extra. GPU and cloud usage were zero.
