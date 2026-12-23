# Counting occupied rows on the actual bands

## Protocol before controls · December 21, 2026

The [translate bound](gfn_theta_line_reuse.md) only
controls duplicates before clipping. On the 1,562-band
binary construction test whether skipping empty boxes
or their exact duplicates could make enumeration affordable.
Use \(j=78025000,\ C=2^j,\ J=CV,\ L=2^{39000012}\).
For an x rectangle of width w and y height U predict
a total number of short points within
\(2^{-7500000}\varphi(J)\) of \(\varphi(J)wU/C\).
Use the upper wheel primes at exponent one, an elementary
fourth moment and dyadic completion. Prove the needed
complete-sum bound, including zero coefficients, common
divisor losses and the normalized interval convention.

Bound the tail of the number n of points in one row by
small differences of two successive points. Test
\(\Pr(n>r)\le16wU/(Cr^2)\) for uniform unit groups.
Require a lower bound on nonempty groups even after the
excess on long rows is removed. Then take a subrectangle
at \(x=1\) with \(L^2/8\le y<L^2/4\), enforcing actual
orientation and continuous lower and upper product bounds.
Try to include an extra five million dyadic places without
losing a positive lower bound. Charge the remaining
product checks and prohibit transferring this lower
bound to later accepted positions or to a scalar oracle.

On small controls compare the two counts by direct
rectangle inversion and lifted digits. Check a true
long row, a step with an even common factor, a failed
generalization to arbitrary nonuniform slopes and
a high-bit filter. Compare an exact additive-energy
calculation to literal tuples in small fields. Target
under .8 CPU seconds on one M4 thread. No physical
operands, GPU or cloud.

## Complete count without generating a physical input

Fix \(J=CV,\ C=2^j,\ j=78025000,\ h=127096404\)
in the [wider 39-million design](gfn_theta_line_dyadic.md#physical-support-and-annual-prices).
For even z from zero through 5,000,000 put
\(C'=2^{j+z/2},\ Q=JC2^z=(C')^2V\).
Take x in w consecutive positions and y in U
consecutive positions within the specified digit ranges.
The corresponding intervals I and B of actual integers
have lengths Jw and JU, because each includes all
low digits. Let \(P_z\) count pairs in this rectangle
whose product is one modulo Q. Multiples of J are
automatically excluded. At z equal to zero this
counts exactly the short points in the rectangle
over all d. Additional z impose genuine binary
places of the eventual product condition.

The following estimate is deterministic:
\[
 \left|\frac{P_z}{\varphi(J)}-\frac{wU}{C2^z}\right|
            <2^{-7576381+z/2}.                              \tag{1}
\]
The denominator counts the possible unit groups.
The proof uses only elementary complete sums.

### A supply of independent small prime moduli

Among the \(3957808-2063688=1894120\) odd primes
in the upper wheel band, at most two divide the
extra smooth padding. The two short factors in
the [padding construction](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
are each below \(2^{26}\). Each has room for at most
one upper prime and the rest of the padding uses five.
Let P be the product of the m upper primes occurring
to exponent one in V. Thus \(m\ge1894118\).
No distribution of the random start enters this count.

Write
\[
 K_q(a,b)=\sum_{x\bmod q,\,(x,q)=1}
               \exp(2\pi i(ax+b x^{-1})/q).
\]
At a prime p, orthogonality gives
\(\sum_{a,b}|K_p(a,b)|^4=p^2 E\), where E counts
ordered quadruples of units with equal pair sums
and equal pair inverse sums. When the common sum
is zero there are \((p-1)^2\) choices. Otherwise
the inverse sum determines the product, leaving
at most two orders of the same pair. Thus
\(E\le3(p-1)^2\). Any nonzero coefficient pair
has \(p-1\) distinct translates \((ta,b/t)\)
with identical K, as t runs through the units.
Consequently \(|K_p(a,b)|<2p^{3/4}<2^{-5}p\)
for these upper primes unless both coefficients
are zero modulo p.

At \((C')^2\) group the unit x by its residue u
modulo \(C'\). Summing over \(x=u+C'v\) vanishes
unless \(a u^2=b\bmod C'\), by the two-term
expansion of the inverse. There are at most
\(4\gcd(a,b,C')\) possible u. After removing the
common binary power the square equation either
has unit coefficients or has no solutions, with
the all-zero case covered by the trivial bound.
So the sum has size at most \(4C'\gcd(a,b,C')\).

CRT multiplies these bounds up to unit twists of
the arguments. Bound the remaining factor \(V/P\)
by its length. At a prime of P dividing both
arguments the lost factor \(2^5\) is less than p.
Combining gives
\[
 |K_Q(a,b)|\le 4J\,2^{z/2-5m}\gcd(a,b,C'P).
\]

### Completing the rectangle

Normalize interval Fourier coefficients by Q.
The constant coefficients give the main term
\(\varphi(Q)|I||B|/Q^2=\varphi(J)wU/(C2^z)\).
At a nonzero centered frequency r a normalized
interval coefficient has absolute value at most
\(1/(2|r|)\) by the geometric sum. For frequencies
divisible by d, excluding zero, these bounds sum
to at most \((1+\log Q)/d\), using natural log.

Majorize the gcd by the sum of the divisors common
to both frequencies and \(C'P\). For each d, the
two-nonzero terms and the two choices of single-zero
terms together cost at most
\((1+\log Q)^2+2(1+\log Q)\) after multiplying by d.
There are \(\tau(C'P)=(j+z/2+1)2^m<2^{27+m}\)
divisors. Here \(2+\log Q<2^{28}\), and the
[wheel product bound](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial)
gives \(4J/\varphi(J)<2^8\). The resulting error
per group is below \(2^{91+z/2-4m}\), proving (1)
including the axis contributions.

## From total points to occupied groups

Take z zero, a whole band and \(\mu=wU/C\).
Choose d uniformly among the units modulo J for
this counting argument. The [negative-square slope](gfn_theta_line_reuse.md#separating-the-two-coordinates)
is uniform over \(C/8\) values. Its intercept may
be arbitrarily dependent. If a clipped row has
\(n>r\) points, its consecutive step \((u,v)\)
satisfies
\[
 1\le u\le w/r,\quad 1\le |v|\le U/r,\quad
                      v=au\bmod C .
\]
The [one-row proof](gfn_theta_line_rays.md#one-row-of-the-short-congruence)
justifies equal spacing. Neither component vanishes
because the slope is a unit and the spans are below C.
For fixed u, \(g=(u,C)\) must divide v, giving
at most \(2U/(rg)\) possibilities. Each equation
allows at most g slopes, with combined probability
at most \(8g/C\). Hence
\[
 \Pr(n>r)\le16\mu/r^2,\qquad
 \mathbb E[(n-65)_+]\le16\mu/64=\mu/4 .
\]
This cannot be applied to a selected population of
slopes. For example, taking only \(y=9-x\bmod4096\)
on a square of side eight gives eight hits certainly
despite \(16\mu=1/4\).

There are 1,561 full bands with ratio \(2^{24970}\)
and a final band with ratio \(2^{21842}\).
For start s a power of two the height is \(L^2/s-1\).
The two slack exponents \(j-2\log_2L-b\) are 6 and
3,134 for the corresponding log ratios b. Thus
\(\mu>2^{-7}\) on every full band and
\(\mu>2^{-3135}\) on the last. In (1) the error
is below \(.001\mu\) in all cases. Since
\(n\le65[n>0]+(n-65)_+\), we have
\[
                       \Pr(n>0)>.01\mu .
\]
Every full band therefore has more than a \(2^{-14}\)
fraction of occupied groups. The [same-D collision
bound](gfn_theta_line_reuse.md#a-bound-on-every-possible-matching-translate)
costs at most \(2^{-28953565}\) of all groups. Even
after dropping all records with any such duplicate,
at least \(2^{-15}\) of the groups are occupied.
Each slope has only four possible D values. With
\(\varphi(J)>2^{h-5}\), this leaves **more than
\(2^{127096382}\) distinct occupied slope and intercept
pairs per full band**. This is a lower bound for
explicit enumeration of these pairs before the
higher binary checks.

## Actual orientation and another five million bits

Take \(x=1,\ L^2/8\le y<L^2/4\). Each d can have
at most one position here, since e is fixed and
y is unique modulo C. All these positions have
\(A<B\) and
\[
               J^2 L^2/8 < AB < J^2 L^2/2.
\]
The lower endpoint exceeds \(1+H\) and the upper
one is below \(1+HK\), since
\(2h+2\log_2L=332192808+24\) and
\(2^{23}(1+2^{-26})^2(1+2^{-30})^2<K\).
This handles the continuous product window for
every permitted start.

Here the main term per group is \(2^{-24979-z}\).
For \(z=5000000\) the error exponent in (1) is
5,076,381, leaving 51,402 bits of relative margin.
Even after the extra binary places **more than
\(2^{122071419}\) groups survive**. At zero extra
places the lower bound is \(2^{127071419}\).
No conclusion about the remaining binary places,
odd multiplier, actual k, coprimality, or final
parity follows. In particular a precision-doubling
root computation can jump past these intermediate
positions without listing them.

## Reproduction and scope

The [controls](gfn_theta_line_occupancy.py) found
energies 36, 90, 270 and 720 at 5, 7, 11 and 17.
They checked all unit groups in four boxes, covering
39 multi-hit rows with even step and two five-hit
rows. Independent direct rectangle inversion agreed
with clipped rows and product tests throughout.

| C | V | Groups | Short points | Two extra bits | Four extra bits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 35 | 3,072 | 603 | 155 | 48 |
| 512 | 7 | 1,536 | 345 | 88 | 22 |
| 1,024 | 11 | 5,120 | 970 | 218 | 50 |
| 4,096 | 5 | 8,192 | 56 | 21 | 1 |

The final box fixed \(x=1\). Independent hand review
confirmed the complete-sum constants and occupancy
argument at zero extra precision. The extension to
five million extra places uses the same argument
with the new dyadic square modulus.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_occupancy.py
~~~

Three M4 runs including endpoint and negative-control
refinements used .48 CPU / .52 elapsed seconds, peak
19,234,816 bytes. No cloud, GPU or target arithmetic.
Retire explicit listings at these stages. The
[physical budget](gfn_theta_line_dyadic.md#physical-support-and-annual-prices)
still requires all 25 answers within 13,561,951.903
seconds including extra setup after proof and replay.
No time saving. The next decisive question is the
parity after **all** the binary places at a fixed
start, including the missing odd-wheel condition.
