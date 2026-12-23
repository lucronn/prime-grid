# Distinct candidates with an order-256 root and a compatible cube root

Four injective generators each produced a 100,000,001-digit candidate
surviving trial division through \(2^{28}\). Extending the screen to
\(2^{33}\) proved the order-1,536 example composite. Primality remains
open for the other three.
Every generated label has an explicit order-256 root, a compatible
primitive cube root, and a deterministic primality test with base seven.
Increasing the prescribed order to 6,144 still leaves **14 uniform
survivor guesses below 5.381%**. Even free screening through \(2^{575}\)
leaves those guesses short of 50% in all four families.

[Construction, finite bounds and replay](grid_affine_norm_chain.py) ·
[Earlier checkpoint](grid_affine_norm_witness.md) ·
[Full-size square checks](grid_affine_norm_transform.md)

| Order m | Screen primes through \(2^{28}\) | Draws to example | u modulo 1,000,000,007 | Prime rate below | Guesses for 50%, at least |
|---:|---:|---:|---:|---:|---:|
| 768 | 57,073 | 3 | 694997396 | 1/3,176 | 2,202 |
| 1,536 | 28,543 | 1 | 121678416 | 1/1,472 | 1,021 |
| 3,072 | 14,277 | 1 | 523728795 | 1/642 | 446 |
| 6,144 | 7,159 | 12 | 924392068 | 1/253 | 176 |

The last two columns are one-sided bounds for uniform draws within
each screened polynomial image. Higher degrees leave shorter sampling
intervals and weaken the sieve bound. The table gives no ranking of
the actual yields.

## One label per input

Let \(N=332192810,\ D=m/3,\ t=D/2,\ w=\lfloor N/D\rfloor\),
\(f=\lfloor w/3\rfloor-2,\ s=w-f\). Use the constants below.

| D | f | s | l | r | Split primes through \(2^{33}\) |
|---:|---:|---:|---:|---:|---:|
| 256 | 432540 | 865088 | 4590 | 4609 | 1,536,717 |
| 512 | 216269 | 432545 | 4336 | 4344 | 768,251 |
| 1,024 | 108133 | 216274 | 4215 | 4218 | 383,871 |
| 2,048 | 54065 | 108138 | 5876 | 5878 | 192,160 |

Choose u uniformly among odd integers in
\([l2^{f-12},r2^{f-12})\) with \(a=2^s u=2\bmod7\).
These form one progression of step 14 with \(J>2^{f-16}\) choices.
Set
\[
 y=a^t,\qquad n=y^2-y+1=\Phi_m(a).
\]
This is the norm of \(y+\omega\) with \(\omega^2+\omega+1=0\).
Equivalently it is the cyclotomic norm of \(a-\zeta_m\), where
\(\zeta_m\) is a primitive mth root of unity. The map is strictly
increasing. The replay checks
\(l^D>2^{12D+N-Dw}\) and \(r^D<3\cdot2^{12D+N-Dw}\).
Thus \(2^N<n<3\cdot2^N\), since the lower mantissa gap contributes
at least \(2^{D(w-12)}>a^t\). Interval logs verify the digit count.

Every prime divisor p is odd and different from three, since y is
zero or one modulo three. The relation \(y^3=-1\bmod n\) and
\(y\ne-1\bmod p\) give y order six. Since t is a power of two, a
has order \(6t=m\) at each p. Thus p is one modulo m. The same
orders hold modulo n, and \(a^{m/256}\) and \(a^{m/3}\) have orders
256 and three. This imposes the two conditions using one input,
without sampling representations of a label.

The replay uses Python Random(2310) independently in each row.
For screening it forms the product of all primes through \(2^{28}\)
equal to one modulo m, reduces a, and computes the norm modulo the
product. It checks the successful residue again using separate powers
of the full a. This screen works with the short parameterization,
without writing out the decimal digits.

The extended replay uses all the split primes in the parameter table
in blocks of at most 32,768. It checks \(\gcd(n,M)\) at each block
product M, also computing it as
\(\gcd(y^3+1,M)/\gcd(y+1,M)\). The common factor products in ascending
order m were **1, 1,624,906,753, 1, 1**. The results agree with a
separate run using one full product per order. For the order-1,536 example
FLINT verified that \(p=1624906753=1536\cdot1057882+1\) is prime.
Direct exponentiation of its base gives \(y=a^{256}=1622008626\bmod p\)
and \(y^2-y+1=0\bmod p\).

## Why base seven alone suffices

Here \(y\bmod7\) is two or four, so \(n\bmod7\) is three or six.
Since \(n=1\bmod4\), quadratic reciprocity gives the necessary prime
condition
\[
                  7^{(n-1)/2}=-1\bmod n .
\]
For sufficiency put \(Q=2^{st},\ c=u^t\). Then
\(n-1=Qc(Qc-1)\) has exact two-part Q, and \(c^2+c<Q\) because
\(u<2^{f+1}\) and \(s\ge2(f+1)+1\). A passing power forces the
order of seven at every prime divisor to be divisible by Q.
If n were composite we could write \(n=(1+Qj)(1+Qk)\) for positive
integers j,k. This gives
\[
              j+k+Qjk=Qc^2-c .
\]
Thus \(jk<c^2\) and \(j+k\le jk+1\le c^2\), while
\(j+k=-c\bmod Q\) forces \(j+k\ge Q-c>c^2\), a contradiction.

At \(t=2,4,8,16,\ s=22\) the replay checked 74 reduced labels per
degree. It also checked all four target degrees at \(s=4,\ u=1\).
FLINT agreed with all 300 base-seven decisions and certified the 11
primes independently.

## Why distinct labels still have limited yield

Call primes one modulo m split. For each split p the progression
index has exactly D forbidden residues. The invertible affine change
to a preserves all D primitive mth roots in the cyclic unit group.
The higher root count offsets the lower density of split primes.

For a trial cutoff \(B=2^b\), let \(V=\prod_{p\le B}(1-D/p)\).
All products and sums in this section use split primes. Set
\(k=\lfloor(f-1024)/2\rfloor,\ Z=2^k\). The
[Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with local density \(D/p\) bounds the prime fraction of all inputs by
\[
 G(Z)^{-1}+\frac{Z^2 e^{23}}J,\qquad
 G(Z)=\sum_{d\le Z}\prod_{p\mid d}\frac{D}{p-D},
\]
with d squarefree on split primes, including one. For two weight
indices d,e the residue count has error at most
\(D^{\omega([d,e])}\). Summing absolute errors uses
\[
 \sum_{d,e\le Z}D^{\omega([d,e])}
 \le Z^2\prod_{p\le Z}(1+2D/p+D/p^2)< Z^2 e^{23}.
\]
This estimate keeps the calculation usable even at D=2,048. The
resulting additive fraction is below \(2^{-970}\).

For details, sieving \(mj+1\) gives the counts above and
\(\sum_{p\le2^{33}}D/p<1.3\), by summing integer reciprocal floors
at scale \(2^{60}\) and adding one unit per prime.
All four moduli are below 10,000. The
[BMOR theta estimate](https://arxiv.org/pdf/1802.00085#page=5)
applies above \(2^{33}\) with main term \(x/D\) and error at most
\(x/(840\log x)\). For \(v\ge L\ge33\log2\) the two partial
summation errors for the log-weighted and unweighted reciprocal
sums on \(e^L<p\le e^v\) are bounded by
\[
 E(L,v)=\frac D{840}(\log(v/L)+2/L),\qquad
 H(L)=\frac D{840}(1/L+2/L^2),
\]
respectively, with main terms \(v-L,\ \log(v/L)\).
These give \(\sum_{p\le Z}D/p<11\), as used in the error product.
At all listed cutoffs \(\sum_{p\le B}D/p<8,\ V>e^{-16}>2^{-24}\).
For \(b\ge256\) also \(\sum_{p\le B}D\log(p)/p\le\log B+25\).
Bonferroni through order 65 gives a survivor fraction at least
\(V(1-2^{-80})\). The omitted ideal term is at most
\(8^{66}/66!<2^{-110}\), and rounding costs at most
\(66(DB)^{66}/J<2^{-1000}\) at each row's cutoffs.

The small-prime part of G has total mass \(1/V\) before truncation.
Under normalization the prime inclusions are independent with
probability \(D/p\). For \(b=28,76\) keep products through
\(B^{32}\), retaining a fraction \(R\ge1-2^{-22}\) since
\(8^{33}/33!<2^{-22}\). For \(b\ge256\) keep products through
\(B^6\). By the exponential moment estimate for log product divided
by \(\log B\), a sum of independent terms in \([0,1]\) of total
mean at most \(\mu=1+25/\log B\), take
\(R=1-\exp(6-\mu-6\log(6/\mu))\).

Let \(j=32\) or 6 correspondingly, \(T=(k-jb)\log2\),
\(L=\max(b,33)\log2\) and
\[
 C=L+E(L,T)+D^2(\log B+1)/B.
\]
The [squarefree product estimate](grid_affine_distinct.md#lower-bound-for-the-large-split-prime-mass)
applies with D in place of 128. It uses zero initial moment credit
until \(e^L\), and bounds the repeat-prime cost by integrating over
all integers above B. Thus
\[
 G(Z)\ge RF/V,\qquad
 F=\frac{2(T+C)L(1+2\log2-H(L))}{(2L+C)^2}.
\]
Dividing by the survivor lower bound gives per-guess upper probability
\((1/(RF)+2^{-946})/(1-2^{-80})\). The replay inflates this by
\(1+2^{-100}\) to allow removal of earlier failed guesses, since
every pool exceeds \(2^{54000}\). With upper probability v on each
uniform draw the chance by draw h is at most \(1-(1-v)^h\).

| m | Minimum guesses at b=76 | At b=256 | Deeper cutoff b | Chance in 14 below at deeper cutoff |
|---:|---:|---:|---:|---:|
| 768 | 999 | 304 | 4,600 | 47.640% |
| 1,536 | 479 | 150 | 2,300 | 47.765% |
| 3,072 | 222 | 73 | 1,150 | 48.073% |
| 6,144 | 97 | 35 | 575 | 48.919% |

Each shallower cutoff leaves a superset containing the same primes,
so the deeper-cutoff upper bound also applies at every earlier depth.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_norm_chain.py --extended
~~~
