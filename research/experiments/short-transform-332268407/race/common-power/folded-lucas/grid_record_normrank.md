# How many diagonal patterns must a linear prime reader preserve?

On the [upper grid](<../../../../../../Explore Prime Grid.html>),
prime **7,958,527** at (20238, 16140) is one step up and left of
prime **7,925,759**. Moving that step adds 32,768 to the label.
Writing the label as \(8n-1\), it adds 4,096 to \(n\). Thus tracks
with the same low twelve bits of \(n\) follow the grid diagonal until
a row wraps. The first prime is the only hit in one of the
sixteen-position searches below.

The [norm tree](grid_record_normscan.md) gives one binary series for
all these positions. On a 4,096-by-128 sample its coefficient matrix
has full column rank. For a larger digit split, confined to
numbers with 100,000,010 digits, the binary rank exceeds
**20,153,022,890,000**. That many coordinates are necessary in any
linear state passed between the two digit blocks if it has to recover
every coefficient in the range. The cost of an isolated parity at
the prize scale remains open. [Replay](grid_record_normrank.py)

## One series and a scattered set of targets

Run the Stern–Brocot tree on \(0<x/y<1\). Retain labels
\(2y^2-x^2=7\bmod8\), which force odd \(x=2a+1\) and even \(y=2b\).
Over the binary field the resulting series is
\[
 F(q)=\sum_{\substack{0\le a<b\\(2a+1,b)=1}}
 q^{b^2-a(a+1)/2}, \qquad f(n)=[q^n]F(q).
\]
The [unit interval argument](principal_triangular.md) for
\(\mathbf Z[\sqrt2]\) applies to every \(N=8n-1>0\).
An inert prime divisor makes a primitive representation impossible.
If all prime divisors split, a primitive representation assigns
each entire prime power to one of two conjugate ideals. The arc
\(0<x<y\) chooses one representative per conjugate pair, giving
\(2^{\omega(N)-1}\) points. For a prime power \(N=7\bmod8\) the
prime is itself 7 modulo eight and splits. Hence \(f(n)=1\) precisely
for prime powers.

Take odd \(e\ge5,\ m=(e+1)/2,\ P=2^\ell-1\) with \(\ell\) even and
coprime to \(e\). Choose a positive integer \(s\) with
\(Ps<2^{e-m-1}\). Write \(j\subseteq s\) when every one bit of \(j\)
is a one bit of \(s\). Then
\[
 \boxed{\quad [q^{2^{e-3}}]F(q)(1+q^{P2^{m-3}})^s
       =\bigoplus_{j\subseteq s} [\,2^e-1-P2^m j\text{ is prime}\,].\quad}
\]
Binary Frobenius gives exactly these shifts. Each label \(N\) is
\(7\bmod24\), lies strictly between \(2^{e-1}\) and \(2^e\) and is
coprime to \(P\) by \(\gcd(2^\ell-1,2^e-1)=1\). A proper power
\(N=z^d\) would require odd \(d\ge3\), hence \(2^m\mid z+1\), and
then \((2^m-1)^3>2^e\) rules it out. An odd sum can be bisected by
fixing a bit and asking for the branch with that bit zero.

For individual confirmation use the [fixed Lucas seed](grid_record_mixed.md)
\(V_0=2,\ V_1=10,\ V_{i+2}=10V_{i+1}-V_i\). At a prime the root
\(t=5+2\sqrt6\) satisfies \(t^N=t^{-1}\). From
\((t+1)^2=12t\) and \((12\mid N)=-1\) one gets
\(t^{(N+1)/2}=-1\), hence \(V_{(N+1)/4}=0\bmod N\).
Conversely a zero forces \(t^{(N+1)/2}=-1\) at each prime divisor
\(p\), so \(2^m\) divides its order, which divides \(p-1\) or \(p+1\).
Two prime factors counted with multiplicity would give
\(N\ge(2^m-1)^2>2^e\).

At \(e=23,\ m=12,\ \ell=4\) the replay computed the coefficient
by repeated polynomial multiplication. It checked every selected
label against the Lucas test and FLINT.

| Mask \(s\) | Coefficient | Offsets \(j\) giving primes |
|---:|---:|---|
| 23 | 1 | 7 |
| 45 | 0 | 9, 37 |
| 55 | 0 | 7, 37, 50, 51, 53, 54 |
| 58 | 1 | 50 |

At \(e=332192841\) take \(m=166096421,\ \ell=51731680\) and
\(s=\sum_{i=0}^{26}2^{4000000i}\). These parameters give
134,217,728 distinct targets in a single coefficient. The offset
zero is already composite since \(3\mid e\). The rank result below
concerns the full coefficient range, which includes every other
target. It allows algorithms specialized to this mask.

## Matrix of low and high digits

Write \(Y=2^{332192841}\), \(H=\log Y\), \(B=2^{110730946}\),
\(K=2^{221461891}\), \(L=\log K\). Thus \(BK=Y/16\).
Use natural logarithms. Consider
\[
       A_{r,t}=f(BK+Bt+r),\qquad 0\le r<B,\quad 0\le t<K.
\]
The top index bit is one and the other bits split at \(B\).
An algorithm writing each answer as a row vector depending on
\(r\) times a column depending on \(t\) needs dimension at least
\(\operatorname{rank}_2 A\). Products of binary digit matrices,
even when the matrices depend on the digit position, have this
form in either reading direction.

The primes \(7\bmod8\) in \((Y/2,Y]\) all occur among these labels.
The excluded endpoint \(Y-1\) is a multiple of seven. At either
endpoint \(u\), the sum of logs of such primes through \(u\)
differs from \(u/4\) by at most \(u/(840\log u)\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

Divide the lower bound on the difference by \(H\). In units of
\(K/H\) the average row weight is at least
\[
        2-\frac{16}{840H}-\frac{8}{840(H-\log2)}
        > 1.95 + H\,2^{-33}.
\]
Every row has weight at most \(K\). Consequently more than
\(B/2^{33}\) rows have weight at least \(1.95K/H\). Call these
rows good.

## Bounding the overlap of two rows

Put \(h=|r-r'|>0\), and write \(h_o\) for its odd part. For each
odd prime \(p\), the two linear forms in \(t\) have
\(\nu(p)=1\) distinct roots between them if \(p\mid h\), and
two otherwise. Neither form vanishes modulo two. Put \(z=K^{0.499}\)
and
\[
 G(z)=\sum_{\substack{d\le z\\d\text{ odd and squarefree}}}
                 \prod_{p\mid d}\frac{\nu(p)}{p-\nu(p)} .
\]
The [Selberg weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
give at most \(K/G(z)+z^2(1+\log z)^2\) positions where both
entries are prime and exceed \(z\). Indeed each residue count at
\([d,e]\) has rounding error at most
\(\nu([d,e])\le\tau(d)\tau(e)\), extending \(\nu\) multiplicatively
on squarefree integers. The weights have absolute value at most one
and \(\sum_{d\le z}\tau(d)\le z(1+\log z)\).
[Related calculation for varying low words](principal_lowwords.md)

An elementary lower bound for the denominator is
\[
                 G(z)\ \ge\ \frac{\phi(h_o)}{h_o}
                                  \frac{(\log z)^2}{8}.
\]
To see this, sum \(1/(ab)\) over odd positive \(ab\le z\) with
\((a,h)=1\). Group by \(d=\operatorname{rad}(ab)\) and drop the
size bound inside each group. At \(p\mid h\) the resulting factor
is \(1/(p-1)\), from powers in \(b\) only. At every other odd prime
it is \((1-1/p)^{-2}-1\le2/(p-2)\). Thus the sum is at most
\(G(z)\). Restoring the part of \(a\) supported on primes dividing
\(h_o\) multiplies this bound by at most \(h_o/\phi(h_o)\).
The unrestricted sum is at least \((\log z)^2/8\). Indeed the
odd harmonic sum \(S(u)\) through \(u\ge1\) is at least
\((\log u)/2\) by comparison with the full harmonic sum. Summing
\(S(z/a)/a\) over odd \(a\le z\) gives at least
\(\tfrac12\int_1^z S(u)\,du/u\).

For the numerical bound, the 4,882,805 odd primes below 83,886,080
have \(\sum_p\lfloor\log_2 p\rfloor=118662949>110730946\).
Their product exceeds \(B\). The product of \(p/(p-1)\) over those
primes bounds \(h_o/\phi(h_o)\), since smaller primes give larger
ratios. The replay multiplies ratios for \(p<100\) directly and
uses \(\log(p/(p-1))<1/(p-1)\) for the rest. Rounding each reciprocal
up to a multiple of \(2^{-44}\) gives the sum
\(24002862112691/2^{44}\). The ratio bound is below 16.263.

Using 16.5 leaves \(K/G(z)<531K/L^2\). Each of
\[
           z^2(1+\log z)^2,\qquad 2z,\qquad 2\cdot332192841\,Y^{1/3}
\]
is below \(K/L^2\). These cover sieve rounding, small primes and all
proper prime powers on either row, since the exponents are odd.
Thus any two distinct rows share fewer than \(540K/L^2\) ones.

## From overlaps to rank

Take up to 364,000 distinct good rows. In each row the number
of ones also appearing in the others is bounded by
\[
          364000\cdot540 K/L^2 < 1.921 K/H < 1.95 K/H .
\]
Each row has a private one. No nonempty such set sums to zero.
Therefore all sums of 182,000 distinct good rows differ, since the
symmetric difference of two choices has size at most 364,000.
For \(g\) good rows and \(d=182000\) the rank satisfies
\[
   \operatorname{rank}_2 A\ge\log_2\binom gd
    \ge d\log_2(g/d)>182000(110730946-33-18)
      =20153022890000 .
\]

The replay used 160-bit ball arithmetic for the bounds. Its
independent small check traversed the norm tree through \(2^{23}-1\)
and compared all 1,048,576 coefficients with the viewer's progression
sieve plus the proper prime powers. It found 141,084 primes and
15 extra odd powers. Binary elimination on the upper half of that
index range gave rank 128. One low-priority thread took 0.33 CPU
seconds, excluding the viewer subprocess.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_normrank.py
~~~
