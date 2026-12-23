# Two shared powers for a grid of P-th root witnesses

Two values from one squaring chain generate a proposed witness for
every label in the [record-prime progression](grid_seven_record.md).
A third value checks every witness. For the full interval of
268,435,455 labels the exponent corrections fit in signed 64-bit
integers. An exact test on two smaller grids reproduced all **43 primes
in 2,302 labels**. A single saved power with small corrections can
work reliably for at most two labels under the hypotheses below.
[Implementation and replay](grid_record_powers.py)

The expanded common modulus makes this calculation too expensive.
Even splitting the interval into arbitrary batches, the lower bound
for writing each full residue once per squaring exceeds 9,204 T4-years
for the generation stage on the survivors of the 32,767 screen.
The prime search needs a way to extract individual results without
streaming all those residues. The simultaneous norm approach also has
a [sampling cost](grid_norm_sampling.md).

## Construction

Write \(p=136279841,\ D=2^p,\ P=D-1\). We use the known primality
of \(P\). For \(|j|<2^{27}\) put
\[
 N_j=64D^3-63(1+2jP)^2,\qquad
 K_j=(N_j-1)/P=64D^2+B_jD+C_j,
\]
\[
 B_j=64-252j^2,\qquad C_j=64+252j(j-1).
\]
The [divisor exclusion](grid_seven_record.md)
ensures that a unit \(z\ne1\) with \(z^D=z\bmod N_j\) proves
primality. A composite has no such unit. On a prime, \(z=g^{K_j}\)
works with probability \(1-1/P\) for a fresh uniform nonzero \(g\),
by cyclicity. A fixed base can give a trivial root on a prime.

For a batch take \(M=\operatorname{lcm}_j N_j\) and one unit \(g\)
modulo \(M\). Three is always a unit since \(N_j=17\bmod24\).
Save
\[
        A_0=g,\qquad A_{i+1}=A_i^D\bmod M,\quad 0\le i<3 .
\]
Use the following two residues modulo each \(N_j\).
\[
 z_j=A_2^{64}A_1^{B_j}A_0^{C_j},\qquad
 y_j=A_3^{64}A_2^{B_j}A_1^{C_j}.
\]
They equal \(g^{K_j}\) and \(z_j^D\). Invert units for negative
powers. Accept if \(z_j\ne1,\ y_j=z_j\). Any returned prime can
be checked from \(z_j\) by one gcd and \(p\) modular squarings,
independently of the large computation. The replay uses base three
and checks the same two residues by direct per-label exponentiation.
For every positive result it verifies the order with integer powering
and checks primality by FLINT.

| \(p\) | Range | Labels | Primes | Witnesses |
|---:|---|---:|---:|---:|
| 17 | \(\lvert j\rvert<128\) | 255 | 14 | 14 |
| 89 | \(\lvert j\rvert<1024\) | 2,047 | 29 | 29 |

At \(p=89\) the following are median CPU milliseconds for production
of both residues over six alternating repetitions on one low-priority
thread. The shared method includes forming \(M\). These are scaled
timings only.

| Batch size | Shared | Separate |
|---:|---:|---:|
| 1 | 0.019 | 0.011 |
| 4 | 0.092 | 0.043 |
| 16 | 0.803 | 0.171 |
| 64 | 7.339 | 0.695 |

## Can one shared power do the same job?

For this argument allow \(p\ge17,\ p=17\bmod24\) with \(P\) prime
and \(|j|<2^b,\ 2b+3\le p\). Then
\(32D^2<K_j<65D^2\) by substitution. Also \(P\nmid K_j\) since
\(K_j=192-252j\bmod P\), and that nonzero integer has magnitude below \(P\).

Fix an integer \(h\), \(|h|<2^{2p+u}\), and suppose each output
is made from \(g^h\) and \(g\) by
\[
                     z_j=g^{a_j h+c_j},
 \qquad |a_j|<2^L,\quad |c_j|<2^V.
\]
The exponents are fixed before drawing the uniform unit \(g\).
Take \(u\ge0,\ b,L,V,w\ge1\) integral, satisfying
\[
         2w+2L+u+2b+20\le p,\qquad 2w+L+V+4\le p.
\]
**Only one value of \(j^2\)** can have a success probability above
\(2^{-w}\) at a prime. In particular the signed labels \(-6,7\)
that passed the deeper screen cannot both get this guarantee.

To prove it, let \(E_j=a_jh+c_j\). At a prime the image of
powering by \(E_j\) has size
\(P K_j/\gcd(PK_j,E_j)\). If \(P\mid E_j\) it contains no element
of order \(P\). Otherwise the success probability is
\[
   \frac{1-1/P}{s_j},\qquad s_j=K_j/\gcd(K_j,E_j).
\]
Success probability above the stated threshold implies
\(s_j<2^w,\ s_j E_j=t_j K_j\) for a nonzero signed integer
\(|t_j|<2^{w+u+L}\). Indeed divide the bound on
\(s_j(|a_jh|+|c_j|)\) by \(32D^2\). Also \(a_j\ne0\), since
\(2^{w+V}<K_j\).

For two such labels eliminate \(h\), giving
\[
 \lambda K_i-\mu K_j=\nu,\qquad
 \lambda=t_i s_j a_j,\quad\mu=t_j s_i a_i,\quad
 \nu=s_i s_j(c_i a_j-c_j a_i).
\]
Here \(0<|\lambda|,|\mu|<2^{2w+2L+u}\) and
\(|\nu|<2^{2w+L+V+1}\). Each of \(B_i,C_i,B_j,C_j\) has
magnitude below \(2^{2b+10}\). The constant coefficient
\(\lambda C_i-\mu C_j-\nu\) and the linear coefficient
\(\lambda B_i-\mu B_j\) both have magnitude below \(D\).
Reducing modulo \(D\), dividing by \(D\), and repeating proves
that both vanish. The quadratic term now forces
\(\lambda=\mu\), hence \(i^2=j^2\).

The pair exception occurs. At \(p=89\), both \(j=\pm250\) are
prime labels and \(h=64D^2+(64-252\cdot250^2)D\) works for both
with \(a_j=1,\ c_j=C_j\). The replay uses \(b=10,\ L=8,\ V=32,\ u=7\)
and \(w=10\). It checks those two certificates explicitly.

At the record exponent take \(b=27,\ u=64,\ L=V=128\).
Even if the two corrections can be chosen after seeing the base,
use \(w=96+2\cdot128+2\). For every prime label outside the single
exceptional absolute index all fixed choices have success probability
at most \(2^{-w}\). A union bound over fewer than \(2^{258}\)
correction pairs gives at most \(2^{-96}\) per such label.
The same \(h\) must still be fixed before sampling. The argument
covers this multiplicative family. It leaves particular fixed bases,
nonlinear functions of the base and new encodings open.

## How much of a batch can share a modulus?

For every odd prime \(q\le32767\), the map \(j\mapsto1+2Pj\bmod q\)
is bijective. The primes 2, 3, 7 never divide
a label. At all other primes in that range two roots occur if
\((14/q)=1\) and none otherwise. The two-root condition follows
directly from \(64D^3=63(1+2Pj)^2\bmod q\) since \(p\) is odd.
The [uniform lower bound](grid_seven_sieve.md#uniform-lower-bounds-on-trial-survivors)
on \(2^{28}-1\) labels gives **at least 13,336,739 survivors**.
That bound uses the number of excluded residues and holds at the
new center as well.

The labels need not be coprime. To bound all possible common factors,
take any subset of \(k\) labels and put \(R=2^{28}\).
For each prime power \(q^a\) let \(c(q^a)\) be the number of these
labels it divides. The prime \(P\) never divides a label. All
possible roots above other primes are simple, so each power covers
at most two arithmetic progressions in \(j\). Therefore
\[
   c(q^a)\le 2[\,c(q^a)>0\,]+2\lfloor R/q^a\rfloor.
\]
Multiply by \(\log_2 q\) and sum. The first term contributes twice
the bit logarithm of the least common multiple. The second contributes
twice that of \(R!\). Since \(N_j>2^{3p+5}\), this gives
\[
 \log_2 M>\frac{k(3p+5)-2R\log_2 R}{2}.
\]
For the minimum survivor count this exceeds
**2,726,285,522,716,828 bits**. Batching does not evade the total
width bound because the product of the batch moduli is divisible
by the lcm of all processed labels.

Charge just one full residue write per squaring for the first two
saved values. At 320 billion bytes per second and 365 days per year,
the generation stage needs over 9,204 years on one T4 for this pool.
Even with all arithmetic and checking free, at most **1,485 distinct
labels** fit one year of such writes. This cost model assumes explicit
residues transferred at that memory bandwidth. Compressed, on-chip
or otherwise implicit approaches require separate accounting.
[T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## How much better would the choices need to be?

In the local-density model, after trial division through \(Z=32767\)
each survivor has probability \(C/\log N_j\). The Euler product for
\(C\) uses a factor \(q/(q-1)\) at screened primes. Above \(Z\) it
uses \(1-\chi(q)/(q-1)\) for \(\chi=(56/\cdot)\), except for \(P\)
where it uses \(P/(P-1)\). Put
\[
 A=\prod_{q\le Z}\frac{q}{q-1},\qquad
 H=\prod_{q\le Z}\frac{q}{q-\chi(q)} .
\]
Dividing each unscreened factor by \(1-\chi(q)/q\) leaves
\(1-\chi(q)/((q-1)(q-\chi(q)))\), with the exceptional ratio at
\(P\) at most \((1-1/P)^{-2}\). Consequently
\[
 C\le \frac{AH}{L(1,\chi)}
      \exp\!\left(\frac{3}{Z-1}\right) <18.55027 .
\]
Here the sum of \((q-1)^{-2}\) is at most \(1/(Z-1)\), and the
exception costs at most \(2/(P-1)\) in the logarithm.
The replay uses interval arithmetic and the finite Fourier formula
for the primitive even character
\[
 L(1,\chi)=-\frac1{\sqrt{56}}\sum_{a=1}^{55}\chi(a)
             \log(2\sin(\pi a/56)).
\]

This bounds the **modeled** probability by \(6.546\cdot10^{-8}\)
per survivor. For a fixed list of 1,485 labels a union bound gives
less than **0.009721%**. Under independent placements at the same
upper rate, a 50% chance needs at least 10,588,969 trials. The
local-density assumption concerns a very short interval compared
with the coefficients. The estimates do not bound a selection rule
with additional information about individual labels.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_powers.py
~~~
