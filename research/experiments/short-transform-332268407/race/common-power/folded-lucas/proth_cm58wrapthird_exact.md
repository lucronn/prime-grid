# An exact stopping probability for the Proth test

For \(n=1+k2^m\equiv17\bmod24\), \(m\ge3\), \(k\) odd,
\(0<k<2^m\), start at one. At each step stop with probability
\(2/3\), otherwise multiply the residue by three modulo \(n\).
Let \(P\) be the probability of stopping in the first third.
In lowest terms it satisfies
\[
                 n\text{ prime}\quad\Longleftrightarrow\quad
                 \nu_2(\operatorname{den}P)=m+1 .
\]

An independent computation matched trial division on all 67
admissible inputs up to 20,000. On the [quadratic prize list](proth_cm58wrapthird.md)
any prime forces at least **7,972,627,117 bits** in the reduced
denominator. Only its power of two matters for this test. Finding
that power cheaply remains open. [Replay](proth_cm58wrapthird_exact.py)

## What simulation can measure

Write \(a_j=3^j\bmod n\), \(f_j=\lfloor3a_j/n\rfloor\),
\(b_j=[f_j=0]\), indexed from zero. The \(f_j\) are the trits of
\(1/n\), of period \(d=\operatorname{ord}_n3\). Thus
\[
 P=\sum_{j\ge0}2b_j3^{-j-1}
   =\frac{2\sum_{j=0}^{d-1} b_j3^{d-1-j}}{3^d-1}.
\]
The first \(\lfloor\log_3 n\rfloor\) trits are all zero.
Consequently \(1-P<3/n\). In \(T\) ordinary simulations the
chance of seeing even one stop outside the first third is below
\(3T/n\). Conditioning on surviving the initial steps skips
this delay. The [two-window experiment](proth_cm58wrapthird.md)
tested information from deeper trits.

## Proof and a second linear system

For a prime, three is a quadratic nonresidue since \(n=17\bmod24\).
Thus \(d=2^m w\) with odd \(w\mid k\). At \(L=d/2\), the state
is negated. The trits in the second half are \(2-f_j\).
The base-three integer in the first half is
\((3^L-(n-1))/n\), which is odd. The number of middle trits
in that half is odd. Since \(L\) is even, the number of outer
trits is also odd. Each outer trit gives one zero in its pair,
so the full period contains an odd number of zeros. The same
argument works from any nonzero starting state \(x\) by using
\((3^L x-(n-x))/n\). Now \(\nu_2(3^d-1)=m+2\) by repeated
squaring, and the numerator of \(P\) has valuation one.

On a composite, no prime divisor \(q\) has \(2^m\mid q-1\),
since \(n/q>1\) would be one modulo \(2^m\) as well and their
product would be too large. Each order modulo \(q^e\) divides
\(q^{e-1}(q-1)\), so \(\nu_2(d)\le m-1\). The valuation of
\(3^d-1\) is \(2+\nu_2(d)\) for even \(d\), one otherwise.
The factor two in the numerator leaves at most \(m\) in the
denominator.

For an alternative exact formulation put \(b(x)=[0<3x<n]\),
\(z=1+2^h\), \(h\ge2\). On all residues solve
\[
 v_x-zv_{3x\bmod n}=-2^{m+h}b(x)\pmod{2^{m+h+1}} .
\]
On a cycle of length \(e\),
\((z^e-1)v_x=2^{m+h}\sum_{j<e}z^j b(3^jx\bmod n)\).
The coefficient has valuation \(h+\nu_2(e)\). Hence solutions
exist, and every solution has the same low vector, one on all
nonzero positions for a prime and zero everywhere for a composite.
This gives a compact low vector, in contrast with the
[point-source system](proth_cm58wrapfive_sparse.md). Reducing the
equations themselves modulo two loses the source. At a prime
the vector modulo \(2^{h+1}\) is invariant under multiplication
by nine and changes by \(2^h\) under multiplication by three at
every nonzero position. It is nonconstant modulo \(\Phi_n\).
The same coefficient collision argument as for the point source
forces at least \(2^{m-1}+1\) ordered pairs when counting both
cross products of a sparse numerator and an invertible denominator.

The ordinary stopping probability from \(x\) directly gives a
related system. Write \(V_x=2^{m+1}P_x\). The same valuation
argument on each cycle leaves an odd denominator, so we may
reduce modulo \(2^{m+3}\). Conditioning on the first step gives
\(3V_x-V_{3x\bmod n}=2^{m+2}b(x)\). Its low bit is again the
prime indicator at any nonzero \(x\).

## Why the exact probability has a large denominator

Suppose \(n=p\) is prime. Form the ternary number
\[
 C=\sum_{j\ge0}2[f_j\ne1]3^{-j-1},\qquad
 P=\tfrac12-\tfrac1p+C/2.
\]
The identity holds separately on each trit. The outer-trit
indicator repeats after \(L\). Write \(D=\operatorname{den}C\).
Its numerator before reduction is twice an odd integer over
\(3^L-1\), so \(\nu_2(D)=m\). Also \(p\nmid D\), since
\(3^L=-1\bmod p\). Consequently \(\operatorname{den}P=2pD\).

Already \(D\) must contain an odd prime factor with order
valuation \(m-1\). Otherwise the order of three on the odd part
divides \(L/2\), as it does on \(2^m\). Then \(C\) repeats after
\(L/2\) trits and has an even numerator over \(3^{L/2}-1\).
That contradicts \(\nu_2(D)=m\).

For each \(1\le j\le m-2\) put \(A=2^j,\ h=L/A\) and let \(r\)
be the first positive integer with \(3^r>A/2\). We claim
\[
 d^2>p\,3^{2rA}\quad\Longrightarrow\quad
 \text{some odd prime } q_j\mid D\text{ has }
 \nu_2(\operatorname{ord}_{q_j}3)=m-j.                       \tag{1}
\]

For \(T\ge0\) write \(C_T=\{3^TC\}\). These are the values for the
shifted trit sequences. Every discarded integer part is even since
all digits of \(C\) are zero or two. There is at least one middle
digit, so these expansions avoid a tail of all twos. Consider
\[
 S_t=\sum_{i=0}^{A-1}(-1)^i C_{t+ih},\qquad
 B=\frac{3^L-1}{1+3^h}.
\]
Then \(S_t+3^tBC\) is an even integer. Since \(h\) is even,
\(\nu_2(B)=m\). If \(D\mid B\), then \(3^tBC\) is an odd
integer and \(|S_t|\ge1\) for every \(t\).

To contradict that conclusion, look for \(t\) with all
\(A\) residues \(3^{t+ih}/p\) within \(3^{-r}\) of an integer.
Each shifted fraction then begins with \(r\) zeros or \(r\)
twos. Either way \(1-3^{-r}\le C_{t+ih}\le1\), giving
\(|S_t|\le(A/2)3^{-r}<1\).

Existence follows from the periodic triangular kernel
\(g(x)=\max(0,1-3^r\|x\|)\) where \(\|\cdot\|\) denotes distance
to the nearest integer. Its Fourier coefficients are nonnegative
by convolution of a short interval with its reflection. They
sum to one and the constant coefficient is \(3^{-r}\). For
\(u=3^h\bmod p\) the product \(\prod_{i<A} g(u^i x)\) also
has nonnegative Fourier coefficients of sum one. Its constant
coefficient is at least \(3^{-rA}\), including any extra
collisions. Average over \(x=3^t/p\) for \(0\le t<d\).
Each nontrivial additive character averages to at most
\(\sqrt p/d\) in magnitude. Indeed expand the indicator of
the subgroup generated by three using its annihilating
multiplicative characters, whose nontrivial Gauss sums have
magnitude \(\sqrt p\). Frequencies divisible by \(p\) contribute
positively. Thus (1)'s size condition makes the average positive.

Now \(D\nmid B\), \(D\mid B(1+3^h)\) and their powers of two
in \(D,B\) agree. Some odd \(q_j\mid D\) divides \(1+3^h\).
Its order divides \(2h\) and fails to divide \(h\), proving
(1). These primes are distinct and \(q_j\ge 1+2^{m-j}\).

For \(m=332192807\) and \(k<2^{63}\), the inequalities
\(p<2^{m+63}\), \(d\ge2^m\) suffice through \(j=22\).
There \(A=4194304,\ r=14\) and \(rA\log_2 3<93069404\),
below \((m-63)/2=166096372\). Therefore
\[
 \operatorname{den} P=2pD>
  2^{\,1+2m+\sum_{j=1}^{22}(m-j)}
   =2^{24m-252}.
\]
Even a packed binary integer takes at least 996,578,390 bytes.
The bound concerns materializing the exact fraction. It leaves
open direct calculations of its denominator valuation.

## Can a short recurrence recover the signal?

Over the binary field, the series of the \(b_j\) has denominator
dividing \(1+X^d\). At a prime the period numerator is one at
\(X=1\), so the pole there has order \(2^m\). On a composite it
has smaller order. Grouping \(s\) consecutive bits by XOR and
sampling the groups at stride \(s\) still gives pole order
\(2^{m-\nu_2(s)}\) for a prime when \(\nu_2(s)<m\).
Over \(d/\gcd(d,s)\) groups, every original position occurs
\(s/\gcd(d,s)\) times, an odd number.

Even on taking just every \(s\)-th bit, a nonzero subsequence
at a prime requires binary linear recurrence degree greater
than \(2^{m-\nu_2(s)-1}\). Put \(e=d/\gcd(d,s)\). Half of this
period negates the state. The two corresponding bits cannot
both be one, so \(e/2\) fails to be a period. Every irreducible
factor of \(1+X^e\) occurs with multiplicity \(2^{\nu_2(e)}\).
A recurrence of degree at most half that multiplicity would force
the minimal polynomial to divide \(1+X^{e/2}\). More generally,
if a periodic predictor has a smaller two-part in its period,
pair times half a joint period apart. Predictions agree in the
pair and at most one true bit is set. This incurs at least as
many errors as predicting zero throughout each joint period.

## Replay

The twenty cases use \(m=5,7,9,11\) and \(k=5,11,17,23,29\).
All 324 cycles, covering 231,220 states, satisfied the linear
system and parity check for each \(h=2,4,9\). All exact rational
decisions matched FLINT primality. The six primes gave 226
decimated rank checks and 48 XOR block checks.

| Prime | Period | Binary rank | Reduced denominator bits |
|---:|---:|---:|---:|
| 353 | 352 | 352 | 288 |
| 929 | 928 | 928 | 746 |
| 641 | 640 | 640 | 517 |
| 1,409 | 1,408 | 1,408 | 1,124 |
| 11,777 | 11,776 | 11,776 | 9,346 |
| 59,393 | 2,048 | 2,048 | 1,639 |

A separate check of the 67 eligible moduli up to 20,000
enumerated 233,108 period positions. All 28 primes and 39
composites matched trial division, and all 38 instances of
(1) gave a nontrivial odd gcd coprime to the input prime.

For each of the twenty cases, Berlekamp–Massey was fit to
16 backward bits and \(\lfloor\operatorname{bitlength}(n)
\log_3 2\rfloor+60\) forward bits. The inferred pole test
missed all six primes. The fitted sequences had 1,267 errors
on the next 2,560 bits. Constant zero had 852 errors.

The main replay used 0.43 internal CPU seconds, the independent
check used 0.13. Both used a single low-priority CPU thread.
The binary ranks use polynomial gcd and the stopping probabilities
use complete periods. Neither calculation is practical at the
prize size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapthird_exact.py
~~~
