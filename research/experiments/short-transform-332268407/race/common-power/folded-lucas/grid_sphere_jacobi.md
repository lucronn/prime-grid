# A 46-bit Jacobi coefficient for 7,460,416 positions

One coefficient of three square series can locate either one or two
marked positions on a quadratic grid. The 46-bit result uses a
translation of the [48-bit circle code](grid_sphere_aligned.md#reading-the-answer)
to resolve a collision between singles and pairs. Under Dirichlet GRH,
given the exact result on a fresh uniform draw, choosing the first
returned position gives a prime with probability above **50.0000036%**.
The final primality proof is unconditional.

I evaluated the contribution of one [whole diagonal band](grid_sphere_jacobiband.md)
at prize size. The fresh test returned zero in 0.690 CPU seconds.
The planted test returned the correct position in 3.738 seconds.
The chance that this band contains any point in a fresh search is
below \(2^{-83048190}\). The time to obtain the full coefficient
remains open. The [direct median estimate](grid_inspector.md) is
165,480 T4 GPU-years before confirmation.

[Selection and probability](grid_sphere_jacobi.py) ·
[Band computation](grid_sphere_jacobiband.py) ·
[Independent checks](grid_sphere_jacobicheck.py)

## Quadratic addresses

Let
\[
 \begin{gathered}
 n=7460416,\quad M=3n/2=11190624,\quad s=110730981,\quad
 Y=2^{25},\qquad L=2^{173058918},\\
 W_0=\prod_{5\le p\le Y}p,\qquad F=2^s W_0,\quad
 B=1+F(4L+1+3u),\quad H=3F(L+v),\quad K=B+HM^2 .
 \end{gathered}
\]
The product is over primes. Draw u and v independently and uniformly
from the integers in \([0,L)\). For zero-based address \(0\le i<n\)
put
\[
 j=i-n/2,\quad t_i=3j+1,\qquad d_i=M^2-t_i^2,\qquad
 N_i=K-Ht_i^2=B+Hd_i .
\]
These t's run from \(1-M\) to \(M-2\) by threes. The squares are
distinct. Every other integer j gives \(|3j+1|\ge M+1\) and a negative
remaining index since \(B/H<7/3\). This is an exact cutoff in an
infinite series.

The wheel has 48,402,918 bits and is one modulo three. Thus
\(2^{332192816}<FL<2^{332192817}\), \(F=2\bmod3\) and \(L=1\bmod3\).
All labels are 17 modulo 24, one modulo F and free of primes through Y.
Here \(2M-1\le d_i<M^2<2^{47}\). Put
\[
 l=332192839,\qquad h=332192867,\qquad X=2^h .
\]
We have \(10^{100000000}<2^l<N_i\le K<X<2^{3s-1}\).
The lower bound follows already from \(3(2M-1)-1>2^{l-332192816}\).
The subtraction allows one step of any progression used below, since
\(3F M^2<FL\). The upper bound uses \(6M^2+8<2^{50}\).

## One word

Work over the field of \(2^{46}\) elements with
\[
 \alpha^{46}+\alpha^{43}+\alpha^{23}+\alpha^3+1=0,\qquad
 P=2^{23}+1=3\cdot2796203 .
\]
The polynomial is irreducible. The code verifies that 2,796,203 is
prime, \(\alpha^P=1\) and neither prime-factor reduction has value one.
Conjugation \(\bar x=x^{2^{23}}\) inverts the powers of \(\alpha\).

Let \(W(q)=\sum_{a>0,\,3\nmid a}q^{a^2}\) and define
\[
 J_z(q)=\sum_{j\in\mathbb Z}z^{j+n/2+1}q^{(3j+1)^2}
 =z^{n/2+1}q\prod_{r\ge1}
 (1+q^{18r})(1+zq^{18r-3})(1+z^{-1}q^{18r-15}).
\]
This is the Jacobi triple product. In particular \(J_1=W\).
The required element is
\[
 \boxed{C=[q^K]\,W(q)W(q^4)\big(J_1(q^H)+J_\alpha(q^H)\big)
       =\sum_{i=0}^{n-1}m_i(1+\alpha^{i+1}) .}
\]
Here \(m_i=[q^{N_i}]W^5\) counts positive \(x^2+4b^2=N_i\) modulo
two. The residue modulo three forces both coordinates to be units
there. Modulo eight the even coordinate \(2b\) is divisible by four.
The [two-square calculation](grid_sphere_four.md#the-scalar) gives
one mark for every prime. A marked composite requires \(N_i=pw^2\)
for a prime p and \(w>1\).

The translation by one matters. Without it positions
\(271,271+P/3,271+2P/3\) have tags summing to zero. The first two
would imitate the last. With translation, a single mark produces the
sum of two distinct norm-one elements, one of them the reserved
element 1. Two marks produce the sum of their two unshifted tags,
neither equal to 1. For any such nonzero sum C the pair is unique,
since its product is \(C/\bar C\). Equivalently, find the powers
\(z=\alpha^k,\ 0\le k\le n\), satisfying
\[
                 \bar C z+C z^{-1}=C\bar C .
\]
Multiplying by z gives a quadratic. The decoder steps through blocks
by shifting a pair of binary field elements in opposite directions.
For zero or fewer than two valid roots return no proposal. Otherwise
remove the reserved exponent zero and subtract one from the remaining
exponents. Choose the least address returned. Three or more marks
can imitate a smaller set and earn no probability credit here.

The 46-bit answer is within one bit of the counting lower bound for
distinguishing every empty, singleton and doubleton input, since
\(2^{44}<1+n(n+1)/2<2^{45}\). This measures output length. Computing
the element can cost much more than emitting its bits.

## Selection probability

Assume Dirichlet GRH. The [directed product](grid_sphere_plain.py)
gives lower and upper bounds \(f_-, f_+\) for
\(f=3F/\varphi(3F)\) between 30.86403435 and 30.86403531.
Use
\[
 p=\frac{f_-}{h\log 2},\qquad q=\frac{f_+}{l\log2},\qquad
 q_*=\frac{f_+}{332192859\log2}.
\]
Let \(I_i\) be the prime indicator, \(R_i=\mathbb E I_i\).
Use the [two-endpoint progression estimate](proth_diffusion_pascalrow.md#prime-probability-with-a-fixed-step)
with absolute count error at most \(E=2^{82}\sqrt X\). Every step used
has log base two below 160 million. At fixed v, varying u gives
\(R_i\ge p-E/L\) after averaging over v.

Order the positions by increasing d. For \(d_i<d_j\), condition on
\(z=u+d_i v\). This fixes the first label. The available v form
a consecutive interval and \(N_j\) runs with step \(3F(d_j-d_i)\).
Every prime factor of \(d_j-d_i\) divides \(3F\), because both
factors \(t_i\pm t_j\) have magnitude below \(2M<Y\).
The progression is reduced and retains density multiplier f.
At most \((1+d_i)L\) values of z occur. Summing over these intervals,
retaining the first prime indicator in the main term, gives
\[
 \mathbb E[I_iI_j]\le q_j R_i+(1+d_i)E/L .
\]
Use \(q_j=q\) on the first \(n/8\) positions and \(q_*\) thereafter.
Indeed exactly \(7n/8\) positions have \(|t_j|\le7M/8\), hence
\(d_j\ge M^2-(7M/8)^2>2^{42}\). The interval for each of these
starts above \(2^{332192859}\), including endpoint slack.

For \(Z=\sum I_i\), \(1_{1\le Z\le2}\ge Z-\binom Z2\).
Every coefficient \(1-\sum_{j>i}q_j\) of \(R_i\) is positive
since \((n-1)q<1\). Thus the main lower bound for one or two primes is
\[
 np(1-(n-1)q_*/2)-p(q-q_*)\binom{n/8}{2}
 >0.50000003914943 .
\]
This uses one random slope, with no independence assumption between
prime indicators.

For a composite mark, \(w\) is coprime to \(3F\). By the
[inverse-square tail](grid_sphere_plainbound.md#shorter-multipliers-at-one-position)
for primes, plus \(1/Y^2\) for composite multipliers above \(Y^2\),
\[
 \sum_{w>1,\,(w,3F)=1} w^{-2}
 \le \sigma=\frac{2\cdot1.25506}{Y\log Y}-\frac{\pi(Y)-1}{Y^2}.
\]
For \(w\le2^{80}\), divide the entire u interval by \(w^2\).
The prime quotient must be in a single reduced class modulo \(3F\).
Use the same estimate with interval length \(3FL/w^2\).
For larger w the divisibility probability is at most \(1/w^2+1/L\)
through \(\sqrt X\). The main debit is
\[
 n\left(\frac{\sigma f_+}{(l-161)\log2}+2^{-80}\right)
 <2.485\cdot10^{-9}.
\]
The sum of all error terms is at most
\((n+n^2(1+M^2)+n2^{80})E/L+n\sqrt X/L<2^{-100}\).
The directed net bound exceeds **0.50000003666**.

Apply the [base-three half-power and discriminant certificate](proth_diffusion_pascalwheel.md#certificate-for-this-family)
to the proposed integer and repeat independently on success. Reserving
1,000 seconds of setup and two modeled 2,256,001-second proof runs
leaves 27,022,998 seconds in a year for computing and decoding C.
The probability calculation assumes those operations succeed in time.

## Replays

At reduced size use \(F=128,\ L=4,\ n\in\{2,4,6,8,12,16\}\) and all
16 draws per width. Explicit multiplication of the Jacobi factors
and separate positive-pair enumeration agreed on 96 words covering
768 positions. All 66 cases with up to two marks decoded correctly.
There were 165 primes and 26 extra marks. Of 45 proposals, 36 were
prime. Those reduced labels omit the large wheel.

Tests also covered all 529 zero-, one- and two-mark patterns on
32 positions. A reduced test caught a zero-field-element truth
conversion that could give a spurious first address. The decoder now
checks equality to zero explicitly. At full width the translated
triple gave 8101178922982 for the pair and 8101178922983 for the
singleton. Eight full-width decoding controls took 1.123 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_jacobi.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_jacobiband.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_jacobicheck.py
~~~
