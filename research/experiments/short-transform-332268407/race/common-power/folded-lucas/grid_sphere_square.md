# Ten lines sharing a single ordinary prefix series

A fresh draw has **6,636,112 positions**. Given exact answers to at
most **23 binary questions**, the probability of selecting a prime
exceeds **50.03386%** under Dirichlet GRH. The selected number has
a deterministic primality test. The probability concerns a fresh
draw and is independent of the race for the award.

The [earlier quadratic grid](grid_sphere_plain.md) used 8,388,608
positions, with a first question covering 4,194,304. Here the first
question covers **2,450,000**, a 41.59% reduction in positions. A
random common residue lets the whole grid share the same square
modulus. Each question addresses one series built from the two
Euler factors and one geometric denominator. It counts ordinary
positive pairs over the entire range.

I constructed the parameters at full size. The [shared enumeration](grid_sphere_squarelift.md)
matched 126 reduced prefix answers. It still visits more than
\(2^{110730951}\) base points at prize size. The first actual answer
remains open. The [direct search reference](grid_inspector.md)
is 165,480 T4 GPU-years for 50% before confirmation.

[Construction and numerical bounds](grid_sphere_square.py) ·
[Shared enumeration](grid_sphere_squarelift.py) ·
[Independent checks](grid_sphere_squarecheck.py)

## The common square modulus

Put
\[
\begin{gathered}
 s=69863460,\quad Q=3^s,\quad Y=2^{25},\quad
 W=\prod_{5\le p\le Y,\ p\ {\rm prime}}p,\qquad
 a=39324390,\quad M=3^a W,\\
 S=8M^2,\quad A=M^2/Q,\quad J=2^{110731611},\quad
 V=J/1024,\quad X=2^{332192841}.
\end{gathered}
\]
Draw e uniformly in \([0,A)\) subject to
\[
       B=4Q-1+8Qe,\qquad (B,W)=1,\qquad B=2\bmod7 .
\]
Draw v uniformly in \([0,V)\) and use \(D=J+v\).
For each of ten lines independently draw \(y_l\) uniformly in
\([J/2,J)\). The positions have the form
\[
  N_{l,i}=B+S(y_l+Di),\qquad 0\le i<T_l,\quad
  T_0=2450000,\quad T_l=2^{22-l}\quad(1\le l\le9).
\]
All \(N_{l,i}=11\bmod24,\ N_{l,i}=2\bmod7,\ N_{l,i}=-1\bmod Q\).
All avoid the primes through Y. Different lines can repeat positions.

Let \(F=\prod_{p\le Y}p/(p-1)\) on primes. The
[finite Mertens product](grid_sphere_plain.md#supply-model-and-experiments)
gives \(30.86403435<F<30.86403531\). Since W divides A, the exact
number L of eligible residues is
\[
 L=A\frac{1}{7}\prod_{p\mid W,\ p\ne7}(1-1/p)=A/(2F)>A/62.
\]
The sampler first enforces the required class modulo seven and
removes the other forbidden residues through 65,536. The remaining
high part is sampled until it passes the rest of the wheel.
Every accepted low part has the same number of eligible high parts
by the Chinese remainder theorem.

The leading 50 bits of W are 604328719212428 and its bit length is
48,402,918. The replay uses these bounds to check
\[
 110730600.61<\log_2 M<110730600.62,\quad A>2^{110730236},
 \qquad 10^{100000000}<2^{332192813}<N_{l,i}<X<Q^3/4 .
\]
The bounds include the endpoints for the progression estimates below.
In particular there is room to extend the upper endpoint by a
stride of up to \(S\max T_l\).

## Reading the prefix

For \(E(q)=\prod_{n>0}(1+q^n)\) over the binary field let
\[
 b=(B-3)/8,\quad
 C(u)=\sum_{j\ge0}[q^{b+M^2 j}]E(q)E(q^8)\ u^j,\qquad
 L_0(u)=\frac{C(u)}{1+u^D}.
\]
A mark is the parity of the number of positive pairs
\(x^2+2z^2=N_{l,i}\). Both coordinates must be odd. Jacobi's
identity for the odd squares gives the coefficient of \(E(q)^9\)
at \((N_{l,i}-3)/8\), and Frobenius gives \(E(q)^9=E(q)E(q^8)\).
Since \(0\le y_l<D\), a prefix of length k has parity
\[
        [u^{y_l+(k-1)D}]L_0(u)
       =[q^{b+M^2(y_l+(k-1)D)}]\frac{E(q)^9}{1+q^{M^2 D}} .
\]
The right side also deletes the factor of index \(M^2D\) from
the first copy of E. This is a coefficient identity. Constructing C
by dense expansion would already require exponentially many bits.

Use the [prefix selector](proth_diffusion_pascalprefix.md#finding-a-marked-position).
Read each whole line until the first odd answer. On this line bisect
between the even empty prefix and the odd final prefix, replacing
the endpoint with the same answer as the midpoint. The final unit
interval supplies one marked position. If all whole-line answers
are even the draw fails. The maximum question count is
\(\max_l(l+1+\lceil\log_2 T_l\rceil)=23\).

## The final decision

Use the [norm-seven Lucas trace](grid_sphere_plain.md#one-starting-trace-and-a-short-independent-check),
with \(V_j(z+z^{-1})=z^j+z^{-j}\). Require
\[
              V_{(N+1)/6}(-13/7)=1\bmod N .
\]
Cubic reciprocity and the Jacobi sign give necessity at a prime.
For sufficiency the [order argument](grid_sphere_hurwitzproof.md#excluding-composites-from-a-short-certificate)
gives a divisor congruent to one of the two signs of one modulo Q.
A composite pass would therefore have the form
\(N=(uQ+1)(wQ-1)\) with positive \(u,w<Q/2\), since \(N<Q^3/4\).
Write
\[
             (N+1)/Q=d+Qc,\qquad -Q/2<d<Q/2 .
\]
Then \(d=w-u,\ c=uw\). Reject whenever \(c>0\) and \(d^2+4c\)
is a square. This condition also suffices to exhibit a composite,
since the square root has the parity of d and exceeds its absolute
value. A prime passes both requirements. The decision and an
independent repeat apply to the selected number without GRH.

## A conditional selection bound

Assume Dirichlet GRH and independent uniform draws as specified.
Use the [common-interval estimate](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
for primes in distinct reduced classes on a common interval below X.
The Euclidean norm of the errors against the logarithmic integrals
is at most \(2^{81}\sqrt X\), with the same endpoint convention.
All moduli used here are below \(2^{400000000}\). Set
\[
 \xi=\frac{2^{81}\sqrt{X/L}}J<2^{-224},\qquad
 p_-=\frac{30.86403435}{332192841\log2},\qquad
 p_+=\frac{30.86403531}{332192813\log2}.
\]

At fixed v and i, the \(J/2\) possible origins give one progression
of step S. Since \(0<B<S\), one common interval
\([S(J/2+Di),S(J+Di))\) works simultaneously for all L classes.
The ratio \(S/\varphi(S)\) is F. Cauchy bounds the mean over e of
either positive deviation of the conditional prime probability
outside \([p_-,p_+]\) by \(2\xi\).

For \(i<j\) on the same line, fix \(z=y_l+iv\). The first number
is fixed given z and e. The possible values of v form a consecutive
integer interval, and the second number has step \(S(j-i)\).
All primes in \(j-i\) divide S. The same L shifts B give distinct
reduced classes and the endpoints can again be shared, since the
shifts are smaller than one step. Keep the first primality indicator
in the main term and discard it in the absolute error. There are
at most \(J/2+iV\) values of z. Dividing by \(JV/2\) bounds the
unconditional joint prime probability by
\[
                 p_+^2+(1024+2i+2p_+)\xi .
\]

Let \(h_l(e,v)\) be the probability of an odd number of primes on
line l given e,v. For a count K we have
\(1_{K\ {\rm odd}}\ge K-K(K-1)\), giving
\[
 \mathbb E h_l\ge a_l-\left(2T_l+T_l(T_l-1)
          (1024+2T_l+2p_+)\right)\xi,\quad
 a_l=T_l p_- -T_l(T_l-1)p_+^2 .
\]
Also \(\mathbb E(h_l-T_l p_+)_+\le2T_l\xi\).
Conditional independence of the ten starts makes the probability
of any odd line \(\sum_l\mathbb E[h_l\prod_{j>l}(1-h_j)]\), by
the last odd line. Replace the later factors by \(1-T_jp_+\),
paying their positive deviations. All these factors are in \([0,1]\).
The resulting lower bound before error charges is
\[
    \sum_l a_l\prod_{j>l}(1-T_jp_+)>0.50033864466 .
\]
The accumulated progression errors here are below \(2^{-140}\).

The [ordinary norm mark](grid_sphere_three.md#what-a-mark-means)
includes every prime. A composite mark requires \(N=p u^2\) with
p prime and \(u>Y\) coprime to \(6W\). At fixed v and i, removing
the restriction on e makes \(e+A(y_l+Di)\) uniform on \(AJ/2\)
consecutive integers. Returning to eligible e costs at most \(2F\).
For \(Y<u\le2^{80}\), keep the necessary residue of N modulo
seven along with the one modulo \(8Q\). Thus p is in one unit
class modulo \(56Q\) on an interval of length \(8Q(AJ/2)/u^2\).
The lower log bound after division uses \(332192813-161\) bits.
Since \(8Q/\varphi(56Q)=1/2\), the resulting main term per
position is at most \(F/((332192813-161)\log2\cdot Y)\).
This uses \(\sum_{u>Y}u^{-2}\le1/Y\).
For larger u, the count of starts with \(u^2\mid N\) is at most
\(AJ/(2u^2)+1\), and \(u<\sqrt X\). The total loss over every
position is bounded by
\[
  6636112\left(\frac{30.86403531}{(332192813-161)\log2\cdot Y}
                         +62\cdot2^{-80}\right)+2^{-140}.
\]
The last slack covers both \(62\sqrt X/(AJ/2)\) per position
and the progression error through \(2^{80}\), using
\(AJ>2^{221461847}\). The replay allows \(2^{-100}\) for all
errors together. Subtraction yields **more than 0.5003386**.
This estimate requires access to the exact parities. Race priority,
verification and publication remain separate [prize conditions](https://www.eff.org/awards/coop/rules).

## Reproduction

With GMP seed 20261221 the full draw produced ten distinct starts.
The first answer is requested at a **110,731,633-bit** address of
the sectioned series. Its last candidate has **332,192,837 bits**.
Two synthetic reply paths chose the last position on the first and
last lines, using 23 calls each. The digests of the unsigned
little-endian encodings were

~~~text
B        ed070da5e67980b1550511e21afa3c4acab82fd2ea0345aa4bd4555b58002539
address  1fca21a6793164cd08e210648ce0f85aee448e1f968101a522aa8bdc78ea0f73
N        3c3378a4189a0182c89bb1ff54b07ccf52f3041349d5052d9c835409d735a1d5
~~~

The full parameter and address generation used 11.411857 CPU seconds.
Peak resident memory was 1,157,513,216 bytes. The fixed seed gives
a reproducible instance. The probability theorem concerns fresh draws.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_square.py
~~~
