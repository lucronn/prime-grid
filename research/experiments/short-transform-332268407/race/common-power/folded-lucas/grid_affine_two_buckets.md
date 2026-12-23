# One 42-bit result for up to two marked positions

A single aggregate of order-256 root counts suffices to reduce a fresh
grid of 36,700,160 positions to **at most eight candidates** with
probability above **51.24%** of certifying a 100,000,001-digit prime.
This result assumes the exact aggregate is available. Computing it
efficiently remains open. The [implemented divisor sweep](grid_affine_projection_sum.md)
takes more than \(2^{166096400}\) iterations for even one full-size line.

| Independent lines | Positions per line | Total | Final proof attempts at most | Success above |
|---:|---:|---:|---:|---:|
| 1,120 | 32,768 | 36,700,160 | 8 | 51.241% |
| 320 | 131,072 | 41,943,040 | 10 | 52.388% |
| 384 | 131,072 | 50,331,648 | 12 | 53.280% |

The [earlier 79-bit calculation](grid_affine_parity.md) identifies
up to three individual positions from a different prime signal.
Here the output lists groups and can include extra composite candidates.
The smaller result describes how much information is sufficient.
Execution time depends primarily on producing that information.

[Decoder, interval arithmetic and tests](grid_affine_two_buckets.py) ·
[Qualifying-label bounds](grid_affine_weighted.md)

The [shared Euler calculation](grid_affine_checkpoints.md) has
less than a 0.694% chance of writing its complete 1,120-line scan in
one T4-year under the stated storage model. The [digit calculation](grid_affine_trace_read.md)
limits exact linear recurrences. Two other approaches use
[a different 42-bit signal](grid_affine_norm_read.md) or
[one small result per line](grid_affine_leakage.md).

## Which aggregate?

Take the [order-256 affine sampler](grid_affine_support.md#what-a-mark-measures)
with its fresh certified q, \(X=2^{332192810}\), \(S=1241560320q\),
offset r, \(K=\lceil X/S\rceil\). Let m and L be the first two columns
of the table. Independently for each line given q, draw A uniformly in
\([K,2K)\) and B uniformly in \([1,D]\), \(D=\lfloor K/(2^{18}L)\rfloor\).
Use \(n_i=r+S(A+iB)\) for \(0\le i<L\). All values lie in \((X,3X)\).
Strike every position divisible by a prime through \(2^{22}\).
Concatenate the survivors in line and position order, with repeated
appearances counted separately.

Let g equal half the final proof budget. Give each g consecutive
survivors one group number starting at one, allowing a short final
group. Abort if the number of groups exceeds \(127^3-1=2048382\).
Identify a number with its three base-127 digits as coefficients
of \(1,z,z^2\) in \(F=\mathbf F_{127}[z]/(z^3-3)\). The cubic is
irreducible since \(3^{42}\ne1\bmod127\), excluding any root.

For survivor n let \(v_n\) be its group element, with a separate
subscript understood for each appearance. Write \(R_n\) for the number
of solutions of \(x^{128}=-1\bmod n\). Compute in \(F^2\)
\[
       (a,b)=\sum_n R_n(v_n,v_n^2).
\]
The sum has six coordinates modulo 127. Packing in base 127 takes
\(\lceil6\log_2 127\rceil=42\) bits. Addition is coordinatewise.
The [local root count](grid_affine_root_mass.md#which-distribution-is-being-sampled)
is zero or \(128^{\omega(n)}\). Thus every qualifying survivor has
coefficient one, regardless of its number of roots. The sum also
works directly with the single-bit output of the divisor calculation.

When at most two positions qualify, pad their group elements with
zeros to get two values u,v. Then \(a=u+v,\ b=u^2+v^2\). Compute
\[
 d=2b-a^2=(u-v)^2,\qquad w=d^{(|F|+1)/4}.
\]
Since \(|F|=3\bmod4\), check \(w^2=d\), then read
\((a+w)/2,(a-w)/2\). Drop zeros and duplicates and test the occupants
of the remaining groups. This works even for two marks in one group.
Three marks in groups 1, 1 and 2, for example, decode to an empty list.
With more than two marks decoding can give an unrelated list. Every decoded
list has at most \(2g\) entries, and each successful proof uses the
[order and discriminant certificate](grid_radial_order_tree.md#certificate).

## Number of marks

Condition on a good q. Let P count primes and Q count all qualifying
positions after screening on **one line**, with means \(\mu,\lambda\).
Put \(a_0=(S/\varphi(S))(\varphi(q)/q)/\log X\). This equals
\((9699690/\varphi(9699690))/\log X\). For each position fix B and
average over A. The progression interval has length \(SK\ge X\).
The simultaneous [weighted estimate](grid_affine_weighted.md#population-and-conventions)
at \(b=22,c=1\) therefore gives
\[
 \mu_-=La_0(1-2^{-26})\le\mu\le La_0(1+2^{-58})=\mu_+,\qquad
 \mu\le\lambda\le R_{\rm upper}\mu_+=\lambda_+,\quad
 R_{\rm upper}<1.13930.
\]
This uses \(q/\varphi(q)<1+2^{-492}\).

For \(i\ne j\), fix \(k=A+iB\) with the first position qualifying.
The possible B form an interval of \(J_k\) consecutive integers.
The second label is \(r+Sk+S(j-i)B\), a reduced progression since
every prime dividing the first label exceeds \(2^{22}>|j-i|\).
Use the [upper sieve for forbidden divisors](grid_affine_support.md#bounding-a-false-mark)
with \(T=S|j-i|\) and \(z=2^{110620909}\). Forbid primes through
\(2^{22}\) as well as every prime outside \(1\bmod256\), omitting
divisors of T. The count of possible B making the other position
qualify is at most
\[
 J_k\frac{T}{\varphi(T)}\frac{\exp(A(110620909))}{\log z}+z^2.
\]
Here \(A(t)\) bounds \(\sum_{p\le2^t}1/(p-1)\) on eligible primes
as in the weighted estimate. This follows by grouping the harmonic
series through z by the radical of the forbidden part. All powers of
each omitted eligible prime cost \(p/(p-1)\). The remaining terms
are the Selberg denominator. Each pair of squared sieve coefficients
costs at most one in interval rounding.

Summing \(J_k\) over just the qualifying k and dividing by KD gives
the actual probability of a mark at i. There are at most \(K+LD<2K\)
possible k. Since \(D>2^{221243867}\), the additive error per ordered
pair is at most \(2^{-2047}\). For each fixed i, expand the extra
factor \(\prod_{p\mid j-i,\,p>19}p/(p-1)\) over squarefree t. At most
\(L/t\) other positions are congruent to i modulo t. Consequently the
sum over j of the factors is at most \(LG\), where
\[
 G=\prod_{19<p\le2^{22}}\left(1+\frac1{p(p-1)}\right)<1.01064 .
\]
Summing gives
\[
 E[Q(Q-1)]\le F_2 =
 G(1+2^{-492})\frac{\exp(A(110620909))\log X}{\log z}
       L a_0\lambda_+ + L^2 2^{-2047}.
\]

## At least one prime in two marks

Put \(p=\Pr(P=Q=1),\ h=\Pr(Q=1)\). Then
\(p\ge\mu_- -F_2,\ h\ge\lambda-F_2,\ \Pr(Q=0)\ge1-\lambda\).
Count the disjoint events with exactly one singleton line containing
a prime, or two singleton lines of which at least one contains a prime,
with all other lines empty. Independence conditional on q gives
the lower bound
\[
 m p (1-\lambda)^{m-1}
 +\binom m2 p(2h-p)(1-\lambda)^{m-2}.
\]
The factor \(p(2h-p)\) increases in both variables over
\(0\le p\le h\). Substitute the lower bounds for p,h. The result is
nonincreasing in \(\lambda\ge\mu_-\) by differentiation, so substitute
\(\lambda_+\). This calculation also tolerates multiple appearances of
the same label in different lines.

## Overflow and verification costs

For each line let U be its survivor fraction after the ordinary
screen. Put \(V=\prod_{19<p\le2^{22}}(1-1/p)\).
Reducing A and B modulo the product of these primes changes any event
probability by less than \(2^{-1000}\). The product has fewer than
\(22\cdot2^{22}\) bits while K and D both exceed \(2^{221243867}\).
On complete periods a pair of indices i,j has joint survival
probability \(V^2\prod_{p\mid j-i,\,19<p\le2^{22}}p/(p-1)\)
by the two linear residue conditions. Hence
\[
 E U\le V+2^{-1000},\qquad
 \operatorname{Var}(U)\le V/L+(G-1)V^2+2^{-990}<0.00051.
\]
The replay rounds each product step outwards on the \(2^{-60}\) grid.
For \(t=(127^3-1)g/(mL)-V-2^{-1000}>0\), the Bernstein inequality
for independent line fractions between zero and one bounds overflow by
\(\exp[-mt^2/(2(\operatorname{Var}(U)+t/3))]\). This is below
0.00001257, 0.00000186 and 0.000000133 respectively. The table
subtracts these costs, \(2^{-60}\) for q, and \(2g\cdot216697/2^{511}\)
for certificate misses.

## Reduced replay

The decoder passed 11,556 cases including repeated groups, high
indices and different root multiplicities. An independent implementation
using polynomial convolution checked all 630 cases it constructed from
explicit root counts on 68 labels, including two prime powers and two
products of distinct primes. On a separate 58,250-label
progression the character sweep computed actual root counts. All
labels were below \(257^5\), so the maximum possible count
\(128^4\) fit in the sweep's ring. FLINT independently identified
6,330 primes. After a fixed shuffle, the replay used 4,855 blocks
of at most 12 labels with group size four. It recovered a prime in
all 2,948 blocks containing a prime with at most two marks. There were
691 blocks with more than two marks. This tests the encoding on
real labels at reduced size. The probability table uses the full
size analytic estimates.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_two_buckets.py
~~~
