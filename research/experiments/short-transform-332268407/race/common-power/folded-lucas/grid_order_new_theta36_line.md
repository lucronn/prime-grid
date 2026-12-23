# Locating one prime using adaptive binary coefficients

The [binary eta signal](grid_order_new_theta36.md) on a **linear** grid
admits a search with at most **23 adaptive bits and one final proof**.
The lower bound on success is **50.717%**, assuming exact answers for
every requested query on every draw. Each bit is one coefficient of
an Euler product times one or two finite geometric sums. If the two
sums need separate evaluations,
the 24-bit, single-interval row below already gives **53.087%**.

The [replay](grid_order_new_theta36_line.py) checks the bounds by interval
arithmetic and exercises exact coefficient extraction on smaller inputs.
The coefficient indices on the full grid exceed \(2^{332192805}\).
The bit count gives no elapsed-time estimate. A sufficiently cheap
extraction method remains open.

The [fixed-stride version](grid_order_new_theta36_stride.md) reuses
one prefix series across all groups. The [square-test control](grid_order_new_theta36_mask.md)
shows where a fast substitute loses the prime signal. A
[revised certificate](grid_order_new_theta36_reuse.md) reduces
the bound on modular products in the final proof by 32.55%.

The [residue-class check](grid_order_new_theta36_residue.md) allows
repeated errors in cumulative coefficients. The [backtracking search](grid_order_new_theta36_noisy.md)
assumes fresh conditional accuracy and the [random-mask search](grid_order_new_theta36_weak.md)
corrects fixed errors on linear masks. A [radial predictor](grid_order_new_theta36_smooth.md)
returned about the same prime yield as uniform screened picks on small labels.

The [two-coefficient search](grid_order_new_theta36_circle.md) uses
a longer common stride and two independent starts. A single 52-bit
sum locates up to two marks. The [translation bound](grid_order_new_theta36_telesc.md)
concerns reusing ordinary cumulative coefficients for random masks.

## Which coefficient to read

Write \(E(t)=\prod_{j\ge1}(1-t^j)\) and \(A(n)=[t^n]tE(t^6)^4\).
For \(n=24k+13\), define
\[
 b(n)=A(n)/2\bmod2=[t^k]E(t)^{13}\bmod2 .
\]
Indeed \(E(t)^4=E(t^2)^2\bmod4\) by squaring
\(E(t)^2=E(t^2)\bmod2\). At degree \(2k+1\) of \(E(t)^2\),
each term pairs an even and an odd power, in both orders.
After halving and reducing modulo two, use
\(E_{\rm odd}=tE'=EF\), \(E_{\rm even}=E+E_{\rm odd}\), where
\[
 F=\sum_{j\ge1}\frac{jt^j}{1-t^j}
   =\sum_{v,u\ge0}t^{2^v(2u+1)^2}\quad\text{over }\mathbf F_2.
\]
The second equality counts odd divisors modulo two.
By Jacobi's triangular identity \(F+F^2=t E(t^8)^3\).
Hence \(E_{\rm even}E_{\rm odd}=E^2(F+F^2)=t E(t^2)^{13}\).

There is a direct interpretation of the binary coefficient.
Write \(E(t)^{13}=E(t) E(t^4)^3\bmod2\). Euler and Jacobi give
\[
 24k+13=(6j-1)^2+12(2u+1)^2,\qquad j\in\mathbb Z,\quad u\ge0 .
\]
Each positive solution of \(n=x^2+3y^2\) occurs once. In fact
\(x\) is odd, coprime to 3 and has one sign congruent to \(-1\bmod6\).
The congruence \(n=5\bmod8\) forces \(y=2\bmod4\).
In the Eisenstein integers, normalization by units as in the
[quartic calculation](grid_order_new_theta36.md#from-weights-to-the-exponent-restriction)
gives one positive solution per conjugate pair of ideals of norm n.
The axes are absent since \(n\) is a nonsquare coprime to 3.
An inert prime with odd exponent forbids all solutions. Otherwise
the number is \(\frac12\prod_{p\ {\rm split}}(v_p(n)+1)\).
It is odd precisely when one split exponent is 1 modulo 4 and every
other exponent is even. Equivalently,
\[
 b(n)=1\quad\Longleftrightarrow\quad n=p m^2,\quad p\ {\rm prime},
 \quad v_p(m)\ {\rm even}.
\]
In the converse direction \(m^2=1\bmod24\) gives \(p=13\bmod24\),
so p splits. The composite \(19573=37\cdot23^2\) marks even after
excluding divisibility by any prime through 19. A proof is necessary.

## Lines and queries

Use the [fresh product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 certified 512-bit primes with duplicate abort. Fix
\(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+2Wq\) and
\(K=\lceil X/S\rceil\). Each raw line of length \(\ell\le2^{25}\)
draws A uniformly in \([K,2K)\) and B independently in
\([1,\lfloor K/(2^{18}\ell)\rfloor]\), with no retries. Draw all
lines independently given q. At index \(0\le i<\ell\),
\[
 n_i=r+S(A+iB),\qquad
 k_i=(n_i-13)/24=(Wq-6)/12+(Wq/6)(A+iB).
\]
Every label has 100,000,001 digits, is 13 modulo 24, and satisfies
\(X<n_i<3X<q^3\). For a contiguous interval ending at v and
containing L indices, read
\[
 [t^{k_v}]\, E(t)^{13}
 \sum_{h=0}^{L-1}t^{hSB/24}\pmod2 .
\]
For the XOR of two intervals let T be the greater endpoint degree,
multiply each sum by \(t^{T-k_v}\), add and extract degree T.
Repeated positions cancel correctly even for coincident lines.

A group with \(2^j\) slots contains either one line or two independent
lines with equal capacities c. A screen through Y gives an ordered
list of survivor indices per line. Replace a line by the empty list
when it has zero or more than c survivors. Without screening every
line has exactly c positions.

1. Query the parity of all **raw** positions in retained lines in the
   first group. Continue to the next group only on even parity.
2. On odd parity choose the odd line, querying the first line if two
   remain. With s survivors, split the raw interval immediately before
   survivor \(\lfloor s/2\rfloor+1\) in one-based order. Query the
   left interval and retain the odd side. Stop when one survivor remains.
3. Apply one [order and discriminant proof](grid_radial_order_tree.md#certificate)
   with an independent uniform base to that survivor. On failure or
   exhaustion return no answer.

Within a retained line the sieve sets the split points. In the absence
of composite marks, screened-out positions contribute zero. An odd raw interval
therefore always contains an odd number of prime survivors. Given that
group number i (counting from one) is the first odd group, the number
of bits is at most \(i+j\). Multiple marks in an odd interval are safe.

## Numerical bounds

For each row use levels j in the indicated order. The first s groups
are split into two lines. On each line take
\(\ell=\min(19000000,\lfloor c\,u\rfloor)\), with u from the table.
The position count includes all groups even after an early answer.

| Max bits | Levels j | s | Y | u | Raw positions | Success above |
|---:|---|---:|---:|---:|---:|---:|
| 26 | 24, 24, 23, 22 | 0 | none | 1 | 46,137,344 | 55.4613% |
| 25 | 24 down to 16 | 1 | none | 1 | 33,488,896 | 50.0189% |
| 24 | 23 down to 18 | 0 | \(2^{16}\) | 2.98 | 43,216,860 | 53.0879% |
| 23 | 22 down to 18 | 1 | \(2^{24}\) | 4.48 | 36,406,555 | 50.4749% |
| 23 | 22 down to 18 | 2 | \(2^{24}\) | 4.48 | 36,406,555 | 50.7170% |

Condition on q satisfying the two simultaneous estimates below.
For the prime count P in one raw line, put
\(a=(W/\varphi(W))/\log X\), \(\mu_-=\ell a(1-2^{-26})\),
\(\mu_+=\ell a(1+2^{-58})\). The
[affine moment argument](grid_affine_parity.md#probability-before-selecting-a-line)
with \(4W\ell<2^{60}\) gives
\[
 \mu_-\le E P\le\mu_+,\qquad E[P(P-1)]\le
 U=\mu_+^2(1+2^{-18})(G+2.003\cdot1.234/668),
\]
where \(G<1.01064\) is the same gap product.
The first moment upper bound also holds for every fixed B.
The prime parity is odd with probability at least \(h=\mu_--U\)
because \(P-P(P-1)\le[P\text{ odd}]\). The probability is at most
\(\mu_+<1/2\).

### Composite marks

For fixed i and B, the probability of a marked composite is bounded by
\[
 f=a(1+2^{-492})(1+2^{-115})\frac{N}{N-2000}
 \left(\zeta(2)\prod_{p\le19}(1-p^{-2})-1\right)
 +2^{-1000}+2^{166096406-221243920}<2.635\cdot10^{-10}.
\]
For \(1<m\le2^{1000}\) coprime to S, the
[shifted prime estimate](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
applies with \(d=m^2\). The reduced class \(r/d\bmod S\) has
32 reduced lifts modulo \(128Wq\) with the same relative error.
The interval for \(n_i/d\) starts just above
\((r+S(K+iB)-1)/d\) and has length \(SK/d\).
Its endpoints lie between \(X/d\) and \(3X/d\).
Divide the prime log sum by \(K(N-2000)\log2\), use
\(q/\varphi(q)<1+2^{-492}\) and sum \(1/m^2\) over m coprime to W.
For larger m, divisibility by \(m^2\) selects at most a proportion
\(1/m^2+1/K\) by the single residue of A. Use
\(\sqrt{3X}<2^{166096406}\), \(K>2^{221243920}\).
Shared factors of m with S are impossible.

### Cost of discarding an oversized line

For screened groups put
\[
 V=\prod_{19<p\le Y}(1-1/p),\qquad
 C_B=\prod_{\substack{19<p\le Y\\p\mid B}}p/(p-1),\qquad
 \lambda=1.11\ell V.
\]
A positive squarefree divisor expansion of \(C_B^{100}\) and
\(\Pr[d\mid B]\le1/d\) give, by Markov,
\[
 \Pr[C_B>1.11]\le
 \beta=\frac{\exp(0.01e^{0.01})}{1.11^{100}}
 \prod_{19<p\le10000}\left(1+\frac{(p/(p-1))^{100}-1}{p}\right)
 <0.002754 .
\]
The omitted log terms sum to at most
\(100 e^{0.01}\sum_{n>10000}1/(n(n-1))\).
By the fixed-B prime estimate, the joint probability of this event
and any prime costs at most \(\mu_+\beta\).

For each other B, temporarily omit screening primes dividing B.
This increases or preserves the survivor count. With A uniform on
a complete period of the remaining primes, the resulting count T
has mean \(\ell V C_B\le\lambda<c\). For a pair at distance d,
the ratio of joint survival to \((V C_B)^2\) is
\[
 \prod_{p}\left(1-\frac1{(p-1)^2}\right)
 \prod_{p\mid d}\left(1+\frac1{p-2}\right),
\]
with both products restricted to those remaining primes.
Expand the second product over squarefree divisors t. At most
\(\ell^2/t\) ordered distinct pairs have distance divisible by t.
The resulting bound on \(E[T(T-1)]\) is \((\ell V C_B)^2\)
because
\((1-1/(p-1)^2)(1+1/(p(p-2)))=1\).
Thus \({\rm Var}(T)\le\lambda\). Replacing the complete period by K
consecutive A values costs at most the period divided by K, below
\(2^{-1000}\) since the product has at most 24,678,239 bits.
Chebyshev's inequality now allows the lower bound for odd prime count
on a retained line to be reduced to
\[
 h' = h-\mu_+\beta-\lambda/(c-\lambda)^2-2^{-1000}.
\]
A zero-survivor line contains zero primes. In unscreened rows take
\(h'=h\).

### Combining groups

The lower bound on odd prime count for a group is \(g=h'\) for
one line and \(g=2h'(1-h')\) for two. The latter follows from
independence conditional on q and the upper bound \(1/2\) on each
odd probability. Group independence then gives \(1-\prod(1-g)\).
Subtract f times all raw positions for any composite mark and the
losses from the two q estimates and the final witness. The replay
charges the full [depth allowance](grid_affine_depth.md#prime-count-on-one-attempt)
below \(2^{-53}\), which even includes unused retries, plus
\(2^{-74}\) for shifted prime windows. The estimates apply to a fresh
draw and require completion of all requested calculations.

## Checks

Two dense products modulo four and two agreed with independent
prime-times-square enumeration on 65,536 consecutive labels. There
were 14,912 primes and 2,303 composite marks. The reduced search used
\(q=127,\ W=6,\ X=2^{18}\), groups of one or two lines and eight
slots per line. It alternated raw lengths eight without screening and
twelve with screening through 19. The reduced experiment used
\(\lfloor K/\ell\rfloor\) to allow multiple strides at this scale.
Among 1,024 groups, 2,643 selector queries included 462 two-interval
queries. Every one of the 501 groups without composite marks agreed
with the predicted odd-prime behavior. Overall 506 proposals produced
399 base-two certificates. FLINT classified all other 107 as composite.
The reduced check exercises correctness and includes repeated labels.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_line.py
~~~
