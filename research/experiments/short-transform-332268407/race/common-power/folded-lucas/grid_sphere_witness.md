# One arbitrary match on a fresh grid

Draw a line **before** looking for simultaneous representations.
On each of seven independent [aligned lines](grid_sphere_aligned.md)
use the first 1,048,576 positions. Stop on the first line where the
[eight positive equations](grid_sphere_overlap.md#the-eight-tests)
have a joint solution. Take **any** matching position, even if the
algorithm consistently favors composites. Submit just this one
candidate to the unconditional base-three proof and independently
confirm a successful proof.

Under Dirichlet GRH the chance of selecting a prime exceeds **53.4025%**
given a complete search for one match on each line. If the unconditional
probability of missing a nonempty line is at most 0.009 per draw, the
bound still exceeds **50.2484%**. The procedure needs neither a uniform
sample within a line nor a list of all survivors. Ordinary positive
representations work even without a gcd test.

There is a large cost to a different sampling order. Count each
possible input draw once for every normalized primitive tuple at every
position on its line. For a uniformly drawn tuple occurrence across
this population, the prime probability is below **1 in 1,350,000**
under the same hypothesis. Even free independent proposals with
replacement would require at least 935,749 draws for a 50% chance
of seeing a prime. This bound concerns that particular distribution.

The reduced generator produced witnesses directly, but the heap reader
took 68.923 ms versus 1.270 ms for direct proofs on eligible positions.
Fast location of even one hit at 100 million digits remains open. The
[direct estimate](grid_inspector.md) is 165,480 T4 GPU-years.

[Bounds](grid_sphere_witness.py) · [Witness generation and controls](grid_sphere_witnesscheck.py) ·
[Character bins](grid_sphere_overlap.py)

## Two finite stress tests

On the 65,536 labels
\[
 N_i=90113+122880i
\]
the smaller wheel fixes only the first two signs. We require the
other six to be positive, leaving 721 eligible labels. This progression
was chosen to include the split composite at index 30,863.

The generator stores x by the residue of \(4N_0-x^2\) modulo four
times the step. It joins each \(dy^2\) to this table and keeps only
positions with primitive pairs in all fields processed so far.
The successive counts were **411, 267, 203, 185, 181, 178, 178, 177**.
All 176 eligible primes survived. The final composite was
\(3792535553=2753\cdot1377601\). It had two normalized pairs in each
of the eight fields, giving 256 tuples.

| Draw rule on this example | Prime share |
|---|---:|
| Uniform surviving position | 176/177 |
| Uniform primitive tuple | 176/432 = 11/27 |
| Uniform nonempty block of 512 positions, worst choice inside it | 93/94 |

The last row partitions a single line for illustration. The probability
proof uses independent draws. The hash join took 97.142 ms. A separate
heap merge popped 712,339 entries and agreed on every eligible hit.
FLINT and the base-three proof agreed on all 721 labels. The timings
exclude the common sign filter.

A second test used the complete reduced wheel through 163, with
\(s=118,h=123,J=512\). The 65,536 possible starts of position zero
all have the eight signs. The largest label has 346 bits. The proof
scan found 2,517 primes. For split primes p through \(2^{23}\) above
163 we generated products \(pq\) in this interval with q prime,
proving both primes with FLINT. At each prime a Euclidean reduction
finds a solution of \(x^2+dy^2=4p\), using both odd lifts for the
discriminants that need them. Multiplication with each relative
conjugation gives two distinct normalized pairs for the product in
every field. The code checks each integer equality and gcd.
The seven products at offsets
4,067, 27,895, 30,651, 49,198, 52,076, 58,041 and 60,258 suffice to
bound the global prime share by \(2517/4309\). Other passing composites
could reduce it further. Generating the seven products took 0.183 CPU
seconds and scanning the full slice took 0.986 CPU seconds.

## How many unwanted labels can occur?

Use the [original constants and draws](grid_sphere_aligned.md#one-progression).
Keep \(T=8109103\) as the reference length, \(Y=2^{23}\),
\(X=2^{332192840}\), \(G=3F\), \(L=AJ/2=2^{209364480}\).
For fixed position and fixed D, the label traverses L consecutive
terms in one reduced class modulo G. Write
\[
 \begin{gathered}
 a=80000000,\quad b=166096420,\quad \ell=209362480,\quad
 K=332192813,\\
 M=256,\quad f=\prod_{p\le Y}(1-1/p)^{-1}<28.395065,\quad
 C=T\cdot28.395065/\log 2 .
 \end{gathered}
\]
Here and below log denotes the natural logarithm. Call a prime above
Y split when all eight characters are positive. A supported integer
has only split prime factors. Every primitive match is supported.

We use two bounds proved below. First,
\[
 \prod_{\substack{p\le2^b\\p\ {\rm split}}}(1-1/p)^{-1}\le H=1.067.
\]
Second, for \(t=\log_2 p\), the measure
\(\nu=\sum_{p\ {\rm split}}(t/p)\delta_t\) above 512 agrees with
\(dt/M\) to within \(2^{-115}\) on every interval through
\(332192839\). Below 512 the total mass is at most 1024.
Higher powers contribute
\(\sum_{p>Y}\log_2 p/[p(p-1)]<0.001\) by integral comparison.

### Small complementary product

Count supported composites of the form \(mP\) with P prime and
\(1<m\le2^a\). For each supported m the cofactor P lies in one
reduced class modulo G on an interval of length \(GL/m\). Apply the
[common interval estimate](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
at \(X/m\). Rounding endpoints is covered by an error
\(2^{82}\sqrt{X/m}\) in the count, and
\(\log P\ge(K-\log_2 m)\log 2\) through the rounded interval.
The sum of all errors, times \(T/L\), is below \(2^{-1000}\)
since \(\sum_{m\le2^a}1/\sqrt m\le2\sqrt{2^a}\).
The reciprocal sum over these m is at most \(H-1\).
Expanding \(\log_2 m\) over prime powers gives
\[
 \sum_{m\le2^a,\ {\rm supported}}\frac{\log_2 m}{m}
 \le H(a/M+1025).
\]
Use \(1/(K-t)\le(1+t/(K-a))/K\) on this interval. The resulting
upper bound on the main term, in units of T positions, is
\[
        \frac C K\left(H-1+\frac{H(a/M+1025)}{K-a}\right)
        <0.06832649.
\]

### A divisor in the central range

Every other supported composite has a supported divisor d in
\([2^a,2^b]\). A prime in that range suffices. For a larger prime
use its complement. If all primes are smaller, multiply them in
order up to the first crossing of \(2^a\), using \(2a<b\).

For fixed d put \(t=\log_2 d\). On multiples of d the quotient
runs in a progression of step G. Use the
[finite sieve](grid_sphere_overlap.md#mean-number-of-occupied-positions)
on this progression with level \(z_d=2^{(\ell-t)/2}\). The number
of terms is at most \(L/d+1\). The reciprocal sum of supported
integers through this level is at most H. This gives the probability
bound
\[
 (1/d+1/L)\frac{2 f H}{(\ell-t)\log 2}+\frac{2^{-2000}}d.
\]
After summing over d and multiplying by T the terms coming from
\(1/L\) and the last summand together cost less than \(2^{-1000}\).

To estimate the remaining sum insert \(1=(\log_2 d)/t\) and expand
the numerator into \(\log_2 p\) for each \(p^j\mid d\).
Writing \(d=r p^j\) leaves a sum over supported r with weight \(1/r\).
For fixed r and \(j=1\) above the cutoff 512, translate the measure
\(\nu\) by \(\log_2 r\). The weight \(1/[t(\ell-t)]\) has one turning
point. Partial summation on its two monotone portions bounds the
answer by the integral on the entire interval divided by M, plus
at most \(4\cdot2^{-115}/[a(\ell-b)]\). Small primes and all higher
powers together cost at most \(1024.001/[a(\ell-b)]\).
Summing over r costs at most H. Thus the second main term is below
\[
 2 C H^2\left(\frac1{M\ell}\log\frac{b(\ell-a)}{a(\ell-b)}
                    +\frac{1025}{a(\ell-b)}\right)<0.02599086.
\]

### Dropping primitivity

In an ordinary joint representation each excluded prime must occur
to even exponent, by removing the common power of that prime from
a pair in a field where it is inert. Write the label as \(w^2 m\),
where w collects precisely these excluded powers and m is supported.
For \(1<w\le2^{80}\) apply the original sieve to m in at most
\(L/w^2+1\) terms at level \(2^{104680000}\). The
[small-square sum](grid_sphere_aligned.md#finite-probability-calculation)
is below \(1.076\cdot10^{-8}\). For larger w sum \(L/w^2+1\)
up to \(\sqrt X\). The resulting addition in T positions is at most
\(3.504\cdot1.076\cdot10^{-8}+T2^{-80}+2^{-1000}\).
Combining all terms bounds the probability of an ordinary composite
match at **each position** by \(0.094318/T\).

## First-match schedules

Use m prespecified positions per draw and put \(x=m/T\).
The [aligned prime estimates](grid_sphere_aligned.md#finite-probability-calculation)
give \(\Pr(\text{any prime})\ge r=x(0.9999998-x/2)\), by the
first two inclusion-exclusion terms. The single-position lower
coefficient before rounding exceeds 0.99999988 and the pair upper
coefficient is below one after scaling by \(T^2\). Every prime has
a positive representation in each field.

The probability of reporting a composite is at most \(0.095x\).
Even allowing missed nonempty lines with probability at most
\(\epsilon\), the probability of any report is at least \(r-\epsilon\).
Run independently until the first report, at most n times. The chance
of a prime is at least
\[
 \left(1-\frac{0.095x}{r-\epsilon}\right)
 \left[1-(1-r+\epsilon)^n\right].
\]
This permits arbitrary tie-breaking. Each returned position must
really be a joint match. A first report uses a single proof attempt,
including when the attempt fails.

| Positions per line | Lines | Maximum positions | Miss allowance per line | Selection floor |
|---:|---:|---:|---:|---:|
| 65,536 | 100 | 6,553,600 | 0 | 50.1452% |
| 1,048,576 | 7 | 7,340,032 | 0 | 53.4025% |
| 1,048,576 | 7 | 7,340,032 | 0.009 | 50.2484% |
| 3,600,000 | 2 | 7,200,000 | 0 | 50.1718% |

Using the [existing budget assumptions](proth_diffusion_filter.py)
of 1,000 seconds for setup and 2,256,001 seconds each for a proof and
repeat leaves 3,860,428 seconds per line for the seven-line design.
These are cost targets. The direct merge still has exponentially
many square inputs.

## Why drawing from all tuples is expensive

On a supported label with k distinct prime factors, each field has
\(2^{k-1}\) primitive pairs after normalizing the first field by
\(x=2\bmod4\). Each prime power belongs entirely to one conjugate
in a primitive representation. The class-number-one calculation in
the [form proof](grid_sphere_overlap.md#the-eight-tests) gives generators.
Signs and conjugation identify opposite choices. In the first field
the extra units rotate the pair, handled by the normalization.
Thus the number of tuples is \(M^{k-1}\), as in the
[orientation count](grid_norm_sampling.md#finite-lower-bound-for-selecting-from-proposals).

We now bound the bias on this particular finite family. For
squarefree supported d let \(w_d=M^{\omega(d)}/d\), including \(w_1=1\).
Set
\[
 R(t)=\sum_{d\le2^t} w_d,\quad J_0(t)=\int_0^t R(v)\,dv,\quad
 E=263000,\quad V=332192839.
\]
All sums in this section use squarefree supported d.
Expanding the logarithm of each d gives
\[
 tR(t)-J_0(t)=
 \sum_{d\le2^t}w_d
 \sum_{\substack{p\le2^t/d,\ {\rm split}\\p\nmid d}}
             M\,\log_2 p/p .
\]
For the upper bound allow the primes dividing d, costing at most
\(M\cdot1025\) in error from the uniform measure. For the lower
bound discard all primes through \(2^{512}\) and subtract at most
\(Mt/Y\) for primes dividing d. Consequently
\[
       (t-E)R(t)\le2J_0(t)\le(t+E)R(t),\qquad 0\le t\le V .
\]
Integrate \(J_0'/J_0\le2/(t-E)\) forward from a and
\(J_0'/J_0\ge2/(t+E)\) backward from a. Both give
\[
 J_0(t)\le J_0(a)(t+E)^2/(a-E)^2,\qquad
 2J_0(a)\le(a+E)R(a).
\]

For \(u=3/a,\ \delta=u/\log2\) write
\[
 B(\delta)=\prod_{p\ {\rm split}}(1+M p^{-1-\delta})
            =u^2\int_0^\infty e^{-ut}J_0(t)\,dt.
\]
The integral past V contributes at most
\(16e^{-3uV/4}B(\delta/4)\) by positivity. Integrating the polynomial
majorant over the positive axis proves
\[
 R(a)\ge
 \frac{[B(\delta)-16e^{-3uV/4}B(\delta/4)](a-E)^2}
      {(a+E)(1/u+E+uE^2/2)}
 >1360000.
\]
The numerical evaluation below gives a lower bound of 1,365,008.

Take all labels of the form \(dP\) with \(d\le2^a\) in this sum and P
prime. Here \(P>2^a\), so d is unique and every such P splits since
the label and d have all eight signs positive. The tuple count equals
\(M^{\omega(d)}\). For fixed D and position the same progression
estimate as for small complements bounds the mean tuple count below by
\[
 \frac{28.3950646877}{332192840\log2} R(a)
       -\frac{2^{82}\sqrt{X2^a}}L R(a).
\]
For the error use \(R(a)\le(1+a\log2)^M<2^{26M}\), by expanding
the M-fold harmonic sum over ordered products. Multiplying the
error by T gives less than \(2^{-1000}\). The mean tuple count is
therefore above \(1350000/T\). The mean prime contribution per
position is at most \(1/T\) after averaging D, since a prime contributes one
normalized tuple. Their ratio gives the global bound, including
for any fixed sublist of positions.

## Numerical ingredients

### Split primes on the logarithmic axis

Apply the [GRH interval bound](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
with modulus \(Q=5496233512<2^{33}\), rescaling its upper endpoint
within \(2^{332192840}\). Its proof uses the endpoint in the square
root and the upper bounds on the logarithms only. The split classes
have proportion \(1/M\). For any part of a binary interval
\([2^j,2^{j+1})\), \(j\ge512\), the count error summed over classes
is at most \(2^{33+81+(j+1)/2}\). Weight by \(\log_2 p/p\) via
partial summation, paying at most \(2(j+1)/2^j\) times this error.
The main integral is length in binary logarithms divided by M.
Summing the geometric tail gives less than \(2^{-115}\), including
integer endpoint rounding. The elementary bound below 512 follows
from \(\sum_{p\le n}\log p/p\le2\log n\) by counting contributions
to \(\log(n!)\).

### A smoothed product of 255 character sums

For \(0<\eta\le6\cdot10^{-8}\), put
\[
 C(\eta)=\zeta(1+\eta)^{-1}\prod_{\chi}L_{>Y}(1+\eta,\chi)
\]
with all 256 characters and the same omitted primes as in the
[earlier product](grid_sphere_overlap.md#a-finite-bound-on-h).
The directed calculation establishes
\(-3.67<\log C(\eta)<-3.04\).
For nonprincipal characters compute
\(\sum_{n\le U}\chi(n)(1/n-n/U^2)\) at \(U=4Y\).
The integer bin weight is \(\lfloor U^2/n\rfloor-n\), with absolute
rounding error at most \(1/U\) after rescaling and summing.
The correction to \(L(1,\chi)\) is bounded by \(5\cdot2^r\sqrt c/U\)
for conductor c and r removed primes.

For details put \(f_h(x)=\min(x/h^2,1/x)\) on \(x>0\) and zero
elsewhere. The correction is \(\sum\chi(n)f_U(n)\).
At frequency of distance \(\theta>0\) from the integers the
Fourier sum is bounded in magnitude by \(1/(4v^2)\), \(v=h\theta\).
Indeed the second differences have absolute sum at most \(4/h^2\)
by the total variation of the derivative, and the squared Fourier
multiplier is at least \(16\theta^2\). For \(v\le1/2\), a second
bound is \(2+\log(1/v)\). Sum through \(k=\lfloor1/(2\theta)\rfloor\).
For \(h\ge1\) the linear part contributes at most one and the harmonic
part at most \(\log(k/\lfloor h\rfloor)\le\log(1/v)\).
For \(h<1\) use \(1+\log k\). The remaining decreasing tail
contributes at most \(1/(2\theta(k+1))\le1\) by geometric summation.
The two-sided decreasing envelope using the logarithmic bound through
\(1/2\) and the quadratic bound afterwards has integral
\(4+\log2<5\). Gauss completion and comparison with this integral
give \(5\sqrt c/h\) for a primitive character. Inclusion-exclusion
uses \(f_U(dn)=f_{U/d}(n)/d\), proving the claim for induced characters.

Changing the exponent from 1 to \(1+\eta\) costs at most \(330\eta\)
per character. The finite derivative sum is bounded by
\(\log U(1+\log U)\), and partial summation of the tail costs at most
\(2^r\sqrt c(1+\log c)\log U/U\), checked for all conductors.
The small Euler factors use the earlier product. The omitted
nonsplit corrections above 65,535 reduce its logarithm by less than
\(129/65535\). The exponent change increases the logarithm by at most
\(300M\eta\).

### Applying the product

The split Euler product through \(2^b\) at exponent one is bounded
by evaluation at \(\eta=1/(b\log2)\) followed by a logarithmic
correction of at most \(1/M+1025/b\) from the split prime measure
and higher powers. Therefore
\[
 \log H_{\rm actual}\le
 \frac{\log(1+1/\eta)-3.04}M + 1/M+1025/b .
\]
This gives \(H_{\rm actual}<1.066673\).
To estimate \(B(\eta)\), compare with \(\zeta(1+\eta)C(\eta)\).
At a split prime, putting \(v=p^{-1-\eta}\), the ratio is
\((1+Mv)(1-v)^M\), with log between \(-33024v^2\) and zero.
At other primes above Y it is \((1-v^2)^{M/2}\), within the same
bounds. The total log loss is less than \(33024/Y<0.004\). Thus
\[
 e^{-3.674}/\eta\le B(\eta)\le e^{-3.04}(1+1/\eta).
\]

The low-priority replay including the bounds, reduced generator and
wheel slice used 2.30 CPU seconds and 102,858,752 bytes peak resident
memory in the Python process. Compilation, exploration and independent
checks are additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_witness.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_witnesscheck.py
~~~
