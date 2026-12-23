# Adaptive digit reads on a single TF32 survivor

Under the [Dirichlet GRH supply estimate](prime_norm_window_sampler_bulk.md),
no single-candidate voter with any of the following path limits can
be 60% correct on **every** TF32 survivor of the
[300-line cubic generator](prime_norm_window_sampler_cubic.md).

* 972,800 arbitrary binary digits of the candidate
* 15,200 arbitrary 64-bit words, including unaligned reads
* 292,800 arbitrary decimal digits

Choose one fixed base for the voter. Addresses can depend on all
prior answers and the voter's coins. Count distinct digit positions
on the path, including preprocessing. The voter gets the TF32
survival flag, independent training and unlimited computation.
Its only further information about the draw comes from the
candidate digits. Extra information from the seed, other candidates,
or the trial report would require a separate analysis.

The result concerns the first call. The [fresh-vote schedule](prime_norm_window_sampler_votes.md)
requires the same accuracy even after earlier calls. Reading 15,201
64-bit words uses only 121,608 bytes. This lower bound rules out
small probes and leaves the 168.26 ms timing question open for
methods reading more data.

## A population of possible first calls

Use \(K=2^{219000000}\), \(U=K-3\), \(L=K(1-2^{-64})\),
\(H=332192840\), \(W=2^{20}\), and the
[original progression](prime_norm_window_sampler_bulk.md)
\[
   N=o+mx,\qquad m=8\cdot3^{69863450}\prod_{5\le p\le W}p,
   \qquad 0\le x<L .
\]
Here and below \(p\) runs over primes. The first slot of line zero
has \(x=a_0\) and every such \(x\) passes the coefficient guard.
Use the uniform distribution on these intercepts. All labels are
below \(2^H\). Let \(P\) denote primality and \(S\) survival
through \(2^{32}\). From the [wheel bounds](prime_norm_window_sampler_log.py),
the progression count and the [occupancy estimate](prime_norm_window_sampler_occupancy.md),
\[
              \Pr(P)>1.07\cdot10^{-7},\qquad \Pr(S)<.626 .
\]
Truncating the original uniform interval costs at most \(2^{-64}\)
in either estimate.

Every surviving \(x\) can occur on a grid passing the occupancy
checks. Freeze \(x\) and choose the remaining seven coefficients
uniformly below \(U\). On line zero each other slot has a uniform
slope parameter \(y\) and label \(o+m(x+iy)\), \(1\le i<32767\).
Each trial prime above \(W\) specifies one forbidden residue of
\(y\). The order-40 bound below gives survival below .626 at
each slot, also for this interval of length \(U\). Markov bounds
line-zero overflow by \((1+32766\cdot .626)/20964\).
At every other line \(j\), the unit coefficient \(j\bmod U\)
of the linear term gives uniform starts even with \(a_0\) fixed.
The slopes are independently uniform. Replacing the two intervals
by \([0,K)\) costs at most \(6/K\) per line. The occupancy tail
there is below \(10^{-6}\) per line. Including the other seven
coefficient guards gives total bad probability below .98. Hence
the first slot can be presented first, even with the grid caps.
Only existence of a compatible grid for each survivor is needed.

## Amplifying the required accuracy

Run the proposed first-call algorithm from scratch 53 times using
independent coins on the same input. Let \(A\) be the event of 53
prime predictions. Extend the digit decision tree to other inputs
by truncating at the budget and assigning arbitrary answers on
missing paths. We will make no accuracy assumption on those
extensions. Writing \(X=\Pr(P\cap A)\), we have
\[
     X>1.07\cdot10^{-7}(.6)^{53},\qquad
     \Pr(S\cap A)\le X+.626(.4)^{53}.                         \tag{1}
\]
This amplification is a proof device. It needs only the proposed
accuracy for a single fresh invocation.

Let \(h\) count the hits on \(N\) by primes in
\((W,2^{32}]\), and use the even Bonferroni polynomial
\[
       B=\sum_{j=0}^{40}(-1)^j\binom hj,\qquad
       0\le B-[S]\le\binom h{41}.
\]
The reciprocal prime sum in this range is below .5 by the
occupancy product lower bound of .6244. Each 41-fold
intersection has one allowed residue modulo its product. Thus
\[
       \mathbb E(B-[S])
           \le .5^{41}/41!+2^{32\cdot41}/L<2^{-200}.         \tag{2}
\]
The same count with the slope in place of \(x\) and length \(U\)
gives the bound used above by comparing the order-40 sum to
the complete-period product below .62568. There are at most
\(2^{32\cdot40}\) distinct product indices in that sum.

Now take \(u=25780000,\ v=26650000\), and put
\[
        T=1-\frac1{12}\sum_{2^u<p\le2^v}[p\mid N],
        \qquad
        \delta=\frac1{12}\sum_{2^u<p\le2^v}\frac1p .
\]
Thirteen such primes have product above \(2^H\). Consequently
\(T\ge0\) and \(T=1\) at a prime. For \(a=u\log 2,\ c=v\log 2\),
the [Rosser–Schoenfeld bounds](quadratic_line_radius_strip_square_budget.md)
give
\[
       12\delta\ge\log\frac{c-1/(2c)}{a+1/(2a)}-2^{-u}>.033 .
\]
The correction pays for all reciprocal powers beyond the first,
using \(\sum_{n>2^u}1/(n(n-1))=2^{-u}\).

## Two digit windows with the full wheel

Use the [two-window method](prime_label_bits.md). The change here
is to keep the TF32 polynomial in the constant term and estimate
only the frequencies from the much larger primes. This compares
the prime mass directly to the mass on surviving inputs to the
voter.

Fix the coins. In base \(b=2\) use \(J=1,\ t=3\). In base
\(b=10\) split \(x\) into \(J=25\) classes modulo 25 and use
\(t=3\). On each class,
\[
            N=c_0+b^t z,\qquad 0\le c_0<b^t,
            \qquad M=mJ/b^t,\quad (M,b)=1 .
\]
The active \(z\)'s form a progression of step \(M\) starting
at \(z_0\). Its length is the number of intercepts in that class.
Using 82,025 primes through \(W\) gives
\(\log_2 M<110730949+20\cdot82025=112371449\).

Choose \(Q=b^\ell\) the smallest power at least
\(M2^{32\cdot40+2v}\). In the interval starting at \(z_0\)
of length \(M\) times the class count, use all complete aligned
chunks of \(Q^2\) integers. Discard the two edge pieces. The
lost probability summed over all classes is at most
\[
              2J(Q^2/M+1)/L < 2^{-200},
\]
since \(Q< bM2^{1280+2v}\). Call the retained event \(C\).
On a complete chunk start with uniform integers \(z\), then
weight by \(M[z=z_0\bmod M]\). The outside multiplier taking
each such weighted average back to the original measure is
\(Q^2/(ML)\). These multipliers sum to at most one.

On the uniform auxiliary chunk the \(2\ell\) moving base-\(b\)
digits are independent. Lower digits of \(N\) and the quotient
above this chunk are fixed. Each leaf of the concatenated
adaptive tree fixes some \(f_1,f_2\) digits in the two windows
of length \(\ell\). For both bases
\[
       (f_1+f_2)\log_2 b\le 53\cdot972800=51558400=F .
\]
Leaves have their actual auxiliary weights, summing to one.

Expand \(B\) as the signed sum of \([d\mid N]\) over products
of at most 40 distinct trial primes, including \(d=1\).
Expand \(T-(1-\delta)\) into the nonconstant characters of each
high prime \(p\). For fixed \(d\), expand the weight modulo \(M\)
and the indicator modulo \(d\). Up to constant phases this gives
frequencies in \(z\)
\[
              \frac ap+\frac rd+\frac sM \pmod1,
       \quad 1\le a<p,\quad 0\le r<d,\quad 0\le s<M
\]
of coefficient magnitude \(1/(12pd)\). The base power
permutes the numerators. The three moduli are pairwise coprime,
so all frequencies for this \(d\), over all high primes, are
distinct. They have circular spacing at least
\(1/(Md2^{2v})\ge1/Q\). Multiplication by \(Q\) permutes them.

For window \(i\), the normalized Fourier polynomial of the
remaining free digits has degree below \(Q\) and squared
coefficient sum \(b^{f_i}/Q\). The
[additive large sieve](https://doi.org/10.1112/S0025579300004708)
bounds the sum of its squared values on this frequency set by
\(2b^{f_i}\). Cauchy–Schwarz on the two windows then bounds the
sum of absolute conditional Fourier averages by \(2^{1+F/2}\).
Because \(\sum_d1/d\le e^{.5}<2\), summing first over the
accepted leaves and then the chunks gives
\[
 \left|\mathbb E [C][A]B\big(T-(1-\delta)\big)\right|
       \le 2^{2+F/2-u}=2^{-798}.                              \tag{3}
\]

## Contradiction and controls

On retained prime inputs \(BT=1\), and \(BT\ge0\) throughout.
Charge discarded primes by the lost probability, then apply
(3), (2) and (1). This yields
\[
     X\le (1-\delta)\big(X+.626(.4)^{53}\big)+2^{-198}.
\]
Yet \((.033/12)\,1.07\cdot10^{-7}(.6)^{53}-.626(.4)^{53}\)
exceeds \(5.85\cdot10^{-24}>2^{-78}\). With 52 calls the
same numerical gap is negative.

The [replay](prime_norm_window_sampler_scattered.py) uses
180-bit intervals and rational bounds. The two-base checks
recover 8,192 toy label occurrences, 97 complete chunks, 44
edges and 2,366 adaptive leaves, including repeated reads.
At two small auxiliary moduli, 1,056 frequencies passed spacing
and permutation checks. Exact cyclic Parseval sums and independent
direct counts checked 80,964 window pairs in 36 bands. Of those,
29 had nonzero discrepancy.

One offline low-priority M4 replay used .55 CPU and .57 wall
seconds at 72,466,432 bytes peak RSS. A preliminary scalar probe
used .03 CPU and .04 wall seconds. No physical labels, GPU or
Colab were used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_scattered.py
~~~
