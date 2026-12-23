# Using a grid step to make the final prime provable

The [nine prime pixels](grid_circle_nine.md) all have \(1057\mid n-1\)
and \(n<1057^3\). They admit a short verification with one base per
number. At **100,000,001 decimal digits** we can keep that proof
structure, retain a lower bound for prime density and incorporate the
small primes in the [sixteen-step run](grid_straight_runs.md).

The [two-read selection rule](grid_circle_cyclic.md) then needs **44,695,552**
positions, down 45% from 81,264,640. Given exact aggregate answers and
uniform random draws, the probability of selecting and certifying a
prime exceeds **50.40204%**. The number of positions is a count of terms
in those queries. Computing the full answers is still infeasible with
the methods tested. The comparison gives no measured reduction in
GPU time or in the existing Proth search.

[Arithmetic and replay](grid_circle_certified.py) ·
[Character-sum proof](grid_circle_vaughan.md) ·
[Limits of Fourier compression](grid_circle_spectrum.md)

The [recursive certificate](grid_circle_recursive.md) uses one prime q
at each scale. Its first 1,333-position test yielded two 1,695-digit
primes by direct modular powers.
The [255-strip design](grid_circle_wheel.md) further reduces the top
batch to 8,355,585 terms. A [square-class count](grid_circle_classes.md)
limits filters built from separate coordinate tables.

## An order test from the spacing

Let \(q>1\) be a product of distinct certified primes. Consider
\(1<n<q^3,\ n=1+kq\). For \(1\le a<n\), put \(r=a^k\bmod n\).
Check
\[
 r^q=1\bmod n,\qquad
 \gcd\left(n,\prod_{p\mid q}(r^{q/p}-1)\right)=1 ,
\]
with p prime. For every prime divisor of n the order of r is exactly q,
so the divisor is one modulo q. If n is composite, the cubic bound
allows only two prime factors counted with multiplicity. Write
\(n=(1+uq)(1+vq)\), where \(u,v\) are positive. Then \(uv<q\) and
\(u+v\le uv+1\le q\). Therefore
\[
 s=1+((k-1)\bmod q)=u+v,\qquad t=(k-s)/q=uv .
\]
Reject if \(t>0\) and \(s^2-4t\) is a nonnegative square. A square
has the required parity for integer roots, both positive since
\(s,t>0\). This makes the rejection exact. The order and discriminant
checks together suffice to prove primality. The discriminant can run
first. A failed base by itself is inconclusive.

For a prime n, a uniform a gives a uniform element r of the subgroup
of order q. The chance that the order is smaller than q is bounded by
\(\sum_{p\mid q}1/p\). In particular, repeated divisibility of k by
primes of q causes no problem.

Split the list into near-equal parts with products \(q_L,q_R\). Send
\(r^{q_R}\) to the left and \(r^{q_L}\) to the right. The leaves get
the complementary powers. Raising one leaf to its own p checks
\(r^q=1\). Products of differences can be accumulated as leaves finish.
For the parameter choice below, the tree depth is 18 with 40,960
leaves at depth 17. Binary powering needs at most **2,236,628,523
modular squarings** including \(a^k\) and the final leaf power.
The count uses \(N+1-511K\) for the initial power and
\(512(18K-40960+1)\) for the rest. Multiplications, gcd, proving the
small primes and construction of the tree cost extra. These are general
moduli. A timing for a special-form Proth modulus cannot price this step.

## Sampling the spacing

Use
\[
 N=332192810,\quad X=2^N,\quad
 m=4\cdot9699690=38798760,\quad \varphi(m)=6635520,\quad
 c=277238417 .
\]
The center pixel c is coprime to m and is 17 modulo 120. The multiplier
four retains the modulus 120 needed by the circle test.

Choose \(K=221184\) distinct primes uniformly without replacement in
\([2^{511},2^{512})\). Their product q satisfies
\[
 113025024\le\log_2 q<113246208,\qquad q^3>3X,\quad q<X^{0.35}.
\]
A precise sampler draws uniform odd integers in the bin independently
and retains new certified primes. A preliminary one-sided composite
screen is allowed. Restricting to an easy subclass of primes would
change the distribution.

### Adapting the character estimate

For the m and q here define
\[
 E_m(q)=X^{-1}\max_{(b,mq)=1}\sup_{0\le Y\le3X}
 |\varphi(mq)\theta(Y;mq,b)-\varphi(m)\theta(Y;m,b)|.
\]
The [maximal estimate and averaging proof](grid_circle_vaughan.md)
use different parameters in their numerical example. The following
changes give the bounds for this sample.

* The prime pool size exceeds \(2^{502}\). In the pool argument there,
  put \(T=2^{511}\), still using modulus 120 for counting the pool.
  The lower bound is \(0.99T/\log(2T)>2^{502}\).
  Since \(K<2^{18}\), any integer \(d>1\) divides q with probability
  at most \(d^{-0.94}\). For a product of j distinct pool primes the
  probability is at most \(2^{-484j}\) and \(484>512\cdot0.94\).
  All other d have zero probability.
* In (1) of that proof replace 120 by m for the character twist and
  coprimality condition. Only the short-sum bounds depend on the
  complete period. Its increase is \(m/120<2^{19}\), so multiplying
  the entire bound by \(2^{19}\) suffices. The number of twists is
  now \(\varphi(m)<2^{23}\).
* After averaging, on each scale \(2^{511}\le D\le X^{0.35}\),
  the four relative terms are
  \[
  D^{2.06}X^{-5/6},\quad D^{-0.94},\quad
  D^{0.06}X^{-1/24},\quad D^{1.06}X^{-1/2}.
  \]
  Each is below \(2^{-480}\). For the second use \(0.94\cdot511>480\).
  For the others substitute the largest D. The total is below
  \(2^{23+27+12+19+6\cdot28+2-480}=2^{-229}\).
  The correction for primes dividing q is at most
  \(2^{23}X^{-0.65}\log X<2^{-229}\).

Thus \(\mathbb E E_m(q)<2^{-228}\). By Markov's inequality the chance
of \(E_m(q)>2^{-164}\) is below \(2^{-64}\). Use the weaker \(2^{-60}\)
in the calculation. This is an averaged statement. It requires no
primality-distribution conjecture at an individually prescribed large q.

## Placing the grid

Let \(C=11\cdot2^{17}, L=31C\), \(S=mq\), and take the first \(n_0\ge X\)
that equals c modulo m and 1 modulo q. Put
\[
 W=\prod_{p\le L}p,\quad H=\lfloor X/S\rfloor,\quad
 M=1+W\left\lfloor (H-1)/W\right\rfloor.
\]
Here W is an index wheel with p running over primes. For positive
integer t the primes in \((\lceil t/2\rceil,t]\) divide
\(\binom{t}{\lfloor t/2\rfloor}\le2^t\). Iteration gives
\(\log_2 W<2L+\lceil\log_2 L\rceil\).
Then \(0\le X-SM<S(W+1)<2^{-512}X\). All positive index differences
below L are units modulo M because \(M=1\bmod W\).

Choose A and B independently uniform modulo M and set
\[
 n_i=n_0+S((A+iB)\bmod M),\qquad 0\le i<L.
\]
Any two positions are independent by the invertible two-by-two
linear transformation of A and B. The interval of the progression
has endpoints \(z_0=n_0-S\) excluded and \(z_1=n_0+(M-1)S\) included.
We have \(X-S\le z_0<X,\ z_1<2X\). Thus all labels have the claimed
digit count. Every label is 17 modulo 120, so it uses the same
[circle parity](grid_circle_single.md) at index \((n_i-17)/120\)
and every genuine prime gives a mark.

## Marginal probabilities

Condition on a q with \(E_m(q)\le2^{-164}\). For \(1\le h\le R=2^{60}\)
coprime to S, count primes in \((z_0/h^2,z_1/h^2]\) in the class
\(n_0h^{-2}\bmod S\). Write \(w=(N-121)\log 2,\ v=(N+1)\log 2\).
All endpoint logs are between w and v and
\(w>0.03\sqrt m\log^3m\). Use the following explicit bound in the
fixed modulus m at both endpoints.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)
\[
 |\theta(y;m,b)-y/\varphi(m)|< y/(160\log y).
\]
The main term in the weighted count is
\(SM/(h^2\varphi(S))\). The relative error is at most
\[
 \delta=\frac{3.01\varphi(m)}{160w}+2^{-42}.
\]
Indeed \((z_0+z_1)/(SM)<3.01\), and the two large-modulus errors
contribute at most \(2\cdot2^{-164}XR^2/(SM)<2^{-42}\).
Also \(1\le q/\varphi(q)<1+2^{-490}\) by the union bound on the
excluded residues. Divide the prime count by M. At \(h=1\) the
prime probability lies in \([a,b]\), and for general h the upper
bound is \(b/h^2\), where
\[
 a=\frac{m(1-\delta)}{\varphi(m)v},\qquad
 b=\frac{m(1+\delta)(1+2^{-490})}{\varphi(m)w}.
\]

Every marked composite has form \(ph^2\) with prime p, \(h>1\)
and \((h,S)=1\). When \(h>R\) at most \(M/h^2+1\) progression
positions are divisible by \(h^2\), since S is invertible modulo
\(h^2\). Their combined probability is at most
\(1/R+\sqrt{2X}/M<1/R+2^{-510}\).
A composite-mark upper bound is
\[
 f=b\left(\frac{\pi^2}{6}\prod_{p\mid m}(1-p^{-2})-1\right)
    +2^{-60}+2^{-510}.
\]
The replay gives \(a>2.53800038\cdot10^{-8}\),
\(b<2.54075468\cdot10^{-8}\) and \(f<2.63569680\cdot10^{-10}\).

Use the five-bit group XOR and the selected 26-bit field sum. The
same decoding works because \(16C<2^{26}-1\). By the
[isolation inequality](grid_circle_cyclic.md#why-the-two-reads-suffice),
including the bad-q and witness probabilities, success is at least
\[
 (1-2^{-60})(1-K/2^{511})
 \frac{3La-L(L-1+2(C-1))b(b+f)}4 > 0.50402049.
\]

## What ran

The replay checked 5,983 small group configurations and 27,042
certificate comparisons, including repeated divisors of k. The
composites 5,461 and 26,824,547 both pass the chosen order checks.
The discriminant rejects each. Eight distinct 512-bit primes were
proven by FLINT from 922 seeded odd draws. This exercises a small
part of the sampling operation.

For two scaled rows of 127 numbers, exact integer square tests after
filtering x by common residues supplied all marks. The divisor count
parity agreed for every position. The weighted circle proof and FLINT
agreed on every prime flag. Each experiment made 1,536 seeded cyclic
draws, using group widths 1 through 4 and deliberately allowing a zero
stride. A single random witness was attempted for each returned address.

| Fixed modulus | q | First label | Last label | Marks | Primes | Sole selected marks | Certificates | Composite returns | Missed prime witnesses |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 1,057 | 93,017 | 16,074,857 | 31 | 28 | 69 | 52 | 9 | 8 |
| 38,798,760 | 101,909 | 886,790,105,657 | 499,083,587,043,497 | 27 | 27 | 115 | 114 | 0 | 1 |

For the second row, only 45,504 of 11,170,089 possible odd x at the
largest radius survived the common residue test. There were 3,853,014
exact square tests across the row. The filter still begins with a scan
to the square root of the largest number. These small rows illustrate
the computations. Their discovery rates differ from the large-grid
probability calculation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_certified.py
~~~
