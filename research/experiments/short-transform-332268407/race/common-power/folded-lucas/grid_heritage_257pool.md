# A single quadratic condition on a new prime grid

Trial division eliminated **191,153,017 of 201,326,592** positions, leaving **10,173,575** unresolved. Their numbers have 100,000,001 through 100,000,018 decimal digits. At the borrowed step time the direct schedule reaches 50% modeled discovery after 5,876,402 Proth tests and **414,111 T4-years**. The [direct Mersenne projection](grid_census.md#costs-and-assumptions) is 165,479 T4-years before proof.

A single positive quadratic representation excludes any input with a nonprincipal prime divisor. Under the incidence estimates below, obtaining even one arbitrary survivor of that test would suffice for a 60.36% lower estimate with one proof attempt. The [small implementation](grid_heritage_maskcheck.md) remains exponential and took far longer than testing the small numbers directly. A [corrected three-bit rule](grid_heritage_257extract.md) removes the incidence assumptions for deciding primality given the counts.

[Trial sieve and schedule](grid_heritage_257pool.py) · [Class calculation](grid_heritage_classmask.md) · [Harmonic bound replay](grid_heritage_257mass.py)

## The actual numbers

Use
\[
 D=76831,\quad u=166096397,\quad s=1+3i,\quad S=2^u s,\quad
 n=1+DS^2,\quad 0\le i<3\cdot2^{26}.
\]
The largest \(Ds^2\) is 28,027,300,914,993,228,460,156, below \(2^{75}\). The two endpoint values of \(\log_{10}(n-1)\) are approximately 100000000.22296 and 100000017.78501. Since \(D=7\bmod24\), each n is 5 modulo 12. At a prime three is a nonsquare, so Euler's criterion is necessary. Removing the powers of two in \(Ds^2\) only enlarges the available power of two in Proth's theorem. Consequently
\[
 n\text{ prime}\quad\Longleftrightarrow\quad 3^{(n-1)/2}=-1\bmod n .
\]
The replay compared the congruence with FLINT on 1,182 smaller Proth inputs, including 23 primes. A second GMP power checked the hits.

At an odd prime \(p>3\) distinct from D, a hit requires a square root \(r^2=-D\bmod p\), and the two possible progressions are given by
\[
                1+3i=\pm(2^u r)^{-1}\bmod p .
\]
The primes 2, 3 and D never divide any label. Through \(B=2^{22}\), FLINT verified 295,947 trial primes and counted them independently over all odd integers. There were 295,930 progressions. Direct modular powers checked their first and last hits. A separate check compared every trial prime against 384 labels at the beginning, middle and end, following an earlier comparison with the full primorial. Both runs gave the same survivor mask. Packed low-bit-first with one for a survivor, its SHA-256 is e99ef22dd1e31ebfa3e1a1b692c4ef0a44b63cf6933d0bbf58cd5dba7b12ff61. The vectorized replay took 3.22 single-thread CPU seconds including the schedule. The earlier version with 384 full primorial gcds took 152.91 CPU seconds.

Use the [same rough-integer heuristic](grid_heritage_classhold.md#cost-and-reproducibility) with independent probabilities \(22e^\gamma/(2u+\log_2(Ds^2))\). This gives mean 1.20001742 and probability 0.69881105 of at least one prime over the full pool. Charging \(2u-1+\lfloor\log_2(Ds^2)\rfloor\) binary updates per test, the first 50% crossing is at \(i=116282007\) after 1,952,098,802,014,235 updates. The 6.689922 ms timing comes from a Mersenne T4 benchmark. It assumes equally fast modular updates at this size and coefficient. With one longest projected proof costing 2,222,345 seconds, reserving two such runs and 1,000 seconds setup leaves 27,090,310 seconds, **2.663 seconds per survivor**, for all selection work. An actual GPU timing for these numbers is missing.

## A possible one-proof selection rule

In \(K=\mathbf Q(\sqrt{-D})\) the [257 ideal classes](grid_heritage_classmask.md) form a cyclic group. The eight primes in \(A=12923632698648127961\) are below B. Their two choices each give 256 ideals covering the nonidentity classes exactly once. For each n surviving the sieve let
\[
 H(n)=\#\{x,y>0:x^2+D y^2=An\}.
\]
Then \(H(n)=0\) exactly when **every** prime dividing n has form \(x^2+Dy^2\). This follows from the [ideal pairing and sign proof](grid_heritage_maskcheck.md#count-and-check). In particular each prime n passes, while \(1+D\cdot306280^2=5583533\cdot1290816997\) also passes despite being composite. Both of its supplied prime divisors exceed B.

Suppose a procedure returns one arbitrary label with \(H=0\) whenever there is one. Let F count the composites that pass. The event that a prime exists and \(F=0\) suffices. For the model below this gives
\[
 \Pr(\text{success})\ge\Pr(\text{a prime exists})-\mathbb E F
 \ge 0.69881-1.20002\cdot0.06826-0.013207>0.60368.
\]
The subtraction allows dependence between F and the prime count. The 0.69881 and 1.20002 inputs use the independent candidate heuristic. Converting the analytic sums below into an expected composite count also requires the following hypotheses.

- For a squarefree composite remove its largest prime. Assume the expected number of such passes is at most 1.20002 times the maximum [cofactor reference sum](grid_heritage_buckets.md#distribution-assumptions) over candidate sizes, using permitted primes \(p=x^2+Dy^2>B\).
- For repeated factors assume the expected total incidence of permitted \(p^2\mid n\) across all original positions is bounded by \(3\cdot2^{26}\sum_{p>B}2/(p(p-1))\), summed over permitted primes.

These are assumptions on a fixed short sequence. The numerical prime-sum bounds below concern the reference sums themselves. No complete selector has been run at this height.

## Finite bounds for the reference sums

Set \(t=166096435\log2\). For the permitted primes the replay proves
\[
 \nu=\sum_{B<p\le e^t}\frac2{p-1}<0.061884,\qquad
 m(n)=\sum_{B<p\le\sqrt n}\frac{2\log p}{(p-1)\log n}<0.002016 .
\]
Use unrounded values in \(R=e^\nu[1+(\nu+2)m]-1<0.06826\). The [ordered-tuple estimate](grid_heritage_buckets.md#distribution-assumptions) bounds the cofactor sum by R.

Here are the details for reproducing the constants. Include ideals at 2, and let \(h=257,\ L_*=h\pi/\sqrt D\). In each reduced class \((a,b,c)\) count the nonzero points of \(ax^2+bxy+cy^2\le X\) up to simultaneous sign. The main term is \(\pi X/\sqrt D\). At each integer y the row length differs from the integer count by at most one. The sum of lengths differs from the integral by at most the maximal length, since lengths decrease on either side of zero. With \(|y|\le2\sqrt{aX/D}\), dividing by two and removing the origin gives an error at most \((1+2\sqrt{a/D}+1/\sqrt a)\sqrt X\) for \(X\ge1\). Summing constants over all forms gives \(J<310.608\).

Evaluate the [finite part formula](grid_heritage_classmass.md#finite-part-at-one) with \(\Delta=\sqrt D/2\) on all reduced forms, using the power of the class over 2 to label each form. There is no subtraction for even norms. Each nonzero frequency of the cosine transform gives \(L_\chi(1)\) since conjugate ideal classes have the same norm counts and common constants cancel. The smallest value exceeds 0.22550. The [partial summation and convolution proof](grid_heritage_classmass.md#from-constants-to-the-finite-prime-sums) applies to each character with coefficient discrepancy J. Average the errors before partial summation to use
\[
 E=\frac{1+14J/L_*+43J\sum_{\chi\ne1}1/L_\chi(1)}h<16110.065,\qquad
 C=\frac{\gamma+\log L_*+\sum_{\chi\ne1}\log L_\chi(1)}h .
\]
For a lower Euler prefix L include all powers of inert primes through \(2^{16}\), the ramified D, and the 483 permitted primes through B. The terms are respectively \(-\log(1-p^{-2})\), \(-\log(1-D^{-1})\) and \(-2\log(1-p^{-1})\). Omitting other terms decreases L. The part of this finite prefix beyond \(e^t\) is below \(10^{-25}\) by geometric summation. Increasing \(2/p\) to \(2/(p-1)\) costs at most \(2/B\). Hence
\[
 \nu\le\log(t)/h+C-L+2E/t+2/B+10^{-25},\qquad
 m(n)\le 1/(2h)+(E+1)/(332192810\log 2).
\]
The latter inequality uses \(2\sum_{j>B}\log j/(j(j-1))<1\). Finally enumerate permitted primes through \(2^{28}\) and use the [disjoint rectangle estimate](grid_heritage_classmass.md#from-constants-to-the-finite-prime-sums) beyond it with spacing \(\sqrt D\). The repeated-factor sum multiplied by all original positions is below 0.013207.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_257pool.py --verify
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_257mass.py
~~~
