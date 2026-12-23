# How much can a predesigned pattern of clear slots buy?

An irregular six-slot pattern produced **45,260** windows clearing a
small-prime screen on a reduced grid. The best straight stride under
the design criterion produced **26,722**. The first slot was prime in
**29.28%** and **29.01%** of these windows, respectively. Screening
only the first slot gave **29.03%**.

At prize size consider **320,000 distinct offsets** on the
[affine grid](grid_order_new_theta36_line.md#lines-and-queries). Give the
designer a favorable residue through \(2^{24}\) and require every position
to avoid all primes through \(2^{256}\).

* Every locally admissible pattern has **more than \(2^{195450000}\)**
  eligible starts, even after fixing one favorable residue vector.
* A uniform start with that vector clears the whole pattern with probability
  **below \(2^{-792177}\)** for any offsets, and **below \(2^{-1007795}\)**
  for any arithmetic progression.
* Grant the best such pattern and a uniform draw from its eligible starts
  for free. At any preselected slot the prime probability is below
  **0.003257%**. Even 14 guesses give less than **0.04560%** success.
  A 50% chance requires at least **15,353** guesses.

A second bound allows the slots to move after each probe. With reports
through \(2^{128}\) on 320,000 adaptive probes per start, 14 final guesses
have success probability below **0.007980%**, and 50% requires at least
**87,726** guesses. This extends the [84-bit report calculation](grid_scan_shared.md).
Both bounds allow a binary primality reply on each final guess. They
concern choices using the specified observations of a random start.
[Interval bounds, exact sieve checks and reduced experiment](grid_order_new_theta36_admissible.py)

## Designing the offsets

On the reduced grid take \(q=32771,32779,32783\), \(X=2^{43}\),
\(S=24q\), \(K=\lceil X/S\rceil\). Enumerate every \(K\le A<2K\)
with \(A=17\bmod35\). At offset t use
\[
 n_t=1+12q+S(A+35t).
\]
These are one modulo 35. For a set of offsets containing zero, choose
spacing by maximizing the independent-residue count
\[
               \prod_{7<p\le127} (p-\#\{t\bmod p\}).
\]
The straight pattern tries every stride 1 through 819. The irregular
pattern starts at zero and greedily adds one unused offset from 0
through 4,095, taking the smallest maximizer. The score uses the
offsets alone, so all three q use exactly the same designs.

| Offsets | Predicted clear | Actual clear | First slot prime | Prime fraction |
|---|---:|---:|---:|---:|
| 0 | 477,449.5 | 477,413 | 138,613 | 29.03% |
| 0 through 5 | 7,742.7 | 7,542 | 2,202 | 29.20% |
| \(143i,\ 0\le i<6\) | 26,546.3 | 26,722 | 7,751 | 29.01% |
| 0, 2431, 2717, 1595, 4026, 1309 | 45,199.0 | 45,260 | 13,251 | 29.28% |

These are counts over the same 958,416 starts. FLINT tested every first
label. Direct gcd checks on every 113th start agreed with the progression
sieve. The small experiment measures a specific design. The full-size
bounds below hold for every choice of offsets in the stated domain.

## An interval with any allowed pattern

At full size use \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq\)
with any fixed product q of 216,697 distinct 512-bit primes as in the
affine grid. Let \(K=\lceil X/S\rceil\), so
\(2^{221243920}<K<2^{221460643}\). For \(K\le A<2K\) take
\[
 n_h=1+2Wq+S(A+h),\qquad 0\le h\le K/2^{18}.
\]
All labels lie in \((X,3X)\). Put \(L=320000,\ Y=2^{24}\) and
\(P=\prod_{19<p\le Y}p\). The sum of the prime bit lengths in P is
24,678,239. Local admissibility requires at least one choice of A
modulo each prime avoiding a hit at every selected offset. Above Y
this is automatic since \(p>L\). Fix any such \(A\bmod P\) using the
Chinese remainder theorem. For example \(h=iP,\ 0\le i<L\), and
\(2A=-1\bmod P\) put all labels at one modulo P.

We count simultaneous constraints through \(Z=2^b\). For the adaptive
case also pin A at primes between Y and Z with product R of at most
\(2^w\). Otherwise \(R=1\). At each unpinned prime in this interval
forbid any \(r_p\le L\) residues. For a clear pattern these are the
roots of the labels in A, so \(r_p\) counts distinct offsets modulo p.
The pinned starts form T consecutive members of a progression of
step PR, with
\[
 T>2^{221243920-24678239-w-1}.
\]
Write \(\alpha_p=r_p/p,\ V=\prod(1-\alpha_p)\). The following bounds
are uniform in every choice of the forbidden sets.

| b | w | Small sieve exponent d | Target sieve exponent z | \(\log_2 V\) above |
|---:|---:|---:|---:|---:|
| 256 | 0 | 82,000,000 | 14,000,000 | −1,114,405 |
| 128 | 37,000,128 | 37,000,000 | 40,000,000 | −788,192 |

**The number of compatible starts is \(TV(1\pm2^{-1000})\)**.
Here and below a compatible start obeys both the pins and the forbidden
sets. In the first row the count is above \(2^{195450000}\).

## A lower bracket from the upper square

In an independent-residue experiment let \(X_p\) be the indicator of
a forbidden residue, \(J=\sum X_p\), and \(F=[J=0]\). For a squarefree
integer m supported on the unpinned primes with \(r_p>0\), set
\(X_m=\prod_{p\mid m}X_p,\ g(m)=\prod_{p\mid m}\alpha_p/(1-\alpha_p)\).
Take \(D=2^d\). Use the [Selberg weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with \(\lambda_1=1,\ |\lambda_m|\le1\). Their square satisfies
\[
 B=\left(\sum_{m\le D}\lambda_m X_m\right)^2,\qquad
 E B=\frac{1}{\sum_{m\le D}g(m)}=\frac{V}{1-\delta},
 \quad \delta=\Pr\!\left(\prod_{X_p=1}p>D\right).
\]
The last equality holds because each exact hit product m has probability
\(Vg(m)\). Pointwise
\[
                  (1-J)B\le F\le B.
\]
On zero hits the square equals one. On all other outcomes the lower
bracket is nonpositive. Its mean is at least
\(V-Z(E B-V)\), since \(JB\le Z(B-F)\). Bounding the product tail
makes this lower bound accurate even for very small V. The replay
checks both brackets on 1,920 exact masks and weight choices.

For explicit estimates put
\[
 M_\pm(k)=e^\gamma k\log 2\left(1\pm\frac{0.2}{(k\log 2)^2}\right),
\quad
 \mu=L\log\frac{M_+(b)}{M_-(24)},\quad
 U=L\sum_{k=25}^b k\log\frac{M_+(k)}{M_-(k-1)}.
\]
The [Mertens bounds](https://arxiv.org/pdf/1002.0442#page=11) give
\(\sum\alpha_p\le\mu\) and \(\sum\alpha_p\log_2 p\le U\).
Thus \(\log V\ge-\mu/(1-L/Y)\). Convexity on \([0,b]\)
and independence give, for \(t=\log(d/U)>0\),
\[
 \delta\le\exp((U(e^t-1)-td)/b).
\]
The two rows give respectively \(\log_2\delta<-1654,-1450\).

On the actual T terms, one residue class differs in count from its
independent main term by at most one. A square term for indices m,n
has at most \(r(m)r(n)\) classes where \(r(m)=\prod_{p\mid m}r_p\).
Also \(\sum_{m\le D}r(m)\le D\prod_p(1+\alpha_p)\le D e^\mu\).
For the lower bracket there is a further factor at most \(1+ZL\).
Even replacing this factor by \(2^{2z}\), the error relative to TV is
\[
                    \frac{2^{2(d+z)}e^{2\mu}}{TV}<2^{-1000000}.
\]
Together the expectation and rounding estimates prove the claimed count.

## Why changing the shape leaves many exclusions

For b=256, write \(C_p\) for the number of pairs of distinct offsets
coinciding modulo p. Then \(r_p\ge L-C_p\). Each nonzero difference
has fewer than \(221460643/45\) prime divisors above \(2^{45}\).
Consequently
\[
 -\log V\ge L\sum_{2^{45}<p\le Z}\frac1p
        -\binom L2\frac{221460643}{45\cdot2^{45}}.
\]
On a straight progression, primes above \(2^{28}\) that do not divide
the step separate all offsets. One may instead subtract
\(L\cdot221460643/(28\cdot2^{28})\) from the corresponding sum starting
at \(2^{28}\). For either starting exponent k, the reciprocal sum
is at least \(\log(M_-(256)/M_+(k))-1/(2(2^k-1))\), by summing the
logarithm remainder over integers. Division by \(\log 2\) gives more
than 792,177.35 and 1,007,795.79 respectively. The relative count
error above fits within the rounding margin.

## Prime selection after conditioning

Fix any target offset using only the specified pattern and pins. Multiply
B by a second Selberg square on the target at primes above Z coprime
to S, with cutoff \(2^z\). Each excludes one residue, and every prime
label makes this square one. Its independent mean is at most
\[
                  \frac{M_+(b)(1+2^{-492})}{z\log 2}.
\]
Indeed the Selberg denominator dominates the harmonic sum to \(2^z\)
restricted to integers supported on those primes, grouping by squarefree
radical. Removing the other primes costs at most the Mertens product
through Z and \(q/\varphi(q)\). The two square means multiply because
they use disjoint primes. Their rounding error was covered by \(2^{2z}\)
above. Dividing by the compatible count gives the displayed bound times
at most \(1+2^{-990}\). For several guesses follow the sequence of
failed primality replies and union bound over the resulting list.

For the 128-bit row grant up to 124 independent starts and their
residues modulo P. At every prime \(Y<p\le Z\) allow L adaptive distinct
guesses of each start modulo p, including interleaving across primes and
starts. A complete screen of one offset costs one such guess per prime.
Stop at the first time any pinned product of hits exceeds \(2^d\).
The extra prime costs at most b bits. A transcript specifies exactly its
pins and the unhit forbidden sets. For any deterministic choice of the
independent coins, the compatible-count estimate applies to each such path.
Relative to independent residues, the probability of a fixed pin is
changed by at most the rounding of T, which can be absorbed into the
\(2^{-1000}\) allowance by the surplus in the bounds.

Under independent residues, choose an independent uniform rank from
1 through p at each prime and start. The first hit occurs at that
distinct guess number, since each remaining residue is equally likely.
The hit product is dominated by the product using all ranks at most L.
The same tail estimate gives stopping probability below
\(124(1+2^{-1000})^{124}2^{-1450}<2^{-1400}\) in the actual experiment.
Apply the conditional prime bound on the unstopped paths. The 256-bit
row instead grants a uniform draw from the deliberately prescribed
clear pattern. Neither calculation charges the work of generating a
compatible start.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_admissible.py
~~~
