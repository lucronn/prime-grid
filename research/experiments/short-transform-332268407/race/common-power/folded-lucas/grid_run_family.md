# The only two-term transfer with an eligible offset

Set \(H=55,\ A=5,\ B=2^m\) for odd \(m\ge5\). This gives the Proth
numbers \(n_m=11\cdot2^m+1\). For the [theta inverse](grid_run_theta.md)
only two coefficients of one fixed series are needed per candidate.
They are at indices \(52\cdot2^m-8\) and \(55\cdot2^m-8\).

A sieve of 100,663,296 odd exponents above the digit threshold left
**19,684,669 candidates**. An independent rough-integer model gives a
lower estimate of **56.00%** for one or two primes and no additional
parity hits. The outstanding computation is to extract the
**39,369,338 remote bits** cheaply. Direct inversion was tested at
\(m=5,7,9\). The full-size sieve computes divisibility only.
[Replay](grid_run_family.py)

## Choosing the multiplier

Work over \(\mathbf F_2\). Let \(W=\sum_{s>0,3\nmid s}q^{s^2}\),
\(P=W^{13}+W^{16}\), \(v=W^{-1}\) under composition, and
\(G(w)=w/v(w)\). For \(H=1\bmod6,\ A\mid H,\ A=5\bmod12,\ A<B\),
the [transfer formula](grid_run_theta.md) gives
\[
 [q^{BH+A}]P=\sum_{1\le k\le H,\ k=1\bmod3} d_k
 [w^{Bk-13+A}]G(w)^A,\qquad
 d_k=[q^H](W^k+W^{k+3}).
\]
The argument uses the congruences of the exponents and works for
nonsquare \(H\) as well. For \(H>1\), \(d_H=d_{H-3}=1\) since
\(H-3\) is even. At \(H=1\) there is no eligible divisor.

To test whether all other terms vanish, write \(W=qf(q^3)\). Through
degree 24, \(f=1+x+x^5+x^8+x^{16}+x^{21}\). For \(H>72\) and
\(2\le j\le24\),
\[
 d_{H-3j}=[x^j]f^{H-3j}+[x^{j-1}]f^{H-3j+3}.
\]
These bits depend only on \(H\bmod32\), as \(f^{32}=1\bmod x^{32}\).
The replay imposes their vanishing in order.

| Checked through \(j\) | Possible \(H\bmod32\) |
|---:|---|
| 2 | 3, 7, 11, 15, 19, 23, 27, 31 |
| 4 | 7, 15, 23, 31 |
| 8 | 7, 23 |
| 16 | 23 |
| 24 | none |

For \(1<H\le72\) directly expanding powers gives exactly two terms
only at 7 and 55. The only eligible divisor across those two values
is 5 at 55. This establishes minimality within the stated transfer.

For \(n=n_m\), \(n=17\bmod24\) and \(5\nmid n\) since
\(2^m\bmod5\in\{2,3\}\). Also \(11<2^m\). Consequently
\[
 [q^{55B+5}]P=b(n),\qquad
 b(n)=\tau(n)/2\bmod2,\qquad
 n\text{ prime}\iff 3^{11\cdot2^{m-1}}=-1\bmod n .
\]
The first identity uses the [coprime parity proof](grid_run_theta.md)
with \(b(5)=1\). The last uses quadratic reciprocity and Proth's
theorem. All requested bits in the varying-exponent family are
distinct since 52 and 55 have different odd parts.

For \(R_d=[q^{Bd+5}]P\), returning the two inverse coefficients to
ordinary powers by the [Lagrange formula](grid_run_inverse.py) gives
\[
 [w^{52B-8}]G^5=R_{16}+R_{28}+R_{40}+R_{52},\qquad
 [w^{55B-8}]G^5=R_{16}+R_{28}+R_{40}+R_{52}+R_{55}.
\]
Their sum still requires the target \(R_{55}\) if computed that way.
Direct inversion gave pairs \((1,0),(1,0),(0,0)\) at the three tested
exponents. Counting lattice points and factoring gave the same parities
at all odd \(5\le m\le39\), with ones exactly at 5, 7, 19 and 21.

## Sieve and model

Take \(m=m_0+2i,\ m_0=332192807,\ 0\le i<96\cdot2^{20}\).
The last exponent is 533,519,397. The first is the smallest odd one
with \(11\cdot2^m>10^{100000000}\). For each odd prime \(q\le Z=8191\),
iterate \(x\mapsto4x\bmod q\) from \(11\cdot2^{m_0}\) until it repeats.
A visit to \(-1\) excludes its whole progression of indices.
The replay checks 384 full-size positions by modular powers and gcd
with the primorial. It also checks all 1,024 odd exponents from 15 to
2,061 by this second method. The smaller sieve retained 204 positions
and the direct Proth congruence passed at 19, 21, 43, 81, 125, 127,
209 and 211.

For a sensitivity calculation, replace each surviving integer by an
independent uniform integer \(r\) from \(X<r\le2X\) with
\(r=17\bmod24\) and no prime factor through \(Z\), where
\(X=11\cdot2^m\) for that exponent. This model retains the size,
congruence and small-factor restrictions. Independence and the
distribution beyond the sieve are assumptions for the actual sequence.

Write \(M=\prod_{q\le Z}q/(q-1)=16.06426352\ldots\) over primes.
Inclusion-exclusion for primes above three gives \(X/(8M)\) available
integers with absolute error below \(2^{1100}\). The sum of natural
logarithms of primes through \(x\) in class 17 modulo 24 differs
from \(x/8\) by at most \(x/(840\log x)\) for \(x\ge8\cdot10^9\).
Taking the difference at \(X,2X\) and bounding the weights between
\(\log X\) and \(\log(2X)\) gives
\[
       (1-10^{-6})M/\log X\le p_m\le(1+10^{-6})M/\log X
\]
for the modeled prime probability, since \(\log X>230000000\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Bounding the log at both ends of each sieve block gives
\(1.0708965<\mu=\sum p_m<1.0762970\). With the unrounded bounds
\(\ell,u\) and upper bound \(p_*\) for any term, independence gives
\[
 \Pr(\text{one or two primes})\ \ge\
 e^{-u/(1-p_*)}\left(\ell+\frac{\ell^2-p_* u}{2}\right)>0.5604706.
\]
This bounds the product of failure probabilities from below and
each success odds ratio from below by \(p_m\).

A composite parity hit must equal \(p d^2\) for a prime \(p\) and
\(d>Z\). For \(d\le X^{1/4}\), \(p=17\bmod24\), since \(d\) is a
unit modulo six. Apply the same prime-count bound at \(X/d^2\ge
\sqrt X\). Dividing by the original number of available integers
gives an upper probability \(3p_m/d^2\) for each \(d\). For larger
\(d\) even counting all multiples of \(d^2\) gives at most
\(2X^{3/4}+\sqrt{2X}\) integers in total. The resulting probability
is below \(10^{-100}\) per position. Thus the total nuisance risk is
at most \(3u/Z+19684669\cdot10^{-100}<0.0003942\).

The resulting lower bound is **0.5600764** in this model. For an
illustrative time budget, allow 2.7 times the [earlier extrapolation](proth_eta_gates.md)
per full proof because the largest operand is 1.61 times as wide.
Reserve two full checks, one independent repeat and 1,000 seconds
for setup. That leaves **0.337 seconds per remote coefficient** in
365 days including all other work. The width multiplier is a planning
assumption. The 2.71 CPU seconds for the replay cover the sieve, model
and small controls.

## Two restrictions on periodic predictions

For every period \(1\le D\le949653\), every residue modulo \(D\)
in the **unsieved** interval of 100,663,296 slots contains a zero
of the exact parity stream.

| Prime \(q\) | Order \(d\) of four | First excluded \(i\bmod d\) | \(4^d\bmod q^2\) |
|---:|---:|---:|---:|
| 19 | 9 | 8 | 58 |
| 43 | 7 | 0 | 1,592 |
| 47 | 23 | 20 | 2,069 |
| 83 | 41 | 17 | 3,985 |
| 107 | 53 | 47 | 1,392 |

The five products \(qd\) are pairwise coprime. Their smallest prime
divisors multiply to \(1049559>D\), so one product is coprime to
\(D\). Each residue class has at least \(106\ge2d\) positions and
therefore two successive visits to the excluded progression. These
are \(dD\) slots apart. Since \(4^d\ne1\bmod q^2\) and \(q\nmid D\),
the two candidates cannot both be divisible by \(q^2\). One has
valuation one. For odd divisor parity this would force \(n=q a^2\)
and \(q=17\bmod24\), contradicted in all five rows. Thus a nonzero
stream on this interval cannot have any of these periods.

Over the infinite sequence of odd \(m\ge5\), an eventual period
cannot contain a one. Suppose it does, at \(n_m=p a^2\) with
\(e=v_p(n_m)=1\bmod4\). Pick a positive multiple \(s\) of the period
in slots so \(g=2^s\) satisfies \(g^2=1\bmod p^{e+1}\), possible by
Euler's theorem. Then \(v_p(n_{m+2sj})=e\) for every \(j\), so each
\(u_j=n_{m+2sj}/p\) must be a square. Yet
\[
                   u_{j+1}=g^2u_j-(g^2-1)/p .
\]
The fixed positive subtraction eventually lies strictly between zero
and the gap to the preceding square.

If any prize-sized member passes, an exact homogeneous binary linear
recurrence for the entire stream from \(m=5\) needs order at least
166,096,402. An order-\(r\) linear state map is periodic after at
most \(r\) steps since its successive images stabilize, and the first
prize index is 166,096,401. A finite automaton reading the binary
indices for either tap reads a fixed prefix for \(k-1\), then \(m-3\)
ones, then three zeros. A run of ones in an \(s\)-state automaton
is periodic after at most \(s-1\) symbols. Thus if two exact tap
automata exist for the infinite family and there is a prize hit,
at least one needs 332,192,806 states. These restrictions leave
direct evaluation at a specified exponent open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_family.py
~~~
