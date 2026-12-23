# At most 25 coefficients of one fixed series for the Proth search

One binary series, independent of both the exponent and the group
being queried, supports a search over the existing archive. The
procedure asks for at most 25 of its coefficients and proposes at
most one candidate. Under the [previous probability assumptions](proth_diffusion_filter.md)
and **given exact answers**, the modeled chance of returning a prime
is at least **50.461819%**. This is a requirement on a future
coefficient algorithm. The two possible opening indices both have
332,192,830 bits.

The [decoder and controls](proth_diffusion_pascal.py) found the small
prime 469,762,049 with eight queries. Computing their answers used 62
individual square counts. At full size the [partial evaluation](proth_diffusion_pascaltop.py)
covers two more levels of the even coordinate across all 67,108,864
labels. It gives the high part of every possible query. The unknown
lower part still includes 83,048,202 levels.

## The change of variable

Use \(E(z)=\prod_{j>0}(1+z^j)\) over the binary field. Define
\[
 F(z)=E(z^6)^3/E(z),\qquad
 B(z)=(1+z)^{-5/3}F\left(\frac z{1+z}\right).
\]
The fractional power is the unique cube root with constant one.
Through degrees below \(2^k\) one can reduce its exponent modulo
\(2^k\) by Frobenius. For \(D=4^r,\ m=2r+3\) put
\[
 n_s=1+(2+3s)2^m,\qquad a(s)=Ds+2(D-1)/3.
\]
By the [square count](proth_eta.md), \(H_s=[z^{a(s)}]F\) is
the parity of positive representations of \(n_s\) as \(x^2+16y^2\).
A prime always gives one. The final proof is the base-three
Proth congruence with an independent repeat.

For any power of four \(T\ge4\), take \(0\le t<T\) and set
\(C=(T+2)/3\), the residue of \(2/3\bmod T\). Write \(x=(t+C)\bmod T\)
and \(y=(s+C)\bmod T\). Let \(y\subseteq x\) mean every one bit
of \(y\) is set in \(x\). Then
\[
 \boxed{\displaystyle [z^{a(t)}]B=
 \bigoplus_{\substack{0\le s<T,\ y\subseteq x\\
                       (x<C)=(y<C)}} H_s.}                         \tag{1}
\]
Indeed at degree \(n\) a term \(F_i\) has weight
\(\binom{n+2/3}{n-i}\bmod2\) by the negative binomial formula.
At \(n=a(t)\), the upper argument is \(D(t+2/3)\). The low
\(2r\) zero bits force \(i=a(s)\) with \(s\le t\). Lucas' rule
on the remaining bits says \(t-s\subseteq x\). In particular
\(t-s\le x\), so subtracting it from \(x\) never wraps. If \(x<C\)
the resulting address lies below \(C\). If \(x\ge C\), then
\(t=x-C\) and it stays at or above \(C\). The converse follows by
subtracting \(y\) from \(x\) without borrowing. This proves (1),
including the split at \(C\).

The [alternating theta calculation](proth_diffusion_alternating.md)
provides a second way to express the common input row. The earlier
[interval calculation](proth_diffusion_scalar.md) uses a polynomial
depending on each endpoint. In (1) only the integer coefficient
index changes between questions.

## Decoding with the archive

Take \(r=166096402,\ T=2^{26},\ C=22369622\). Use the following
two orders with probabilities \(1/3,2/3\) respectively. Each number
\(p\) selects the address \(x=(p+1)2^{20}-1\) in (1).

| Order | Prefixes | Maximum calls if stopping at each prefix |
|---|---|---|
| P | 55, 63, 15, 19, 43, 20, 28, 22 | 23, 24, 24, 24, 25, 25, 25, 25 |
| Q | 15, 55, 63, 19, 43, 20, 28, 22 | 22, 24, 25, 24, 25, 25, 25, 25 |

Stop at the first odd answer. If they are all zero return no label.
For a group containing exactly one raw hit, another query at
\(x-2^j\) for a set bit \(j\) answers one precisely when the hit
has bit \(j\) clear. If the deletion crosses below \(C\) from above,
the intended subset is empty. Supply zero directly in that case.
Reuse previously read answers, including the deletion from 63 to 55.
Every test refines the same original group. Earlier groups of even
parity can contain hits. The sufficient success event requires
exactly one in the group now being read.

Determine the bits at positions 9 and above this way, then inspect
the resulting aligned block of 512 rotated addresses. Keep the
[archived eligible labels](proth_diffusion_cm.md) in that block.
On each of six further questions, choose the low bit giving the
most balanced split, breaking ties by lowest bit. Keep the indicated
side. Stop if one is left and take the lowest surviving address at
the limit. An empty block gives no label. This is a tentative
selection and every positive result requires the full Proth proof.

The masks cover 4,773,742 of 4,798,585 eligible labels. The omitted
24,843 are in \([21\cdot2^{20},C)\) in rotated coordinates. The
replay visits all 131,072 aligned blocks and counts 5,225 singleton
losses under the six-question rule, including losses outside the
covered region. A subtree with \(n\) labels and at least \(n-1\)
questions has zero losses since each split is nonconstant. In a
separate test, 14,010 supplied singleton cases across the two orders
gave ten unrecovered addresses and a maximum of 25 queries.

## Probability calculation

Use the marginal and joint bounds, special cases, and repeated-prime
allowances from the [filter model](proth_diffusion_filter.md).
Write \(l=182\cdot10^{-9}, u=183\cdot10^{-9}, v=151\cdot10^{-9}\).
Start with the independent comparison on the eligible labels. For
each stopping group count the event that all prior parities are
zero and exactly one eligible hit belongs to the current group.
These events are disjoint. Group the labels by their membership
bits through the current question. A table tracks earlier parities
and the current count zero or one, dropping higher counts.

* For a membership class of size \(n\) in the current group, use
  lower bounds \((1-u)^n\) for zero and \(nl(1-l)^{n-1}\) for
  exactly one. The singleton probability is increasing in each
  marginal here. Its derivative is the probability of zero other
  hits times \(1-\sum_{j\ne i}p_j/(1-p_j)>0\), since
  \(n\le3200018\).
* For a class in prior groups only, lower bounds for even and odd
  parity are \((1+(1-2u)^n)/2\) and \((1-(1-2l)^n)/2\).
  The update uses only additions and multiplications of nonnegative
  probabilities.

At a common rate \(l\), a second computation used every signed
parity character of the preceding questions. For sign \(s_i\) on
label \(i\) and current group \(G\), its contribution before averaging
is
\[
 l(1-l)^{|G|-1}\left(\sum_{i\in G}s_i\right)
           (1-2l)^{\#\{i\notin G:s_i=-1\}} .
\]
All 16 checks matched within \(10^{-25}\).

Let \(z_A,z_B\) be the independent probabilities of no outside
hits in the upper and lower rotated ranges. Their product is at
least \(z=(1-v)^{562813}(1-u)^{440}=0.9184523172\ldots\).
The first two P groups use only the upper range. The first Q
group uses only the lower range. Require no outside hit in the
respective range for these events and in both for later events.
The weighted probabilities of the three cases before this condition
are bounded below by \(a=0.12673834\ldots,\ b=0.11693153\ldots,\)
and \(c=0.29687566\ldots\). The resulting lower bound is
\[
 az_A+bz_B+cz_Az_B\ \ge\ 2\sqrt{abz}+cz=0.50600020244\ldots .
\]
Using the 13th moment remainder costs \(0.00000083973\) rounded
up. Repeated factors cost at most \(0.00042498976\). The union
bound for the local address losses costs \(5225u=0.000956175\).
With full interval arithmetic the result is \(0.50461819795\ldots\).

## The part computed at prize size

Write \(k=(m-1)/2=166096403\). Consider \(n_s=x^2+w^2\) with
\(w\) even, and \(d=v_2(w)\). The [previous bound](proth_diffusion_sections.md)
covered \(d\ge83048206\). The new calculation covers
**all \(d\ge83048204\)**. For \(x>1\) put \(e=2d-1-k\).
The [root congruence](proth_diffusion_swap.md) gives
\[
 x=|1-a2^{k+e}|,\quad a=1\bmod8,\quad
 (w/2^d)^2=a+(h-a^2 2^{2e-1})2^{k-e},\quad h=2+3s .
\]
Here \(4\le e\le14\) is even and
\(|a|\le\lfloor\sqrt{2(3T-1)}\,2^{-e}\rfloor\).
Larger \(e\) force \(x>\sqrt{n_s}\). The class \(a=2\bmod3\)
would make \(3\mid x\). Start at the first label with
\(h\ge a^2 2^{2e-1}+\mathbf1_{a<0}\).

For each prime \(5\le q\le197\), use a repeating bit mask for
\(6s\) square modulo \(q\), including zero. Shift by
\((2-a^2 2^{2e-1}+a2^{e-k})/3\bmod q\). The ratio of the leading
coefficients is a square since \(k-e-1\) is even. The replay checks
every residue directly against \(n_s-x^2\) and intersects the
shifted masks in blocks of 32,768 positions.

| \(e\) | Positions covered | Surviving equalities |
|---|---:|---:|
| 14, 12, 10, 8 | 819,844,441 | 6 |
| 6 | 2,337,425,413 | 6 |
| 4 | 9,351,598,738 | 12 |

All 24 survivors have \(a=u^2>0,\ h=u^4 2^{2e-1}\).
Conversely each such solution has \(w/2^d=u\), so the sieve has
settled the complete list. These 24 distinct labels each cancel
an \(x=1\) contribution among the 6,689 labels with \(h=2u^2\).
Thus 6,665 high contributions remain. Each is a square case
outside the eligible set. Such labels enter unmasked queries.

There are 191 distinct possible queries across both orders,
including every permitted one-bit deletion. The high part is
one in 84. Each word below has the parent answer at bit zero
and the answer for deletion \(j\) at bit \(j+1\). Unused bits
are zero. Direct tests on the original differences \(t-s\)
and on rotated submasks agreed.

| Prefix | 55 | 63 | 15 | 19 | 43 | 20 | 28 | 22 |
|---|---|---|---|---|---|---|---|---|
| High part, hex | 6548070 | 4d31c3c | 0c238d3 | 00a87d0 | 139ee5f | 2880493 | 0103640 | 00665bc |

## Controls and cost

Direct composition through degree 4,095 matched 5,456 coefficients
checked using independent square counts across five depths.
With \(m=23,\ T=64\), order P reached prefix 43 and recovered
label 18. The base-three proof and FLINT both certified
\(1+56\cdot2^{23}=469762049\).

The full-size opening labels are 36,350,633 and 61,516,457. Expanding
their masks individually includes 19,573,418 and 16,777,216 positions
respectively before exclusions. An efficient direct calculation
of a single requested coefficient remains open. Even a fixed finite
binary automaton for **all** coefficients would be impossible.
Indeed the support of \(F\) through degree \(n\) has size
\(\Theta(n/\log n)\). The prime number theorem in the progression
17 modulo 24 gives the lower bound. For the upper bound sum
\(\pi((24n+17)/u^2)\) over possible square parts. Split at
\(u=n^{1/4}\) and use the trivial bound above it. A finite automaton
would give a constant-coefficient linear recurrence for the support
counts below \(2^j\) by multiplying its transition matrix, incompatible
with \(\Theta(2^j/j)\) by the exponential-polynomial form of a
recurrence. By Christol's theorem \(F\) is transcendental. The
substitution \(z/(1+z)\) is an involution and the weight is algebraic,
so \(B\) is transcendental too. This argument leaves isolated queries
and algorithms that grow with the depth open.

The one-year budget after 1,000 setup seconds and two 2,256,001-second
proof runs is 27,022,998 seconds. That leaves an average of
1,080,919.92 seconds per coefficient when all 25 are used. These are
budget ceilings. The direct GPU estimate gets no reduction from the
conditional model.

A low-priority single-thread M4 replay used 0.3000, 3.1963 and
2.6022 internal CPU seconds respectively for the alternating series,
decoder and high rows. The combined process took 6.37 seconds elapsed
with 137,871,360 bytes peak resident memory. Exploratory checks and
reruns were additional. No GPU or cloud compute was used.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_alternating.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascal.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascaltop.py
~~~
