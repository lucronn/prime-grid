# How many positions can residue sums and divisibility tests eliminate?

For odd \(p=2k+1\ge332{,}192{,}831\), write
\[
 M=2^p-1,\qquad H(t)=2^p-(1+4t)^2.
\]
The [sphere polynomial](grid_inspector_mersenne_sphere.md) has
coefficient \(\tau(H(t))/2\bmod2\) when \(H(t)>0\) and
\(3\nmid1+4t\). The target position is zero. One cyclic row of
period m supplies all sums of the coefficients by t modulo m.
[Divisor certificates](grid_inspector_mersenne_support.md) can
remove other positions found to have a suitable prime divisor.

Give a reconstruction algorithm every row for **all periods through
\(2^{30}\)** and let it discard **every** noncentral position where
\(H(t)\) has a divisor among any \(2^{128}\) primes coprime to M.
Even granting this removal for free, any linear combination of entries
whose weight at zero is one still assigns nonzero weight to more than
\[
                           2^{28{,}901{,}683}
\]
other positions. This holds even if the primes and weights are chosen
specifically for this exponent. A prime dividing M would already give
a separate divisibility test.

The bound counts uneliminated positions. Their actual coefficients
can be zero or cancel. The proof rules out recovery by these sums
and exclusions alone when all remaining bits are treated as unknowns.
It leaves room for arithmetic identities among those bits.
[Replay](grid_inspector_mersenne_masks.py) ·
[Collisions on actual prime and composite inputs](grid_inspector_mersenne_mix.md)

## Why combining the rows still leaves other positions

Partition the periods among twelve groups with common multiples
\(L_i\). Include in each \(L_i\) the largest power through \(2^{30}\)
of each prime through \(2^{15}\). Distribute the primes in
\((2^{15},2^{30}]\) as evenly as possible among the groups,
multiplying each into its assigned \(L_i\). A period can contain
at most one such large prime, with exponent one. Assign the smooth
periods to any group. Two counts in the replay give
\(\pi(2^{30})=54{,}400{,}028\), so
\[
 \log_2 L_i \le 30(32768+\lceil54400028/12\rceil)=136983120.
\]

Choose steps \(x_i=L_i a_i\) with \(1\le a_i\le N=2^{29000000}\).
All subset sums \(t_S=\sum_{i\in S}x_i\) are below
\(2^{165983124}\le2^{k-3}\). Their H values are positive,
and \(1+4t_S=1\bmod3\). We choose the steps in order to keep
all H values free of the selected primes. The empty sum is safe
by hypothesis. A prime dividing \(L_i\) preserves the old
residue at this step. Any other prime q exceeds 32,768. For each
previous sum t, \(H(t+L_i a_i)=0\bmod q\) forbids at most two
classes of \(a_i\), hence at most \(D=2^{12}=4096\) in total.
The counting lemma below leaves at least
\[
                     R=N2^{-24D-1}=2^{28901695}
\]
choices at every step for every allowed prefix.

The weight F of a position in a linear combination of cyclic rows
is a sum of periodic functions. Each function cancels in pairs in
the alternating sum along its own group's step. Thus
\[
              \sum_{S\subseteq\{1,\ldots,12\}}
                         (-1)^{|S|}F(t_S)=0 .
\]
This holds over the binary field as well. If \(F(0)=1\), at least
one nonempty S has nonzero weight. Choose each multiplier uniformly
among the allowed choices **conditional on the previous steps**.
For a fixed nonempty S and fixed value t, expose all choices before
the last index in S. At most one choice there gives \(t_S=t\).
Thus the probability of this event is at most \(1/R\). The union
bound gives at least \(R/(2^{12}-1)\) different nonzero positions
of nonzero weight, proving the claim.

In particular an arbitrary decoder given sums of otherwise free
binary entries also fails. Given fewer than \(2^{28901683}\)
additional individual entries away from zero, the same union bound
allows a choice avoiding all of them on nonempty subsets. Toggle
one bit for each subset sum, using its multiplicity modulo two.
Every row remains identical and the zero bit flips. Such a toggle
produces a second formal assignment. Establishing a relation among
actual sphere coefficients would add information to this model.

## A finite sieve bound

Suppose \(D=2\) or \(4096\), and at most \(2^{128}\) distinct
primes \(q>2D\) each forbid at most D residue classes. In any
interval of N consecutive integers with
\[
                   N\ge 2^{4088D+150},
\]
at least \(N2^{-24D-1}\) integers avoid every forbidden class.
The proof adapts the [banded inclusion-exclusion argument](grid_scan_shared.md)
to simultaneous subset sums and arbitrarily large extra primes.

First keep the primes at most \(2^{256}\), grouped into seven
bands \(2^b<q\le2^{2b}\) for \(b=2,4,8,\ldots,128\).
The product of primes in \((2^j,2^{j+1}]\) divides the middle
binomial coefficient of order \(2^{j+1}\). Thus their number
is at most \(2^{j+1}/j\). In each band the sum of reciprocals
is at most \(2\sum_{j=b}^{2b-1}1/j\le5/3\), verified with exact
fractions in the replay.

Temporarily take independent uniform residues at each prime.
In band i write v for the number of violations and \(\mu_i\)
for its mean. Each violation has probability below one half and
\(\mu_i\le5D/3\). The probability of no violation is at least
\(2^{-2\mu_i}\), since \(1-x\ge2^{-2x}\) on \([0,1/2]\).
Use the even truncation at \(E=8D\),
\[
 U_i=\sum_{j=0}^E(-1)^j {v\choose j},\qquad B_i={v\choose E}.
\]
For \(I_i=[v=0]\), Bonferroni gives \(0\le U_i-I_i\le B_i\).
Writing \(u_i=\mathbb E U_i\), we get \(u_i\ge2^{-10D/3}\) and
\[
 \mathbb E B_i\le \mu_i^E/E!\le(5e/24)^{8D}<2^{-6D}<u_i/40.
\]
Now \(U=\prod_i U_i\) bounds the full indicator from above, and
\(U-\sum_i B_i\prod_{j\ne i}U_j\) bounds it from below by telescoping.
Their independent means are u and at least \((1-7/40)u\), respectively,
where \(u=\prod_i u_i\ge2^{-24D}\).

Return to an actual interval. Each term, expanded into simultaneous
residue classes, differs in count from N times its independent
probability by at most one by the Chinese remainder theorem.
For \(X=2^{2b},\ z=8/X\le1\), the number of terms from a band
in one product is bounded by
\[
 \sum_{j\le E}{X\choose j}D^j\le z^{-E}(1+Dz)^X
              \le(eX/8)^E\le X^E .
\]
Since \(\sum_b 2b=508\), a whole product costs at most
\(T=2^{4064D}\) in rounding error. The lower bound costs \(8T\).

For each extra prime \(q>2^{256}\) use the upper product U on
each of its forbidden classes, at cost at most \(D(Nu/q+T)\).
Subtracting these gives at least
\[
                Nu(1-7/40-2^{-116})-(8+2^{140})T.
\]
Since \(Nu\ge 2^{150}T\), this exceeds \(Nu/2\). This argument
uses no statistical assumption about prime factors.

## Two other consequences

* **One period.** For any integer \(1\le m\le2^{k-8331}\) take
  \(t=3ma,\ 1\le a\le 2^{8326}\). Primes dividing \(3m\)
  preserve the central value modulo that prime, and H is odd.
  The remaining primes forbid at most two classes each.
  At least \(2^{8277}\) other positions survive in the zero
  class. Thus the [25-bit saving](grid_inspector_mersenne_support.md)
  and further optimizations of the same divisibility method still
  require a period with essentially half the exponent in bits.
* **Inverse series.** In the [individual lookup formula](grid_inspector_mersenne_taps.md)
  put \(r=(p-3)/2,\ d=r-j\). For either scale \(e=1,2\), take
  \(z=6a+1,\ 1\le a\le2^{d-3}\) at \(d\ge8329\). Then
  \(z<2^d\) and \(3M-8e\,4^jz^2>2^p-3\). This number is
  coprime to six and each prime above three forbids at most two
  classes of a. Even with an independent set of \(2^{128}\) primes
  per lookup, at least \(2^{d-52}\) terms survive per lookup.
  At \(p=332192831\) this covers **166,088,085** lookups with
  \(j\ge1\) in each list. The known cancellation at \(j=0\)
  illustrates why a sum can still be easy by other means.

## Direct checks

The replay counts primes by sieving all distinct floor quotients of
\(2^{30}\) and independently by tracking the eight unit classes
modulo 24. It also builds four-step examples, choosing the first
valid multiplier at each step. Both examples give sixteen distinct
positions free of divisors through 4,096. Even and odd subsets
have identical histograms for every period tested.

| p | Periods checked | Multipliers | Largest position in bits |
|---:|---:|---|---:|
| 1,279 | 1 through 256 | 1, 4, 5, 131 | 146 |
| 332,192,831 | 1 through 1,024 | 1, 1, 3, 92 | 450 |

The replay took 0.38 CPU seconds on a single low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_mersenne_masks.py
~~~
