# Three interval splits and seventeen bits of one coefficient index

The [previous group selection](proth_diffusion_fareydouble.md)
used a list of surviving labels ranked by index. One can instead
use the same consecutive square progression for **every** group
calculation, including the final readout. The [sieve](proth_diffusion_fareydouble.md)
is needed only to choose up to eleven final tests from a decoded
group of 64. This gives a modeled lower bound of **51.357%**
over means 1.5–2.2 under the assumptions below. The arithmetic
reduction and conditional odds are separate from the still-open
cost of computing the requested coefficient.
[Replay and census](proth_diffusion_fareyreadout.py)

## A fixed progression for the last readout

Write \(r=166\,096\,402,\ D=4^r,\ M=2r+3\), and
\[
 s_i=3073+6i,\quad k_i=29Ds_i^2=5D+2^M h_i,\qquad
 h_i=(29s_i^2-5)/8,\quad 0\le i<2^{26}.
\]
Start with the full interval of indices. Take the parity of the
raw bits in its left half. Keep the left half if odd, otherwise
the right. Three splits leave an ordinary interval \(I\) of
\(2^{23}\) labels. For the last 17 bits return the XOR of
\(w_i=h_i\bmod2^{17}\) over raw ones in \(I\). Keep the first
\(K\) survivors with that word by increasing label, or all if
fewer remain. Only a successful base-three Proth proof with an
independent replay can establish a discovery.

For either [combined binary product](proth_diffusion_fareyternary.md)
\(F(x)=\sum f(k)x^k\) define its single decimated series
\[
       G(y)=\sum_{t\ge0} f(5D+2^M t)y^t .
\]
If \(b=\max I\), the reverse mask in the decimated index is
\[
 C_I(y)=\sum_{j=0}^{|I|-1}y^{87j(s_b-3j)/2}.
\]
Indeed \(h_b-h_{b-j}=87j(s_b-3j)/2\). The ordinary raw parity is
\([y^{h_b}]C_I(y)G(y)\). For the final readout use
\[
 L_I(z)=[y^{h_b}]C_I(y)G(y(1+z))\pmod{z^{65537}} .
\]
Its coefficient at \(z^{2^a}\) gives bit \(a\), for \(0\le a<17\).
This follows from \((1+z)^t=\prod_{j:t_j=1}(1+z^{2^j})\)
over the binary field. Equivalently these are Hasse derivatives
of \(F\) at orders \(2^{M+a}\), with the original powers restored
by multiplying by \(x^{2^{M+a}}\). The identity removes all
dependence on the irregular sieve order from the series. It
does not bound the work needed to evaluate \(G\) or \(L_I\).

## Inverting an output

The possible multipliers satisfy
\[
            s_i^2=(8w+5)/29\bmod 2^{20}.
\]
The right side is one modulo eight. It has four odd roots modulo
\(2^{20}\), recovered by testing the two lifts of each current
root one bit at a time. For each root solve
\(i=(s_i-3073)/2\cdot3^{-1}\bmod2^{19}\). All four classes
occur sixteen times in \(I\). The two lifts differing by \(2^{19}\)
in \(s_i\) can also be combined to give two opposite classes
in \(s_i\) modulo \(2^{19}\), reducing the label period to
\(2^{18}\). The 64 entries can be reconstructed from the word
and block alone.

## Actual capacities and conditional probability

Let \(N=13\,894\,426\) and suppose each surviving label is
independently prime with probability \(p=\lambda/N\). For each
block \(j\) and word \(w\), let \(g_{jw}\) count surviving labels.
Write \(a_j=\sum_w g_{jw}\) and \(b_j=\sum_w\min(K,g_{jw})\).
The latter counts possible sole winners we can reach within the
final proof budget. Here are the measured counts at \(K=11\).

| Block in index order | Surviving | Reachable as a singleton |
|---:|---:|---:|
| 1 | 1,737,088 | 1,389,557 |
| 2 | 1,735,270 | 1,389,100 |
| 3 | 1,736,745 | 1,388,648 |
| 4 | 1,737,174 | 1,389,304 |
| 5 | 1,736,551 | 1,389,441 |
| 6 | 1,736,621 | 1,389,951 |
| 7 | 1,737,503 | 1,390,063 |
| 8 | 1,737,474 | 1,389,733 |

For a leaf, start with \(S_j=T_j=b_jp(1-p)^{a_j-1}\).
Use the earlier selected-singleton probability \(S\) and its
intersection \(T\) with an odd total. For children with sizes
\(a,b\) and \(E(a)=[1+(1-2p)^a]/2\), the parent has size
\(a+b\) and
\[
          S=T_L+E(a)S_R,\qquad T=E(b)T_L+E(a)T_R .
\]
Other configurations can also succeed. This calculation counts
only the sufficient singleton events.

The raw queries include previously eliminated labels. Use the
[whole-pool false-hit model](proth_diffusion_fareyraw.md) at
\(X=2^{17}\) with the conditional prime quotient bound raised
to \(v=1.6\cdot10^{-7}\). Among the original labels, 19,616,945
had no small prime and 166,500 had a nontrivial square small
part. An odd small valuation forces a zero by the squarefree-part
bound. On the square part assume a prime quotient probability
at most \(v\). On both classes, after small part removal assume
the same bounds \(w_q=2/[q(q-1)]\) on \(q^2\) incidence for
\(q>X\), products for two distinct squares, \(w_q/q^2\) on
fourth powers and \(v\) for a prime quotient conditional on
one square through \(2^{64}\). With the dyadic bound \(L=L(17)\)
from that analysis the all-label false-hit charge is
\[
 166500v+19783445\left(L^2/2+L/2^{34}+vL+L(64)\right)
     <0.026771577 .
\]
Subtract it once for the entire procedure. This extra model
for factors outside the known small part is required even
though the final tests are on the deeper sieve.

| \(K\) | Reachable labels | Central mean 1.78825 | Lower bound over 1.5–2.2 | T4 seconds left |
|---:|---:|---:|---:|---:|
| 10 | 10,265,506 | 50.3509% | 47.2241% | 6,235,000 |
| 11 | 11,115,797 | 54.7427% | 51.3570% | 3,935,000 |
| 12 | 11,857,522 | 58.5737% | 54.9620% | 1,635,000 |

The estimates round down. The range check uses 700 intervals
of width 0.001 in the mean and 160-bit ball arithmetic. Singleton
probabilities increase since \(a_jp<1\), and \(E\) decreases.
Evaluate each at the less favorable endpoint and combine by
the nonnegative recursion. The time column uses 2,300,000
seconds per proof plus one replay, 1,000 seconds for setup
and a 365-day year. It must cover all 20 answers and overhead.

## Checks

The replay multiplied both series explicitly on small inputs,
verified 24 raw queries and their five-bit Hasse readouts against
divisor counts and checked all 1,022 words for lengths one through
nine. In the actual census the SHA-256 of the eight successive
arrays of 131,072 counts as little-endian unsigned 16-bit values is

~~~text
7e471f26c27065359cbfd7181347e34bc15fa52aac6139a388c460a2e2d13551
~~~

Independent counting via the shorter period reproduced the
block totals and all capacities. Enumerating all \(3^8\) patterns
of block parity and reachable singleton events gave charged bounds
0.54978907230, 0.58573724902 and 0.62205473781 at the three
sampled means with twelve guesses. A separate 56-digit decimal
calculation confirmed all three central probabilities and the
entire word histogram from the independently rebuilt sieve.
The full-range lower bound includes the interval allowance.

The final low-priority single-thread M4 replay took 8.1664
internal CPU seconds, 9.09 elapsed and 246,611,968 peak resident
bytes. Of this, 6.7162 CPU seconds rebuilt the sieve and 0.1917
counted the groups. The separate count and probability check
took 6.0551 internal CPU seconds, 6.60 elapsed and 228,671,488
peak resident bytes including mask preparation. Earlier trials
were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyreadout.py
~~~
