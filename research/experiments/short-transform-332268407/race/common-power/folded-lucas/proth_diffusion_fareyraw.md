# One half and four quarters for raw determinant-58 parity

For the [quadratic pool](proth_diffusion_fareypool.md), 29 **raw**
parity answers suffice to locate a prime with modeled probability
at least **0.5162741613**. The same budget allows a further
0.0162741613 probability of failure before falling below 50%.
This uses two assumptions about the prime count and separate
assumptions about false hits, specified below. Computing the answers
at prize size remains open. [Replay](proth_diffusion_fareyraw.py)

## Exact inputs to the model

Take \(u=166\,096\,403,\ T=2^{26},\ s_i=3073+6i\) and
\(n_i=1+58(2^u s_i)^2\), \(0\le i<T\). The answer for an interval
is the XOR of the bits \(R_i=\tau(n_i)/2\bmod2\) at its labels.
As \(n_i\equiv17\bmod24\), the divisor count is even.
All primes give one. A composite giving one has the form
\(n_i=P r^2\) with \(P\) prime, \(r>1\) and \(\nu_P(r)\) even,
by multiplying the local divisor counts. The
[Pell bound](proth_diffusion_fareypell.md) gives \(P>575\cdot10^{12}\).
Thus **any odd valuation at a prime through \(X=2^{17}\) forces a
raw zero**, even when just one such valuation is odd.

The replay classified all labels by their small part
\(d_i=\prod_{p\le X}p^{\nu_p(n_i)}\).

| Small part | Count | Potential contribution |
|---|---:|---|
| Nonsquare | 47,325,419 | Zero |
| One | 19,616,945 | Prime or false hit |
| Nontrivial square | 166,500 | False hit |

Write \(A=19\,616\,945\), \(D=166\,500\). The largest observed
\(\sqrt{d_i}\) in the last row was 980,561. The sieve assigns
bytes 0, 1 and 2 in table order. For each prime with roots, lift
each root through successive powers by the invertible derivative
of the polynomial. For each odd power mark its entire progression
zero and restore the nested even-power progression from a saved
copy, changing 1 to 2. Stop when the next progression is empty.
This preserves zero from every earlier odd valuation. A second
pass over just the even progressions recovers every required root
by multiplying in one prime for each even power. Direct modular
powering verified \(d_i\mid n_i\) at all 166,500 labels.
Replacing every 2 with zero recovered the
[independent prime sieve digest](proth_diffusion_fareypool.md).
The SHA-256 digest of the three-state bytes in label order is

~~~text
fcbf6f2f8ed2a15585a65516080d1d2dc1c3fefac1fe9a182a2a868950ad11c9
~~~

## Decoder for arbitrary fixed prime locations

For each probe independently draw \(a\) uniformly from the odd
residues modulo \(T\) and \(b\) uniformly from all residues.
Map \(i\) to \(a i+b\bmod T\). Probe the initial half on the
first map and the initial quarter on up to four further maps.
On the first odd answer, keep its map and bisect that interval.
Test the left half and keep the odd half at each split. Invert
the permutation at the singleton. Stop with no result if all
five initial probes fail. A first-probe hit needs 25 bisections,
and a later hit needs 24, giving a maximum of 29 answers.
Each answer can use the [whole progressions](proth_diffusion_fareyhash.md)
directly, including all divisor pairs without a coprimality check.
Prove the resulting candidate by the base-three Proth criterion
and independently repeat a successful proof.

First analyze a hypothetical decoder given only the true prime
bits. Let \(H=h\) be their total. A uniformly translated half
has odd count with probability exactly \(1/2\) for odd \(h\),
since the opposite half has opposite parity. For an interval
fraction \(f=1/2\) or \(1/4\), each label lands inside with
probability \(f\), and each distinct pair with probability at
most \(f^2\). In detail, for cyclic difference of valuation \(j\),
take \(m=fT/2^j\). If \(m\le1\), simultaneous inclusion is
impossible. Otherwise \(m\) is an even power of two. The transformed
difference is uniform over \(m/(2f)\) odd multiples of \(2^j\).
The sum of the simultaneous inclusion probabilities over those
differences, using uniform translation, is
\(2f\sum_{k=1,3,\ldots,m-1}(1-k/m)=fm/2\).
Dividing yields \(f^2\).

For the number \(J\) landing inside, \([J\text{ odd}]\ge J-J(J-1)\).
Its mean gives a per-probe lower bound \(hf-h(h-1)f^2\).
For \(h=2,3\) the half succeeds at least half the time and each
quarter at least \(3/8\). Set
\[
 r=1-\tfrac12(5/8)^4=0.9237060546875 .
\]
With independent maps, the chance of at least one odd answer is
at least \(r\) at \(h=2,3\). At \(h=4\) the quarters alone
give at least \(1-(3/4)^4>2r/3\). At \(h=1\) each quarter
succeeds with probability \(1/4\), so the half and quarters
together exceed \(2r/3\). Consequently for every \(h\ge0\)
the success probability is at least \(r h(5-h)/6\).

Adopt the [same count assumptions](proth_diffusion_fareyhash.md)
\(1.5\le\lambda=\mathbb E H\le2.2\) and
\(\mathbb E[H(H-1)]\le1.1\lambda^2\). The mean success is at
least \(r(4\lambda-1.1\lambda^2)/6\), a concave quadratic
minimized here at 2.2, giving
\[
             B=r\cdot869/1500=0.53513370768229\ldots .
\]

## Cost of replacing the true bits by raw bits

Write \(m_i=n_i/d_i\) on the \(A+D\) possible labels. The unknown
events below are modeled for the **fixed, already sieved pool**.
Use \(v=1.125\cdot10^{-7}\), slightly above \(2.2/A\).
The small square factors cost fewer than 40 bits, and a square
through \(2^{64}\) costs at most 128 more. This motivates using
the same conditional prime scale. Assume the following upper bounds.

* On each of the \(D\) labels, \(m_i\) is prime with probability
  at most \(v\).
* For each prime \(q>X\), the probability of \(q^2\mid m_i\)
  is at most \(w_q=2/[q(q-1)]\). Assume an upper bound \(w_qw_p\)
  for two distinct such squares on the same label and \(w_q/q^2\)
  for a fourth power. These local scales follow in a comparison
  with independent uniform units at each prime and simple lifts
  of at most two roots.
* For \(X<q\le2^{64}\), conditionally on \(q^2\mid m_i\), the
  probability that \(m_i/q^2\) is prime is at most \(v\).

The prime-count and false-hit assumptions do not require
independence across labels. For \(b\ge17\), use
\[
 \sum_{q>2^b} w_q\le
 L(b)=\frac{4}{2^b-1}\left(\frac1b+\frac1{b+1}\right)
\]
with the sum over primes. Indeed the primes in \((x,2x]\)
divide \(\binom{2x}{x}<4^x\), so there are at most
\(2x/\log_2 x\) of them. Take \(x=2^{b+j}\). For \(j\ge1\)
use \(x-1\ge2^j(2^b-1)\) and \(\log_2 x\ge b+1\).

For any false hit, after small square removal either \(m_i\)
is prime on a \(D\) label or there remains a large square.
Charge two different squares by the product bounds and fourth
powers separately. Charge any square with prime base above
\(2^{64}\) at its full rate. In every other case there is
one remaining square \(q^2\) and \(m_i/q^2\) must be prime.
A union bound with \(L=L(17)\) gives
\[
 F=Dv+(A+D)\big(L^2/2+L/X^2+vL+L(64)\big)
     =0.0188595463790879\ldots .
\]
When no false hit occurs the two decoders have identical answers
for all probes. The raw decoder therefore has success at least
\(B-F=0.5162741613032037\ldots\) under the specified model.
Further faults that can change any probe can be charged against
the residual \(B-F-1/2\) by a union bound. The chance a prime
exists in this particular fixed pool remains unknown.

## Verification and budget

The replay checked 40,960 small labels against direct gcds with
a power of the primorial, including 201 nontrivial square parts.
It checked every support of size one through four on 8 and 16
labels, giving 2,678 supports over all affine maps. Ten supplied
singleton tests exercised the two edges of each target probe.
Complete raw progressions matched direct factorization on 449
small interval queries. In 96 small searches 94 returned a hit,
all prime. A separate singleton check included among the 449
gave one at \(u=5,i=18,s_i=1+6i\), where
\(n_i=705636353=31^2\cdot734273\), a composite.

The final low-priority single-thread M4 replay used 0.4593 CPU
seconds for the controls and 1.9311 for the target sieve.
Wall time was 4.05 seconds, peak resident memory 137,101,312 bytes.
Earlier runs were additional. GPU and Colab use was zero.
The [provisional annual budget](proth_diffusion_fareyhash.md)
of 26,935,000 seconds after proof, replay and setup would allow
928,793 seconds per answer on average, including retries.
The full progressions extend up to the square root of a
100-million-digit integer. The replay evaluates them only
on small controls.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyraw.py
~~~
