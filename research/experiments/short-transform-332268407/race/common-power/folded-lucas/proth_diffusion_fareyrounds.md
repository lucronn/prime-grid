# Twenty parity answers in three rounds

The [minimum adaptive budget](proth_diffusion_fareyadaptive.md)
can also reach 50% under the central independent model with two
one-bit decisions followed by one 18-bit readout. Seven final
tests give a narrow margin. Nine provide a modeled lower bound of
**52.1473%** throughout the mean supply range 1.5–2.2. These
calculations assume access to the group answers. Direct evaluation
of the [series formula](proth_diffusion_fareyternary.md) already
loses to direct primality tests in the small controls.
[Replay](proth_diffusion_fareyrounds.py)

## Decoder

Start with the first \(4m\) of the [surviving labels](proth_diffusion_fareysharing.md)
in increasing order, \(m=K2^{18}\), in four equal blocks \(A,B,C,D\).
The underlying bit for a query is the XOR of the labels' prime indicators
or their raw divisor parities.

1. Query \(A\cup B\). Retain \(A,B\) if odd and \(C,D\) otherwise.
2. Query the first retained block. Use it if odd, the other if even.
3. In that block assign each consecutive \(K\) labels the same
   integer word, from 0 through \(2^{18}-1\). For each word bit
   ask the parity on labels where that bit is set. Use the 18
   returned bits as the group index, including zero.

Test that group's labels by the base-three Proth criterion and
independently repeat a successful proof. A singleton in the
selected block always identifies its group. With independent
prime indicators of rate \(p=\lambda/N,\ N=15\,875\,415\), put
\[
 W=mp(1-p)^{m-1},\qquad E(j)=(1+(1-2p)^j)/2,\quad e=E(m).
\]
A singleton in \(A\) or \(B\) succeeds with an even partner. If
their sum is even, a singleton in \(C\) suffices, as does one in
\(D\) with \(C\) even. These events are disjoint and give
\[
 S=W[2e+E(2m)(1+e)]=W(1+e+2e^3).
\]
This lower bound increases over \(1.5\le\lambda\le2.2\) for all
four budgets below. Here \(mp<0.44\), so \(p W'/W=(1-mp)/(1-p)>0.56\).
For \(G(e)=1+e+2e^3\), \(G'/G\le2\) since
\(2G-G'=1-2e(1-e)(2e-1)>0\) on \([1/2,1]\). Consequently
\(-p\,d\log G(e)/dp\le 2mp\exp(-2mp)/(1-2p)<0.369\).

## Raw parity error

All surviving labels are coprime to every prime through \(X=2^{21}\).
Adapt the [square-factor assumptions](proth_diffusion_fareyraw.md)
to this fixed pool. For a given survivor assume, for prime \(q>X\),
that \(q^2\mid n_i\) has probability at most \(w_q=2/[q(q-1)]\),
two distinct squares have probability at most the corresponding
product, and \(q^4\mid n_i\) has probability at most \(w_q/q^2\).
Conditionally on the square, assume a prime quotient \(n_i/q^2\)
has probability at most \(v=1.4\cdot10^{-7}\) for \(q\le2^{64}\).
These are hypotheses about the unknown factorizations.

The dyadic binomial-coefficient bound gives
\(\sum_{q>2^b}w_q\le L(b)=4(1/b+1/(b+1))/(2^b-1)\) over primes.
With \(L=L(21)\), the chance of any false raw hit in the four blocks
is bounded by
\[
 F(4m)=4m\big[L^2/2+L/2^{42}+vL+L(64)\big].
\]
The terms cover two distinct squares, a fourth power, a square
with prime quotient and any square above the cutoff. They cover
all composite raw hits. Using all \(N\) labels instead gives
\(F(N)<6.448\cdot10^{-7}\). No independence among raw errors is
needed. Outside this exceptional event the raw and exact answers
coincide on the entire path.

## Modeled lower bounds and budget

The central mean is 1.78825. The fourth column uses the lower
endpoint 1.5. The numerical checks use 160-bit ball arithmetic.

| Final tests \(K\) | Central \(S\) | Central \(S-F(4m)\) | Worst \(S-F(4m)\) | Seconds left | Seconds per entry |
|---:|---:|---:|---:|---:|---:|
| 7 | 0.50046640 | 0.50046610 | 0.45147490 | 13,135,000 | 1.78950 |
| 8 | 0.53746758 | 0.53746724 | 0.48867669 | 10,835,000 | 1.29163 |
| 9 | 0.56933076 | 0.56933038 | 0.52147348 | 8,535,000 | 0.90440 |
| 12 | 0.64068013 | 0.64067962 | 0.59843215 | 1,635,000 | 0.12994 |

Budget the [assumed](proth_diffusion_fareybelt.md) 2,300,000 T4
seconds per test and one independent replay, plus 1,000 setup
seconds, from 31,536,000 seconds. The last column divides the balance
by \(4m\). A streaming arithmetic implementation could cache each
quarter's parity and packed XOR in one pass. The literal adaptive
queries visit \(2m+m+m\) entries including revisits if all 18 bits
are accumulated together. These are spending limits. They include
data movement, arithmetic, retries and any additional overhead.

## Checks and limitations

The replay examined 65,792 tiny configurations. It found 63,728
successful outcomes including all 28,896 guaranteed cases. Six
independent binomial sums agreed with the event formula. For
smaller \(s_i=1+6i\), enumerating \(a^2+T_b=k_i\) requires
\(a^2\equiv k_i-1\bmod9\), since \(T_b\equiv1\bmod3\) forces
\(T_b\equiv1\bmod9\). All 56 labels matched divisor counts.
Independent trial division and a different bitmask implementation
reproduced the prime counts, shifted outcomes and exhaustive totals.

| \(u\) | Labels | Raw hits | Primes | Successful cyclic shifts | Raw CPU seconds | Proth plus FLINT CPU seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 8 | 2 | 2 | 6 | 0.00445 | 0.000191 |
| 9 | 16 | 7 | 7 | 10 | 0.03186 | 0.000075 |
| 10 | 32 | 3 | 3 | 32 | 0.27797 | 0.000152 |

The direct row scan takes work proportional to \(\sqrt{k_i}\)
per candidate, exponential in \(u\). At prize size the replay
only checked supplied singleton positions, 40 each for seven
and nine guesses. The four final labels were 7,755,049, 15,514,795,
23,273,406 and 31,034,878 for seven, and 9,970,578, 19,948,243,
29,926,472 and 39,895,371 for nine. SHA-256 of the selected label
prefixes as little-endian 32-bit unsigned integers, in that order,

~~~text
cb9944938e0f2352798f7a7495ff1f9ff585f26efc75b4f458d7aecb985c585d
c6a5d3ed380fd97801e3ee7023f6380f12e1d14ddae38895fd29bbd843bca1f6
~~~

The final low-priority single-thread M4 replay took 3.2002 internal
CPU seconds, including 2.4181 for the mask and 0.1928 to select
ranks. Wall time was 4.00 seconds and peak resident memory 199,262,208
bytes. An independent decimal and trial-division check used 0.125
CPU seconds. Previous runs and development checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyrounds.py
~~~
