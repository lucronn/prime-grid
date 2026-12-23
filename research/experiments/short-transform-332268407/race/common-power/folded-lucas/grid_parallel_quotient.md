# Can a million prime tests share the first two reductions?

The grid produced **2,097,152 exact low words** in 3.81 CPU seconds. These are the last 64 bits of the remainders at squares 28 and 29 for 1,048,576 different numbers. A full test needs the result after 332,192,809 squares and an odd exponent. The compact first checkpoint loses information needed at the next square. The second checkpoint came from squaring the full shared power.

Small-prime screening through 16,411 removed **846,929 composites**, leaving **201,647 unresolved**. This screening works independently of the early words. The [visualizer replay](grid_scan_sanity.md) also found no extra predictive advantage from the tested spacings after matching on small divisors and local position.

[Shared computation](grid_parallel_quotient.cpp) · [Independent audit](grid_parallel_quotient.py) · [Row and column rank](grid_parallel_rank.md) · [Grouped transforms](grid_parallel_cluster.md) · [Streaming readout](grid_parallel_readout.md)

## Grid and proof of primality

Set \(m=332192810,\ W=2^m,\ u_x=1+6x,\ v_y=402653185+6y,\ h=u_xv_y,\ n_h=1+Wh\), for \(0\le x,y<1024\).
Since \(u_{\max}(v_{\max}-v_{\min})<6v_{\min}\), consecutive rows occupy disjoint ranges. We have \(2^{28}<h<2^{42}<W\). The numbers have 100,000,009 to 100,000,013 decimal digits. Write
\[
 H=\prod_x u_x\prod_y v_y,\qquad
 J=\operatorname{lcm}_x(u_x)\operatorname{lcm}_y(v_y).
\]
Their bit lengths are 40,677 and 28,530. Each is an odd multiple of every h. For either \(D=H\) or \(J\), and also for the individual \(D=h\),
\[
 n_h\text{ is prime}\quad\Longleftrightarrow\quad
 3^{D2^{m-1}}=-1\pmod{n_h}.
\]
Indeed \(n_h=17\bmod24\), so a prime has 3 as a quadratic nonresidue. Raise Euler's criterion to the odd power \(D/h\). Conversely every prime divisor of a passing number has the order of 3 divisible by \(2^m\), hence is at least \(W+1\). Two such factors already exceed \(n_h\). A zero low word at the terminal step is necessary since \(n_h-1=Wh\). Certification requires the full congruence.

## What was checked

| Check | Result |
|---|---|
| Full-size run with direct samples | 3.179 CPU s preparing shared data and 0.589 s decoding. Checking three corners or interior positions at each of two steps took about 18.81 s separately. All six words matched. |
| Full-size repeat | 3.278 CPU s preparing and 0.528 s decoding. Peak resident memory 684 MB. The two repeat hashes were 73d9d9f801a1da8d and 7f62a0f77314581d. |
| Reduced runs | At m = 634, 10,138 and 162,204, C++ compared every pair of words to direct arithmetic and checked both full-residue identities. Independent FLINT powers matched both hashes for all three batches, totaling 82,944 pairs. |
| Complete small tests | At m = 64 on a 16 by 16 grid, both common exponents gave exactly the 16 primes found by FLINT among 256 numbers. |

The production runs used one low-priority CPU thread. Timings exclude the comparison checks and reporting. A hash rerun checks reproducibility. Direct full-size comparisons covered only grid indices 0, 349525 and 1048575.

## Screening and reference odds

For each prime \(5\le p\le16381\) with \(p\nmid u_x\), strike
\(y=(-2^{-m}u_x^{-1}-v_0)/6\bmod p\). When \(p\mid u_x\) the entire row avoids p. The 201,657 survivors were independently reproduced by sieving across the other axis. The byte mask in row order has SHA-256
3c9b409b443a3be3a08809be60ff19bf4cea1f61f9ed164c5b181051143c6d69.
The replay checks a further 1,000 mask positions by a direct gcd with the product of the small primes. Testing every survivor against the next prime 16,411 removed ten more.

A rough scale comparison assumes each survivor behaves like an independent random integer of its size conditioned on the same exclusions. This gives
\[
 p_{\rm model}=\frac{1}{\log n}\prod_{\ell\ {\rm prime}\le16411}\frac{\ell}{\ell-1}
 \simeq7.51\cdot10^{-8}.
\]
It gives about **1.50%** for at least one prime among 201,647 positions and about **9.23 million** similarly screened trials for 50%. The grid is deterministic and structured. These odds have no empirical calibration at prize size. The [earlier T4 reference](../../broad-screen/cuda/summary.json) used different Mersenne candidates and odds. Its 110,663 device-years came from projecting 26.11 days per test over 1,546,929 equal trials. Neither the screening count nor checkpoint throughput supplies a new full-test timing.

## How the two early checkpoints share work

Write \(T=3^{2^t}=\sum_{i=0}^d t_i W^i\) with \(0\le t_i<W\). The pairs \((t,d)\) are (28,1) and (29,2). Put \(A_i=\lfloor T/W^i\rfloor\). Direct expansion gives
\[
 \frac{T}{n_h}=\frac{S}{h^d}+\frac{F}{n_h},\qquad
 S=\sum_{i=1}^d(-1)^{i-1}A_i h^{d-i},\qquad
 F=\sum_{i=0}^d(-1)^i t_i/h^i.
\]
The high 24 bits of the bottom digit are nonzero at each checkpoint, giving \(0<F/n_h<1/(h-1)\). For \(d=1\) the upper bound sharpens to \(1/h\). Let \(z=S\bmod h^d\). For \(d=2\), all cells passed \(z\le h^2-h-2\). Hence the extra fraction cannot carry and
\[
 Q=\lfloor T/n_h\rfloor=\lfloor S/h^d\rfloor,\qquad
 r=T\bmod n_h=F+n_h z/h^d,\qquad
 r\bmod 2^{64}=(T-Q)\bmod 2^{64}.
\]
Each \(A_i\) is needed only modulo \(2^{64}H^i\) for this readout. The implementation reduces again modulo the corresponding product from each 8 by 8 tile. The two low words of T, two high guards and three reduced \(A_i\) values occupy **20,385 packed bytes** before decoding. This excludes grid parameters, workspace and output.

Alternatively keep the two full powers and one correction z per cell at each step. The powers cost 425,460,132 and 850,920,264 bits and the corrections fit in 42 and 84 bits per cell. The resulting mathematical payload is 176,062,622 bytes. A fixed-width layout explicitly saving both grids of full residues costs 87,082,362,994,688 bytes. The ratio of about 494,610 applies only to those two storage layouts at these early steps. The C++ production run emits low words and discards the full powers.

## A collision at the next square

At 28 the bottom digit starts with 5,667,068 in its high 24 bits, so \(1/4<t_0/W<3/8\). Set \(T'=T+2^{64}\). Both inputs give identical first packets, quotients and low words. Indeed
\[
 r=W(A_1\bmod h)+t_0-Q,\qquad Q/W<2^{-1000}.
\]
Thus \(r/n_h\) stays more than \(2^{-46}\) from 0, 1/2 and 1. To see this, multiply those three comparison points by h. They are integers or half-integers, whereas the fractional part of \(r/W\) is between \(1/4-2^{-1000}\) and \(3/8\), and \(h<2^{42}\). Adding \(2^{64}\) cannot wrap the residue.

The change in the quotient on squaring r differs by less than one from
\((2^{65}r+2^{128})/n_h\), which is more than one away from any multiple of \(2^{64}\). The low word of the unreduced square stays fixed. The reduced low word therefore changes for **every cell**. The replay also checks the collision directly on 65,536 smaller cells. This obstructs a general update using the first packet alone. A method exploiting the specific base-three power could recompute missing information.

## How rapidly a shared fraction grows

For any fixed set of a labels let \(L=\operatorname{lcm}_h(n_h)\). Pairwise gcds divide nonzero differences of h, each smaller than \(2^{42}\). Successively adjoining the labels gives
\(L>2^B,\ B=am-42\binom a2\).
Suppose \(P/Q=Y_t=3^{2^t}\bmod n_h\) for every label with each denominator invertible. For \(b=\log_2\max(|P|,|Q|)\),
\[
 b\ge\min\big(\log_2Y_t,\ B-\log_2Y_t-1\big).
\]
Otherwise \(P-QY_t\) is a multiple of L of magnitude less than L, and equality as ordinary integers forces \(b\ge\log_2Y_t\). A ratio of two integer polynomials in h of degree at most d, with coefficient magnitudes below W, becomes one such fraction of height below \((d+1)m\) by substituting \(-1/W\) and clearing \(W^d\).

| Square | Lower bound on log height, full grid | Minimum polynomial degree |
|---:|---:|---:|
| 28 | 425,460,131 | 1 |
| 29 | 850,920,263 | 2 |
| 30 | 1,701,840,526 | 5 |
| 40 | 1,742,684,699,131 | 5,246 |
| 46 | 111,531,820,744,437 | 335,744 |
| 47 | 102,176,044,286,483 | 307,580 |

At square 46 this takes at least 13.94 TB for just the larger explicit integer on the full grid. The single-state estimate ceases to give a positive bound after 47 on that grid.

For a longer chain suppose a fixed batch uses one explicit reduced fraction \(P_j/Q_j\) per state for \(3^{D2^j}\), with \(D=1,J\) or H. Let \(b_j\) be the integer bit length of the larger absolute component. An inexact rational transition makes \(P_j^2Q_{j+1}-Q_j^2P_{j+1}\) a nonzero multiple of L. Its magnitude is below \(2^{2b_j+b_{j+1}+1}\), giving \(2b_j+b_{j+1}\ge B\). An exact rational square satisfies \(b_{j+1}\le2b_j\).

If no rational state is 0 or \(\pm1\), in every w-state window with \(2^w-1\ge B\) the sum of the bit lengths plus the first bit length is at least B. For the first inexact edge, telescope the preceding inequalities \(2b_j\ge b_{j+1}\) up to that edge. If all edges are exact, the larger starting component is at least two, giving at least \(2^i\) bits after i squares. Summing the windows on \(0\le j\le m-2\) charges each state at most \(w+1\) times. Writing the larger component explicitly at each state therefore requires at least \(B(m-w)/(w+1)\) bits of traffic.

| Fixed labels | B | w | Write time at 320 GB/s, 365-day years |
|---:|---:|---:|---:|
| 1,048,576 | 325,239,685,775,360 | 49 | 26.7656 |
| 201,657 | 66,135,033,262,338 | 46 | 5.78998 |
| 201,647 | 66,131,796,027,868 | 46 | 5.78969, conditional |

The full grid has \(13\mid n_{0,5}\) and the first screened grid has \(16411\mid n_{77,500}\). Each divisor witnesses a nontrivial odd part in the order of \(3^D\), preserved under squaring. The second witness was removed in the last screen. For the remaining grid this traffic bound applies if any label is prime, since then the order contains \(2^m\), or if another such odd-order witness exists. This model charges a fresh dense write every step on one device. Regrouping, removing labels, sparse encodings, arithmetic circuits and jumps between states fall outside it. [Earlier window argument](proth_cm58wrapheight.md)

## Why a dense Walsh transform also grows

Take any signed integer lifts \(P_{xy}\equiv T\bmod n_h\), \(|P_{xy}|<2^{m+1000}\), and let \(Q_{xy}=(T-P_{xy})/n_h\). For zero-sum integer weights c of magnitude at most \(2^{12000}\), suppose \(a=J\sum c/h\ne0\). It is an integer with \(|a|<H\), using \(H/J\) of bit length 12,148 and \(\sum 1/h<2^{-8}\). Then
\[
 \sum cQ=(T/W)a/J+E,\qquad
 |E|\le 2^{12000}(2^{1000}+T/W^2).
\]
At 28 the main term has magnitude between \(2^{93238791}\) and \(W/2\). At 29 write \(T/W=W(A_2+\alpha)\) with \(\alpha=\{T/W^2\}\). The C++ Euclidean calculation on the first 100,000 fractional bits certifies a reduced approximation \(r/s\) with \(4H<s<2^{40680}\) and \(|\alpha-r/s|\le 1/(2Hs)\). The Euclidean rows have determinant of magnitude one and the residual bound includes s for the truncation. Hence the distance of \(a\alpha\) from an integer is at least \(1/(2s)\), and the main term is at least \(W/(2Js)\) away from multiples of W. The error at 29 is below \(2^{186546645}\).

Since \(\sum cP=-\sum cQ\bmod W\), the absolute contrasts exceed \(2^{93238790}\) at 28 and \(2^{332123598}\) at 29. Every nonconstant unnormalized Walsh contrast, even on a subcube of the 20 address bits, has \(a\ne0\). Indeed integrate \(t^{A+6x-1}\) on (0,1) to express \(1/(A+6x)\). Summing over free bits inserts factors \(1\pm t^{6\cdot2^i}\), all positive on that interval. The two axis sums multiply. The 1,048,575 nonconstant coefficients of the full transform alone therefore need over 12.2 TB and 43.5 TB respectively if written as dense integers. The shared quotient construction avoids those writes.

## Replay

Run in this directory with Homebrew GMP and the cached Python environment. Keep assertions enabled. The last two commands are optional full-size runs. The final command also does the six expensive direct checks.

~~~sh
rtk proxy nice -n 19 clang++ -std=c++17 -O3 -mcpu=native -Wall -Wextra -Wno-deprecated-literal-operator -isystem /opt/homebrew/opt/gmp/include grid_parallel_quotient.cpp -L/opt/homebrew/opt/gmp/lib -lgmpxx -lgmp -o /tmp/prime-grid-quotient
rtk proxy nice -n 19 /tmp/prime-grid-quotient
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_quotient.py
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs
rtk proxy nice -n 19 /tmp/prime-grid-quotient --prize
rtk proxy nice -n 19 /tmp/prime-grid-quotient --prize-direct
~~~
