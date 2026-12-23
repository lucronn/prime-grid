# Can implicit square-chain coefficients meet the time budget?

For the [first checkpoint](proth_eta_gates.md), a program computing a common multiple of every prime from \(2^{31}\) through \(2^{48}\) requires at least 52 gates. A program computing the [square-chain screen](proth_eta_chain.md) by generating the necessary suffix coefficients and its multiple requires **at least 58 gates**. This rules out both initial prices of 51 and 56 gates for that particular route.

Charging the resulting minimum prefix lengths as if attainable puts a hypothetical 502-stage schedule within minutes of the one-year cutoff under one set of assumptions. The explicit construction still costs exponentially more, and a method to classify the result in 10 ms is missing. [Replay](proth_eta_chain_budget.py)

## An independent growth test with three primes

Begin with 0 and 1, allowing binary \(+,-,\times\) and arbitrary reuse. Let \(H_t\) be the base-two log of the largest available magnitude after \(t\) gates, at most \(2^{t-1}\) for \(t\ge1\). If the program introduces each of
\[
               2147483857,\quad2147484331,\quad2147483713
\]
as a divisor of some nonzero register by \(g\le76\), then
\[
                         H_g\le 0.55\cdot 2^{g-2}.
\]
Trial division certifies these primes. Each first introduction needs an additive gate whose previous height exceeds 30. Two different such gates give \(H_g/2^{g-2}\le(31/30)^2/2<0.55\). This uses the upper growth factor \(31/30\) for those additions and 2 for all other gates after the first.

Otherwise one addition or subtraction must introduce all three. Its previous height exceeds 92 by the product of the primes. To violate the claimed bound, the normalized height \(H_t/2^{t-1}\) immediately before that gate would have to exceed \(0.55(92/93)>0.544\). The same holds at every earlier gate. Indeed a delayed first attainment of 2 would already limit the ratio to one half, and it never increases once the height reaches 1.

At six gates exactly 27 of 11,343 reachable magnitude sets clear the 0.544 threshold. Starting with \(\{0,1\}\), the replay adjoins \(x+y, |x-y|\) or \(xy\) for each pair, one operation at a time. Each of those 27 sets lies in the powers of one base \(a\), together with 0 and the listed exceptions.

| Base \(a\) | Possible extra magnitudes | Prime used for the cube test |
|---:|---|---:|
| 2 | none | |
| 3 | 2 | 2147483857 |
| 5 | 2, 3, 4 | 2147484331 |
| 6 | 2, 3, 4 | 2147483713 |
| 24 | 2, 4, 6 | 2147483857 |

From gate 7 onward until the critical addition, any addition or use of an exception as a factor would give normalized height at most \(1/2+\log_2(6)/64<0.544\). Multiplication of two powers preserves the form. The critical addition must involve a power and a second nonzero operand.

* For two powers, dividing out the smaller leaves \(a^d\pm1\), or a trivial zero or twice a power. The order of \(a\) at each prime would have to divide \(2d\le 2^{76}\). The least common multiple of the three orders exceeds \(2^{78}\) in every row. The replay checks each order by prime factorization of \(p-1\) and modular exponentiation.
* For a power and an exception \(y\), the listed prime satisfies \(a^{(p-1)/3}=1\) and \(y^{(p-1)/3}\ne1\) modulo \(p\). Since the exponent is even, neither sign is possible.

This proves the height bound. At 51 gates it gives at most \(1.10\cdot2^{48}\) bits of log height. The [elementary prime-mass estimate](proth_eta_gates.md) requires over \(1.29\cdot2^{48}-31\cdot2^{31}\) even after dropping the first 31 bits of prime coverage. This supplies a separate check on the [general gate theorem](proth_eta_gate_bound.md). At 57 gates the height bound gives \(70.4\cdot2^{48}\), whereas the coefficient bound for \(M>2^{48}\) distinct integer roots requires over \(92\cdot2^{48}\).

## Pricing all the suffixes

For this calculation each stage \(j\) uses a chain with more than \(2^{b_j}\) distinct roots. Its program generates the required suffix, including all coefficients after layer \(b_j\), and a nonzero common multiple covering the new primes. The complete-splitting case with \(k=b_j+1,\ c_k\ne0\) also meets the root count by Walker's Proposition 1.1. The height requirement applies even if the coefficients are shared across chains. A directly supplied formula for the multiple bypassing the large coefficients would need its own price.

Let \(g_j\) count cumulative gates on the [502-stage path](proth_eta_gates.md), starting at \(b_1=48\) and ending at \(b_{502}=2^{26}\). Consider short programs with \(g_j<b_{j+1}\) at all earlier checkpoints. This covers both proposed prices. A new additive introduction is compulsory at each later stage. In fact the prime mass in its top four bits exceeds \(1.30\cdot2^{b_j}\), whereas the [earlier radical bound](proth_eta_gate_bound.md) is at most \(2^{g_{j-1}-2}+3\).

After the first checkpoint the log height already exceeds \(2^{48}\), so a compulsory additive gate can grow it by a factor of at most \(1+2^{-48}\). Allow every other gate a factor of two. Using the three-prime bound at the first checkpoint gives
\[
 (2b_j-4)2^{b_j}<H_{g_j}
 \le0.55(1+2^{-48})^{j-1}2^{g_j-j-1}
 <0.551\cdot 2^{g_j-j-1}.
\]
The resulting minimum cumulative counts begin at 58, 80, 107, 138, 174 and end at **67,109,395**. They are lower bounds in this model. The separate assumption \(g_j<b_{j+1}\) excludes early precomputation of a later stage.

For an optimistic price example, take exactly these prefix lengths, charging each incremental gate 6.78969 ms at the projected T4 rate and each call an additional 10 ms. The nominal filter mean is **18,690,437 seconds**. The four-proof reserve leaves 21,946,996 seconds. With the [joint stage-entry assumptions](proth_eta_gates.md), write \(W\) for the full-path cost and \(M(\lambda)\) for the per-label exponential moment upper bound at parameter \(\lambda\). The 2% overrun allowance charges \((N\log M(\lambda)+\log 50)/\lambda\).

| Parameter | Rounded filter allowance | Seconds left |
|---|---:|---:|
| \(1/W\) | 21,947,324 | −328 |
| \(0.95/W\) | 21,946,412 | 584 |

Both rows use the same hypothetical work and differ only in the probability inequality. The few minutes of margin are smaller than the uncertainty in timing, density and transfers. The coefficient theorem prices literal circuit construction. The arithmetic cost, treatment of extra prime factors, and actual availability of the inputs to the circuit all require independent validation.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_chain_budget.py
~~~
