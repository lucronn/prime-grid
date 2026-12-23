# Short periods beyond the trial cutoff

Searching by period found **591 prime divisor classes** above 32,768. They
exclude **1,010,041** more positions from the [verified survivor grid](grid_eisenstein_bias.md).
This leaves **11,554,713** unresolved out of 67,108,864, a 24.18%
reduction from the 15,240,251 left at the initial cutoff of 4,096.
The largest divisor found is 40,627,777. A divisor can recur within
a row of 16,384 columns only if its period is at most 16,383.

[Replay](grid_eisenstein_strikes.py) · [Input mask](grid_eisenstein_bias.bits) · [Prime test and locator](grid_eisenstein_slice.md)

## Three divisors with dense strike patterns

For \(N_{p,j}=1+4^j3^p\), a prime q has a transferable strike class
when \(4^c=-1/3\bmod q\) for some c. Let h be the period of 4 modulo q.
Because p is odd, this gives \(q\mid N_{p,j}\) precisely at
\(j=cp\bmod h\). Every row uses the same h and c.

An independent scan of all trial primes from 32,769 to 119,999 checked
the first 1,024 powers of 4 for a return to 1 and the target residue.
Primes equal to 2 modulo 3 are impossible since a divisor would admit
a square root of −3. These three classes exhaust that range at this
period cap. Here p is prime and exceeds q, so raising to p is a
permutation of the residue group and of the powers of 4. Thus a
strike on any row also forces a transferable class in this range.

| q | h | c | Hits on input mask | New exclusions in this order |
|---:|---:|---:|---:|---:|
| 55,201 | 600 | 358 | 39,469 | 39,469 |
| 119,191 | 685 | 74 | 20,493 | 20,493 |
| 51,349 | 778 | 403 | 12,074 | 12,049 |

Together the three primes remove 72,011 positions, leaving 12,492,743.

## Enumerating by period

If a transferable class has period h then
\[
 q\mid \gcd(4^h-1,(-3)^h-1).
\]
Conversely if q divides this gcd and 4 has exact period h, its h
distinct powers exhaust the h roots of \(X^h-1\) modulo q. They
include \((-3)^{-1}\), giving c. This equivalence permits enumeration
without choosing an upper bound on q.

The replay evaluated the gcd for each \(1\le h\le16383\). The largest
gcd used 362 bits. Whenever its value exceeded 32,768, the replay
checked the factor product and verified each constituent prime with
FLINT. It retained q above the cutoff with exact period h and checked
the first strike by direct powering on each of the 4,096 rows. The
classes in the smaller trial box matched the independent scan exactly.
Of the 591 classes, 138 hit only positions already eliminated by the
initial sieve. For instance, at \(q=160681\) we have \(h=1545\)
and \(c=1463\), forcing \(j=2p\bmod3\), which is the strike
condition for 7.

| Period cap | Cumulative classes above 32,768 | Remaining labels |
|---:|---:|---:|
| 1,024 | 5 | 12,450,506 |
| 4,096 | 41 | 12,275,113 |
| 8,192 | 195 | 11,957,694 |
| 16,383 | 591 | 11,554,713 |

Two extra classes with periods at most 1,024 have \((q,h,c)\) equal to
\((264331,801,342)\) and \((145501,970,73)\). The full enumeration
guarantees coverage of transferable classes through the period cap.
This exhausts possible repeat strikes within any one row for all
prime divisors below the first row exponent, 209,590,369. Longer
periods can still remove one position per row.
For very large q with some row exponent p dividing \(q-1\), a strike
on that row alone need not transfer from the class at exponent one.

## Independent check

A second calculation used the same 591 primes and their periods.
For each prime it indexed the distinct residues of the first h powers
of four. It started with \(-3^{-P}\) and multiplied by \(3^{-\Delta p}\)
between rows. Looking up each result directly gave the first matching
column. It cleared every matching column in an unpacked array. This
skips the formula \(j=cp\bmod h\) and the repeated integer masks.
Both methods returned the same 11,554,713 cells. The SHA-256 in the
[original mask format](grid_eisenstein_bias.md#reproduction) is
`3c8098ee269f5f3aa686b79215aff58ba9707335e9d716c26e2d643ad3197106`.

## Model sensitivity

A naive additional sieve factor \(\prod_q(1-1/q)\) over these 591
primes predicts about 92,386 exclusions. The observed count is
**10.93 times** that prediction. The period criterion deliberately
selects primes that strike many columns at once. Applying the same
generic correction to the smaller surviving pool would move the
independent-model estimate of at least one prime to 60.78–60.80%
and the lower expression for one or two primes to 53.87%. This
comparison illustrates the effect of biased selection on the
formula. The actual set of prime positions is identical before and
after the extra screen.

The replay used 8.47 CPU seconds on one low-priority thread. It
reads the existing mask and evaluates the extra exclusions in memory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_strikes.py
~~~
