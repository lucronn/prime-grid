# Enforcing the digit threshold without cutting the sum

## Protocol · 2026-12-19

The [wide-center sum](quadratic_line_radius_strip_wide_center.md)
has a size issue. Its known correction falls below the
target band. Use the actual prize condition of **at least**
100 million decimal digits. Allow larger outputs and charge
the new proof scale. Seek an odd sum with every retained label
above the required threshold, a supplied auxiliary prime,
a whole small-prime sieve and the class 1 modulo 81.

* Use two consecutive powers of the same pivot and the
  same offset. Bound the distance between two potentially
  undersized parameters after scaling the smaller one.
  Test the minimum by exact integer square root. Use
  all small centers \(A=16\bmod24\) through 8,192,
  multipliers \(5,7,13\) and cutoffs through 32 when
  the bound applies. Check both branches, exact equalities,
  the exception from keeping multiples of the pivot,
  and a failure of removing the lower bound on \(A\).
* Choose the first order-certified pivot in the family
  \(p=1+4\cdot3^{1000}\cdot5\cdot7\cdot43\cdot h\),
  positive odd \(h\) through 4,095. Verify the order
  using the fixed base two and repeat with independent
  modular arithmetic. Construct one CRT class giving
  exact valuation nine at 43, unit offset at three and
  nonsquare \(3(p+3v^2)\) at the other primes through
  1,024. Check every residue at those primes. Retain
  \(v=0\bmod7\) for the terminal trace condition. Price
  setup, both candidate-set sizes and the potential
  verification penalty. Use certified rational bounds
  for all production exponents, no production powers.
* On small cases check the entire retained bit and the
  composite contribution by direct enumeration. Include
  a screen at 43, the smaller combined parent, and
  physically scaled examples at both sides of a digit
  threshold. Reject a claim of prime discovery unless
  the selected marker has a valid proof and the
  acquisition procedure fits the full budget.

## Two scales suffice for the digit condition

Put \(L=10^{99999999}\). Let \(A\ge p^2L^2\) and
\(p\ge5\) odd. Compute \(u\) as the greatest odd integer at
most \(\lfloor\sqrt{\lfloor(A-1)/3\rfloor}\rfloor\).
If \(A-3u^2\ge L\), use \(A\). Otherwise use \(p^2A\)
and retain only parameters prime to \(p\). Indeed if
\(0<p^2A-3w^2<L\), then
\[
 |w-pu|=\frac{|p^2(A-3u^2)-(p^2A-3w^2)|}{3(w+pu)}
       <\frac{pL}{\sqrt{3(A-L)}}<1 .
\]
Thus \(w=pu\) is removed. This proof covers equality at
the digit threshold and any further filters. It uses
only the smaller center for the branch decision.

At \(p=1+4\cdot3^{1000}\cdot5\cdot7\cdot43\cdot871\)
the input has 1,608 bits. For \(t=2^{(p-1)/3}\bmod p\)
both FLINT and Python give \(t^3=1\bmod p\) and
\(\gcd(t-1,p)=1\). At each prime divisor the order
of two therefore contains the entire three-part of
\(p-1\), at least \(3^{1000}>\sqrt p\). This proves
primality. The search visited 436 odd multipliers,
including 112 modular powers after trial screening
through 8,192.

Let \(P_{10}\) be the product of primes from 5 through
1,024. Choose \(v=1\bmod24\). At 43 lift 10 to a root of
\(p+3v^2\bmod43^9\) and take the least nonlifting next
digit. At all other \(q\mid P_{10}\) choose the least
\(v\bmod q\) with \(3p+9v^2\) nonsquare. This includes
\(v=0\bmod7\). The period \(24P_{10}43^9\) has 1,471
bits and more than \(2^{135}\) representatives
\(0<v<p/2\). For each, write \(A_j=p^{2j}(p+3v^2)\).
On positive odd \(u\) with \((u,3\cdot43\cdot p)=1\)
the label \(N=A_j-3u^2>0\) passes the entire sieve
through 1,024. The [order-nine identity](quadratic_line_radius_strip_hecke_nine.md)
gives an odd sum of \(f(N)=\tau(N)/2\bmod2\)
at \(N=1\bmod81\) at either scale since \(p=1\bmod81\).

The rational bounds in the [replay](quadratic_line_radius_strip_digit_guard.py)
use one exponent for the entire CRT family. All
\(A_{206680}>p^2L^2\). The absolute size enclosures are

| \(j\) | Bounds on \(\log_2 A_j\) | Decimal digits of center |
| ---: | ---: | ---: |
| 206680 | 664390094–664390368 | 200001348–200001430 |
| 206681 | 664393309–664393582 | 200002316–200002397 |

Using the first branch if it passes and the second
otherwise therefore gives an **odd marker sum entirely
above the minimum digit count**. It costs a full-size
power and an integer square root to decide the branch
in production. No branch choice was simulated at scale.

### Supply and verification

Take \(0<u<\sqrt{A_j}/2\). One odd class
\(u=p^jv\bmod27\) before dropping multiples of 43
and \(p\) suffices for more than \(2^{332192800}\)
labels in the selected group. For the [cubic test](quadratic_line_radius_strip_third.md)
one may take \(a=139728560\), since \(3^{3a}>A_j\)
at both scales. Now \((A_j-1)/3=1\bmod3\) has two
simple square roots modulo \(3^{a-1}\). At seven,
\(A_j=1\bmod7\) and \(N=2\bmod7\) means \(u^2=2\bmod7\).
Choose one root at each prime together with oddness,
a class modulo \(14\cdot3^{a-1}\). Both excluded
primes are coprime to this period, so the fraction
removed is at most \(1/43+1/p\) plus two endpoints.
This leaves more than
\(\sqrt{A_j}/(1024\cdot3^a)>2^{110730509}\)
positions satisfying all proof conditions. Here
\(N=5\bmod8\) is automatic.

The odd sum also includes other positions. A positive
mark may be a composite of the form \(q s^2\) with
\(q\) prime and \(v_q(s)\) even. Neither the fraction
of primes among the marked labels nor the parity on
the smaller proof class is known. In the illustrative
scenario of linear time per bit of width per round,
doubling both width and rounds gives **360.92–407.87
T4-days** for proof and independent replay of a
near-200-million-digit proof-class label, before the
75-day reserve, localization or screening. This
extrapolates the 100-million-digit costs. It is no
timing measurement or lower bound on other approaches.

### Controls and reproduction

Of 8,121 eligible threshold checks, 14 switched scale
and seven had equality. The lower-size hypothesis cannot
simply be removed. At \(A=88,p=5,L=14\) both minima
are 13 even after screening the second row. Four planted
cases would fail if \(p\mid w\) were retained. Direct
enumeration of 26 small primitive rows gave 46,482
positions, 11,234 marks and 1,153 composite marks.
The first pass missed the 43 slice. Extending the small
control checked 836 multiples of 43 for divisibility
and, at valuation one of the center, zero parity.
The CRT check exhausts 80,184 local residues. The
valuation-nine assertion uses the separate modular-form
proof above.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_digit_guard.py
~~~

Two Apple M4 runs used .34 and .74 CPU seconds, .36 and
5.62 elapsed seconds, with peak RSS 29,769,728 bytes.
No target powers, fitting, GPU or cloud compute.

