# A three-bit first result for the Mersenne census

On the 2,328,349 candidates through exponent 449,999,999, the residue modulo **20** of the product of all prime hits would identify a class containing a prime with **50.4424%** probability in the independent model. At most 21 more single-bit answers then locate one prime. Splitting the first calculation into batches of 64 cuts the largest individual state from **113.86 TB to 3.60 GB**. Writing the states once per iteration would still take **4,448 years** at 320 GB/s.

[Replay](grid_census_detect.py) · [Actual candidate population and replay command](grid_census.md) · [Shared Lucas identity](principal_mersenne.md)

The [wider test](grid_census_pole.md) handles prime exponents at least
13 through four times the smallest exponent. It includes the 1,457
additional candidates in the full census. A mirror comparison gives
the largest hit from one sequence period.

## Exact operation needed

For any nonempty selection S of these prime exponents, let \(a=\min S,\ t=\max S,\ M_p=2^p-1,\ P=\prod_{p\in S}M_p\). Use the integers \(C_0=4,\ C_{j+1}=C_j^2-2\) and put
\[
 A=\gcd(P,C_t-2),\quad B=\gcd(P,C_{a-1}-2),\quad
 G=A/B=\prod_{\substack{p\in S\\M_p\ \mathrm{prime}}} M_p .
\]
The linked proof uses \(t\le 2a-2\), valid here. The extra factors of \(C_t-2\) are squares of \(C_i\) with \(a-2\le i\le t-2\). Each odd prime dividing one of these terms is \(1\) or \(-1\) modulo \(2^a\) by the order of the corresponding Lucas root. If it properly divided an \(M_p\), its complementary factor would have the opposite sign modulo \(2^a\), and the two factors would exceed the size bound together. Lucas–Lehmer supplies the zero for each prime hit.

Every label is coprime to 20, so \(A/B\bmod20\) needs only \(A\bmod20\) and \(B\bmod20\) once those are known. For the two exponent classes \(p=1,3\bmod4\), the individual Mersenne numbers are respectively 11 and 7 modulo 20. Their orders are two and four and the generated subgroups intersect only at one. Thus there are eight possible answers to the initial query. Write x and y for the two classes' hit counts.

| \(G\bmod20\) | Consequence | What to ask about the left half of the chosen class |
|---|---|---|
| 11, 17, 19, 13 | x odd | Is its product 3 modulo 4? |
| 7, 9, 3 | x even and y nonzero modulo 4 | Does its product differ from 1 modulo 5? |
| 1 | x even and y zero modulo 4 | Inconclusive |

Whenever the left child has nonidentity product keep it. Otherwise the right child must have nonidentity product. Both halves contain only labels from the selected class. Modulo 4 suffices for the first class and 7 has order four modulo 5 for the second. The two class sizes are 1,187,088 and 1,141,261. Taking the smaller half as the query at each step costs at most 3,515,436 total input appearances including the initial query. An independent full proof for the located candidate is still needed.

A second exact readout works when the two large gcds themselves are available. For odd A and B, if \(A=B\) there is no hit. Otherwise take the one of \(A+B,A-B\) divisible by four. Its number of trailing zero bits equals the least winning exponent. Indeed for h hits,
\[
 (-1)^hG=\prod_{\rm hits}(1-2^p)\equiv1-2^{p_{\min}}\pmod{2^{p_{\min}+1}} .
\]
Multiplying through by odd B preserves the valuation. There is no division or reconstruction of the full product of hits in this readout.

## Why modulus 20

Use the [per-exponent probabilities](grid_census.md#costs-and-assumptions) \(u_p\). For class \(c=1,3\) define \(F_c(z)=\prod_{p\equiv c\bmod4}(1-u_p+u_pz)\). Independent outcomes give the exact model probability
\[
 1-\Pr(x\text{ even})\Pr(y\equiv0\bmod4)
 =1-\frac{1+F_1(-1)}2\,
       \frac{1+F_3(-1)+2\Re F_3(i)}4 .
\]
The two means are 0.3976738625 and 0.3823224084. The result was 0.5044240105. An independent Poisson approximation gave 0.5044239354 with a total variation error bounded by \(2\sum u_p^2<5.27\cdot10^{-7}\) within the same assumptions. The estimated chance that any hit exists is 54.1592%. The 50% crossing is sensitive to the calibration of the prime frequencies.

For the single unweighted test \(G\bmod m\ne1\) on this population or a subset, **20 is the least modulus reaching 50% in this model**. At \(m=4,8,12,16\) the outcome is hit parity, whose odd probability is \((1-\prod(1-2u_p))/2\). This increases with the selected set. Modulo two the answer is always one. For the remaining smaller moduli let r be the order of two modulo their odd part. Every label with \(p\equiv1\bmod r\) contributes one. Even one hit among the other labels has probability at most 0.475244, maximized in this bound at modulus 19. The minimum claim is specific to this product test.

## Experiments and limitation

* For 2,724 small batches I computed both gcds via modular iterations and checked the actual prime hits independently with FLINT. The search found a prime in 2,271 cases. In 60 nonempty batches the initial residue was one. The trailing-zero rule agreed in every batch and in a further example with a nontrivial early gcd.
* For 1,152 artificial subsets at actual prize indices, including zero through eight hits, 922 returned a planted hit, 102 nonempty subsets were hidden and 128 were empty. These are decoder controls. All 256 possible outcomes of an eight-label probability control also agreed with the formula.
* Reducing every modeled prime probability by 1.41% gives 50.0022% detection. A reduction of 1.42% gives 49.9991%, and 2% gives 49.8164%. These are sensitivity checks. The candidate frequencies at prize size remain uncertain.

## How much work does the first answer require?

I timed the shared calculation against individual Lucas–Lehmer tests on the first 4, 16 and 64 prime exponents starting at 521. FLINT independently confirmed that only 521 and 607 give primes among the 64. The table gives median CPU milliseconds from five runs on one Mac thread, alternating the order of the methods. The shared column stops as soon as the two gcds yield G, before decoding or follow-up queries. Run the [replay](grid_census_detect.py) directly for these timings and [the census](grid_census.py) for the full population estimates.

| Candidates | All individual tests | First shared calculation | Shared / individual |
|---:|---:|---:|---:|
| 4 | 0.511 ms | 0.729 ms | 1.43× |
| 16 | 2.154 ms | 6.080 ms | 2.82× |
| 64 | 13.985 ms | 108.957 ms | 7.79× |

The full interval's exponents sum to 910,917,655,318,663. Since G multiplies across disjoint batches, we can compute each batch separately and multiply its answer into a running residue modulo 20. For a batch B the implemented recurrence performs \(\max_{p\in B} p\) steps. Its modulus has exactly \(\sum_{p\in B}p\) bits because \(\prod_{p\in B}(1-2^{-p})>1/2\). One full state write per step therefore costs at least
\[
 \sum_B \left(\max_{p\in B} p\right)\sum_{p\in B}p
 \ \ge\ \sum_p p^2
\]
bits for the first answer. At 320 GB/s and 365 days per year this gives 4,447.48 years for singleton batches, 4,447.50 years for consecutive batches of 64 and 5,077.44 years for one full batch. This estimate covers writes alone, assuming a dense state in device memory at every step. Each state also needs space for the modulus and working buffers during the calculation. A faster approach would have to change how the first answer is computed.

Two other checks recovered the same type of information on small inputs. A [character sum](grid_query_character.md) requires exponentially many visits. [Overlapping parity queries](grid_query_transfer.md) also need the expensive first calculation. Neither method demonstrated a speedup.
