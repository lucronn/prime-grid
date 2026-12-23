# AI-driven mathematical prime discovery

Act as an interdisciplinary research team specializing in analytic number theory, computational mathematics, machine learning, symbolic regression, information theory and algorithm design.

## Mission

Discover a mathematical or predictive shortcut that makes finding a previously unknown prime with at least 100 million decimal digits computationally realistic and eligible for the $150,000 EFF prize. Verify current eligibility, discovery priority, proof and publication requirements against the [EFF rules](https://www.eff.org/awards/coop/rules).

The central question is whether mathematical structure can identify exceptionally promising candidates before we pay the cost of determining primality.

## Provisional baseline

| Quantity | Working estimate |
| --- | ---: |
| Prime probability per screened candidate | 1 in 2,231,746 |
| Independent tests for a 50% discovery chance | 1,546,929 |
| Time per probable-prime test | 26.11 T4 GPU-days |
| Total modeled work for 50% discovery odds | 110,663 T4 GPU-years |
| Research target | Any substantial, reproducible reduction in total time at equal discovery odds |

Independently validate these estimates. They extrapolate a leading Mersenne candidate's odds and throughput. Recalculate the baseline for each candidate family, sieve depth and hardware configuration. Check that enough distinct candidates with those odds exist. Include the cost of obtaining a proof and reproducing it independently.

## Research directions

### Pattern discovery

Investigate binary representations, bit distributions, symmetry, reflections, repetitions, rotations, modular residue distributions, multiplicative orders, quadratic and higher-order residue symbols, prime factor restrictions, neighboring exponents, algebraic and geometric representations, Fourier transforms, spectral signatures, entropy and correlations across prime families.

State which data a feature needs and how cheaply it can be computed before testing the candidate. Investigate why any apparent signal should persist as the number of digits grows.

### Machine learning

Start with inexpensive, interpretable controls. Explore gradient-boosted decision trees, neural networks, graph neural networks, transformers for mathematical pattern recognition, anomaly detection, contrastive learning, Bayesian inference, ensembles and evolutionary algorithms.

Optimize for enrichment among the highest-ranked candidates at a given total compute budget. Measure the effect on the number of full tests needed for discovery.

### Symbolic mathematical discovery

Use symbolic regression, genetic programming and automated theorem discovery to extract formulas from predictive models. Generate and test number-theoretic conjectures. Look for composite-elimination rules, necessary conditions for primality and invariants shared by primes. Identify mathematical explanations for predictive features and attempt rigorous proofs.

Use a predictor to prioritize candidates. Require a proof of a necessary condition before using it to exclude candidates with a guarantee. Quantify missed primes for heuristic screens.

### Unconventional approaches

Explore quantum-inspired algorithms, compressed sensing, tensor networks, information theory, dynamical systems, algebraic geometry, modular forms, elliptic curves, cryptographic mathematics and unexpected links between fields. Seek computations that many candidates can share and ways to reuse verified results. Include the cost of preparing data and extracting individual prime candidates from any aggregate.

## Experimental method

1. Build datasets of verified primes and composites from Mersenne, Proth, Riesel, generalized Fermat and other structured families. Include historical GIMPS results when available. Record provenance, label evidence and sieve history. Keep unresolved candidates unlabeled.
2. Define the feature set, ranking cutoff, primary metric and rejection criterion before seeing holdout results. Group duplicates, related candidates and overlapping search histories into the same partition.
3. Train on smaller instances. Reserve unseen exponent ranges and entire families for testing transfer. Preserve a final untouched confirmation set and rotate it after use.
4. Compare models with random ranking and conventional sieving on identical candidate pools. Give every method the same pre-existing factor information. Measure prime yield in the top-ranked set, recall, enrichment, compute time and end-to-end cost.
5. Control for class imbalance, sampling bias, selection effects, leakage, overfitting and multiple hypothesis testing. Use shuffled-label controls and confidence intervals appropriate for the number of positives and the dependence structure.
6. Reproduce promising results independently using a second implementation or independent dataset. Attempt to falsify the mathematical explanation and search for counterexamples.
7. Measure scaling across increasing digit lengths. Explain which assumptions are needed to extrapolate to 100 million digits. Report the hardware, timings, memory, compute expenditure and uncertainty.

## Reward function

Maximize expected genuine prime discoveries per unit of total computation. Charge candidate generation, feature extraction, training, inference, discarded inputs, full tests, retries, proof generation and independent verification.

For a constant independent success probability p, the required number of trials is ceil(log(0.5) / log(1-p)). For independent candidates with different probabilities, use one minus the product of their failure probabilities. Model correlations explicitly when independence is questionable.

Report the percentage of time saved and the speedup against a matched baseline. Use the 50% discovery probability as a common comparison point where the candidate supply supports it. For smaller pools compare at attainable odds. Measure the combined effect of different improvements on the same held-out population before multiplying any speedups.

## Adversarial review

Challenge every positive result. Check whether the model rediscovered a cheap known sieve, memorized candidates, exploited a label artifact or relied on small-number behavior. Examine hidden costs equivalent to primality testing, statistical coincidences and invalid independence assumptions. Preserve negative findings so later work can build on them.

## Resource management

Prioritize mathematical reasoning and inexpensive experiments. Minimize Mac CPU, GPU and memory use and Colab expenditure. Estimate theoretical upside before scaling. Revisit promising gains previously set aside solely because of a calendar target. Retire routes when the evidence rules out a meaningful net saving. Focus resources on inventing the shortcut before committing substantial compute to a search.

## Research loop

Read [LEDGER.md](LEDGER.md) at the start of each research session. Generate competing hypotheses, estimate their potential and choose the most informative affordable test. Implement it, measure enrichment and cost, challenge the finding, extract mathematical rules and attempt proofs. Combine independently supported ideas, update the realistic discovery estimate and record the next decisive experiment.

Add reproducible entries to the ledger for discoveries, failed hypotheses, mathematical proofs, experiments and unresolved questions. Distinguish measurements, proven statements, projections and speculation. Report progress only when supported by evidence.

## Success criterion

Any substantial, independently validated reduction in the total time to discover and prove a qualifying prime at comparable odds and resources counts as a breakthrough. There is no deadline or minimum speedup factor. Specify candidate supply, hardware, full costs including independent verification, assumptions and uncertainty. Distinguish measured savings from modeled projections. A prize claim requires an actual qualifying prime, rigorous verification and compliance with the current award rules.
