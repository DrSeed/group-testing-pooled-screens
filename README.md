# Group Testing for Pooled Screens

> At 0.1% prevalence, pooling in groups of 32 costs 6 tests per 100 samples. At 30% prevalence it saves you 1%. The arithmetic is from 1943 and takes a minute to redo for your assay.

## Demo Output

![Demo](figures/demo.png)

Produced by `demo.py`: cost curves with their minima, the optimal pool size across prevalences with the savings it buys, and what dilution does to the positives you find.

## Why This Exists

Pooling is the standard answer to "we cannot afford to test everything" — in diagnostics, in screening libraries, in environmental sampling. The saving is real and it is also bounded, strongly prevalence-dependent, and paid for in sensitivity. All three are computable before anyone touches a plate. This repo does the arithmetic, checks it against simulation, and then prices in the part that usually gets left out.

## How It Works

| Function | What it does |
|----------|--------------|
| `expected_tests_per_sample` | Dorfman two-stage cost: 1/k for the pool, plus k more whenever the pool reads positive |
| `optimal_pool_size` | Exhaustive search over pool sizes, with the 1/√p rule of thumb for comparison |
| `dilution_sensitivity` | Sensitivity declining with pool size — the part the formula omits |
| `simulate_screen` | Runs the actual two-stage procedure and counts tests, hits, misses and false alarms |

## Results

Analytic optimum against simulation (20,000 samples, 20 replicates each, perfect assay):

| Prevalence | Optimal pool | 1/√p | Predicted tests/sample | Simulated | Tests saved |
|------------|--------------|------|------------------------|-----------|-------------|
| 0.1% | 32 | 32 | 0.063 | 0.062 | 93.7% |
| 0.5% | 15 | 14 | 0.139 | 0.140 | 86.1% |
| 1%   | 11 | 10 | 0.196 | 0.195 | 80.4% |
| 2%   | 8  | 7  | 0.274 | 0.273 | 72.6% |
| 5%   | 5  | 4  | 0.426 | 0.424 | 57.4% |
| 10%  | 4  | 3  | 0.594 | 0.591 | 40.6% |
| 20%  | 3  | 2  | 0.821 | 0.822 | 17.9% |
| 30%  | 3  | 2  | 0.990 | 0.990 | 1.0%  |

Simulation matches theory to three decimals, which is the check that both are right. The rule of thumb is good at low prevalence and drifts off above 1%.

Above about 30% prevalence pooling stops being worth doing at all — the curve for 20% in the left panel is already above 1.0 for any pool larger than 10, meaning you would do *more* tests than just testing everyone.

Now dilution. At 1% prevalence, with a base sensitivity of 98% and sensitivity halving around a pool of 16:

| Pool size | Pool sensitivity | Tests per sample | Positives found |
|-----------|------------------|------------------|-----------------|
| 1  | 0.96 | 1.009 | 94.4% |
| 4  | 0.87 | 0.283 | 85.1% |
| 8  | 0.72 | 0.180 | 69.9% |
| 16 | 0.49 | 0.134 | 47.7% |
| 32 | 0.26 | 0.104 | 25.9% |
| 48 | 0.16 | 0.084 | 16.4% |

The optimal pool size with a perfect assay is 11. With this dilution curve, a pool of 11 would find roughly 60% of the positives. Going from a pool of 8 to a pool of 16 saves a further 4.6 tests per 100 samples and loses 22% of the positives — the kind of trade that looks fine in a budget and terrible in an outbreak.

## When NOT to Use This

- **High prevalence.** Above about 30%, test individually. The table says so exactly.
- **Assays with a hard limit of detection.** The smooth decline modelled here is optimistic; many assays fail abruptly past a dilution threshold. Measure your own curve.
- **When a missed positive is catastrophic.** Pooling trades sensitivity for throughput. If that trade is unacceptable, no pool size is right.
- **Correlated positives.** This assumes each sample is independently positive. Household or plate-level clustering changes the optimum — usually making pooling *better*, since positives land in the same pool.
- **Multi-stage or array designs.** Dorfman is the simplest scheme. Matrix pooling and adaptive designs do better; see the combinatorial group testing literature.

## The Uncomfortable Truth

The cost formula has no sensitivity term in it, so the optimal pool size people quote is always the one that would be right if dilution did not exist. It is also always larger than the one you should use. The formula optimises the quantity that is easy to measure — tests — and is silent about the quantity that matters, which is the positives you never heard about.

## Further Reading

- Dorfman R. "The detection of defective members of large populations." Annals of Mathematical Statistics (1943).
- Du D.-Z. & Hwang F. K. "Combinatorial Group Testing and Its Applications." World Scientific (2000).
- Hogan C. A., Sahoo M. K. & Pinsky B. A. "Sample pooling as a strategy to detect community transmission of SARS-CoV-2." JAMA (2020).
- Cleary B. et al. "Using viral load and epidemic dynamics to optimize pooled testing in resource-constrained settings." Science Translational Medicine (2021).
- Mutesa L. et al. "A pooled testing strategy for identifying SARS-CoV-2 at low prevalence." Nature (2021).
