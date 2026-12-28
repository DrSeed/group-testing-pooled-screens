"""Group testing: how many assays you really need, and what pooling costs.

Dorfman's 1943 idea: test samples in pools; a negative pool clears everyone in
it at once, a positive pool gets retested individually. At low prevalence the
saving is enormous. At high prevalence it is negative. The crossover is
computable, and so is the sensitivity you lose to dilution.
"""
import numpy as np


def expected_tests_per_sample(pool_size, prevalence, sensitivity=1.0,
                              specificity=1.0):
    """Dorfman two-stage testing, analytically.

    A pool of k costs 1 test. It is retested (k more) if it reads positive,
    which happens if it truly contains a positive and the assay catches it, or
    if it is clean and the assay misfires.
    """
    k, p = pool_size, prevalence
    if k == 1:
        return 1.0
    p_has_positive = 1 - (1 - p) ** k
    p_pool_positive = (p_has_positive * sensitivity
                       + (1 - p_has_positive) * (1 - specificity))
    return 1 / k + p_pool_positive


def optimal_pool_size(prevalence, max_size=64, **kwargs):
    """Search for the pool size with the lowest expected cost. The classic
    rule of thumb is about 1/sqrt(prevalence)."""
    sizes = np.arange(1, max_size + 1)
    costs = np.array([expected_tests_per_sample(int(k), prevalence, **kwargs)
                      for k in sizes])
    best = int(sizes[costs.argmin()])
    return best, float(costs.min())


def dilution_sensitivity(pool_size, base=0.98, half_pool=16.0):
    """Sensitivity falls as a sample is diluted into a larger pool.

    Modelled as a smooth decline with pool size, reaching half the base
    sensitivity at `half_pool`. Real assays differ; the point is the shape.
    """
    return base / (1 + (pool_size / half_pool) ** 1.5)


def simulate_screen(rng, n_samples, prevalence, pool_size, sensitivity=1.0,
                    specificity=1.0, dilute=False):
    """Run a two-stage screen and count what actually happened."""
    truth = rng.random(n_samples) < prevalence
    pool_sens = dilution_sensitivity(pool_size) if dilute else sensitivity
    order = np.arange(n_samples)
    tests = 0
    called = np.zeros(n_samples, dtype=bool)
    for start in range(0, n_samples, pool_size):
        idx = order[start:start + pool_size]
        tests += 1
        has_positive = truth[idx].any()
        pool_reads_positive = (rng.random() < pool_sens if has_positive
                               else rng.random() > specificity)
        if not pool_reads_positive:
            continue
        tests += len(idx)
        for i in idx:
            if truth[i]:
                called[i] = rng.random() < sensitivity
            else:
                called[i] = rng.random() > specificity
    return dict(tests=tests, tests_per_sample=tests / n_samples,
                true_positives=int((called & truth).sum()),
                false_positives=int((called & ~truth).sum()),
                missed=int((~called & truth).sum()),
                n_positive=int(truth.sum()))
