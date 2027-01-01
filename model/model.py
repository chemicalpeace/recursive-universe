"""
The Recursive Universe — branching-process model.

Assumptions
-----------
- Every universe (layer d) "attempts" to build a new universe N times.
- The probability that an attempt gives rise to a civilization that can itself
  build universes:
      p = P(T) * P(B) * P(E) * P(K)
  T: technological capability, B: consciousness (substrate independence),
  E: open-ended evolution, K: sufficient resources.
- The number of child universes is Poisson(m), m = N * p  (Galton–Watson process).
- Each layer has a fraction f of the resources of the layer above it (0 < f <= 1).
  When the resources R_d = f^d * R0 < R_min, that layer cannot build universes:
      D_max = floor( log(R0/R_min) / log(1/f) )
- The number of observers in a universe is proportional to its resources raised
  to the power alpha:
      w_d = f^(alpha*d)   (alpha=0: every universe equally populous,
                           alpha=1: proportional to resources)

Main result (expected-value measure)
------------------------------------
Let x = m * f^alpha. The fraction of random observers that are simulated (d>=1):
      P(sim) = 1 - 1 / sum_{d=0..D} x^d
When D is infinite and x<1,  P(sim) = x.
"""
import numpy as np


def p_layer(PT, PB, PE, PK):
    return PT * PB * PE * PK


def max_depth(f, R0_over_Rmin):
    if f >= 1:
        return np.inf
    return int(np.floor(np.log(R0_over_Rmin) / np.log(1 / f)))


def p_simulated(m, f, alpha, D):
    """Fraction of random observers located in a layer d>=1 (using expected numbers)."""
    x = m * f ** alpha
    if np.isinf(D):
        if x >= 1:
            return 1.0
        return x
    d = np.arange(D + 1)
    with np.errstate(over="ignore"):
        s = np.sum(x ** d)
    return 1 - 1 / s


def extinction_prob(m, iters=2000):
    """For a Poisson(m) Galton–Watson process, the probability that the lineage
    stays finite: the fixed point of q = exp(m(q-1))."""
    q = 0.0
    for _ in range(iters):
        q = np.exp(m * (q - 1))
    return q


def reach_prob(m, depth):
    """Probability that a chain starting from a single root universe reaches at
    least 'depth' layers."""
    q = 0.0  # P(Z_k = 0)
    for _ in range(depth):
        q = np.exp(m * (q - 1))
    return 1 - q


def expected_depth_of_observer(m, f, alpha, D):
    x = m * f ** alpha
    if np.isinf(D):
        if x >= 1:
            return np.inf
        return x / (1 - x)
    d = np.arange(D + 1)
    w = x ** d
    return float(np.sum(d * w) / np.sum(w))


def monte_carlo(m, f, alpha, D, trees=20000, cap=200000, seed=1):
    """Observer-weighted estimate of P(sim) by actually generating the trees."""
    rng = np.random.default_rng(seed)
    obs_base = 0.0
    obs_sim = 0.0
    for _ in range(trees):
        z = 1
        d = 0
        obs_base += 1.0
        while z > 0 and d < D:
            z = rng.poisson(m * z) if z < cap else int(m * z)
            d += 1
            obs_sim += z * f ** (alpha * d)
    return obs_sim / (obs_sim + obs_base)


def p_simulated_simplifying(x0, g, D=200):
    """If layers simplify: x_d = x0*g^d, W_d = x0^d * g^(d(d-1)/2).
    Returns: (sublayer fraction, most populous layer)."""
    W = [1.0]
    for d in range(1, D + 1):
        W.append(W[-1] * x0 * g ** (d - 1))
    S = sum(W)
    return 1 - 1 / S, int(np.argmax(W))


if __name__ == "__main__":
    # Example: every condition 0.1 -> p = 1e-4
    p = p_layer(0.1, 0.1, 0.1, 0.1)
    for N in [1e2, 1e4, 1e5, 1e6]:
        m = N * p
        D = max_depth(0.01, 1e20)
        print(f"N={N:.0e} m={m:.3g} D={D} P(sim)={p_simulated(m, 0.01, 0.0, D):.3f} "
              f"q={extinction_prob(m):.3f}")
    print("MC check (m=0.8, f=0.5, alpha=1, D=20):",
          round(monte_carlo(0.8, 0.5, 1, 20), 3),
          "analytic:", round(p_simulated(0.8, 0.5, 1, 20), 3))
