"""Deterministic examples and varied bounded, tiny random LP--LP instances."""

import numpy as np

from .model import BilevelProblem


def hand_example():
    """y(x)=max(x,1-x), x in [0,1]; optimistic optimum is (1/2,1/2)."""
    return BilevelProblem(
        A=np.array([[-1.0], [1.0], [0.0], [0.0]]),
        B=np.array([[1.0], [1.0], [1.0], [-1.0]]),
        b=np.array([0.0, 1.0, 0.0, -2.0]), d=np.array([1.0]),
        x_lower=np.array([0.0]), x_upper=np.array([1.0]),
        C=np.zeros((0, 2)), h=np.zeros(0), c=np.array([0.0, 1.0]),
        name="tent_follower")


def random_instance(seed, n_x=2, n_y=2, n_extra=3, n_upper=2):
    """Generate a reproducible bounded instance with a known feasible anchor.

    x lies in [-1,1], all y bounds are encoded rows.  A fixed interior
    follower-feasible anchor guarantees relatively complete recourse.
    Leader rows are constructed around an actual follower optimum at x=0,
    guaranteeing a nonempty optimistic bilevel set.  Objectives and mixed
    follower-row signs vary with the seed; no cut family is built in.
    """
    if min(n_x, n_y) < 1 or min(n_extra, n_upper) < 0:
        raise ValueError("invalid dimensions")
    rng = np.random.default_rng(seed)
    y_upper = rng.uniform(2.0, 4.0, n_y)
    extra_A = rng.uniform(-0.8, 0.8, (n_extra, n_x))
    extra_B = rng.uniform(-0.7, 2.0, (n_extra, n_y))
    anchor_y = 0.6 * y_upper
    extra_b = extra_B @ anchor_y - np.sum(np.abs(extra_A), axis=1) - rng.uniform(0.05, 0.4, n_extra)
    A = np.vstack((np.zeros((2 * n_y, n_x)), extra_A))
    B = np.vstack((np.eye(n_y), -np.eye(n_y), extra_B))
    b = np.concatenate((np.zeros(n_y), -y_upper, extra_b))
    d = rng.uniform(0.3, 2.0, n_y)
    if seed % 3 == 1:
        d *= rng.choice([-1.0, 1.0], n_y)
    c = rng.uniform(-1.5, 1.5, n_x + n_y)
    temporary = BilevelProblem(A, B, b, d, -np.ones(n_x), np.ones(n_x),
                               np.zeros((0, n_x + n_y)), np.zeros(0), c)
    follower = temporary.follower(np.zeros(n_x))
    if not follower.success:
        raise RuntimeError("generator failed its feasible anchor construction")
    C = rng.uniform(-1.0, 1.0, (n_upper, n_x + n_y))
    z_anchor = np.concatenate((np.zeros(n_x), follower.x))
    h = C @ z_anchor + rng.uniform(0.1, 0.8, n_upper)
    return BilevelProblem(A, B, b, d, -np.ones(n_x), np.ones(n_x), C, h, c,
                           name=f"random_s{seed}_x{n_x}_y{n_y}")


def small_instances(seeds=range(12)):
    """Return the hand example and seeded instances with 1--3 x/y variables."""
    return [hand_example()] + [
        random_instance(seed, n_x=1 + seed % 3, n_y=1 + (seed // 3) % 3,
                        n_extra=2 + seed % 4, n_upper=seed % 3)
        for seed in seeds
    ]
