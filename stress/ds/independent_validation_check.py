"""Exact arithmetic checks for the locked independent comparison, no biological inputs."""

from fractions import Fraction
from itertools import product
from math import comb, prod


MARGIN = Fraction(1, 100)
ALPHA = Fraction(1, 80)


def exceeds_margin(differences):
    """Check only the bound. Eligibility, pairing and variation are separate gates."""
    if not differences or any(not -1 <= d <= 1 for d in differences):
        raise ValueError("Expected paired block differences in [-1, 1]")
    return ALPHA * prod(1 + d for d in differences) > (1 + MARGIN) ** len(differences)


def check():
    gains = [Fraction(i, 100) for i in (-4, -2, 2, 4)]
    pairs = list(product(gains, repeat=2))
    # For two distinct blocks the exact lower bootstrap quantile is the smaller gain.
    old = sum(a != b and min(a, b) > MARGIN for a, b in pairs)
    new = sum(exceeds_margin(pair) for pair in pairs)
    assert (old, new) == (2, 0)
    print(f"Two-block false wins: {old}/16 before, {new}/16 after")
    assert not exceeds_margin([1] * 6)
    assert exceeds_margin([1] * 6 + [Fraction(1, 2)])
    assert not exceeds_margin([Fraction(2, 100)] * 444)
    assert exceeds_margin([Fraction(2, 100)] * 445)

    # Exact null mean of 0.01, with support inside the sensitivity range.
    for low, high in [(-1, 1), (Fraction(-1, 10), Fraction(1, 2))]:
        p = (MARGIN - low) / (high - low)
        for n in (7, 16, 64):
            # Include constant draws to check the bound before the extra variation gate.
            risk = sum(comb(n, k) * p**k * (1 - p)**(n - k)
                       for k in range(n + 1) if exceeds_margin([high] * k + [low] * (n - k)))
            assert risk <= ALPHA
            print(f"Null support [{low}, {high}], n={n}, rejection probability {float(risk):.8g}")


if __name__ == "__main__":
    check()
