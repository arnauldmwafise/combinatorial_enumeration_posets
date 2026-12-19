"""Closed forms and generating functions of the paper, evaluated with exact integers.

No computer algebra is needed: every series is computed from its defining algebraic
equation by integer recurrences or power-series arithmetic.  ``counts(rule, N)``
returns, for every n <= N, the dictionary of proved (or, where marked, conjectured)
values used in Tables 2-6 of the paper.
"""
from __future__ import annotations

from typing import Dict, List


def large_schroeder(N: int) -> List[int]:
    """r_0, ..., r_N  (OEIS A006318): (n+1) r_n = 3(2n-1) r_{n-1} - (n-2) r_{n-2}."""
    r = [1, 2]
    for n in range(2, N + 1):
        r.append((3 * (2 * n - 1) * r[n - 1] - (n - 2) * r[n - 2]) // (n + 1))
    return r[: N + 1]


def little_schroeder(N: int) -> List[int]:
    """s_0, ..., s_N with s_0 = 0, s_1 = 1 (OEIS A001003): s_n = r_{n-1}/2 for n >= 2."""
    r = large_schroeder(max(N, 1))
    return [0, 1] + [r[n - 1] // 2 for n in range(2, N + 1)]


def fibonacci(N: int) -> List[int]:
    f = [0, 1]
    while len(f) <= N + 2:
        f.append(f[-1] + f[-2])
    return f


# ----------------------------------------------------------- series helpers
def series_mul(a: List[int], b: List[int], N: int) -> List[int]:
    c = [0] * (N + 1)
    for i, x in enumerate(a[: N + 1]):
        if x:
            for j, y in enumerate(b[: N + 1 - i]):
                c[i + j] += x * y
    return c


def series_inv(a: List[int], N: int) -> List[int]:
    """1/a for a power series with a[0] = +-1 (integer coefficients)."""
    assert a[0] in (1, -1)
    inv = [0] * (N + 1)
    inv[0] = a[0]
    for n in range(1, N + 1):
        s = sum(a[k] * inv[n - k] for k in range(1, min(n, len(a) - 1) + 1))
        inv[n] = -s * a[0]
    return inv


def F_series(N: int) -> List[int]:
    """F(x) = sum_{n>=1} r_{n-1} x^n."""
    r = large_schroeder(N)
    return [0] + [r[n - 1] for n in range(1, N + 1)]


# --------------------------------------------------------------- families
def general_counts(N: int) -> Dict[int, Dict[str, int]]:
    """Theorems 5.3, 5.6 and Proposition 5.7 (proved)."""
    r, s = large_schroeder(N), little_schroeder(N + 2)
    out = {}
    for n in range(2, N + 1):
        out[n] = {"total": r[n - 1], "connected": s[n], "selfdual": r[n // 2],
                  "selfdual_conn": s[n // 2 + 1]}
        if n >= 3:
            out[n]["semi_left"] = out[n]["semi_right"] = sum(s[m] - s[m // 2 + 1] for m in range(2, n))
            out[n]["double"] = s[n - 2] - s[n // 2] if n >= 4 else 0
    return out


def min_counts(N: int) -> Dict[int, Dict[str, int]]:
    """Theorem 6.2 (proved) and Conjecture 6.4 (selfdual_conn, marked)."""
    r, s = large_schroeder(N), little_schroeder(N)
    out = {}
    for n in range(2, N + 1):
        sc = 2 ** ((n - 1) // 2) - 1 if n % 2 else 3 * 2 ** (n // 2 - 1) - 2
        out[n] = {"total": r[n - 1], "connected": s[n], "selfdual_conn [conjectural]": sc}
    return out


def boundary_counts(N: int) -> Dict[int, Dict[str, int]]:
    """Theorem 7.8 and Proposition 7.10 (proved); even symmetric values: Conjecture 7.11."""
    F = F_series(N)
    c = [0] + [0] + [F[n - 1] for n in range(2, N + 1)]          # C(x) = x F(x)
    one_minus = [1] + [-(1 if n == 1 else 0) - c[n] for n in range(1, N + 1)]
    tot = series_inv(one_minus, N)                                  # 1/(1-x-C)
    r = large_schroeder(N)
    out = {}
    for n in range(2, N + 1):
        d = {"total": tot[n], "connected": r[n - 2]}
        if n % 2:
            d["selfdual"] = tot[(n - 1) // 2] if n >= 5 else 1
            d["selfdual_conn"] = 0
        else:
            d["selfdual_conn [conjectural]"] = r[n // 2 - 1]
        out[n] = d
    return out


def fibonacci_counts(N: int) -> Dict[int, Dict[str, int]]:
    """Theorem 8.1 for rules (a) and (e)."""
    f = fibonacci(N + 2)
    out = {}
    for n in range(2, N + 1):
        m = n // 2
        out[n] = {"total": f[n + 1], "selfdual": f[m + 2] if n % 2 == 0 else f[m + 1]}
    return out


def right_growth_general(N: int) -> Dict[int, int]:
    """Theorem 3.3: 2x^2(1-x)/(1-4x+2x^2)."""
    h = {2: 2, 3: 6}
    for n in range(4, N + 1):
        h[n] = 4 * h[n - 1] - 2 * h[n - 2]
    return {n: h[n] for n in range(2, N + 1)}


def counts(rule: str, N: int) -> Dict[int, Dict[str, int]]:
    if rule == "general":
        return general_counts(N)
    if rule in ("min", "max"):
        return min_counts(N)
    if rule == "boundary":
        return boundary_counts(N)
    if rule in ("a", "e"):
        return fibonacci_counts(N)
    raise ValueError(f"no closed form is known for rule {rule!r} (see Problem 8.4)")
