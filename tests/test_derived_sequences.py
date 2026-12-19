"""Section 1.2-1.3 of the paper: Fibonacci numbers, palindromic compositions, derived profiles
(duplication, lacunary form, interleaving, complementary difference) and the Fibonacci profiles
(2.43) observed in the block models, checked against data/counts (n <= 16)."""
import os
import re

import sympy as sp

DATA = os.path.join(os.path.dirname(__file__), "..", "data", "counts")
x = sp.symbols("x")
F = [0, 1]
for _ in range(60):
    F.append(F[-1] + F[-2])


def coeffs(f, N):
    s = sp.series(f, x, 0, N).removeO()
    return [int(s.coeff(x, k)) for k in range(N)]


def load(name):
    out = {}
    for line in open(os.path.join(DATA, name)):
        kv = dict(re.findall(r"(\w+)=([\d.]+)", line))
        out[int(kv["n"])] = {k: float(v) for k, v in kv.items()}
    return out


def palindromic(n):
    def comps(k):
        if k == 0:
            yield ()
        for part in (1, 2):
            if part <= k:
                for c in comps(k - part):
                    yield (part,) + c
    return sum(1 for c in comps(n) if c == c[::-1])


def test_fibonacci_gf_and_binet():
    assert coeffs(x / (1 - x - x**2), 30) == F[:30]
    phi, psi = (1 + sp.sqrt(5)) / 2, (1 - sp.sqrt(5)) / 2
    assert all(sp.simplify((phi**k - psi**k) / sp.sqrt(5)) == F[k] for k in range(20))


def test_palindromic_compositions():
    pal = [palindromic(n) for n in range(18)]
    assert pal == [F[n // 2 + 2] if n % 2 == 0 else F[n // 2 + 1] for n in range(18)]
    assert coeffs((1 + x + x**2) / (1 - x**2 - x**4), 18) == pal


def test_derived_gf_lemma():
    a = [3, 1, 4, 1, 5, 9, 2, 6]
    b = [2, 7, 1, 8, 2, 8, 1, 8]
    A = sum(c * x**k for k, c in enumerate(a))
    B = sum(c * x**k for k, c in enumerate(b))
    inter = [v for pair in zip(a, b) for v in pair]
    assert coeffs(A.subs(x, x**2) + x * B.subs(x, x**2), 16) == inter
    assert coeffs((1 + x) * A.subs(x, x**2), 16) == [a[n // 2] for n in range(16)]
    assert coeffs(A.subs(x, x**2), 16) == [a[n // 2] if n % 2 == 0 else 0 for n in range(16)]
    assert coeffs(A / (1 - x), 8) == [sum(a[: k + 1]) for k in range(8)]


def test_fibonacci_families_and_self_dual_interleaving():
    for name in ("A_a.txt", "A_e.txt"):
        d = load(name)
        assert all(d[n]["total"] == F[n + 1] for n in range(3, 17))
        assert all(d[n]["selfdual"] == (F[n // 2 + 2] if n % 2 == 0 else F[n // 2 + 1]) for n in range(3, 17))


def test_block_fibonacci_profiles_eq_2_43():
    b, f, g = load("A_b.txt"), load("A_f.txt"), load("A_g.txt")
    assert all(b[n]["selfdual"] == 2 * F[(n - 1) // 2 - 1] for n in range(5, 17, 2))
    for d in (f, g):
        assert all(d[n]["selfdual_conn"] == 2 * F[n // 2] for n in range(4, 17, 2))
        assert all(d[n]["selfdual_conn"] == 2 * F[(n - 1) // 2 - 1] for n in range(5, 17, 2))
    assert [int(b[n]["selfdual"]) for n in range(4, 17, 2)] == [4, 8, 16, 36, 80, 192, 496]


def test_schroder_duplication_and_lacunary_profiles():
    R = sp.sqrt(1 - 6 * x + x**2)
    S = coeffs((1 - x - R) / (2 * x), 20)
    gen, bd = load("A_general.txt"), load("A_boundary_conn.txt")
    assert all(gen[n]["selfdual"] == S[n // 2] for n in gen if n >= 3)                 # duplication
    assert all(bd[n]["selfdual_conn"] == (0 if n % 2 else S[n // 2 - 1]) for n in bd if n >= 3)  # lacunary
