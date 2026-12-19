"""Counts: Python enumeration vs. closed forms vs. C programs vs. logged data."""
import os
import re
import shutil
import subprocess

import pytest

from posetmatrices import left_growth
from posetmatrices.formulas import (boundary_counts, fibonacci_counts, general_counts, large_schroeder,
                                    little_schroeder, min_counts)
from posetmatrices.statistics import summarize

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = 9


def test_schroeder_numbers():
    assert large_schroeder(8) == [1, 2, 6, 22, 90, 394, 1806, 8558, 41586]
    assert little_schroeder(8)[1:] == [1, 1, 3, 11, 45, 197, 903, 4279]


@pytest.mark.parametrize("rule,formula", [("general", general_counts), ("min", min_counts),
                                          ("max", min_counts), ("boundary", boundary_counts),
                                          ("a", fibonacci_counts), ("e", fibonacci_counts)])
def test_enumeration_matches_formulas(rule, formula):
    fam = left_growth(rule, N)
    F = formula(N)
    keys = ("total", "connected", "selfdual", "selfdual_conn", "semi_left", "semi_right", "double")
    for n in range(2, N + 1):
        s = summarize(fam[n], keys)
        for k, v in F[n].items():
            kk = k.split(" ")[0]
            assert s[kk] == v, (rule, n, k)


def test_block_constant_table_8():
    expected_total = {"b": [2, 3, 6, 16, 40, 112, 314, 900], "c": [2, 4, 10, 28, 80, 244, 774, 2524]}
    expected_conn = {"c": [1, 2, 6, 18, 54, 168, 540, 1778], "f": [1, 2, 4, 10, 26, 76, 234, 746]}
    for r, seq in expected_total.items():
        fam = left_growth(r, 9)
        assert [len(fam[n]) for n in range(2, 10)] == seq
    for r, seq in expected_conn.items():
        fam = left_growth(r, 9)
        assert [summarize(fam[n], ("connected",))["connected"] for n in range(2, 10)] == seq
    for r1, r2 in (("c", "d"), ("f", "g"), ("c", "f")):
        assert [len(left_growth(r1, 8)[n]) for n in range(2, 9)] == [len(left_growth(r2, 8)[n]) for n in range(2, 9)]


def _parse(text):
    out = {}
    for line in text.splitlines():
        m = re.match(r"n=(\d+)\s+(.*)", line)
        if m:
            out[int(m.group(1))] = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", m.group(2))}
    return out


@pytest.mark.skipif(not os.path.exists(os.path.join(ROOT, "build", "pmgen")), reason="run `make` first")
@pytest.mark.parametrize("rule", ["general", "min", "boundary", "a", "b", "c", "d", "e", "f", "g"])
def test_c_generator_agrees_with_python(rule):
    out = subprocess.run([os.path.join(ROOT, "build", "pmgen"), rule, "agg", "9", "0", "1"],
                         capture_output=True, text=True, check=True).stdout
    data = _parse(out)
    fam = left_growth(rule, 9)
    for n in range(3, 10):
        s = summarize(fam[n])
        assert all(data[n][k] == s[k] for k in s), (rule, n)


@pytest.mark.skipif(not os.path.exists(os.path.join(ROOT, "build", "pmrs")), reason="run `make` first")
@pytest.mark.parametrize("rule", ["general", "min", "max"])
def test_c_reverse_search_agrees_with_hashing(rule):
    a = _parse(subprocess.run([os.path.join(ROOT, "build", "pmgen"), rule, "agg", "11"],
                              capture_output=True, text=True, check=True).stdout)
    b = _parse(subprocess.run([os.path.join(ROOT, "build", "pmrs"), rule, "11"],
                              capture_output=True, text=True, check=True).stdout)
    for n in range(3, 12):
        for k in ("total", "connected", "selfdual", "selfdual_conn"):
            assert a[n][k] == b[n][k]


def test_logged_data_matches_formulas():
    d = os.path.join(ROOT, "data", "counts")
    G = general_counts(16)
    B = boundary_counts(16)
    for fname, F in (("A_general.txt", G), ("B_general15.txt", G), ("A_boundary.txt", B)):
        data = _parse(open(os.path.join(d, fname)).read())
        for n, row in data.items():
            for k, v in F[n].items():
                if k in row:
                    assert row[k] == v, (fname, n, k)
