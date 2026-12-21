"""Tests for the Table II parser and loader."""
import numpy as np
import pytest

from fewbody.paper_data import (build_table2, cutoff_consistency, load_table2,
                                parse_paren_uncertainty)


@pytest.mark.parametrize("text, expected", [
    ("21.0(20)", (21.0, 2.0)),
    ("-3.7(6)", (-3.7, 0.6)),
    ("-30(10)", (-30.0, 10.0)),
    ("6.8 (2)", (6.8, 0.2)),   # the paper prints this one with a space
])
def test_parser(text, expected):
    assert parse_paren_uncertainty(text) == pytest.approx(expected)


def test_parser_rejects_garbage():
    with pytest.raises(ValueError):
        parse_paren_uncertainty("21.0+-2")


def test_table_loads_21_rows_and_matches_raw():
    built = build_table2()
    df = load_table2()
    assert len(df) == 21
    np.testing.assert_allclose(df["a22_fm"], built["a22_fm"])


@pytest.mark.parametrize("lam, zeta, a22, a22_err, a31, a31_err", [
    (6, 2.1, 16.0, 1.0, -30.0, 10.0),
    (8, 4.0, 10.0, 0.5, -12.2, 3.0),
    (10, 6.2, 6.8, 0.2, -9.4, 0.9),
])
def test_spot_check_rows(lam, zeta, a22, a22_err, a31, a31_err):
    df = load_table2()
    row = df[(df["lambda_fm2"] == lam) & np.isclose(df["zeta1"], zeta)].iloc[0]
    assert (row["a22_fm"], row["a22_err_fm"], row["a31_fm"], row["a31_err_fm"]) == \
        pytest.approx((a22, a22_err, a31, a31_err))


def test_cutoff_consistency_groups_zeta_about_6():
    pairs, summary = cutoff_consistency(load_table2(), "a22")
    assert (pairs["zeta_group"] == 6.0).sum() == 3       # (6,8), (6,10), (8,10)
    assert 0.0 <= summary["frac_within_1sigma"] <= summary["frac_within_2sigma"] <= 1.0
