"""Loading and analysing the paper's Table II (dimer-dimer and trimer-atom scattering lengths).

Source: Mondal, Goswami, Raha, Kirscher, arXiv:2411.00386, Table II (p. 4).
The raw file ``data/table2_raw.csv`` keeps the paper's notation, e.g. ``21.0(20)``.
All numbers and uncertainties are produced from those strings by code in this module.
"""

from __future__ import annotations

import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd

# Folder that holds the data files, found relative to this file (no absolute paths).
DATA_DIR = Path(__file__).resolve().parents[2] / "data"
RAW_TABLE2 = DATA_DIR / "table2_raw.csv"
TABLE2 = DATA_DIR / "table2_scattering_lengths.csv"

_PAREN = re.compile(r"^\s*([+-]?\d+(?:\.(\d+))?)\s*\(\s*(\d+)\s*\)\s*$")


def parse_paren_uncertainty(text: str) -> tuple[float, float]:
    """Convert the compact notation ``value(uncertainty)`` into two floats.

    The digits in parentheses are the uncertainty in the *last digits* of the value:
    ``"21.0(20)"`` -> (21.0, 2.0), ``"-3.7(6)"`` -> (-3.7, 0.6), ``"-30(10)"`` -> (-30.0, 10.0).

    Parameters
    ----------
    text : the string from the paper, e.g. ``"21.0(20)"`` (spaces are tolerated).

    Returns
    -------
    (value, uncertainty) as floats.
    """
    match = _PAREN.match(text)
    if match is None:
        raise ValueError(f"Not in 'value(uncertainty)' form: {text!r}")
    value_str, decimals, err_digits = match.groups()
    n_decimals = len(decimals) if decimals else 0
    uncertainty = int(err_digits) * 10.0 ** (-n_decimals)
    return float(value_str), round(uncertainty, n_decimals)


def build_table2(raw_path: Path = RAW_TABLE2, out_path: Path = TABLE2) -> pd.DataFrame:
    """Read the raw transcription, parse every entry, and write the numeric CSV.

    Output columns: ``lambda_fm2, zeta1, a22_fm, a22_err_fm, a31_fm, a31_err_fm,
    a22_raw, a31_raw``.
    """
    raw = pd.read_csv(raw_path, dtype={"a22_raw": str, "a31_raw": str})
    df = raw[["lambda_fm2", "zeta1"]].copy()
    for name in ("a22", "a31"):
        parsed = raw[f"{name}_raw"].map(parse_paren_uncertainty)
        df[f"{name}_fm"] = [value for value, _ in parsed]
        df[f"{name}_err_fm"] = [err for _, err in parsed]
    df["a22_raw"] = raw["a22_raw"]
    df["a31_raw"] = raw["a31_raw"]
    df.to_csv(out_path, index=False)
    return df


def load_table2(path: Path = TABLE2) -> pd.DataFrame:
    """Load the numeric Table II as a DataFrame (one row per (lambda, zeta1) pair)."""
    return pd.read_csv(path, dtype={"a22_raw": str, "a31_raw": str})


def zeta_group(zeta1: float) -> float:
    """Label used to compare the same zeta1 across cutoffs.

    zeta1 is rounded to one decimal. The paper lists 6.0, 6.1 and 6.2 for
    lambda = 6, 8, 10 (the 3-body force cannot be tuned to exactly the same value);
    we treat these three as one group "about 6".
    """
    if abs(zeta1 - 6.0) <= 0.25:
        return 6.0
    return round(float(zeta1), 1)


def cutoff_consistency(df: pd.DataFrame, column: str) -> tuple[pd.DataFrame, dict[str, float]]:
    """Compare every pair of cutoffs that share a zeta1 group.

    For each pair, z = |x1 - x2| / sqrt(s1^2 + s2^2) measures the difference in units
    of the combined uncertainty. z < 1 or z < 2 means the two cutoffs agree within
    1 or 2 standard deviations.

    Parameters
    ----------
    df : Table II as returned by :func:`load_table2`.
    column : ``"a22"`` or ``"a31"``.

    Returns
    -------
    pairs : one row per compared pair (zeta group, the two lambdas, both values, z).
    summary : number of pairs and the fractions with z < 1 and z < 2.
    """
    value, err = f"{column}_fm", f"{column}_err_fm"
    work = df.assign(zeta_group=df["zeta1"].map(zeta_group))
    rows = []
    for group, sub in work.groupby("zeta_group"):
        for (_, r1), (_, r2) in itertools.combinations(sub.iterrows(), 2):
            z = abs(r1[value] - r2[value]) / np.hypot(r1[err], r2[err])
            rows.append({"zeta_group": group, "lambda_1": r1["lambda_fm2"],
                         "lambda_2": r2["lambda_fm2"], "x_1": r1[value],
                         "x_2": r2[value], "z": z})
    pairs = pd.DataFrame(rows)
    summary = {"n_pairs": len(pairs),
               "frac_within_1sigma": float((pairs["z"] < 1).mean()),
               "frac_within_2sigma": float((pairs["z"] < 2).mean())}
    return pairs, summary
