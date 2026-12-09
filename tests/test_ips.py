import numpy as np
import pandas as pd
import pytest
from melanoma_ips.ips import (
    CP_WEIGHTS, architecture_scores, cp_gene_contributions,
    perturb_gene, within_sample_zscores,
)


def test_within_sample_zscores_use_sample_sd():
    expr = pd.DataFrame({"p1": [1., 2., 3.], "p2": [2., 4., 6.]}, index=["a", "b", "c"])
    z = within_sample_zscores(expr)
    np.testing.assert_allclose(z["p1"], [-1, 0, 1])
    np.testing.assert_allclose(z["p2"], [-1, 0, 1])


def test_standardization_refuses_constant_or_incomplete():
    with pytest.raises(ValueError):
        within_sample_zscores(pd.DataFrame({"p1": [1., 1.]}))
    with pytest.raises(ValueError):
        within_sample_zscores(pd.DataFrame({"p1": [1., np.nan]}))


def test_cp_weights_and_denominator():
    assert len(CP_WEIGHTS) == 10
    assert sum(weight == -1 for weight in CP_WEIGHTS.values()) == 8
    assert sum(weight == 1 for weight in CP_WEIGHTS.values()) == 2
    z = pd.DataFrame({"p1": [1.] * 10}, index=list(CP_WEIGHTS))
    c = cp_gene_contributions(z)
    assert c["p1"].sum() == pytest.approx(-0.6)
    assert c.loc["CD27", "p1"] == pytest.approx(0.1)
    with pytest.raises(ValueError):
        cp_gene_contributions(z.drop("IDO1"))


def test_architectures_and_perturbations():
    x = pd.DataFrame({"MHC": [1.], "CP": [-0.6], "EC": [0.5], "SC": [-0.2]}, index=["p1"])
    s = architecture_scores(x)
    assert s.loc["p1", "Splus"] == pytest.approx(0.7)
    assert s.loc["p1", "S0"] == pytest.approx(1.3)
    assert s.loc["p1", "Sminus"] == pytest.approx(1.9)
    p = perturb_gene(s["Splus"], s["S0"], pd.Series({"p1": -0.1}))
    assert p.loc["p1", "ablation"] == pytest.approx(0.8)
    assert p.loc["p1", "reversal"] == pytest.approx(0.9)
    assert p.loc["p1", "add_reversed_to_S0"] == pytest.approx(1.4)


def test_mismatched_indices_rejected():
    a = pd.Series([1.], index=["a"])
    b = pd.Series([0.], index=["b"])
    with pytest.raises(ValueError):
        perturb_gene(a, a, b)
