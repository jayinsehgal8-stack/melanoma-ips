import numpy as np
import pandas as pd
import pytest

from melanoma_ips.ips import score_pillars, within_sample_zscores


def definitions(rows):
    return pd.DataFrame(rows, columns=["GENE", "NAME", "CLASS", "WEIGHT"])


def test_score_pillars_matches_sample_standardized_feature_formula_and_alias():
    expression = pd.DataFrame(
        {"s1": [1.0, 2.0, 4.0, 8.0], "s2": [8.0, 4.0, 2.0, 1.0]},
        index=["mhc_gene", "alias_current", "ec_gene", "sc_gene"],
    )
    genes = definitions([
        ("mhc_gene", "mhc_feature", "MHC", 1),
        ("alias_old", "cp_feature", "CP", -1),
        ("ec_gene", "ec_feature", "EC", 1),
        ("sc_gene", "sc_feature", "SC", -1),
    ])
    pillars = score_pillars(expression, genes, aliases={"alias_old": "alias_current"})
    z = within_sample_zscores(expression)
    np.testing.assert_allclose(pillars["MHC"], z.loc["mhc_gene"])
    np.testing.assert_allclose(pillars["CP"], -z.loc["alias_current"])
    np.testing.assert_allclose(pillars["EC"], z.loc["ec_gene"])
    np.testing.assert_allclose(pillars["SC"], -z.loc["sc_gene"])


def test_missing_gene_is_omitted_within_feature_but_empty_feature_propagates():
    expression = pd.DataFrame({"s1": [1.0, 2.0, 4.0, 8.0], "s2": [2.0, 4.0, 8.0, 16.0]},
                              index=["mhc", "cp", "ec_present", "sc"])
    genes = definitions([
        ("mhc", "mhc_feature", "MHC", 1),
        ("cp", "cp_feature", "CP", -1),
        ("ec_present", "ec_feature", "EC", 1),
        ("ec_absent", "ec_feature", "EC", 1),
        ("sc_absent", "sc_feature", "SC", -1),
    ])
    pillars = score_pillars(expression, genes)
    z = within_sample_zscores(expression)
    np.testing.assert_allclose(pillars["EC"], z.loc["ec_present"])
    assert pillars["SC"].isna().all()


def test_score_pillars_rejects_inconsistent_feature_class():
    expression = pd.DataFrame({"s1": [1.0, 2.0, 3.0, 4.0]},
                              index=["a", "b", "c", "d"])
    genes = definitions([
        ("a", "shared", "MHC", 1),
        ("b", "shared", "CP", 1),
        ("c", "ec", "EC", 1),
        ("d", "sc", "SC", 1),
    ])
    with pytest.raises(ValueError):
        score_pillars(expression, genes)
