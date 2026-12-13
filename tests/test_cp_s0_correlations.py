"""The CP/S0 audit must use the unsigned, three-pillar comparator."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_cp_s0_correlations import cp_s0_rho  # noqa: E402


def test_cp_vs_s0_spearman_uses_mhc_ec_sc():
    pillars=pd.DataFrame({'MHC':[4.,3.,2.,1.],'CP':[1.,2.,3.,4.],
                          'EC':[.1,.1,.1,.1],'SC':[.2,.2,.2,.2]})
    assert cp_s0_rho(pillars)==pytest.approx(-1.)
    assert cp_s0_rho(pillars.assign(CP=[1.,1.,2.,2.])) < 0
    with pytest.raises(ValueError,match='Expected matched'):
        cp_s0_rho(pillars.drop(columns=['EC']))
    with pytest.raises(ValueError,match='Pillars must be finite'):
        cp_s0_rho(pillars.assign(CP=[1.,2.,np.nan,4.]))
