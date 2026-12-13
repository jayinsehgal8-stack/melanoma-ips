import numpy as np
import pandas as pd
import pytest

from melanoma_ips.ips import ips_display_score, validate_reference_definition


def reference_shaped_fixture():
    mhc = ['HLA-DPA1', 'HLA-DPB1'] + [f'MHC_{i}' for i in range(8)]
    cp = ['PDCD1', 'CTLA4', 'LAG3', 'TIGIT', 'HAVCR2', 'CD274',
          'PDCD1LG2', 'CD27', 'ICOS', 'IDO1']
    ec = ['HLA-DPA1', 'HLA-DPB1'] + [f'EC_{i}' for i in range(100)]
    sc = [f'SC_{i}' for i in range(40)]
    rows = [(x, x, 'MHC', 1) for x in mhc]
    rows += [(x, x, 'CP', 1 if x in ('CD27', 'ICOS') else -1) for x in cp]
    for start, stop, name in ((0, 26, 'ec_1'), (26, 52, 'ec_2'),
                              (52, 77, 'ec_3'), (77, 102, 'ec_4')):
        rows += [(x, name, 'EC', 1) for x in ec[start:stop]]
    rows += [(x, 'sc_1' if i < 20 else 'sc_2', 'SC', -1)
             for i, x in enumerate(sc)]
    return pd.DataFrame(rows, columns=['GENE', 'NAME', 'CLASS', 'WEIGHT'])


def test_original_r_positional_layout_and_weights_are_guarded():
    defs = reference_shaped_fixture()
    counts = validate_reference_definition(defs)
    assert counts['definition_rows'] == 162
    assert counts['unique_genes'] == 160
    assert counts['features_per_pillar'] == {'MHC': 10, 'CP': 10, 'EC': 4, 'SC': 2}
    moved = pd.concat([defs.iloc[10:11], defs.iloc[:10], defs.iloc[11:]], ignore_index=True)
    with pytest.raises(ValueError, match='positional'):
        validate_reference_definition(moved)
    changed = defs.copy()
    changed.loc[changed.GENE.eq('CD27'), 'WEIGHT'] = -1
    with pytest.raises(ValueError, match='CP gene order or original sign'):
        validate_reference_definition(changed)


def test_r_bounded_display_scale_is_distinct_from_raw_ranking():
    raw = pd.Series([-2., 0., 0.15, 0.45, 1.5, 2.99, 3., 99.], index=list('abcdefgh'))
    result = ips_display_score(raw)
    assert isinstance(result, pd.Series) and result.index.equals(raw.index)
    np.testing.assert_array_equal(result.to_numpy(), [0, 0, 0, 2, 5, 10, 10, 10])
    assert ips_display_score(1.5) == 5
    with pytest.raises(ValueError, match='finite'):
        ips_display_score([0, np.nan])
