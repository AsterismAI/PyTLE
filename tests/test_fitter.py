import numpy as np
import pytest

from PyTLE.mapper import mapper
from PyTLE.tle_fitter import tle_fitter


@pytest.mark.parametrize('range1,range2,p1,p2', [
    ([0, 180],   [0, 1],  None, None),
    ([0, 360],   [0, 1],  360,  1),
    ([-1, 1],    [0, 1],  None, None),
    ([1e-15, 1], [0, 1],  None, None),
])
def test_mapper_roundtrip_linear(range1, range2, p1, p2):
    m = mapper(range1, range2, range1_period=p1, range2_period=p2)
    for v in np.linspace(range1[0], range1[1], 51):
        back = m.backward(m.forward(v))
        if p1:
            d = (back - v + p1 / 2) % p1 - p1 / 2
            assert abs(d) < 1e-9, f'{v} -> {back}'
        else:
            assert abs(back - v) < 1e-9, f'{v} -> {back}'


def test_fitter_array_roundtrip(tle_type0_iss):
    L1, L2 = tle_type0_iss
    t = tle_fitter().parseLines(L1, L2)
    A = t.to_array()
    assert A.ndim == 1
    assert np.all(A >= 0) and np.all(A <= 1)

    t2 = tle_fitter().parseLines(L1, L2).from_array(A)
    np.testing.assert_allclose(t2.to_array(), A, atol=1e-12)


def test_fitter_dict_roundtrip(tle_type0_iss):
    L1, L2 = tle_type0_iss
    t = tle_fitter().parseLines(L1, L2)
    d = t.to_dict()
    assert set(t.get_available_field_names()) == set(d.keys())

    t2 = tle_fitter().parseLines(L1, L2).from_dict(d)
    np.testing.assert_allclose(t2.to_array(), t.to_array(), atol=1e-12)


def test_fitter_named_fields_roundtrip(tle_type0_iss):
    L1, L2 = tle_type0_iss
    t = tle_fitter().parseLines(L1, L2)
    names = t.get_available_field_names()
    sub = names[:3]
    vals = t.get_fields(sub)
    t2 = tle_fitter().parseLines(L1, L2).from_fields(sub, vals)
    np.testing.assert_allclose(t2.get_fields(sub), vals, atol=1e-12)


def test_fitter_type4_has_extra_fields(tle_type0_iss, tle_type4_example):
    t0 = tle_fitter().parseLines(*tle_type0_iss)
    t4 = tle_fitter().parseLines(*tle_type4_example)
    n0 = len(t0.get_available_field_names())
    n4 = len(t4.get_available_field_names())
    assert n4 == n0 + 1   # Bterm + AGOM replaces Bstar

def tle_type0_iss_fixture():
    return (
        '1 25544U 98067A   23137.83559306  .00011914  00000-0  21418-3 0  9990',
        '2 25544  51.6409 118.9691 0006630 359.0829  72.4864 15.50282135397083',
    )
