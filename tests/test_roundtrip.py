import pytest

from helpers import assert_roundtrip


def test_roundtrip_type0_iss(tle_type0_iss):
    L1, L2 = tle_type0_iss
    assert_roundtrip(L1, L2)


def test_roundtrip_type0_gps(tle_type0_gps):
    L1, L2 = tle_type0_gps
    assert_roundtrip(L1, L2)


def test_roundtrip_type4_example(tle_type4_example):
    L1, L2 = tle_type4_example
    assert_roundtrip(L1, L2)


def test_roundtrip_all(tle_cases):
    for label, (L1, L2) in tle_cases:
        print(f'--- {label} ---')
        assert_roundtrip(L1, L2)


@pytest.mark.parametrize('satno', [1, 99999, 100000, 123456, 339999])
def test_satno_alpha_roundtrip(satno, tle_type0_iss):
    from PyTLE import TLE
    L1, L2 = tle_type0_iss
    t = TLE().parseLines(L1, L2)
    t.satno = satno
    out1, out2 = t.generateLines()
    # the satno field is chars 2:7 on both lines
    assert out1[2:7].strip() == out2[2:7].strip()
    # reparsing gives the same integer
    t2 = TLE().parseLines(out1, out2)
    assert t2.satno == satno
