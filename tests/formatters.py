import math
import pytest

from PyTLE.formatters import (
    generate_expo_format,
    process_expo_format,
    generate_ndot,
    epoch_str_todatetime,
    datetime_to_epochstr,
)


# --- BSTAR / agom / B 8-char exponential format ---

@pytest.mark.parametrize('v,s', [
    (0.0,          ' 00000-0'),
    (0.00021418,   ' 21418-3'),
    (-0.00021418,  '-21418-3'),
    (1.0,          ' 10000+0'),
    (-1.0,         '-10000+0'),
    (0.00049749,   ' 49749-3'),
])
def test_generate_expo_format_type0(v, s):
    assert generate_expo_format(v) == s


@pytest.mark.parametrize('v,s', [
    (0.0,          '+00000-0'),
    (0.00021418,   '+21418-3'),
    (-0.00021418,  '-21418-3'),
])
def test_generate_expo_format_type4(v, s):
    assert generate_expo_format(v, plus_for_positive=True) == s


@pytest.mark.parametrize('v', [
    1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0,
    -1e-6, -1e-4, -1e-2,
    1.2345e-4, 2.1418e-4, 4.9749e-3,
])
def test_expo_format_roundtrip(v):
    s = generate_expo_format(v)
    assert len(s) == 8
    back = process_expo_format(s)
    assert math.isclose(back, v, rel_tol=5e-4, abs_tol=1e-12)


@pytest.mark.parametrize('s', [' 00000-0', ' 21418-3', '-21418-3', ' 49749-3', '+00000-0'])
def test_process_expo_format_accepts_8_chars(s):
    assert len(s) == 8
    process_expo_format(s)  # shouldn't raise


# --- N-dot 10-char format ---

def test_generate_ndot_type0():
    assert generate_ndot(0.00011914) == ' .00011914'
    assert generate_ndot(-0.00011914) == '-.00011914'


def test_generate_ndot_type4():
    assert generate_ndot(0.00011914, plus_for_positive=True) == '+.00011914'
    assert generate_ndot(0.00000000, plus_for_positive=True) == ' .00000000'
    assert generate_ndot(-0.00011914, plus_for_positive=True) == '-.00011914'


# --- epoch string / datetime roundtrip ---

@pytest.mark.parametrize('s', [
    '23137.83559306',
    '22321.55519027',
    '98001.00000000',   # requires the trailing-zero fix
    '20001.50000000',
    '57001.00000000',   # pivot year: >= 57 is 1900s
    '56001.00000000',   # pivot year: < 57 is 2000s
])
def test_epoch_roundtrip(s):
    dt = epoch_str_todatetime(s)
    back = datetime_to_epochstr(dt)
    assert back == s
