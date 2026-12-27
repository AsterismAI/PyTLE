import pytest
from PyTLE.alpha import alpha_to_integer, integer_to_alpha


@pytest.mark.parametrize('i,s', [
    (0,      '00000'),
    (1,      '00001'),
    (99999,  '99999'),
    (100000, 'A0000'),
    (100001, 'A0001'),
    (339999, 'Z9999'),
])
def test_integer_to_alpha(i, s):
    assert integer_to_alpha(i) == s


@pytest.mark.parametrize('s,i', [
    ('00000',   0),
    ('00001',   1),
    ('99999',   99999),
    ('A0000', 100000),
    ('A0001', 100001),
    ('Z9999', 339999),
    ('12345',  12345),   # numeric passthrough
    ('99999',  99999),
])
def test_alpha_to_integer(s, i):
    assert alpha_to_integer(s) == i


def test_roundtrip_range():
    for i in range(1, 340_000, 977):
        s = integer_to_alpha(i)
        assert len(s) == 5, f'{i} -> {s!r}'
        assert alpha_to_integer(s) == i


def test_integer_to_alpha_rejects_overflow():
    with pytest.raises(Exception):
        integer_to_alpha(340_000)
