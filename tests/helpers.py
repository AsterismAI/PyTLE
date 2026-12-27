import re
from PyTLE.base import calculate_tle_checksum

# Any TLE exponential field with a zero mantissa, e.g. `00000+0` or `00000-0`.
# The sign is semantically meaningless in that case (both mean 0), so we
# normalize it before comparing generated vs original lines.
_ZERO_EXPO = re.compile(r'00000[+-]0')


def canonicalize(line: str) -> str:
    '''Normalize sign-of-zero in exponential fields, then fix the checksum.'''
    if len(line) != 69:
        return line
    body = _ZERO_EXPO.sub('00000-0', line[:68])
    return body + calculate_tle_checksum(body)


def diff_columns(a, b):
    return [i for i, (x, y) in enumerate(zip(a, b)) if x != y]


def assert_roundtrip(L1, L2):
    from PyTLE import TLE

    rt = TLE().parseLines(L1, L2)
    out1, out2 = rt.generateLines()

    assert len(out1) == 69, f'L1 is {len(out1)} chars: {out1!r}'
    assert len(out2) == 69, f'L2 is {len(out2)} chars: {out2!r}'

    for name, orig, gen in (('L1', L1, out1), ('L2', L2, out2)):
        if canonicalize(orig) == canonicalize(gen):
            continue
        cols = diff_columns(orig, gen)
        raise AssertionError(
            f'{name} round-trip mismatch\n'
            f'  orig: {orig!r}\n'
            f'  gen : {gen!r}\n'
            f'  differing cols (0-idx): {cols}'
        )
