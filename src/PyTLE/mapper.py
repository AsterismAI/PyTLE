import numpy as np


class mapper:
    '''
    A linear mapper between two value ranges.

    ``forward`` maps a value from ``range1`` into ``range2``; ``backward`` maps
    it back. If a period is supplied for a range, the corresponding input is
    wrapped modulo that period before mapping (e.g. anomaly values in [0, 360)
    or [0, 1)).

    Values outside the source range are clamped to the endpoints, matching
    ``numpy.interp``.

    The mapping is strictly linear, so it's implemented with scalar arithmetic
    instead of ``numpy.interp``. The fitter calls ``forward``/``backward`` for
    every element on every optimizer step, and ``np.interp`` has enough
    per-call overhead to matter at that rate.
    '''

    def __init__(self, range1, range2, range1_period=None, range2_period=None):
        assert len(range1) == 2
        assert len(range2) == 2
        self._range1 = (float(range1[0]), float(range1[1]))
        self._range2 = (float(range2[0]), float(range2[1]))
        self._range1_period = range1_period
        self._range2_period = range2_period

    # ------------------------------------------------------------------
    # public api

    def forward(self, value):
        if self._range1_period:
            value = value % self._range1_period
        return self._interp(value, self._range1, self._range2)

    def backward(self, value):
        if self._range2_period:
            value = value % self._range2_period
        return self._interp(value, self._range2, self._range1)

    # ------------------------------------------------------------------
    # internals

    @staticmethod
    def _interp(x, src, dst):
        '''Linear map of x from [src[0], src[1]] into [dst[0], dst[1]],
        clamped to the destination endpoints. Matches np.interp for scalars.'''
        if x <= src[0]:
            return dst[0]
        if x >= src[1]:
            return dst[1]
        t = (x - src[0]) / (src[1] - src[0])
        return dst[0] + t * (dst[1] - dst[0])

    # ------------------------------------------------------------------
    # repr for debugging

    def __repr__(self):
        def fmt(r, p):
            return '{}{}'.format(tuple(r), ' period={}'.format(p) if p else '')
        return 'mapper({} -> {})'.format(
            fmt(self._range1, self._range1_period),
            fmt(self._range2, self._range2_period),
        )
