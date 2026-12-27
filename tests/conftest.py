import pytest


@pytest.fixture
def tle_type0_iss():
    return (
        '1 25544U 98067A   23137.83559306  .00011914  00000-0  21418-3 0  9990',
        '2 25544  51.6409 118.9691 0006630 359.0829  72.4864 15.50282135397083',
    )


@pytest.fixture
def tle_type0_gps():
    return (
        '1 43556U 18046C   22321.55519027  .00025005  00000+0  49749-3 0  9993',
        '2 43556  51.6329 154.1269 0008144 222.8163 137.2191 15.46745497242947',
    )


@pytest.fixture
def tle_type4_example():
    return (
        '1 12345U xyzzyz   23038.45547454 +.00000000 +46171+0 +33000-1 4 99992',
        '2 12345   9.7332 113.4837 7006332 206.5371  38.9576 01.00149480000003',
    )


@pytest.fixture
def tle_cases(tle_type0_iss, tle_type0_gps, tle_type4_example):
    return [
        ('type0 ISS', tle_type0_iss),
        ('type0 GPS', tle_type0_gps),
        ('type4 example', tle_type4_example),
    ]
