# ###############################################################################
# MIT License
#
# Copyright (c) 2023 Kerry Wood
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
# ###############################################################################

from datetime import datetime, timedelta
import math
import numpy as np

# -----------------------------------------------------------------------------------------------------
def generate_expo_format(val, plus_for_positive=False):
    if abs(val) < 1e-9:
        return '+00000-0' if plus_for_positive else ' 00000-0'
    sign = '+' if (val >= 0 and plus_for_positive) else \
           (' ' if val >= 0 else '-')
    val = abs(val)
    e = int(math.floor(math.log10(val))) + 1
    m = int(round(val * 10 ** (5 - e)))
    if m >= 100000:
        m //= 10
        e += 1
    elif m < 10000:
        m *= 10
        e -= 1
    exp_sign = '+' if e >= 0 else '-'
    exp_digit = abs(e)
    if exp_digit > 9:
        raise ValueError('exponent too large')
    return f'{sign}{m:05d}{exp_sign}{exp_digit}'

# -----------------------------------------------------------------------------------------------------
# this takes the "00000-0" format as specified in TLE's and outputs a float
def process_expo_format(string):
    if string[0] == '-': neg = -1
    else: neg = 1
    mant = string[1:-2]
    exp = string[-2:]
    return neg * float("0.{}".format(mant)) * (10 ** int(exp))
    #return neg * float('0.%s' % mant) * (10 ** int(exp))

# -----------------------------------------------------------------------------------------------------
def epoch_str_todatetime( S ):
    year = int(S[0:2])
    if year > 57: tyear = datetime( year=1900+year, month=1, day=1 )
    if year < 57: tyear = datetime( year=2000+year, month=1, day=1 )
    # https://celestrak.org/columns/v04n03/
    # While talking about the epoch, this is perhaps a good place to answer the other time-related questions. First, how is the epoch time format interpreted? 
    # This question is best answered by using an example. 
    # An epoch of 98001.00000000 corresponds to 0000 UT on 1998 January 01—in other words, midnight between 1997 December 31 and 1998 January 01. 
    # An epoch of 98000.00000000 would actually correspond to the beginning of 1997 December 31—strange as that might seem. 
    # Note that the epoch day starts at UT midnight (not noon) and that all times are measured mean solar rather than sidereal time units (the answer to our third question).
    frac = float( S[2:] ) - 1
    return tyear + timedelta( days=frac )

# -----------------------------------------------------------------------------------------------------
def datetime_to_epochstr(dt):
    tyear = datetime(year=dt.year, day=1, month=1)
    frac = (dt - tyear).total_seconds() / 86400.
    days = int(frac)
    decimals = frac - days
    year = dt.strftime('%y')[:2]
    days_str = '{:03d}'.format(days + 1)[:3]
    us = int(round(decimals * 1e8))
    return '{}{}.{:08d}'.format(year, days_str, us)

# -----------------------------------------------------------------------------------------------------
def generate_ndot(val, plus_for_positive=False):
    sign = ('+' if plus_for_positive else ' ') if val >= 0 else '-'
    return sign + f"{abs(val):.8f}"[1:]

# =====================================================================================================
if __name__ == "__main__":
    print( epoch_str_todatetime('22000.0'))
