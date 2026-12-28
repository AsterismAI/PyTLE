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

from datetime import datetime, timedelta, timezone 
import pprint
from sgp4.ext import rv2coe
import numpy as np
import logging

log = logging.getLogger(__name__)

from .alpha import alpha_to_integer, integer_to_alpha

from .formatters import generate_expo_format, process_expo_format, generate_ndot
from .formatters import epoch_str_todatetime, datetime_to_epochstr

WGS84  = 398600.5
gL1    = '1 25544U 98067A   23137.83559306  .00011914  00000-0  21418-3 0  9990'
gL2    = '2 25544  51.6409 118.9691 0006630 359.0829  72.4864 15.50282135397083'
gEPOCH = datetime.fromisoformat('2000-01-01T12:00:00.000') 

# -----------------------------------------------------------------------------------------------------
def format_ecc( ecc ):
    return '{:9.7f}'.format(ecc)[2:].ljust(7,'0')


# -----------------------------------------------------------------------------------------------------
def calculate_tle_checksum(line: str) -> int:
    """Calculates the modulo-10 checksum for a single TLE line."""
    # Only evaluate the first 68 characters to ignore the trailing checksum digit itself
    line_to_check = line[:68]
    total = 0
    for char in line_to_check:
        if char.isdigit():
            total += int(char)
        elif char == '-':
            total += 1
    return str(total % 10)[:1]

# -----------------------------------------------------------------------------------------------------
class TLE:
    def __init__(self, L1=None, L2=None):
        self.clear()

    def clear( self ):
        self._epoch = gEPOCH
        self._line1 = None
        self._line2 = None
        self._satno = 99999
        self._class = 'U'
        self._intld = ''
        self._elset = 9999
        self._incl    = 0.
        self._raan    = 0.
        self._ecc     = 0.
        self._argp    = 0.
        self._ma      = 0.
        self._mm      = 0. 
        # type 2
        self._ndot    = 0.
        self._ndotdot = 0.
        self._type    = 0.
        self._bstar   = 0.
        # type 4
        self._B       = 0.
        self._agom    = 0.

        # human readable / helper
        self._perigee = None
        self._apogee  = None

        # old fields
        self._elset   = 0

    @property
    def epoch( self ): return self._epoch

    @epoch.setter
    def epoch( self, epoch ):
        if isinstance(epoch,str)      : self._epoch = datetime.fromisoformat( epoch )
        if isinstance(epoch,datetime) : self._epoch = epoch

    @property
    def satno( self ): return self._satno

    @satno.setter
    def satno( self, newno ) : 
        # TODO : support for alpha
        assert newno > 0 and newno < 340000
        self._satno = newno

    @property
    def inclination( self ): return self._incl

    @inclination.setter
    def inclination( self, incl ):
        self._incl = (incl + 180) % 180

    @property
    def RAAN( self ) : return self._raan

    @RAAN.setter
    def RAAN( self, raan ):
        self._raan = (raan + 360) % 360

    @property 
    def eccentricity( self ): return self._ecc

    @eccentricity.setter
    def eccentricity( self, ecc ):
        self._ecc = np.clip( ecc, 0, 1 )

    @property 
    def arg_perigee( self ): return self._argp
    @arg_perigee.setter
    def arg_perigee( self, argp ):
        self._argp = (argp+ 360) % 360

    @property 
    def mean_anomaly( self ) : return self._ma
    @mean_anomaly.setter
    def mean_anomaly( self, ma ):
        self._ma = (ma + 360) % 360

    @property 
    def mean_motion( self ) : return self._mm
    # TODO: add some error checking here
    @mean_motion.setter
    def mean_motion( self, mm ): self._mm = mm

    @property
    def B( self ): return self._B
    @B.setter
    def B(self, newB ) : 
        self._B = newB

    @property
    def AGOM( self ) : return self._agom
    @AGOM.setter
    def AGOM( self, agom ):
        self._agom = agom

    @property
    def note( self ) : return self._intld
    @note.setter
    def note( self, note : str ):
        self._intld = note[:8]
        
    @property
    def perigee( self ):
        if self._perigee is None: self._calculate_apogee_perigee()
        return self._perigee
    
    @property
    def apogee( self ):
        if self._apogee is None: self._calculate_apogee_perigee()
        return self._apogee

    def parseDate( self, S ):
        ''' assume this is just the date string '''
        self._epoch = epoch_str_todatetime( S )
 
    def parseLines( self, L1, L2 ):
        if L1[62] == '0' or L1[62] == '2' : 
            return self._parse_type0( L1, L2 )
        if L1[62] == '4' : 
            return self._parse_type4( L1, L2 )

    def _calculate_apogee_perigee( self, earth_rad = 6378.135):
        ''' Default value for earth_rad is taken from space-track.
        space-track : https://www.space-track.org/documentation#/faq
        Additional references: http://www.satobs.org/seesat/Dec-2002/0197.html
        [I192G'''
        semi_major = (8681663.653 / self.mean_motion) ** (2.0/3.0)
        self.perigee = ( semi_major * (1 - self.eccentricity) ) - earth_rad
        self.apogee =  ( semi_major * (1 + self.eccentricity) ) - earth_rad

    def _calculate_apogee_perigee( self, earth_rad = 6378.135):
        ''' Default value for earth_rad is taken from space-track.
        space-track : https://www.space-track.org/documentation#/faq
        Additional references: http://www.satobs.org/seesat/Dec-2002/0197.html
        '''
        semi_major = (8681663.653 / self.mean_motion) ** (2.0/3.0)
        self._perigee = ( semi_major * (1 - self.eccentricity) ) - earth_rad
        self._apogee =  ( semi_major * (1 + self.eccentricity) ) - earth_rad


    def fromCOE( self,
                epoch : datetime,
                a     : float = 7000, 
                ecc   : float = 1e-10, 
                incl  : float = 1e-3, 
                argp  : float = 0, 
                raan  : float = 0, 
                mean_anomaly : float = 0,   # COE elements
                bstar : float = 0,                                              # TLE type 0/2 only
                bterm : float  = 0,
                agom  : float  = 0,
                EARTHMU : float = WGS84,
                **kwargs):
        '''
        degrees and km
        '''
        self._incl  = incl
        self._ecc   = ecc
        self._argp  = argp
        self._raan  = raan 
        self._ma    = mean_anomaly
        # calculate the mean motion (these are km values, so we get rads/s, convert to TLE units)
        mm          = np.sqrt(EARTHMU / a ** 3)
        self._mm    = (mm * 86400) / (2 * np.pi)
        self._epoch = epoch
        if bstar : self._bstar = bstar
        if bterm : self._bterm = bterm
        if agom  : self._agom  = agom
        return self

    def fromPV(self,
               epoch : datetime, 
               P : np.array,
               V : np.array,
               bstar : float = None,
               bterm : float = None,
               agom  : float = None,
               EARTHMU : float = WGS84,
               **kwargs):
        '''
        fromPV : given state position and velocity (in TEME), build an initial TLE
        note   : this is *not* going to build mean elements
        '''
        # return p, a, ecc, incl, omega, argp, nu, m, arglat, truelon, lonper
        if V[2] == 0:
            raise Exception('cannot init an orbit with perfectly zero inclination (velocity[Z] ~ 1e-5km/s minimum)')

        try: p, a, ecc, incl, omega, argp, nu, m, arglat, truelon, lonper = rv2coe(P, V, EARTHMU )
        except Exception:
            #print('could not init TLE from P: {} V: {}'.format( P,V ) )
            log.warning('rv2coe raised for P=%r V=%r', P, V, exc_info=True)
            return None

        # rv2coe in sgp4 returns > 999999 to indicate undefined or infinite... (see code)
        if any( (X > 999999. for X in [p,a,ecc,incl,omega,argp,nu,m] ) ):
            log.warning('rv2coe returned undefined (>99999) value')
            #print('rv2coe returned undefined (> 999999) value')
            #print([p,a,ecc,incl,omega,argp,nu,m] )
            return None

        # a = 7000, ecc = 1e-10, incl = 1e-3, argp = 0, raan = 0, mean_anomaly = 0,
        return self.fromCOE( 
                epoch, 
                a=a, 
                ecc=ecc, 
                incl=np.degrees(incl), 
                argp=np.degrees(argp), 
                raan=np.degrees(omega), 
                mean_anomaly=np.degrees(m),
                bstar = bstar,
                bterm = bterm,
                agom  = agom,
                EARTHMU = EARTHMU)


    def __str__( self ): return '\n'.join( self.generateLines() )
    
    def __repr__( self ): return str(self)
    
    def generateLines( self ):
        if self._type == 0 or self._type == 2 :
            return self._type0_generateLine1(), self._type0_generateLine2()
        if self._type == 4 :
                return self._type4_generateLine1(), self._type4_generateLine2()
    
    def _parse_type0( self, L1, L2 ):
        self._type0_parseLine1( L1 )
        self._type0_parseLine2( L2 )
        return self
    
    def _type0_parseLine1( self, S ):
        if S[0] != '1' : raise Exception('LINE1 must begin with 1')
        self._satno = alpha_to_integer( S[2:7] )
        self._class = S[7]
        self._intld = S[9:17]
        self.parseDate( S[18:32] ) 
        self._ndot    = float( S[33:43] )
        self._ndotdot = process_expo_format( S[44:52] )
        self._bstar  = process_expo_format( S[53:61] )
        self._type   = int(S[62])
        self._elset = int(S[64:68])

    def _type0_parseLine2( self, S ):
        if S[0] != '2' : raise Exception('LINE2 must begin with 2')
        if alpha_to_integer( S[2:7] ) != self._satno : raise Exception('satno does not match')
        self._incl = float(S[8:16])
        self._raan = float(S[17:25])
        self._ecc  = float( '0.{}'.format( S[26:33] ) )
        self._argp = float(S[34:42])
        self._ma   = float(S[43:51])
        self._mm   = float(S[52:63])
        
    def _type0_generateLine1( self ):
        #1 25544U 98067A   23137.83559306  .00011914  00000-0  21418-3 0  9990
        L1 = '1 {:5}{:1} {:8} {:14} {} {} {} {} {}0'.format(
                integer_to_alpha( self._satno ).rjust(5,'0'),
                self._class[0],
                self._intld[:8].rjust(8,' '),
                datetime_to_epochstr( self._epoch ),
                # "{:09.8f}".format( self._ndot ).ljust(9,' '),
                generate_ndot( self._ndot) ,
                generate_expo_format( self._ndotdot),
                generate_expo_format( self._bstar ),
                0,  # <--------- TYPE FLAG
                "{}".format( self._elset ).rjust(4,' ')
                )
        return L1

    def _type0_generateLine2( self ):
        #L2='2 12345   9.7332 113.4837 7006332 206.5371  38.9576 01.00149480000003'
        L2 = '2 {:5} {:8} {:8} {:7} {:8} {:8} {} {}3 '.format(
                integer_to_alpha( self._satno ).rjust(5,'0'),
                "{:>8.4f}".format( self._incl )[:8], 
                "{:>8.4f}".format( self._raan)[:8], 
                #"{}".format( self._ecc )[2:10],
                format_ecc( self._ecc ),
                "{:>8.4f}".format( self._argp)[:8], 
                "{:>8.4f}".format( self._ma)[:8], 
                "{:>011.8f}".format( self._mm)[:12], 
                "{:04d}".format( self._elset)[:4]
                )
        return L2


    def _parse_type4( self, L1, L2 ):
        self._type4_parseLine1( L1 )
        self._type4_parseLine2( L2 )
        return self

    def _type4_parseLine1( self, S ):
        if S[0] != '1' : raise Exception('LINE1 must begin with 1')
        self._satno = alpha_to_integer( S[2:7] )
        self._class = S[7]
        self._intld = S[9:17]
        self.parseDate( S[18:32] ) 
        self._agom = process_expo_format( S[44:52] )
        self._B    = process_expo_format( S[53:61] )
        self._type = int(S[62])
        self._elset = int(S[64:68])
    
    def _type4_parseLine2( self, S ):
        if S[0] != '2' : raise Exception('LINE2 must begin with 2')
        if alpha_to_integer( S[2:7] ) != self._satno : raise Exception('satno does not match')
        self._incl = float(S[8:16])
        self._raan = float(S[17:25])
        self._ecc  = float( '0.{}'.format( S[26:33] ) )
        self._argp = float(S[34:42])
        self._ma   = float(S[43:51])
        self._mm   = float(S[52:63])
        
    def _type4_generateLine1( self ):
        #L1='1 12345U xyzzyz   23038.45547454 +.00000000 +46171+0 +33000-1 4 99992'
        L1 = '1 {:5}{:1} {:8} {:14} +.00000000 {} {} 4 {}'.format(
                integer_to_alpha( self._satno ).rjust(5,'0'),
                self._class[0],
                self._intld[:8].rjust(8,' '),
                datetime_to_epochstr( self._epoch ),
                generate_expo_format( self._agom ),
                generate_expo_format( self._B ),
                "{:d}".format( self._elset).rjust(4,'0')[-4:]
                 )

        checksum = calculate_tle_checksum( L1 )
        L1 += checksum
        return L1

    def _type4_generateLine2( self ):
        #L2='2 12345   9.7332 113.4837 7006332 206.5371  38.9576 01.00149480000003'
        L2 = '2 {:5} {:8} {:8} {:7} {:8} {:8} {} {}'.format(
                integer_to_alpha( self._satno ).rjust(5,'0'),
                "{:>8.4f}".format( self._incl )[:8], 
                "{:>8.4f}".format( self._raan)[:8], 
                #"{}".format( self._ecc )[2:10],
                format_ecc( self._ecc ),
                "{:>8.4f}".format( self._argp)[:8], 
                "{:>8.4f}".format( self._ma)[:8], 
                "{:>011.8f}".format( self._mm)[:12], 
                "{:d}".format( self._elset).rjust(4,'0')[-4:]
                )
        checksum = calculate_tle_checksum( L2 )
        L2 += checksum
        return L2



# -----------------------------------------------------------------------------------------------------
def demo():
    from sgp4.io import twoline2rv
    from sgp4.earth_gravity import wgs72
    from sgp4.propagation import sgp4 as sgprop
    L1='1 12345U xyzzyz   23038.45547454 +.00000000 +46171+0 +33000-1 4 99992'
    L2='2 12345   9.7332 113.4837 7006332 206.5371  38.9576 01.00149480000003'
    
    def printTLE( TLE ):
        print('\n'.join( TLE.generateLines() ) )

    print('-----------------------------------------------------------------------------------------------------')
    print('Original TLE')
    print(L1)
    print(L2)
    print('-----------------------------------------------------------------------------------------------------')

    print()
    print('-----------------------------------------------------------------------------------------------------')
    print('Type 4 testing')
    print('CODE: test = TLE.parseLines( L1, L2 )')
    test = TLE().parseLines( L1, L2 )
    lines = test.generateLines()
    print('original   ', L1)
    print('generated  ',lines[0] )
    print('original   ',L2)
    print('generated  ',lines[1])
    

    print()
    print('Setting international designator / note to {}'.format( 'ABC123' ))
    test.note = 'ABC123'
    lines = test.generateLines()
    printTLE( test )
    
    print('Setting international designator / note to {}'.format('ABCDEFGHIJKLMNO'))
    test.note = 'ABCDEFGHIJKLMNO'
    printTLE( test )
    
        
    print()
    RAAN = 15000000
    print('Setting RAAN to {}'.format( RAAN ))
    test.raan = RAAN
    printTLE( test )

    print()
    AGOM = 10e6
    print('Setting AGOM to {}'.format(AGOM))
    test._agom = AGOM
    printTLE( test )


    print('-----------------------------------------------------------------------------------------------------')
    print('Type 0 testing')
    print('CODE: test = TLE.parseLines( L1, L2 )')
    L1 = '1 25544U 98067A   23137.83559306  .00011914  00000-0  21418-3 0  9990'
    L2 = '2 25544  51.6409 118.9691 0006630 359.0829  72.4864 15.50282135397083'
    test = TLE().parseLines( L1, L2 )
    lines = test.generateLines()
    print('original   ', L1)
    print('generated  ',lines[0] )
    print('original   ',L2)
    print('generated  ',lines[1] )

    print()
    print('Setting RAAN to 999999999')
    test.raan = 999999999
    lines = test.generateLines()
    print('original   ', L1)
    print('generated  ',lines[0] )
    print('original   ',L2)
    print('generated  ',lines[1] )

    print()
    print('Setting inclination to 999999999')
    test.inclination = 999999999
    lines = test.generateLines()
    print('original   ', L1)
    print('generated  ',lines[0] )
    print('original   ',L2)
    print('generated  ',lines[1] )


    print()
    print('Reparsing ORIGINAL and outputting dict')
    Y = TLE().parseLines( L1, L2 )
    pprint.pprint(Y.__dict__)

    #X = TLE.fromCOE( datetime.utcnow() ).set_note('fromCOE')
    now = datetime.now( timezone.utc ).replace( tzinfo=None )
    X = TLE().fromCOE( now )
    X.note = 'fromCOE'
    print('From COE:')
    print('\n'.join( X.generateLines())) 

    P = [9000,0,0]
    V = [0,8,0.001]
    print('\nFrom P: {} V: {}'.format( P, V ))
    now = datetime.now( timezone.utc ).replace( tzinfo=None )
    X = TLE().fromPV( now, P, V,
                        type = 0 )
                        
    L1,L2 = X.generateLines()
    print(L1)
    print(L2)
    T = twoline2rv(L1,L2,wgs72)
    print()
    print('Repropagated to epoch: {}'.format( sgprop(T,0)) )

    X.satno = 339999
    print(X)
        

# =====================================================================================================
if __name__ == '__main__':
    demo()
