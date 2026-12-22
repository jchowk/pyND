import numpy as np
from astropy.io import fits,ascii
import matplotlib.pyplot as plt

from astropy.table import Table
from astroquery.simbad import Simbad
from astropy.coordinates import SkyCoord
import astropy.constants as c
import astropy.units as u
import os

from ..spec.spec import resample as _resample_spectrum
from ..spec.spec import _pixel_edges, _interpolate_gaps, _overlaps_flagged

# TODO: Work masks into resample method.

# TODO: Change OPTICAL to RADIO LSR
# TODO: Heliocentric to RADIO
# TODO: Estimate RMS / stats
# TODO: fit Gaussian?


def _sdfits_velocity(row):
    """
    Radio-convention velocity [km/s] for one GBTIDL SDFITS row, in the frame of
    the row's VELDEF (e.g., LSR).

    GBTIDL stores the frequency axis in the observed (topocentric) frame,
    CTYPE1 = 'FREQ-OBS'. VFRAME [m/s] is the velocity of that frame relative
    to the VELDEF frame, so observed frequencies are Doppler-shifted
    (relativistically) into the VELDEF frame before conversion, as GBTIDL does.
    """
    nchan = np.size(row['DATA'])
    nu = ((np.arange(nchan) + 1) - row['CRPIX1']) * row['CDELT1'] + row['CRVAL1']

    if str(row['CTYPE1']).strip().upper() in ('FREQ-OBS', 'FREQ-TOP'):
        beta = row['VFRAME'] / c.c.to('m/s').value
        nu = nu * np.sqrt((1. + beta) / (1. - beta))

    nu0 = row['RESTFREQ']
    return (nu0 - nu) / nu0 * c.c.to('km/s').value


def _sdfits_tb(row):
    """Brightness temperature for an SDFITS row; copies the data (never in place)."""
    Tb = np.array(row['DATA'], dtype=float)
    if str(row['TUNIT7']).strip() == 'Ta*':
        Tb = Tb / 0.88  # Main beam efficiency correction
    return Tb


class GBTspec(object):

    @classmethod
    def from_ascii(cls,input_filename,
                    format='no_header',
                    header_start=1,
                    data_start=3,
                    **kwargs):

        # Read the data as an astropy table
        a = ascii.read(input_filename,
            format=format,
            header_start=header_start,
            data_start=data_start,
            **kwargs)

        # Temperature system: antenna or brightness?
        if a.colnames[1] != 'Tb':
            efficiency_correction = 1./0.88 # Main beam efficiency
        else:
            efficiency_correction = 1.

        # Fill the spectral information
        velocity = np.array(a[a.colnames[0]])
        Tb = np.array(a[a.colnames[1]])*efficiency_correction

        # Initiate
        slf = cls(velocity, Tb)

        # META DATA:
        # Fill the information about the object:
        slf.meta['filename'] = os.path.abspath(input_filename)

        # Read the file as a whole to grab information.
        #  [Assumes standard GBTIDL ASCII output.]
        rd = open (slf.meta['filename'], "r")

        # Read list of lines
        out = rd.readlines()
        rd.close()

        # Parse the object name.
        object_name = out[0].split()[2]

        # Set the velocity frame.
        frm = out[1].split()[0]
        vsys = out[2].split()[0].split('-')[1]
        slf.meta['veldef'] = frm+'-'+vsys

        # Apply the object name
        slf.meta['object'] = object_name

        simbad_result = Simbad.query_object(slf.meta['object'])
        if isinstance(simbad_result,Table) and len(simbad_result) > 0:
            if 'ra' in simbad_result.colnames:
                # astroquery >= 0.4.8: decimal degrees
                coords = SkyCoord(np.array(simbad_result['ra'], dtype=float),
                      np.array(simbad_result['dec'], dtype=float), unit=u.deg)
            else:
                coords = SkyCoord(simbad_result['RA'],simbad_result['DEC'],
                      unit=(u.hourangle, u.deg))
            slf.meta['RA'] = coords.ra.deg[0]
            slf.meta['DEC'] = coords.dec.deg[0]

            slf.meta['l'] = coords.galactic.l.deg
            slf.meta['b'] = coords.galactic.b.deg

        return slf

    @classmethod
    def from_GBTIDL(cls,input_filename,object_name=None):

        # Load the GBTIDL data:
        a = fits.open(input_filename)

        if object_name == None:
            object_name = input("Object to extract: ")

        for j in np.arange(1,np.size(a)):
            xxx = a[j].data
            gd=(xxx['OBJECT'] == object_name)
            if gd.sum() > 0:
                b = xxx[gd]

        if ('b' in locals()) == False:
            print('No matching object found.')
            return

        # Define the spectrum (velocity in the VELDEF frame, e.g. LSR):
        velocity = _sdfits_velocity(b[0])
        Tb = _sdfits_tb(b[0])

        # Initiate
        slf = cls(velocity, Tb)

        # META DATA
        # Fill the information about the object:
        slf.meta['filename'] = os.path.abspath(input_filename)
        slf.meta['object'] = object_name

        # Fill in some data/information from the GBTIDL format:
        slf.meta['RA'] = b['TRGTLONG'][0]
        slf.meta['DEC'] = b['TRGTLAT'][0]
        # slf.meta['RA'] = b['TRGTLONG']
        # slf.meta['DEC'] = b['TRGTLAT']

        # Define the Galactic coordinates
        slf._fill_Galactic_coords()

        # Details of the GBT data
        slf.meta['veldef'] = b['VELDEF'][0]
        slf.meta['restfreq'] = b['RESTFREQ'][0]
        slf.Tsys = b['TSYS'][0]

        return slf

    @classmethod
    def from_GBTIDLindex(cls,input_filename,
                        object_indx=None):

        # Load the GBTIDL data:
        a = fits.open(input_filename)

        if object_indx == None:
            tbl=GBTspec.index_GBTIDL(input_filename,
                            return_list=True)

            valid = False
            while valid == False:
                try:
                    object_indx = int(input("Index of object to load: "))
                except:
                    # Not a numerical entry.
                    print("Enter numerical value from list of indeces.")
                if (object_indx <= np.max(tbl[tbl.colnames[0]])) & (object_indx >= 0):
                    valid = True
                    break
                else:
                    print("Enter an index within the range listed.")



            # What array indeces
            array_indx = tbl['ARRAY_INDECES'][object_indx]
        else:
            tbl=GBTspec.index_GBTIDL(input_filename,
                                        silent=True,
                                        return_list=True)
            array_indx = tbl['ARRAY_INDECES'][object_indx]


        # Set the output object:
        b = a[array_indx[0]].data[array_indx[1]]

        # Define the spectrum (velocity in the VELDEF frame, e.g. LSR):
        velocity = _sdfits_velocity(b)
        Tb = _sdfits_tb(b)

        # Initiate
        slf = cls(velocity, Tb)

        # META DATA
        slf.meta['filename'] = os.path.abspath(input_filename)

        # Fill in some data/information from the GBTIDL format:
        slf.meta['object'] = b['OBJECT']
        slf.meta['RA'] = b['TRGTLONG']
        slf.meta['DEC'] = b['TRGTLAT']

        # Define the Galactic coordinates
        slf._fill_Galactic_coords()

        # Details of the GBT data
        slf.meta['veldef'] = b['VELDEF']
        slf.meta['restfreq'] = b['RESTFREQ']

        slf.Tsys = b['TSYS']

        return slf

    def __init__(self, velocity, Tb, mask=None, meta=None):

        # The velocity and brightness temperatures
        self.velocity = velocity.copy()
        self.Tb = Tb.copy()

        if mask is None:
            self.mask = np.repeat(False,len(Tb))
        else:
            self.mask = mask.copy()

        if meta is None:
            self.meta = {}
            # Where are the data?
            self.meta['filename'] = None

            # Information from the GBTIDL structure
            self.meta['object'] = None
            self.meta['RA'] = None
            self.meta['DEC'] = None

            self.meta['veldef'] = None
            self.meta['restfreq'] = None

            self.meta['Tsys'] = None

        else:
            self.meta = meta.copy()



    def _fill_Galactic_coords(self):

            coords = SkyCoord(self.meta['RA'],self.meta['DEC'],unit=u.deg)

            self.meta['l'] = coords.galactic.l.deg
            self.meta['b'] = coords.galactic.b.deg




    def plotspectrum(self,**kwargs):
        try:
            kwargs['color']
        except:
            kwargs['color']='green'

        try:
            ylim=kwargs.pop('ylim')
        except:
            ylim=None

        try:
            xlim=kwargs.pop('xlim')
        except:
            xlim=None

        plt.figure(figsize=(10,5))

        plt.plot(self.velocity,self.Tb,drawstyle='steps-mid',
                    **kwargs)
        plt.axhline(0.,linestyle='--',linewidth=1,color='k',zorder=0)

        # if self.meta['veldef'].find('LSR') > 0:
        #     xlbl_text = 'LSR Velocity [km/s]'
        # elif self.meta['veldef'].find('HELI') > 0:
        #     xlbl_text = 'Heliocentric Velocity [km/s]'
        # else:
        #     xlbl_text = '{0} Velocity [km/s]'.format(self.meta['veldef'])

        xlbl_text = '{0} Velocity [km/s]'.format(self.meta['veldef'])

        plt.xlabel(xlbl_text)
        plt.ylabel('$T_b$ [K]')
        plt.title(self.meta['object'])

        ylim=plt.ylim(ylim)
        xlim=plt.xlim(xlim)


    def index_GBTIDL(input_filename, silent=False,
                        return_list=False):
        """Return an index of information in the GBTIDL FITS file."""
        # Load the GBTIDL data:
        a = fits.open(input_filename)

        # Create the index
        # Counter variable
        i=0
        # Outputs
        indx=[]
        object_names = []
        array_indeces = []

        for j in np.arange(1,np.size(a)):
            xxx = a[j].data
            for k in np.arange(np.size(xxx)):
                indx.append(i)
                object_names.append(xxx['OBJECT'][k])
                array_indeces.append((j,k))

                if silent == False:
                    # print("{0}: {1:20s}   \t{2}".format(i,
                    #     object_names[i],array_indeces[i]))
                    print("{0}: {1:20s}".format(i,
                        object_names[i]))

                # Advance the counter
                i+=1

        if return_list:
            tbl = Table([indx,object_names,array_indeces],
                        names=['INDX','OBJECT','ARRAY_INDECES'])
            return tbl

    def change_veldef(self):
        # Equivalent to GBTDL code `veltovel`, but limited to RADIO/OPTICAL LSR frames.

        light_speed = np.double(c.c.to('m/s').value)
        nu0 = np.double(1420405800.0000000000000000000)

        if not self.meta['restfreq']:
            self.meta['restfreq'] = nu0

        if self.meta['veldef'] == 'OPTICAL-LSR':
            # Change OPTICAL-->RADIO definition of LSR

            # First calculate "TRUE" velocity
            result = self.velocity*1000. / light_speed
            result = (2.e0 * result + result * result) / (2.e0 + 2.e0 * result + result * result)

            # Calculate RADIO definition
            result = 1.e0 - np.sqrt((1.e0 - result) / (1.e0 + result))

            # Update:
            self.velocity = result*light_speed/1000.
            self.meta['veldef'] = 'RADI-LSR'

        elif self.meta['veldef'] == 'RADI-LSR':
            # Change RADIO-->OPTICAL definition of LSR

            # First calculate "TRUE" velocity
            result = self.velocity*1000. / light_speed
            result = (2.e0 * result - result * result) / (2.e0 - 2.e0 * result + result * result)

            # Calculate OPTICAL definition
            result = np.sqrt((1.e0 + result) / (1.e0 - result)) - 1.e0

            # Update veldef:
            self.velocity = result*light_speed/1000.
            self.meta['veldef'] = 'OPTICAL-LSR'
        else:
            print('Inappropriate velocity definition.')


    def columndensity(self,vel_range=[-100,100.]):
        """Optically-thin HI column density [cm^-2] integrated over vel_range.

        Single bad pixels (masked, NAN, or INF) are linearly interpolated over.
        If there are two or more consecutive bad pixels within vel_range, a
        warning is issued and NAN is returned.

        Parameters
        ----------
        vel_range : list, optional
          Velocity limits [km/s], [min, max]. Default = [-100, 100]
          Every pixel centered within the limits, inclusive of both, is
          counted in full.
        """
        import warnings

        scalefactor = 1.823e18

        # Work in order of increasing velocity.
        srt = np.argsort(self.velocity)
        velocity = np.asarray(self.velocity, dtype=float)[srt]
        Tb = np.asarray(self.Tb, dtype=float)[srt]
        bad = np.asarray(self.mask, dtype=bool)[srt] | ~np.isfinite(Tb)

        vlh, dvl = _pixel_edges(velocity)

        # Find nearest pixels.
        # For now the integration is done only over the nearest central velocities.
        in_range = slice(np.searchsorted(velocity,vel_range[0],side='left'),
                         np.searchsorted(velocity,vel_range[1],side='right'))

        # Deal with bad pixels
        Tb, gaps = _interpolate_gaps(velocity, Tb, bad)
        if gaps[in_range].any():
            warnings.warn("Two or more consecutive bad pixels (or a bad pixel at the end "
                          "of the spectrum) in the velocity range; returning NAN.")
            return np.nan
        if bad[in_range].any():
            warnings.warn("Interpolated over {0} isolated bad pixel(s) in the "
                          "velocity range.".format(bad[in_range].sum()))

        # Cumulative Sum
        HIcolumn = scalefactor * np.sum(Tb[in_range] * dvl[in_range])

        return HIcolumn

    def resample(self, new_velocity,
                fill_value=None, **kwargs):
        """ ADAPTED FROM LINETOOLS REBIN CODE. [https://github.com/linetools/linetools]

        Resample a single spectrum to a new velocity array.

        Uses simple linear interpolation.  The default (and only)
        option conserves counts (and flambda).

        WARNING: Do not trust either edge pixel of the new array.

        Also be aware that neighboring pixels are likely to be
        correlated in a manner that is not described by the error
        array.

        Single NAN/INF pixels are linearly interpolated over; new pixels that
        overlap longer gaps are set to fill_value and masked. New pixels that
        overlap a masked pixel are masked.

        Parameters
        ----------
        new_velocity : array
          New velocity array
        fill_value : float, optional
          Fill value at the edges and in gaps of more than one bad pixel
          Default = None [filling with NAN]
        """
        new_velocity = np.asarray(new_velocity, dtype=float)
        velocity = np.asarray(self.velocity, dtype=float)

        new_Tb = _resample_spectrum(new_velocity, velocity, self.Tb,
                                    fill_value=fill_value)

        # Mask new pixels without data, and those overlapping either masked
        # pixels or gaps in the original spectrum.
        _, gaps = _interpolate_gaps(velocity, self.Tb, ~np.isfinite(self.Tb))
        vlh, dvl = _pixel_edges(new_velocity)
        edges = np.concatenate([[vlh[0] - dvl[0]], vlh])
        new_mask = np.isnan(new_Tb) | \
            _overlaps_flagged(edges, velocity, self.mask | gaps)

        # Return new spectrum
        self.velocity = new_velocity.copy()
        self.Tb = new_Tb
        self.mask = new_mask


    def copy(self):
        new = GBTspec(self.velocity.copy(),self.Tb.copy(),
                        mask=self.mask.copy(), meta = self.meta.copy())
        return new
