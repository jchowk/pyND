from ..plotting import plotzero,plotaxes
from numpy import mean

def rebin(myarr,factor,estimator=mean):
    """

    rebin(myarray, binfactor, estimator=mean)

    Rebin an input spectral element. Each element (wave, flux, variance)
    must be entered separately. A 1D spectrum or 2D collection of spectra
    [n_spectra, n_wavelengths] may be passed.

    KEYWORDS:
        estimator - default to meanp.  You can downsample by summing or
            something else if you want a different estimator
            (e.g., downsampling error: you want to sum & divide by sqrt(n))
    """
    import numpy as np

    shape = myarr.shape
    #Test for 1D shape:
    if len(shape)==1:
        xs=shape[0]
        crarr = myarr[:xs-(xs % int(factor))]
        dsarr = np.zeros(int(xs/factor))
        dsarr = estimator(
            np.concatenate([[crarr[j::factor]
                                for j in range(factor)]]),
            axis=0)
    else:
        ys,xs=shape

        crarr = myarr[:,:xs-(xs % int(factor))]
        dsarr = np.zeros([ys,int(xs/factor)])
        for i in np.arange(ys):
            dsarr[i,:] = estimator(
                np.concatenate([[crarr[i,j::factor]
                                    for j in range(factor)]]), axis=0)

    return dsarr

def congrid(a, newdims, method='linear', centre=True, minusone=False):
    '''Arbitrary resampling of source array to new dimension sizes.
    Currently only supports maintaining the same number of dimensions.
    To use 1-D arrays, first promote them to shape (x,1).

    Uses the same parameters and creates the same co-ordinate lookup points
    as IDL''s congrid routine, which apparently originally came from a VAX/VMS
    routine of the same name.

    method:
    neighbour - closest value from original data
    nearest and linear - uses n x 1-D interpolations using
                         scipy.interpolate.interp1d
    (see Numerical Recipes for validity of use of n 1-D interpolations)
    spline - uses ndimage.map_coordinates

    centre:
    True - interpolation points are at the centres of the bins
    False - points are at the front edge of the bin

    minusone:
    For example- inarray.shape = (i,j) & new dimensions = (x,y)
    False - inarray is resampled by factors of (i/x) * (j/y)
    True - inarray is resampled by(i-1)/(x-1) * (j-1)/(y-1)
    This prevents extrapolation one element beyond bounds of input array.

    Adopted from sci-py cookbook: http://scipy-cookbook.readthedocs.io/items/Rebinning.html .
    '''
    import numpy as np

    import scipy.interpolate
    import scipy.ndimage

    if not a.dtype in [np.float64, np.float32]:
        a = a.astype(float)

    m1 = np.asarray(minusone, dtype=int)
    ofs = np.asarray(centre, dtype=int) * 0.5
    old = np.array( a.shape )
    ndims = len( a.shape )
    if len( newdims ) != ndims:
        print("[congrid] dimensions error. " \
              "This routine currently only support " \
              "rebinning to the same number of dimensions.")
        return None
    newdims = np.asarray( newdims, dtype=float )
    dimlist = []

    if method == 'neighbour':
        for i in range( ndims ):
            base = np.indices(newdims)[i]
            dimlist.append( (old[i] - m1) / (newdims[i] - m1) \
                            * (base + ofs) - ofs )
        cd = np.array( dimlist ).round().astype(int)
        newa = a[list( cd )]
        return newa

    elif method in ['nearest','linear']:
        # calculate new dims
        for i in range( ndims ):
            base = np.arange( newdims[i] )
            dimlist.append( (old[i] - m1) / (newdims[i] - m1) \
                            * (base + ofs) - ofs )
        # specify old dims
        olddims = [np.arange(i, dtype = float) for i in list( a.shape )]

        # first interpolation - for ndims = any
        mint = scipy.interpolate.interp1d( olddims[-1], a, kind=method )
        newa = mint( dimlist[-1] )

        trorder = [ndims - 1] + range( ndims - 1 )
        for i in range( ndims - 2, -1, -1 ):
            newa = newa.transpose( trorder )

            mint = scipy.interpolate.interp1d( olddims[i], newa, kind=method )
            newa = mint( dimlist[i] )

        if ndims > 1:
            # need one more transpose to return to original dimensions
            newa = newa.transpose( trorder )

        return newa
    elif method in ['spline']:
        oslices = [ slice(0,j) for j in old ]
        oldcoords = np.ogrid[oslices]
        nslices = [ slice(0,j) for j in list(newdims) ]
        newcoords = np.mgrid[nslices]

        newcoords_dims = range(np.rank(newcoords))
        #make first index last
        newcoords_dims.append(newcoords_dims.pop(0))
        newcoords_tr = newcoords.transpose(newcoords_dims)
        # makes a view that affects newcoords

        newcoords_tr += ofs

        deltas = (np.asarray(old) - m1) / (newdims - m1)
        newcoords_tr *= deltas

        newcoords_tr -= ofs

        newa = scipy.ndimage.map_coordinates(a, newcoords)
        return newa
    else:
        print("Congrid error: Unrecognized interpolation type.\n", \
              "Currently only \'neighbour\', \'nearest\',\'linear\',", \
              "and \'spline\' are supported.")
        return None




def _pixel_edges(xxx):
    """Upper edges and widths of pixels centered at xxx (monotonic; widths are
    negative if xxx is descending)."""
    import numpy as np

    npix = len(xxx)
    vlh = (xxx + np.roll(xxx, -1)) / 2.
    vlh[npix - 1] = xxx[npix - 1] + \
                    (xxx[npix - 1] - xxx[npix - 2]) / 2.
    dvl = vlh - np.roll(vlh, 1)
    dvl[0] = 2 * (vlh[0] - xxx[0])

    return vlh, dvl


def _interpolate_gaps(xxx, flux, bad, max_gap=1):
    """Linearly interpolate over runs of at most max_gap consecutive bad pixels.

    Longer runs, and runs touching either end of the spectrum, are left alone.

    :param xxx: Pixel centers (monotonic)
    :param flux: Flux values
    :param bad: Boolean array, True for bad pixels
    :param max_gap(=1): Longest run of bad pixels to interpolate over
    :return: flux with short gaps filled (a copy), boolean array of pixels still bad
    """
    import numpy as np

    flux = np.array(flux, dtype=float)
    still_bad = np.array(bad, dtype=bool)

    # First pixel of each bad run, and first good pixel after it.
    steps = np.diff(np.concatenate([[0], still_bad.astype(int), [0]]))
    starts = np.where(steps == 1)[0]
    stops = np.where(steps == -1)[0]

    for i0, i1 in zip(starts, stops):
        if (i1 - i0 > max_gap) or (i0 == 0) or (i1 == len(flux)):
            continue
        frac = (xxx[i0:i1] - xxx[i0 - 1]) / (xxx[i1] - xxx[i0 - 1])
        flux[i0:i1] = flux[i0 - 1] + frac * (flux[i1] - flux[i0 - 1])
        still_bad[i0:i1] = False

    return flux, still_bad


def _overlaps_flagged(new_edges, xxx, flagged):
    """Which new pixels (bounded by new_edges) overlap any flagged pixel of xxx?"""
    import numpy as np

    vlh, dvl = _pixel_edges(xxx)
    edges = np.concatenate([[vlh[0] - dvl[0]], vlh])
    # Cumulative width of the flagged pixels
    cumflag = np.concatenate([[0.], np.cumsum(np.where(flagged, dvl, 0.))])
    if edges[0] > edges[-1]:
        edges, cumflag = edges[::-1], cumflag[::-1]

    overlap = np.abs(np.diff(np.interp(new_edges, edges, cumflag)))
    # Ignore overlaps consistent with round-off in the pixel edges
    tolerance = 1.e-3 * min(np.abs(dvl).min(), np.abs(np.diff(new_edges)).min())

    return overlap > tolerance


def resample(new_xxx, xxx, flux, err=None,
            do_sig=False,grow_bad_sig=True,
            fill_value=None,
            **kwargs):
    """ ADAPTED FROM LINETOOLS REBIN CODE.
    [https://github.com/linetools/linetools]

    Resample a single spectrum to a new velocity or wavelength array.

    Uses simple linear interpolation.  The default (and only)
    option conserves counts (and flambda).

    WARNING: Do not trust either edge pixel of the new array.

    Also be aware that neighboring pixels are likely to be
    correlated in a manner that is not described by the error
    array.

    Single NAN/INF pixels in the flux are linearly interpolated over. New
    pixels that overlap a longer run of NAN/INF pixels are set to fill_value
    (NAN by default). With do_sig=True, the error is set to 0 (i.e., flagged as
    bad) in every new pixel that overlaps a NAN/INF pixel, including those that
    were interpolated, and in every pixel set to fill_value.

    Parameters
    ----------
    new_xxx : array
      New velocity / wavelength array

    xxx : array
      Input velocity / wavelength array


    fill_value : float, optional
      Fill value at the edges and in gaps of more than one bad pixel
      Default = None [filling with NAN]

    grow_bad_sig : bool, optional
      Allow sig<=0. values and grow them

    """
    from scipy.interpolate import interp1d
    import numpy as np
    import warnings

    new_xxx = np.asarray(new_xxx, dtype=float)
    xxx = np.asarray(xxx, dtype=float)
    flux = np.asarray(flux, dtype=float)

    # Deal with nan
    badf = ~np.isfinite(flux)
    if np.sum(badf) > 0:
        warnings.warn("NAN or INF in flux: interpolating over single pixels; "
                      "longer gaps are set to fill_value")
    flux, gaps = _interpolate_gaps(xxx, flux, badf)
    flux[gaps] = 0.

    # Check for bad pixels (not prepared for these)
    if err is not None:
        sig = np.array(err, dtype=float)
        bad_sig = sig <= 0.
        if np.sum(bad_sig[~badf]) > 0:
            if not grow_bad_sig:
                raise IOError("Data contains rejected pixels (sig=0). Use grow_bad_sig to proceed and grow them.")
        bad_sig |= ~np.isfinite(sig**2)  # Includes way too large values
        bad_sig |= badf

    # Upper edges, widths of original pixels
    vlh, dvl = _pixel_edges(xxx)
    med_dvl = np.median(dvl)

    # We "bin" the variance rather than error
    if do_sig:
        if err is None:
            raise IOError("err must be set to rebin uncertainties")
        var = np.where(bad_sig, 0., sig)**2
    else:
        var = np.ones_like(flux)

    # To conserve flux, use the cumulative sum as a function of xxx as
    # the basis for the interpolation.

    # Cumulative sum of the flux, variance
    cumsum = np.cumsum(flux * dvl)
    cumvar = np.cumsum(var * dvl, dtype=np.float64)


    # Interpolate the cumulative sum FILL_VALUE should probably be 0.
    fcum = interp1d(vlh, cumsum, fill_value=0., bounds_error=False)
    fvar = interp1d(vlh, cumvar, fill_value=0., bounds_error=False)

    # Endpoints of new pixels
    nnew = len(new_xxx)
    nvlh, _ = _pixel_edges(new_xxx)
    # Pad starting point
    bvl = np.zeros(nnew + 1)
    bvl[0] = new_xxx[0] - (new_xxx[1] - new_xxx[0]) / 2.
    bvl[1:] = nvlh

    # Evaluate
    newcum = fcum(bvl)
    newvar = fvar(bvl)

    # Rebinned flux
    new_fx = (np.roll(newcum, -1) - newcum)[:-1]
    new_var = (np.roll(newvar, -1) - newvar)[:-1]

    # Normalize (preserve counts and flambda)
    new_dvl = bvl - np.roll(bvl, 1)
    new_fx = new_fx / new_dvl[1:]
    # Preserve S/N (crudely)
    med_newdvl = np.median(new_dvl)
    new_var = new_var / (med_newdvl/med_dvl) / new_dvl[1:]


    # Deal with the regions beyond the original data (either edge of the new
    # pixel is outside) and those overlapping gaps in the original data.
    outside = (bvl < vlh.min()) | (bvl > vlh.max())
    bd_vel = outside[:-1] | outside[1:] | _overlaps_flagged(bvl, xxx, gaps)
    if fill_value is None:
        fill_value = np.nan
    new_fx[bd_vel] = fill_value
    new_var[bd_vel] = fill_value

    # Return new spectrum
    if do_sig:
        # Create new_sig
        new_sig = np.zeros_like(new_var)
        gd = (new_var > 0.) & ~bd_vel
        new_sig[gd] = np.sqrt(new_var[gd])

        # Deal with bad pixels (grow_bad_sig should be True): flag every new
        # pixel overlapping a bad original pixel.
        new_sig[_overlaps_flagged(bvl, xxx, bad_sig)] = 0.

        # Zero out edge pixels -- not to be trusted
        igd = np.where(gd)[0]
        if len(igd) > 0:   # Otherwise no new pixel has data; all are already 0
            new_sig[igd[0]] = 0.
            new_sig[igd[-1]] = 0.
    else:
        new_sig = None


    if do_sig:
        return new_fx, new_sig
    else:
        return new_fx


def vac_to_air(lam_vac):
    """
    Convert vacuum to air wavelengths using
    equation (1) of Ciddor 1996, Applied Optics 35, 1566
        http://dx.doi.org/10.1364/AO.35.001566

    By convention, wavelengths below 2000 Angstroms are always in vacuum, and
    are returned unchanged.

    :param lam_vac - Wavelength in Angstroms
    :return: lam_air - Wavelength in Angstroms

    ** Borrowed from M. Cappellari's ppxf_util software.

    """
    import numpy as np

    # The clip avoids the formula's divergence near 1320 A; those values aren't used.
    sigma2 = (1e4/np.clip(lam_vac, 2000., None))**2
    fact = 1 + 5.792105e-2/(238.0185 - sigma2) + 1.67917e-3/(57.362 - sigma2)
    fact = np.where(np.asarray(lam_vac) < 2000., 1., fact)

    return lam_vac/fact

###############################################################################

def air_to_vac(lam_air):
    """
    Convert air to vacuum wavelengths using
    equation (1) of Ciddor 1996, Applied Optics 35, 1566
        http://dx.doi.org/10.1364/AO.35.001566

    By convention, wavelengths below 2000 Angstroms are always in vacuum, and
    are returned unchanged.

    :param lam_air - Wavelength in Angstroms
    :return: lam_vac - Wavelength in Angstroms

    ** Borrowed from M. Cappellari's ppxf_util software.

    """
    import numpy as np

    # The clip avoids the formula's divergence near 1320 A; those values aren't used.
    sigma2 = (1e4/np.clip(lam_air, 2000., None))**2
    fact = 1 + 5.792105e-2/(238.0185 - sigma2) + 1.67917e-3/(57.362 - sigma2)
    fact = np.where(np.asarray(lam_air) < 2000., 1., fact)

    return lam_air*fact
