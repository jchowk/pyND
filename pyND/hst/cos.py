def exp_time_func():
        """COS exposure times for S/N = 10, interpolated from the tabulated values.

        Interpolates log(time) linearly in FUV magnitude. Returns NaN outside of
        the tabulated range (FUV = 15-20).

        :return: magnitude grid, G130M times [s] on the grid, G160M times [s] on the grid,
                 function for the G130M time, function for the G160M time
        """
        import os
        import numpy as np

        from astropy.table import Table

        data_dir = os.path.dirname(__file__)
        exp = Table.read(os.path.join(data_dir, 'cos_g130m_g160m_snr10.csv'))

        fuvmag = np.array(exp['FUV'])
        log_t130m = np.log10(exp['tg130m'])
        log_t160m = np.log10(exp['tg160m'])

        def func1(mag):
            return 10.**np.interp(mag, fuvmag, log_t130m, left=np.nan, right=np.nan)

        def func2(mag):
            return 10.**np.interp(mag, fuvmag, log_t160m, left=np.nan, right=np.nan)

        ti = np.arange(15.,20,0.1)

        return ti, func1(ti), func2(ti), func1, func2


def calc_orbits(fuvmag,torbit=54,snr=10):
        """Estimate the HST orbits needed for COS G130M and G160M observations.

        Assumes G160M is observed after G130M in the same visit, so that only
        G130M includes the first-orbit acquisition overheads.

        :param fuvmag: FUV magnitude (15-20; NaN is returned outside of this range)
        :param torbit(=54): Orbital visibility [minutes]
        :param snr(=10): Signal-to-noise ratio
        :return: G130M orbits, G160M orbits, G130M exposure [s], G160M exposure [s]
        """
        import warnings
        import numpy as np

        ti, tout_g130m,tout_g160m,func1,func2 = exp_time_func()

        t1 = func1(fuvmag) *(snr/10.)**2
        t2 = func2(fuvmag) *(snr/10.)**2

        if np.any(np.isnan(t1)):
            warnings.warn("Exposure times are only tabulated for FUV = 15-20; "
                          "returning NAN outside of this range.")

        # Exposure times are in seconds; torbit and the overheads are in minutes.
        no1 = t1/torbit/60.
        no2 = t2/torbit/60.
        # ; first orbit
        over = (6+10+5)/torbit
        # ; second
        over1 = (4 + 2)/torbit
        no1 = no1 + over
        # Reacquisition for each orbit after the first
        no1 = np.around(no1 + 4/torbit * np.floor(no1),1)
        no2 = np.around(no2 + over1 * np.floor(no2) + 1./torbit,1)

        return no1,no2,np.around(t1,1),np.around(t2,1)
