def exp_time_func():
        import os
        import numpy as np
        from numpy.polynomial import polynomial as P

        from astropy.table import Table


        data_dir = os.path.dirname(__file__)
        exp = Table.read(os.path.join(data_dir, 'cos_g130m_g160m_snr10.csv'))

        fuvmag = np.array(exp['FUV'])
        tg130m = np.array(exp['tg130m'])
        tg160m = np.array(exp['tg160m'])
        ti = np.arange(15.,20,0.1)
        # g130m fit
        coef1 = P.polyfit(fuvmag,tg130m,5)
        coef1 = np.ndarray.tolist(coef1)
        coef1.reverse()
        func1 = np.poly1d(coef1)
        tout_g130m = func1(ti)
        # g160m fit
        coef2 = P.polyfit(fuvmag,tg160m,5)
        coef2 = np.ndarray.tolist(coef2)
        coef2.reverse()
        func2 = np.poly1d(coef2)
        tout_g160m = func2(ti)
        return ti, tout_g130m,tout_g160m,func1,func2


def calc_orbits(fuvmag,torbit=50,snr=10):
        """Estimate the HST orbits needed for COS G130M and G160M observations.

        Assumes G160M is observed after G130M in the same visit, so that only
        G130M includes the first-orbit acquisition overheads.

        :param fuvmag: FUV magnitude (tabulated for 15-20)
        :param torbit(=50): Usable time per orbit [minutes]
        :param snr(=10): Signal-to-noise ratio
        :return: G130M orbits, G160M orbits, G130M exposure [s], G160M exposure [s]
        """
        import numpy as np

        ti, tout_g130m,tout_g160m,func1,func2 = exp_time_func()

        t1 = func1(fuvmag) *(snr/10.)**2
        t2 = func2(fuvmag) *(snr/10.)**2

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
