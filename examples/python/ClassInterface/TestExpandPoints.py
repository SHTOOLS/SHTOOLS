"""
Compare SHCoeffs.expand(lat=, lon=) with the 'ducc' and 'shtools' backends
for real and complex coefficients, all normalizations and both
Condon-Shortley phase conventions.
"""
import warnings
import numpy as np
import pyshtools as pysh
from pyshtools.backends import ducc0_wrapper

# Maximum difference between the backends relative to the maximum of the
# function.
TOLERANCE = 1.e-12

# Number of test points
NPOINTS = 60

# Number of calls of the ducc0 point evaluation functions
NCALLS = {'MakeGridPoints': 0, 'MakeGridPointsC': 0}


def test_points():
    """Return NPOINTS latitudes and longitudes in degrees, including the
    poles, points near the poles, latitudes outside of [-90, 90] and
    longitudes outside of [0, 360).

    Points closer to the poles than 0.1 degrees are not used, because shtools
    computes cos(colatitude) as sin(latitude), which there shifts the point by
    more than round-off: at 89.99 degrees and lmax 150 the error is 1e-12.
    """
    rng = np.random.default_rng(12345)
    lat = np.array([90., -90., 90., -90., 89.9, -89.9, 89.5, -89.5, 0., 45.,
                    -30., 10., 100., -100., 270., -200.])
    lon = np.array([0., 0., 123., 360., 0., 360., -45., 200., 360., -180.,
                    -0.5, 720., 30., 300., 75., -20.])
    nrandom = NPOINTS - lat.size
    lat = np.concatenate([lat, rng.uniform(-90., 90., nrandom)])
    lon = np.concatenate([lon, rng.uniform(-360., 720., nrandom)])
    return lat, lon


def count_calls():
    """Replace the ducc0 point evaluation functions by versions that count
    their calls in NCALLS."""
    for fname in NCALLS:
        func = getattr(ducc0_wrapper, fname)

        def counted(*args, _func=func, _fname=fname, **kwargs):
            NCALLS[_fname] += 1
            return _func(*args, **kwargs)

        setattr(ducc0_wrapper, fname, counted)


def ncalls():
    return NCALLS['MakeGridPoints'] + NCALLS['MakeGridPointsC']


def check(name, ducc, shtools, fmax):
    """Raise an error if the values or their types differ."""
    if type(ducc) is not type(shtools):
        raise RuntimeError('{}: type {} differs from shtools type {}.'
                           .format(name, type(ducc), type(shtools)))
    if isinstance(shtools, list):
        if len(ducc) != len(shtools):
            raise RuntimeError('{}: list lengths differ.'.format(name))
        for d, s in zip(ducc, shtools):
            if type(d) is not type(s) or np.shape(d) != np.shape(s):
                raise RuntimeError('{}: list elements differ in type or shape.'
                                   .format(name))
    if np.shape(ducc) != np.shape(shtools) or \
            np.asarray(ducc).dtype != np.asarray(shtools).dtype:
        raise RuntimeError('{}: shape or dtype differs from shtools.'
                           .format(name))
    err = np.abs(np.asarray(ducc) - np.asarray(shtools)).max() / fmax
    if err > TOLERANCE:
        raise RuntimeError('{}: maximum relative error {:e} exceeds {:e}.'
                           .format(name, err, TOLERANCE))
    return err


def test_coeffs(clm, lmax_calc, lat, lon, label):
    """Compare the backends for all input types and coordinate conventions."""
    fmax = np.abs(clm.expand(grid='DH2', lmax_calc=lmax_calc,
                             backend='shtools').data).max()
    ref = clm.expand(lat=lat, lon=lon, lmax_calc=lmax_calc, backend='shtools')
    maxerr = 0.
    for degrees in (True, False):
        scale = 1. if degrees else np.pi / 180.
        clat = 90. * scale - lat * scale
        for coord, value in (('lat', lat * scale), ('colat', clat)):
            inputs = {
                '1-D array': (value, lon * scale),
                '2-D array': (value.reshape(2, -1),
                              (lon * scale).reshape(2, -1)),
                'list': (list(value), list(lon * scale)),
                'scalar': (float(value[4]), float(lon[4] * scale)),
            }
            for kind, (x, y) in inputs.items():
                kwargs = {coord: x, 'lon': y, 'lmax_calc': lmax_calc,
                          'degrees': degrees}
                name = '{}, {}, degrees={}, {}'.format(
                    label, coord, degrees, kind)
                ducc = clm.expand(backend='ducc', nthreads=1, **kwargs)
                shtools = clm.expand(backend='shtools', **kwargs)
                maxerr = max(maxerr, check(name, ducc, shtools, fmax))
            # compare also with shtools for lat and lon in degrees
            ducc = clm.expand(backend='ducc', nthreads=1, lmax_calc=lmax_calc,
                              degrees=degrees,
                              **{coord: inputs['1-D array'][0],
                                 'lon': inputs['1-D array'][1]})
            maxerr = max(maxerr, check(label + ', reference', ducc, ref,
                                       fmax))
    return maxerr


def test_special_cases(kind):
    """Test the choice of the backend, invalid input and non-finite
    coordinates."""
    lmax = 30
    degrees = np.arange(lmax + 1, dtype=np.float64)
    degrees[0] = 1.
    clm = pysh.SHCoeffs.from_random(degrees**(-2), seed=1, kind=kind)
    fmax = np.abs(clm.expand(grid='DH2', backend='shtools').data).max()
    lat, lon = test_points()

    # the default backend for coordinates is shtools, even if ducc0 is the
    # preferred backend
    n = ncalls()
    values = clm.expand(lat=lat, lon=lon)
    if ncalls() != n:
        raise RuntimeError('The default backend used ducc0.')
    if not np.array_equal(values,
                          clm.expand(lat=lat, lon=lon, backend='shtools')):
        raise RuntimeError('The default backend differs from shtools.')

    # backend='ducc' uses ducc0 for every input type
    for name, x, y in (('3 points', lat[:3], lon[:3]),
                       ('scalar', float(lat[4]), float(lon[4])),
                       ('list', list(lat), list(lon))):
        n = ncalls()
        values = clm.expand(lat=x, lon=y, backend='ducc')
        if ncalls() != n + 1:
            raise RuntimeError('ducc0 was not used for {}.'.format(name))
        check(name, values, clm.expand(lat=x, lon=y, backend='shtools'),
              fmax)

    # lists of unequal length are truncated to the shorter one
    for la, lo in ((list(lat), list(lon[:-3])), (list(lat[:-3]), list(lon))):
        check('unequal lists', clm.expand(lat=la, lon=lo, backend='ducc'),
              clm.expand(lat=la, lon=lo, backend='shtools'), fmax)

    # NaN and infinite coordinates give NaN
    la = lat.copy()
    lo = lon.copy()
    la[[3, 20]] = [np.nan, np.inf]
    lo[[7, 21]] = [np.nan, -np.inf]
    ducc = clm.expand(lat=la, lon=lo, backend='ducc')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        shtools = clm.expand(lat=la, lon=lo, backend='shtools')
    nan = np.isnan(shtools)
    if not np.array_equal(np.isnan(ducc), nan) or nan.sum() != 4:
        raise RuntimeError('NaN values differ from shtools.')
    check('NaN coordinates', ducc[~nan], shtools[~nan], fmax)

    # masked arrays
    mask = np.arange(lat.size) % 3 == 0
    la = np.ma.masked_array(lat, mask=mask)
    lo = np.ma.masked_array(lon, mask=~mask)
    ducc = clm.expand(lat=la, lon=lo, backend='ducc')
    shtools = clm.expand(lat=la, lon=lo, backend='shtools')
    if not (type(ducc) is type(shtools) and
            np.array_equal(np.ma.getmaskarray(ducc),
                           np.ma.getmaskarray(shtools))):
        raise RuntimeError('Masked array output differs from shtools.')
    check('masked arrays', ducc.data, shtools.data, fmax)

    # arrays of the same size and different shape, invalid backend and
    # number of threads
    try:
        clm.expand(lat=lat.reshape(2, -1), lon=lon, backend='ducc')
    except ValueError:
        pass
    else:
        raise RuntimeError('No error for lat and lon of different shape.')
    try:
        clm.expand(lat=10., lon=20., backend='none')
    except RuntimeError:
        pass
    else:
        raise RuntimeError('No error for an invalid backend.')
    nthreads = ducc0_wrapper.nthreads
    synthesis_general = ducc0_wrapper.ducc0.sht.synthesis_general
    received = []

    def recorded(**kwargs):
        received.append(kwargs['nthreads'])
        return synthesis_general(**kwargs)

    ducc0_wrapper.ducc0.sht.synthesis_general = recorded
    try:
        clm.expand(lat=10., lon=20., backend='ducc', nthreads=3)
    finally:
        ducc0_wrapper.ducc0.sht.synthesis_general = synthesis_general
        ducc0_wrapper.set_nthreads(nthreads)
    if not received or set(received) != {3}:
        raise RuntimeError('synthesis_general received nthreads = {}.'
                           .format(received))


def main():
    if not ducc0_wrapper.available():
        print('ducc0 is not available: test skipped.')
        return

    count_calls()
    lat, lon = test_points()
    for kind in ('real', 'complex'):
        for normalization in ('4pi', 'ortho', 'schmidt', 'unnorm'):
            # unnormalized Legendre functions are accurate only to about
            # degree 15
            lmaxes = (15,) if normalization == 'unnorm' else (15, 100)
            for csphase in (1, -1):
                for lmax in lmaxes:
                    degrees = np.arange(lmax + 1, dtype=np.float64)
                    degrees[0] = 1.
                    clm = pysh.SHCoeffs.from_random(degrees**(-2), seed=lmax,
                                                    kind=kind)
                    clm = clm.convert(normalization=normalization,
                                      csphase=csphase)
                    for lmax_calc in (lmax, lmax // 3, 0):
                        label = ('{:7s} {:7s} csphase={:2d} lmax={:3d} '
                                 'lmax_calc={:3d}'
                                 .format(kind, normalization, csphase, lmax,
                                         lmax_calc))
                        err = test_coeffs(clm, lmax_calc, lat, lon, label)
                        print('{}: maximum relative error = {:e}'
                              .format(label, err))

    if NCALLS['MakeGridPoints'] == 0 or NCALLS['MakeGridPointsC'] == 0:
        raise RuntimeError('ducc0 point evaluation was not used: {}'
                           .format(NCALLS))

    for kind in ('real', 'complex'):
        test_special_cases(kind)
        print('{:7s} special cases: passed'.format(kind))


if __name__ == "__main__":
    main()
