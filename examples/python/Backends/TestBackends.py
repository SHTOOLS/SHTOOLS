"""
This script compares the complex spherical harmonic transforms of the ducc
and shtools backends for all normalizations and Condon-Shortley phases.
"""
import numpy as np
import pyshtools as pysh


# ==== MAIN FUNCTION ====

def main():
    if not pysh.backends.ducc0_wrapper.available():
        print('ducc0 is not installed: skipping backend comparison.')
        return
    for lmax in (10, 7):
        test_complex_transforms(lmax)
    test_complex_transforms(10, lmax_calc=6)
    test_complex_roundtrip(10)
    test_complex_class_roundtrip(7)


# ==== TEST FUNCTIONS ====

def _l2error(a, b):
    return np.sqrt(np.sum(np.abs(a - b)**2) / np.sum(np.abs(b)**2))


def _check(name, a, b, tol=1.e-12):
    error = _l2error(a, b)
    print('{:s}: L2 error = {:e}'.format(name, error))
    if error > tol:
        raise Exception('{:s}: L2 error = {:e} exceeds {:e}'
                        .format(name, error, tol))


def _random_cilm(lmax, rng):
    cilm = (rng.standard_normal((2, lmax + 1, lmax + 1)) +
            1j * rng.standard_normal((2, lmax + 1, lmax + 1)))
    cilm[1, :, 0] = 0.
    for l in range(lmax + 1):
        cilm[:, l, l + 1:] = 0.
    return cilm


def _convert(cilm, normalization, csphase):
    # Unit unnormalized coefficients give grids that are dominated by the
    # high orders, so start from 4pi coefficients of order one.
    return pysh.SHCoeffs.from_array(cilm).convert(
        normalization=normalization, csphase=csphase).to_array()


def test_complex_transforms(lmax, lmax_calc=None):
    print('\n---- comparing complex transforms of ducc and shtools, '
          'lmax = {}, lmax_calc = {} ----'.format(lmax, lmax_calc))
    ducc = pysh.backends.backend_module('ducc')
    shtools = pysh.backends.backend_module('shtools')

    rng = np.random.default_rng(12345)
    cilm = _random_cilm(lmax, rng)
    nlat = 2 * lmax + 2
    griddh = (rng.standard_normal((nlat, 2 * nlat)) +
              1j * rng.standard_normal((nlat, 2 * nlat)))
    zero, w = shtools.SHGLQ(lmax)
    gridglq = (rng.standard_normal((lmax + 1, 2 * lmax + 1)) +
               1j * rng.standard_normal((lmax + 1, 2 * lmax + 1)))

    for norm in (1, 2, 3, 4):
        for csphase in (1, -1):
            kwargs = dict(norm=norm, csphase=csphase, lmax_calc=lmax_calc)
            case = 'norm = {:d}, csphase = {:2d}'.format(norm, csphase)
            for sampling in (1, 2):
                for extend in (False, True):
                    _check('MakeGridDHC, sampling = {:d}, extend = {:d}, {:s}'
                           .format(sampling, extend, case),
                           ducc.MakeGridDHC(cilm, sampling=sampling,
                                            extend=extend, **kwargs),
                           shtools.MakeGridDHC(cilm, sampling=sampling,
                                               extend=extend, **kwargs))
                grid = griddh[:, ::3 - sampling]
                _check('SHExpandDHC, sampling = {:d}, {:s}'
                       .format(sampling, case),
                       ducc.SHExpandDHC(grid, sampling=sampling, **kwargs),
                       shtools.SHExpandDHC(grid, sampling=sampling, **kwargs))
            for extend in (False, True):
                _check('MakeGridGLQC, extend = {:d}, {:s}'
                       .format(extend, case),
                       ducc.MakeGridGLQC(cilm, zero, extend=extend, **kwargs),
                       shtools.MakeGridGLQC(cilm, zero, extend=extend,
                                            **kwargs))
            _check('SHExpandGLQC, {:s}'.format(case),
                   ducc.SHExpandGLQC(gridglq, w, zero, **kwargs),
                   shtools.SHExpandGLQC(gridglq, w, zero, **kwargs))


def test_complex_roundtrip(lmax):
    print('\n---- complex synthesis and analysis round trip with ducc, '
          'lmax = {} ----'.format(lmax))
    ducc = pysh.backends.backend_module('ducc')
    cilm4pi = _random_cilm(lmax, np.random.default_rng(54321))
    zero, w = pysh.backends.backend_module('shtools').SHGLQ(lmax)
    for norm, normalization in enumerate(('4pi', 'schmidt', 'unnorm',
                                          'ortho'), start=1):
        for csphase in (1, -1):
            kwargs = dict(norm=norm, csphase=csphase)
            case = 'norm = {:d}, csphase = {:2d}'.format(norm, csphase)
            cilm = _convert(cilm4pi, normalization, csphase)
            grid = ducc.MakeGridDHC(cilm, sampling=2, **kwargs)
            _check('DHC round trip, {:s}'.format(case),
                   ducc.SHExpandDHC(grid, sampling=2, **kwargs), cilm)
            grid = ducc.MakeGridGLQC(cilm, zero, **kwargs)
            _check('GLQC round trip, {:s}'.format(case),
                   ducc.SHExpandGLQC(grid, w, zero, **kwargs), cilm)


def test_complex_class_roundtrip(lmax):
    print('\n---- complex unnormalized SHCoeffs and SHGrid round trip, '
          'lmax = {} ----'.format(lmax))
    cilm4pi = _random_cilm(lmax, np.random.default_rng(2468))
    for csphase in (1, -1):
        cilm = _convert(cilm4pi, 'unnorm', csphase)
        clm = pysh.SHCoeffs.from_array(cilm, normalization='unnorm',
                                       csphase=csphase)
        for backend in ('ducc', 'shtools'):
            for grid in ('DH', 'DH2', 'GLQ'):
                grd = clm.expand(grid=grid, backend=backend)
                clm2 = grd.expand(normalization='unnorm', csphase=csphase,
                                  backend=backend)
                _check('{:s} round trip, backend = {:s}, csphase = {:2d}'
                       .format(grid, backend, csphase),
                       clm2.to_array(), cilm)


# ==== EXECUTE SCRIPT ====
if __name__ == "__main__":
    main()
