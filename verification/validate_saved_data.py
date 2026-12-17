"""Inspect saved high-precision spectra and outer-boundary formulas without root finding."""
from pathlib import Path
import csv
import json
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'supplement/data'
mp.mp.dps = 120


def read(name):
    with (DATA / name).open(encoding='utf8', newline='') as stream:
        return list(csv.DictReader(stream))


def number(value):
    return mp.nstr(value, 16)


def main():
    rows = read('v13_1_residuals_latest.csv')
    threshold = [r for r in rows if r['regime'] == 'THRESHOLD']
    assert len(rows) == 123 and len(threshold) == 101
    assert len({(r['g'], r['sigma'], r['n']) for r in rows}) == 123
    assert all((int(r['n']) >= 1 and mp.mpf(r['p0']) < mp.mpf('.15'))
               == (r['regime'] == 'THRESHOLD') for r in rows)
    counts = {key: sum(r[key] == 'RESOLVED' for r in rows)
              for key in ['status_R0', 'status_Qp', 'status_Q0', 'status_T0']}
    assert list(counts.values()) == [101, 101, 101, 100]
    coefficients = {(r['g'], r['sigma']): r for r in read('v13_1_coefficients.csv')}
    for r in rows:
        g, p, p0, A, B = (mp.mpf(r[k]) for k in ['g', 'p', 'p0', 'A', 'B'])
        s2 = g - mp.mpf('.25')
        assert abs(A - g/(4*s2*(1+s2))) < mp.mpf('1e-70')
        assert abs(mp.mpf(r['two_A_sq']) - 2*A*A) < mp.mpf('1e-70')
        assert B == mp.mpf(coefficients[r['g'], r['sigma']]['B_sigma'])
        for field, argument in [('R_p', p), ('R_0', p0)]:
            recalculated = mp.log(p/p0) - A*argument**2*mp.log(argument) - B*argument**2
            tolerance = max(mp.mpf(r['delta_' + field]), mp.mpf('1e-75'))
            assert abs(recalculated - mp.mpf(r[field])) <= tolerance
    endpoints = []
    for g in dict.fromkeys(r['g'] for r in rows):
        for sigma in ['0', '1']:
            pair = sorted([r for r in threshold if (r['g'], r['sigma']) == (g, sigma)],
                          key=lambda r: int(r['n']))
            r = pair[-1]
            scale = mp.mpf(r['two_A_sq'])
            endpoints.append(dict(g=g, sigma=sigma, n=r['n'],
                                  Q0_over_C=number(mp.mpf(r['Q_0']) / scale),
                                  Qp_over_C=number(mp.mpf(r['Q_p']) / scale),
                                  T0=number(mp.mpf(r['T_0_diag']))))
    # Saved solver records contain separate cutoff changes and method discrepancies.
    raw = read('v10_eigenvalues.csv') + read('v13_extra_eigenvalues.csv')
    latest = {(r['g'], r['sigma'], r['n']): r for r in raw}
    assert len(latest) == 123
    for r in latest.values():
        expected = max(mp.mpf(r[k]) for k in ['err_m1', 'err_m2'])
        difference = abs(mp.mpf(r['p_m1']) - mp.mpf(r['p_m2']))
        estimate = mp.mpf(r['p_err_est'])
        # Error strings are rounded separately to eight significant figures.
        assert estimate >= max(expected, difference) * mp.mpf('.9999998')
    unresolved = [dict(g=r['g'], sigma=r['sigma'], n=r['n'],
                       relative_T0_uncertainty=number(abs(mp.mpf(r['delta_T_0']) /
                                                         mp.mpf(r['T_0_diag']))))
                  for r in threshold if r['status_T0'] != 'RESOLVED']
    # Compare boundary logarithmic derivatives at stored roots. No integration of
    # the eigenvalue ODE and no root adjustment is performed here.
    boundary = []
    mp.mp.dps = 60
    for key in [('0.5', '0', '6'), ('5', '1', '8')]:
        r = latest[key]
        g, p, Y = (mp.mpf(r[k]) for k in ['g', 'p_m1', 'Y1'])
        order = mp.j * mp.sqrt(g - mp.mpf('.25'))
        K = mp.besselk(order, Y)
        dK = -(mp.besselk(order - 1, Y) + mp.besselk(order + 1, Y)) / 2
        bessel = mp.re(mp.mpf('.5') / Y + dK / K)
        u = Y / p
        v = g / (1 + u*u)
        vp = -2*g*u / (1 + u*u)**2
        vpp = 2*g*(3*u*u - 1) / (1 + u*u)**3
        k = mp.sqrt(p*p - v)
        kp = -vp / (2*k)
        kpp = (-vpp - 2*kp*kp) / (2*k)
        wkb = (-k - kp/(2*k) + (3*kp*kp - 2*k*kpp)/(8*k**3)) / p
        boundary.append(dict(g=key[0], sigma=key[1], n=key[2], Y=number(Y),
                             dimensionless_Bessel_logderivative=number(bessel),
                             dimensionless_WKB_logderivative=number(wkb),
                             difference=number(wkb-bessel),
                             leading_Lorentzian_boundary_scale=number(g*p*p/(2*Y**4))))
    result = dict(unique_levels=len(rows), threshold_levels=len(threshold),
                  resolution_counts=counts, unresolved_T0=unresolved,
                  deepest_saved_diagnostics=endpoints,
                  outer_boundary_formula_comparison=boundary,
                  scope='Stored-root diagnostics and boundary formulas only. '
                        'Boundary scales are asymptotic diagnostics, not eigenvalue error bounds.')
    output = Path(__file__).resolve().parent / 'saved_data_validation.json'
    output.write_text(json.dumps(result, indent=2), encoding='utf8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
