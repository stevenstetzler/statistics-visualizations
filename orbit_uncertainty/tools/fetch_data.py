#!/usr/bin/env python3
"""Fetch the inputs for the orbit-uncertainty page from JPL (stdlib only).

For each object:
  * SBDB (ssd-api.jpl.nasa.gov/sbdb.api): the orbit solution, its covariance
    (osculating elements e, q, tp, node, peri, i [, A1, A2, A3]) and the
    non-gravitational model parameters.
  * Horizons (ssd.jpl.nasa.gov/api/horizons.api): heliocentric ecliptic-J2000
    state vectors of the object with 1-sigma uncertainties (XYZ and ACN) on a
    uniform grid, and positions of the Sun's perturbers over the same window,
    which the page interpolates to integrate the orbit in the browser.

Usage:  python3 tools/fetch_data.py            (writes data/*.json)
"""
import json, os, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'data')

OBJECTS = [
    # key, SBDB search string, Horizons COMMAND, end of window (TDB), output intervals
    dict(key='apophis', sstr='99942', cmd='99942;', stop='2031-01-01', n=240,
         blurb='Well-observed (18 years of optical and radar data), but passes 38,000 km from Earth on 2029 April 13.'),
    dict(key='2024yr4', sstr='2024 YR4', cmd='DES=2024 YR4;', stop='2034-01-01', n=240,
         blurb='About 14 months of data. Passes Earth in December 2028 and the Moon in December 2032.'),
    dict(key='2008jl3', sstr='2008 JL3', cmd='DES=2008 JL3;', stop='2013-05-01', n=240,
         blurb='Observed for only 7 days in 2008, then lost. The orbit is poorly constrained.'),
]

# perturbers: Horizons id, centre, step in days, significant digits kept.  Positions only (8-point
# Lagrange interpolation in the page).  Moon is geocentric.
BODIES = [
    ('mercury', '199', '500@10', 2, 11), ('venus', '299', '500@10', 4, 11),
    ('earth', '399', '500@10', 1, 12), ('moon', '301', '500@399', 1, 9),
    ('mars', '4', '500@10', 8, 11), ('jupiter', '5', '500@10', 32, 11),
    ('saturn', '6', '500@10', 32, 11), ('uranus', '7', '500@10', 32, 11),
    ('neptune', '8', '500@10', 32, 11),
]


def get(url, params):
    q = urllib.parse.urlencode(params, quote_via=urllib.parse.quote)
    for k in range(5):
        try:
            with urllib.request.urlopen(url + '?' + q, timeout=120) as r:
                return r.read().decode()
        except Exception as e:  # noqa
            print('  retry', k, e); time.sleep(2 * (k + 1))
    raise RuntimeError('failed: ' + url)


def horizons(cmd, center, start, stop, step, table):
    p = dict(format='json', COMMAND=f"'{cmd}'", EPHEM_TYPE='VECTORS', CENTER=f"'{center}'",
             START_TIME=f"'{start}'", STOP_TIME=f"'{stop}'", STEP_SIZE=f"'{step}'",
             VEC_TABLE=f"'{table}'", REF_PLANE='ECLIPTIC', REF_SYSTEM='ICRF', OUT_UNITS='AU-D',
             CSV_FORMAT='YES', VEC_LABELS='NO', OBJ_DATA='NO', TIME_TYPE='TDB')
    txt = json.loads(get('https://ssd.jpl.nasa.gov/api/horizons.api', p))['result']
    if '$$SOE' not in txt:
        raise RuntimeError(txt[:2000])
    rows = []
    for line in txt.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines():
        f = [s.strip() for s in line.split(',')]
        rows.append([float(f[0])] + [float(v) for v in f[2:] if v])
    return rows, txt


def jd_to_iso(jd):
    # TDB calendar date for Horizons (JD -> 'YYYY-MM-DD HH:MM:SS.sss')
    z = int(jd + 0.5); f = jd + 0.5 - z
    a = z if z < 2299161 else z + 1 + (al := int((z - 1867216.25) / 36524.25)) - al // 4
    b = a + 1524; c = int((b - 122.1) / 365.25); d = int(365.25 * c); e = int((b - d) / 30.6001)
    day = b - d - int(30.6001 * e); month = e - 1 if e < 14 else e - 13; year = c - 4716 if month > 2 else c - 4715
    s = f * 86400
    return f'{year:04d}-{month:02d}-{day:02d} {int(s // 3600):02d}:{int(s % 3600 // 60):02d}:{s % 60:06.3f}'


def main():
    os.makedirs(OUT, exist_ok=True)
    for ob in OBJECTS:
        print('==', ob['key'])
        sb = json.loads(get('https://ssd-api.jpl.nasa.gov/sbdb.api',
                            dict(sstr=ob['sstr'], cov='mat', **{'full-prec': '1'})))
        orb, cov = sb['orbit'], sb['orbit']['covariance']
        el = {e['label']: float(e['value']) for e in cov['elements']}
        sig = {e['label']: float(e['sigma']) for e in cov['elements']}
        ng = {m['name']: float(m['value']) for m in orb.get('model_pars', [])}
        t0 = float(cov['epoch'])
        start = jd_to_iso(t0)
        rows, txt = horizons(ob['cmd'], '500@10', start, ob['stop'], str(ob['n']), '2xa')
        # check that Horizons used the same solution as SBDB
        src = txt.split('{source: ')[1].split('}')[0]
        d = dict(
            key=ob['key'], name=sb['object']['fullname'].strip(), spkid=sb['object']['spkid'],
            blurb=ob['blurb'],
            sbdb=dict(orbit_id=orb['orbit_id'], soln_date=orb['soln_date'], first_obs=orb.get('first_obs'),
                      last_obs=orb.get('last_obs'), data_arc=orb.get('data_arc'), n_obs_used=orb.get('n_obs_used'),
                      condition_code=orb.get('condition_code'), epoch=t0, labels=cov['labels'],
                      elements=el, sigma=sig, cov=[[float(v) for v in r] for r in cov['data']],
                      nongrav=ng),
            horizons=dict(source=src, frame='heliocentric ecliptic J2000 (ICRF), au, au/d, TDB',
                          cols=['jd', 'x', 'y', 'z', 'vx', 'vy', 'vz', 'sx', 'sy', 'sz', 'svx', 'svy', 'svz',
                                'sa', 'sc', 'sn', 'sva', 'svc', 'svn'],
                          rows=rows),
            bodies={},
            fetched=time.strftime('%Y-%m-%d'),
        )
        print('  SBDB', d['name'], 'orbit', orb['orbit_id'], '| Horizons', src, '| rows', len(rows))
        pad = 8 * 32  # Lagrange stencil margin
        for name, bid, cen, step, digits in BODIES:
            pr, _ = horizons(bid, cen, jd_to_iso(t0 - pad), jd_to_iso(rows[-1][0] + pad), f'{step}d', '1')
            d['bodies'][name] = dict(t0=pr[0][0], step=step,
                                     xyz=[float(f'{v:.{digits}g}') for r in pr for v in r[1:4]])
            print('  ', name, len(pr))
        with open(os.path.join(OUT, ob['key'] + '.json'), 'w') as f:
            json.dump(d, f, separators=(',', ':'))
        print('  wrote', os.path.getsize(os.path.join(OUT, ob['key'] + '.json')), 'bytes')


if __name__ == '__main__':
    main()
