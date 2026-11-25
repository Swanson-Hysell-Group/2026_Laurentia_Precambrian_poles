"""Build the revised MagIC contribution for the Nonesuch Shale and Freda Sandstone of Henry et al. (1977).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026).

Henry, S. G., Mauk, F. J., & Van der Voo, R. (1977). Paleomagnetism of the upper Keweenawan
sediments: Nonesuch Shale and Freda Sandstone. Canadian Journal of Earth Sciences 14,
1128-1138. doi:10.1139/e77-103 (specimen directions from the Henry, 1976, MSc thesis,
University of Michigan).

Fuentes, A. J., Fairchild, L. M., Hodgin, E. B., Alemu, T., & Swanson-Hysell, N. L. (2025).
Termination of Laurentia's rapid plate motion at the start of the Grenvillian Orogeny.
Journal of Geophysical Research: Solid Earth 130, e2025JB031794. doi:10.1029/2025JB031794.

The published contribution earthref.org/MagIC/16450 holds the sites, samples and specimens of
Henry et al. (1977) (no measurements, no locations table). This build reads the archived copy
``../magic_contribution_16450.txt`` and writes a revised version.

Structure and interpretation
----------------------------
- Henry et al. (1977) collected 58 hand samples (127 specimens) at 31 sites on either side of
  the Porcupine Mountain uplift, Michigan: 25 at its eastern end (Big Iron River, Lake
  Superior shoreline, Silver City) and 6 in the Presque Isle Syncline at its western end
  (Presque Isle River). The sites are grouped into two locations by formation: 20 Freda
  Sandstone sites (lower Freda Formation) and 11 Nonesuch Shale sites (Henry et al., 1977,
  Table 1; site 40, 15 m above the Nonesuch-Freda contact, is a Freda site). Each site's
  locality is named in its description.
- Site rows: the primary (PRIM, high-temperature specularite) site means of Henry et al.
  (1977, Table 1), with the number of specimens used, the stratigraphic position relative to
  the Nonesuch-Freda contact (height, m) and the site VGP calculated from the tilt-corrected
  direction at the site coordinates of 16450. These reproduce the site poles of Table 1 to
  about 0.1 degree; Table 1 prints the pole latitudes of sites 14 and 34 in the other
  hemisphere. Secondary (SEC, pigmentary hematite) site means of the 13 Freda sites with SEC
  specimen directions are added, calculated from the specimen directions (Henry, 1976).
- Freda Formation location, four pole rows:
  (1) the pole used in the Swanson-Hysell et al. (2026) compilation: Fisher mean of the
      virtual geomagnetic poles of the 85 tilt-corrected PRIM specimen directions of the 20
      Freda sites (the specimens of Henry's site means; 18Z and NS17, with declinations
      below 240 degrees, are not used), each calculated at its site's coordinates.
      Following Fuentes et al. (2025), each specimen direction is treated as a reading of
      the field, the specimens of a site spanning slight stratigraphic intervals;
  (2) the Freda Sandstone pole of Henry et al. (1977, Table 3) from the mean direction
      (GPMDB 2051, which lists the pole recalculated from the 20 site means);
  (3) the SVEI inclination-shallowing-corrected Kent mean pole of Fuentes et al. (2025,
      Table 1), with the ellipse axes as given by their code;
  (4) the secondary-component pole of Henry et al. (1977, Table 3) (GPMDB 2052).
  Nonesuch Formation location: the Nonesuch Shale pole of Henry et al. (1977, Table 3)
  (GPMDB 2053, which lists the pole recalculated from the 11 site means).
- Field tests: the bootstrap fold test of Fuentes et al. (2025) on the combined Freda
  Formation data, including these, is positive for the specularite (95-102% unfolding) and
  pigmentary hematite (97-104%) components: fold_test F+ on the Freda poles.
- Ages are depositional ages from the Oronto Group age model of Fuentes et al. (2025,
  Table 1): lower Freda 1075.2 Ma (1063.3-1084.8), Nonesuch 1077.3 Ma (1066.3-1085.5).
- Other fixes to 16450: longitudes in degrees east; Shale (not in the vocabulary) as
  Mudstone; site specimen lists of Nonesuch sites 10 and 11 and the samples of specimens
  35a, 37a, 38a and 38b linked to the samples table; specimen counts of sites 16, 18, 32
  and 34 set to the specimens used (Table 1); sample method codes (FS-H, hand samples;
  SO-NO, orientation method not stated) and citations.

Outputs: ``../Henry1977_Nonesuch_Freda_<DD.Mon.YYYY>.txt`` (combined upload file) and the
``locations``, ``sites``, ``samples`` and ``specimens`` tables in ``..``.
Run from any directory: ``python build_lower_freda.py``.
"""
import io
import json
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.ipmag as ipmag
import pmagpy.pmag as pmag

HERE = os.path.dirname(os.path.abspath(__file__))
POLE_DIR = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(POLE_DIR))
SOURCE = os.path.join(POLE_DIR, 'magic_contribution_16450.txt')
NORDIC = os.path.join(REPO, 'data', 'nordic_summaries', '1075_Lower_Freda.csv')
DATA_MODEL = os.path.join(os.path.dirname(os.path.dirname(pmag.__file__)), 'pmagpy',
                          'data_model', 'data_model.json')
SEP = '>>>>>>>>>>'
CIT = 'This study'
FUENTES2025 = '10.1029/2025JB031794'

LOC = {'Freda': 'Freda Formation, Porcupine Mountains',
       'Nonesuch': 'Nonesuch Formation, Porcupine Mountains'}
AGE = {'Freda': dict(age='1075.2', age_low='1063.3', age_high='1084.8', age_unit='Ma'),
       'Nonesuch': dict(age='1077.3', age_low='1066.3', age_high='1085.5', age_unit='Ma')}
GEOG = dict(continent_ocean='North America', country='United States of America',
            state_province='Michigan')
SPECIMEN_SAMPLE = {'35a': 'NS35', '37a': 'NS37', '38a': 'NS38', '38b': 'NS38'}
SITE_SPECIMENS = {'10': '35a', '11': '37a:38a:38b'}
LOCALITY_TEXT = {
    'Big Iron River': 'Big Iron River, eastern end of the Porcupine Mountain uplift',
    'Lake Superior Shoreline': 'Lake Superior shoreline, eastern end of the Porcupine '
                               'Mountain uplift',
    'Silver City': 'Lake Superior shoreline near Silver City, eastern end of the Porcupine '
                   'Mountain uplift',
    'Presque Isle River': 'Presque Isle River in the Presque Isle Syncline, western end of '
                          'the Porcupine Mountain uplift'}

# Henry et al. (1977), Table 1: site -> (position in m relative to the Nonesuch-Freda
# contact, specimens used)
TABLE1 = {
    '17': (667, 4), '22': (645, 2), '23': (628, 2), '24': (615, 4), '16': (612, 6),
    '21': (594, 4), '20': (579, 4), '15': (557, 9), '14': (535, 9), '13': (515, 4),
    '12': (486, 3), '18': (407, 5), '19': (271, 4), '6': (84, 3), '35': (73, 3),
    '5': (52, 3), '34': (28, 6), '4': (21, 4), '40': (15, 4), '3': (9, 2),
    '2': (-17, 3), '7': (-47, 1), '8': (-65, 5), '9': (-81, 3), '33': (-100, 4),
    '10': (-122, 1), '32': (-137, 1), '11': (-138, 3), '31': (-167, 1), '30': (-183, 1),
    '41': (-200, 4)}

# Table 1 site poles that differ in hemisphere from the VGP of the tabulated direction
TABLE1_POLE_NOTE = {
    '14': ' The VGP is calculated from the direction; Table 1 lists the site pole as 181.8 E, '
          '2.0 N.',
    '34': ' The VGP is calculated from the direction; Table 1 lists the site pole as 194.5 E, '
          '12.4 N.'}

# Henry et al. (1977), Table 3: N, k, a95, dec, inc, plon, plat, dp, dm
HENRY_FREDA = (85, 31, 3, 271.3, 0.7, 179.5, 1.2, 1.4, 2.8)
HENRY_SECONDARY = (34, 81, 3, 280.6, -9.5, 169.2, 3.7, 1.4, 2.7)
HENRY_NONESUCH = (27, 22, 6, 279.8, 9.8, 176.5, 10.3, 3.1, 6.2)
# Fuentes et al. (2025), Table 1 and study code output: SVEI-corrected Kent mean pole
KENT = dict(lon=179.8, lat=1.3, zdec=88.2, zinc=50.6, zeta=2.6, edec=270.8, einc=39.4, eta=2.5)

# compilation pole (lat, lon, A95, N) and specimen mean direction (dec, inc, a95, k)
EXPECT_POLE = (1.2, 179.7, 2.4, 85)
EXPECT_DIR = (271.3, 0.7, 2.8, 30.7)


def read_blocks(path):
    """Return {table: body} of a combined MagIC file (BOM and CRLF line ends removed)."""
    with open(path, encoding='utf-8-sig') as f:
        text = f.read()
    blocks = {}
    for chunk in text.split(SEP):
        chunk = chunk.strip('\n')
        if chunk:
            marker, _, body = chunk.partition('\n')
            blocks[marker.strip().split('\t')[-1]] = body
    return blocks


def to_df(body):
    return pd.read_csv(io.StringIO(body), sep='\t', dtype=str, keep_default_na=False)


def fmt(x, nd=1):
    return f'{x:.{nd}f}'


def fix_samples_specimens(samples, specimens):
    samples = samples.copy()
    samples['method_codes'] = 'FS-H:SO-NO'
    samples['citations'] = CIT
    specimens = specimens.copy()
    specimens['sample'] = specimens['sample'].replace(SPECIMEN_SAMPLE)
    assert set(specimens['sample']) <= set(samples['sample'])
    return samples, specimens


def specimen_frame(specimens, samples, sites):
    sp = specimens.merge(samples[['sample', 'site']], on='sample', how='left')
    assert sp['site'].notna().all()
    sp = sp.merge(sites[['site', 'lat', 'lon']], on='site')
    for c in ('dir_dec', 'dir_inc', 'lat', 'lon'):
        sp[c] = pd.to_numeric(sp[c])
    sp['lon'] = sp['lon'] % 360
    return sp


def fix_sites(sites, sp):
    """PRIM site rows of 16450, revised; plus SEC site means of the Freda sites."""
    sites = sites.copy()
    sites.loc[sites['site'] == '40', ['formation', 'lithologies']] = ['Freda', 'Sandstone']
    sites['lithologies'] = sites['lithologies'].replace('Shale', 'Mudstone')
    for site, specs in SITE_SPECIMENS.items():
        sites.loc[sites['site'] == site, 'specimens'] = specs
    sites['lon'] = [f'{float(x) % 360:.3f}' for x in sites['lon']]
    locality = dict(zip(sites['site'], sites['location']))
    sites['location'] = sites['formation'].map(LOC)
    for formation, age in AGE.items():
        rows = sites['formation'] == formation
        for k, v in age.items():
            sites.loc[rows, k] = v
    sites['citations'] = CIT
    sites['height'] = [str(TABLE1[s][0]) for s in sites['site']]
    sites['dir_n_specimens'] = [str(TABLE1[s][1]) for s in sites['site']]
    sites['dir_n_samples'] = sites['dir_n_specimens']   # one specimen per sample in 16450
    sites['vgp_lat'], sites['vgp_lon'] = '', ''
    for i, r in sites.iterrows():
        plon, plat = pmag.dia_vgp(float(r['dir_dec']), float(r['dir_inc']), 0,
                                  float(r['lat']), float(r['lon']))[:2]
        sites.loc[i, ['vgp_lat', 'vgp_lon']] = [fmt(plat, 2), fmt(plon, 2)]
    sites['description'] = [
        (f"{LOCALITY_TEXT[locality[s]]}; {abs(TABLE1[s][0])} m "
         f"{'above' if TABLE1[s][0] > 0 else 'below'} the Nonesuch-Freda contact. Site mean of "
         'the primary (PRIM) high-temperature specularite component of Henry et al. (1977, '
         'Table 1).' + TABLE1_POLE_NOTE.get(s, '')) for s in sites['site']]

    sec = sp[(sp['dir_comp'] == 'SEC') & (sp['dir_tilt_correction'] == '100')
             & (sp['description'] == 'Freda sandstone')]
    rows = []
    for site, g in sec.groupby('site', sort=False):
        base = sites[sites['site'] == site].iloc[0].to_dict()
        n = len(g)
        if n > 1:
            m = ipmag.fisher_mean(dec=g['dir_dec'].tolist(), inc=g['dir_inc'].tolist())
            stats = dict(dir_alpha95=fmt(m['alpha95']), dir_k=fmt(m['k'], 0))
        else:
            m = dict(dec=g['dir_dec'].iloc[0], inc=g['dir_inc'].iloc[0])
            stats = dict(dir_alpha95='', dir_k='')
        plon, plat = pmag.dia_vgp(m['dec'], m['inc'], 0, float(base['lat']),
                                  float(base['lon']))[:2]
        base.update(stats, specimens=':'.join(g['specimen']),
                    samples=':'.join(dict.fromkeys(g['sample'])), dir_comp_name='SEC',
                    dir_dec=fmt(m['dec']), dir_inc=fmt(m['inc']), dir_n_specimens=str(n),
                    dir_n_samples=str(g['sample'].nunique()), vgp_lat=fmt(plat, 2),
                    vgp_lon=fmt(plon, 2))
        base['description'] = (
            f"{LOCALITY_TEXT[locality[site]]}; {abs(TABLE1[site][0])} m above the "
            'Nonesuch-Freda contact. Site mean of the secondary (SEC) pigmentary hematite '
            'component, calculated from the specimen directions (Henry, 1976); Henry et al. '
            '(1977) tabulate the primary component only.')
        rows.append(base)
    sites = pd.concat([sites, pd.DataFrame(rows)], ignore_index=True).fillna('')
    order = {s: i for i, s in enumerate(TABLE1)}
    sites = sites.sort_values(['site', 'dir_comp_name'],
                              key=lambda c: c.map(order) if c.name == 'site' else c)
    return sites.reset_index(drop=True), len(rows)


def compilation_pole(sp, sites):
    drm = sp[(sp['description'] == 'Freda sandstone') & (sp['dir_comp'] == 'PRIM')
             & (sp['dir_tilt_correction'] == '100') & (sp['dir_dec'] > 240)]
    vgps = np.array([pmag.dia_vgp(d, i, 0, la, lo)[:2] for d, i, la, lo in
                     zip(drm['dir_dec'], drm['dir_inc'], drm['lat'], drm['lon'])])
    pole = ipmag.fisher_mean(vgps[:, 0].tolist(), vgps[:, 1].tolist())
    direction = ipmag.fisher_mean(dec=drm['dir_dec'].tolist(), inc=drm['dir_inc'].tolist())
    freda_sites = sites.loc[(sites['formation'] == 'Freda') & (sites['dir_comp_name'] == 'PRIM'),
                            'site'].tolist()
    assert set(drm['site']) == set(freda_sites) and len(freda_sites) == 20
    got_pole = (round(pole['inc'], 1), round(pole['dec'], 1), round(pole['alpha95'], 1),
                int(pole['n']))
    got_dir = tuple(round(direction[k], 1) for k in ('dec', 'inc', 'alpha95', 'k'))
    assert got_pole == EXPECT_POLE, got_pole
    assert got_dir == EXPECT_DIR, got_dir
    nordic = pd.read_csv(NORDIC, encoding='utf-8-sig').iloc[0]
    assert (nordic['PLAT'], nordic['PLONG'], nordic['A95'], nordic['N']) == EXPECT_POLE, \
        nordic[['PLAT', 'PLONG', 'A95', 'N']]
    sec = sp[(sp['dir_comp'] == 'SEC') & (sp['dir_tilt_correction'] == '100')
             & (sp['description'] == 'Freda sandstone')]
    m = ipmag.fisher_mean(dec=sec['dir_dec'].tolist(), inc=sec['dir_inc'].tolist())
    assert (len(sec), round(m['dec'], 1), round(m['inc'], 1)) == (34, 280.6, -9.5)
    print(f'-I- compilation pole reproduced: {got_pole}; direction {got_dir}')
    return pole, direction, freda_sites, sorted(sec['site'].unique(), key=int)


def bbox(sites, names):
    sub = sites[sites['site'].isin(names)]
    lat, lon = pd.to_numeric(sub['lat']), pd.to_numeric(sub['lon'])
    return dict(lat_s=fmt(lat.min(), 3), lat_n=fmt(lat.max(), 3), lon_w=fmt(lon.min(), 3),
                lon_e=fmt(lon.max(), 3))


def henry_row(values):
    n, k, a95, dec, inc, plon, plat, dp, dm = values
    return dict(dir_dec=fmt(dec), dir_inc=fmt(inc), dir_k=str(k), dir_alpha95=str(a95),
                dir_n_sites=str(n), pole_lat=fmt(plat), pole_lon=fmt(plon), pole_dp=fmt(dp),
                pole_dm=fmt(dm), pole_n_sites=str(n))


def location_rows(sites, pole, direction, freda_sites, sec_sites):
    nonesuch_sites = sites.loc[(sites['formation'] == 'Nonesuch'), 'site'].unique().tolist()
    common = dict(location_type='Outcrop', citations=f'{CIT}:{FUENTES2025}',
                  geologic_classes='Sedimentary', result_type='a', result_quality='g',
                  dir_tilt_correction='100', pole_reversed_perc='0', **GEOG)
    age_note = (' Age from the Bayesian thermal-subsidence age model of the Oronto Group '
                '(Fuentes et al., 2025, Table 1; 95% credible interval).')
    fold = (' The specularite (PRIM) and pigmentary hematite (SEC) components pass a bootstrap '
            'fold test on these data combined with the Freda Formation data of Fuentes et al. '
            '(2025), with tightest grouping at 95-102% and 97-104% unfolding.')
    freda = dict(common, location=LOC['Freda'], lithologies='Sandstone', **AGE['Freda'],
                 **bbox(sites, freda_sites))
    n = str(int(pole['n']))
    rows = [dict(
        freda, sites=':'.join(freda_sites), fold_test='F+', pole_comp_name='PRIM',
        result_name='Lower Freda Formation specularite DRM pole (85 specimen VGPs)',
        method_codes='LP-DIR-T:DE-BFL:DE-FM:DE-VGP:ST-F',
        dir_dec=fmt(direction['dec']), dir_inc=fmt(direction['inc']),
        dir_alpha95=fmt(direction['alpha95']), dir_k=fmt(direction['k']), dir_n_sites=n,
        pole_lat=fmt(pole['inc']), pole_lon=fmt(pole['dec']), pole_alpha95=fmt(pole['alpha95']),
        pole_k=fmt(pole['k']), pole_n_sites=n,
        description=(
            'Paleomagnetic pole of the lower Freda Formation used in the Swanson-Hysell et al. '
            '(2026) compilation: the Fisher mean of the virtual geomagnetic poles of the 85 '
            'tilt-corrected primary (PRIM) high-temperature specularite specimen directions of '
            'the 20 Freda Sandstone sites of Henry et al. (1977), each calculated at its site\'s '
            'coordinates. Following Fuentes et al. (2025), each specimen direction is treated '
            'as a reading of the field, the specimens of a site spanning slight stratigraphic '
            'intervals; pole_n_sites is the number of specimen VGPs. Specimens 18Z and NS17, '
            'with declinations below 240 degrees, are not in the site means of Henry et al. '
            '(1977) and are not used. No inclination-shallowing correction is applied. All '
            'directions are of one polarity. The two Presque Isle River sites (34, 35) have a '
            'mean declination about 18 degrees west of that of the eastern sites.'
            + fold + age_note)),
        dict(freda, sites=':'.join(freda_sites), fold_test='F+', pole_comp_name='PRIM',
             result_name='Freda Sandstone pole of Henry et al. (1977)',
             method_codes='LP-DIR-T:DE-BFL:DE-FM:ST-F', external_database_ids='GPMDB[2051]',
             **henry_row(HENRY_FREDA),
             description=(
                 'Freda Sandstone pole of Henry et al. (1977, Table 3), calculated from the '
                 'Fisher mean of the 85 specimen directions of the primary (PRIM) '
                 'high-temperature component. GPMDB result 2051 lists this result as '
                 '179.0 E, 2.2 N (dp 3.0, dm 5.9), recalculated from the 20 site-mean '
                 'directions.' + fold + age_note)),
        dict(freda, sites=':'.join(freda_sites), fold_test='F+', pole_comp_name='PRIM',
             result_name='Lower Freda Formation SVEI-corrected Kent mean pole',
             method_codes='LP-DIR-T:DE-BFL:DE-FM:DE-VGP:DA-DIR-FLAT:ST-F',
             pole_lat=fmt(KENT['lat']), pole_lon=fmt(KENT['lon']),
             pole_alpha95=fmt((KENT['zeta'] * KENT['eta']) ** 0.5), pole_n_sites=n,
             pole_conf=':'.join(fmt(KENT[k]) for k in
                                ('zdec', 'zinc', 'zeta', 'edec', 'einc', 'eta')),
             description=(
                 'Inclination-shallowing-corrected lower Freda pole of Fuentes et al. (2025, '
                 'Table 1): the 85 specimen directions corrected with flattening factors drawn '
                 'from the SVEI 95% range of 0.59-0.87 determined on the upper Freda Formation '
                 'at Wolf Point (Tauxe et al., 2024), with the flattening and directional '
                 'uncertainty propagated following Pierce et al. (2022) and summarized as a Kent '
                 'mean pole. pole_conf gives the Kent 95% ellipse (major axis declination, '
                 'inclination and semi-angle, then minor axis) as calculated by the study code; '
                 'Table 1 lists the two axis directions in the other order. pole_alpha95 is the '
                 'radius of the circle with the same area.' + fold + age_note)),
        dict(freda, sites=':'.join(sec_sites), fold_test='F+', pole_comp_name='SEC',
             result_name='Freda Sandstone secondary-component pole of Henry et al. (1977)',
             method_codes='LP-DIR-T:DE-BFL:DE-FM:ST-F', external_database_ids='GPMDB[2052]',
             **henry_row(HENRY_SECONDARY), **bbox(sites, sec_sites),
             description=(
                 'Pole of the secondary (SEC) component of Henry et al. (1977, Table 3), '
                 'calculated from the Fisher mean of 34 tilt-corrected specimen directions of '
                 '13 Freda Sandstone sites; the component is carried by pigmentary hematite and '
                 'is removed below about 550 C. Henry et al. (1977) interpret it as a chemical '
                 'remanence acquired after deposition; Fuentes et al. (2025) interpret the '
                 'pigmentary hematite remanence of the Freda Formation as acquired during burial '
                 'and before tilting. The age is that of the rock.' + fold + age_note)),
        dict(common, location=LOC['Nonesuch'], lithologies='Mudstone', **AGE['Nonesuch'],
             **bbox(sites, nonesuch_sites), sites=':'.join(nonesuch_sites),
             pole_comp_name='PRIM', result_name='Nonesuch Shale pole of Henry et al. (1977)',
             method_codes='LP-DIR-T:DE-BFL:DE-FM', external_database_ids='GPMDB[2053]',
             **henry_row(HENRY_NONESUCH),
             description=(
                 'Nonesuch Shale pole of Henry et al. (1977, Table 3), calculated from the '
                 'Fisher mean of the 27 specimen directions of the primary (PRIM) component of '
                 'the 11 Nonesuch sites. GPMDB result 2053 lists this result as 178.1 E, 7.6 N '
                 '(dp 3.9, dm 7.8), recalculated from the 11 site-mean directions. Age from the '
                 'Bayesian thermal-subsidence age model of the Oronto Group (Fuentes et al., '
                 '2025, Table 1; 95% credible interval).')),
    ]
    return pd.DataFrame(rows).fillna('')


def table_text(table, df):
    return f'tab delimited\t{table}\n' + df.to_csv(sep='\t', index=False)


def main():
    blocks = read_blocks(SOURCE)
    samples, specimens = fix_samples_specimens(to_df(blocks['samples']),
                                               to_df(blocks['specimens']))
    sites = to_df(blocks['sites'])
    sites_lon = sites.assign(lon=[f'{float(x) % 360:.3f}' for x in sites['lon']])
    sp = specimen_frame(specimens, samples, sites_lon)
    sites, n_sec = fix_sites(sites, sp)
    pole, direction, freda_sites, sec_sites = compilation_pole(sp, sites)
    locations = location_rows(sites, pole, direction, freda_sites, sec_sites)

    tables = [('locations', locations), ('sites', sites), ('samples', samples),
              ('specimens', specimens)]
    with open(DATA_MODEL, encoding='utf-8') as f:
        model = json.load(f)['tables']
    for name, df in tables:
        unknown = [c for c in df.columns if c not in model[name]['columns']]
        assert not unknown, (name, unknown)
        with open(os.path.join(POLE_DIR, f'{name}.txt'), 'w', encoding='utf-8',
                  newline='') as f:
            f.write(table_text(name, df))

    stamp = date.today().strftime('%d.%b.%Y')
    upload = os.path.join(POLE_DIR, f'Henry1977_Nonesuch_Freda_{stamp}.txt')
    with open(upload, 'w', encoding='utf-8', newline='') as f:
        f.write((SEP + '\n').join(table_text(t, df) for t, df in tables))
    print(f'-I- wrote {upload}: {len(locations)} location rows, {sites["site"].nunique()} sites '
          f'({len(sites)} rows, {n_sec} SEC), {len(samples)} samples, {len(specimens)} '
          'specimen rows')

    sys.path.insert(0, os.path.join(REPO, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    if not validate_upload_file(upload, server=True):
        sys.exit('-E- validation failed')


if __name__ == '__main__':
    main()
