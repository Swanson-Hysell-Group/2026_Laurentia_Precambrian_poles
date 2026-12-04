"""Build the updated MagIC contribution for Zhang et al. (2024): Death Valley sills, Cardenas Basalt.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Zhang, Y., Anderson, N. S., Mohr, M. T., Nelson, L. L., Macdonald, F. A., Schmitz, M. D.,
Thurston, O. G., Guenthner, W. R., Karlstrom, K. E., & Swanson-Hysell, N. L. (2024).
Paleomagnetic records from pulsed magmatism in the southwestern Laurentia large igneous
province and Cardenas Basalt support rapid late Mesoproterozoic plate motion. Journal of
Geophysical Research: Solid Earth 129, e2024JB029036. doi:10.1029/2024JB029036

Ages: Mohr, M. T., Schmitz, M. D., Swanson-Hysell, N. L., Karlstrom, K. E., Macdonald,
F. A., Holland, M. E., Zhang, Y., & Anderson, N. S. (2024). Geology. doi:10.1130/G51786.1

The published contribution earthref.org/MagIC/20009 holds the Death Valley sill, Cardenas
Basalt and Unkar Group intrusion data. This build reads the cached copy
``../magic_contribution_20009.txt``, passes the specimens and measurements tables through
unchanged, revises the sites, samples and locations tables, and adds an ages table.

Structure and interpretation
----------------------------
- Sites. The site means of Zhang et al. (2024, Table 1) are the 'g' rows of their
  characteristic components. Two site means used in the Cardenas Basalt pole are added
  (component 'mt+ht', tilt-corrected and geographic): lava flow CB4, from the normal-polarity
  hematite fits of six specimens and the titanomagnetite fit of specimen CB4-2a (the
  antipodal mht directions of this flow are interpreted as a self-reversal), and CB11-CBS1,
  from the titanomagnetite fits of lava flow CB11 and the hematite fits of the baked
  interflow sandstone CBS1 within 0.2 m of its base. As in Table 1, the VGP of these two
  sites is the Fisher mean of their specimen VGPs.
- Death Valley sills were demagnetized in an a-series (without) and, for some sills, a
  b-series (with a liquid-nitrogen bath), with each series a separate site row. The series
  not used for Table 1 (b-series of CS7, CS9 and CS13; a-series of CS12) and the fits of the
  sills not used for the mean (CS3, CS5, CS14) are 'b' rows with the reason in their
  description.
- Site ages are rock ages: the CA-ID-TIMS U-Pb zircon dates of Mohr et al. (2024) for the
  dated sills and lava flow CB3 (age_sigma = half the 95% internal uncertainty); the
  envelope of the three Death Valley dates (1097.2-1099.0, no nominal age) for the undated
  Death Valley sills; the CB3 date for the other Cardenas Basalt sites; and a bracket spanning
  the ca. 1098 and ca. 1082 Ma episodes for the undated intrusions UI1-UI3, which Zhang et
  al. (2024) consider possible feeders of the Cardenas Basalt or part of the older episode.
  The ages table holds the six dates.
- Origin (dir_nrm_origin) follows Zhang et al. (2024): 'p' for the titanomagnetite remanence
  of the sills, intrusions and lava flows, the early-oxidation hematite of the lava flows,
  the baked interflow sandstone CBS1 and the pooled mt+ht means; 's' for the low-temperature
  present-field overprint (a Brunhes Chron remanence, stated in the description; the row
  carries the rock age, as every site row does); empty for the CB4 mht component (a tentative self-reversal)
  and the fits of the sills not interpreted (CS3, CS5, CS14).
- Polarity is set from the tilt-corrected directions of the characteristic components;
  the low-temperature overprint rows and the CS3 rows are left blank.
- Geologic types follow Table 1 (Sill; the Hance dike UI2 is a Volcanic Dike); the
  Cardenas Basalt lava flows are Basalt:Basaltic Andesite (most lavas plot as basaltic
  andesite in the geochemical data of Zhang et al., 2024); CBS1 is baked sandstone.
- Locations. Each of the two archived locations has a row that lists every site, followed
  by its result: the tilt-corrected mean direction of the eight Death Valley sills (no
  pole, following the recommendation of Zhang et al., 2024, that it not be included in
  curated paleogeographic databases until Neogene vertical-axis rotations are constrained),
  and the Cardenas Basalt pole, the Fisher mean of the tilt-corrected VGPs of 18 lava-flow
  sites (the pole used in the compilation).

- Central Arizona. Zhang et al. (2024, Section 5.4, Table S3) compiled the site data of
  Harlan (1993) and Donadini et al. (2011) for the central Arizona diabase sills into
  individual cooling units and calculated normal- and reversed-polarity poles. The upload
  file adds that compilation as a third location, 'Central Arizona diabases', from the
  tables written by data/1098_Central_Arizona_sills/contribution_build/build_central_arizona.py
  (its sites, locations and ages tables are appended as they are).

Outputs: ``../{sites,samples,specimens,measurements,locations,ages}.txt`` (Death Valley and
Grand Canyon) and ``../Zhang2024_Death_Valley_Cardenas_Central_Arizona_<DD.Mon.YYYY>.txt``
(combined upload file, with the Central Arizona tables).
Run from any directory: ``python build_cardenas.py``.
"""
import io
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
SOURCE = os.path.join(POLE_DIR, 'magic_contribution_20009.txt')
NORDIC = os.path.join(REPO, 'data', 'nordic_summaries', '1082_Cardenas.csv')
SEP = '>>>>>>>>>>'
PASSTHROUGH = ['specimens', 'measurements']
MOHR2024 = '10.1130/G51786.1'
CHARACTERISTIC = ['mt', 'ht', 'mht', 'mt+ht']

# Cardenas Basalt pole sites (Table 1) and the Death Valley sills of the mean direction
CARDENAS_POLE_SITES = ['CB1', 'CB2', 'CB3', 'CB4', 'CB5', 'CB6', 'CB7', 'CB8', 'CB9', 'CB10',
                       'CB11-CBS1', 'CB12', 'CB13', 'CB14', 'CB15', 'CB16', 'CB17', 'CB18']
DV_MEAN_SITES = ['CS1', 'CS2', 'CS6', 'CS7', 'CS8', 'CS9', 'CS12', 'CS13']

# compilation pole (lat, lon, A95, K, N), its mean direction (dec, inc, a95, k) and the
# Death Valley mean direction (Zhang et al., 2024)
EXPECT_POLE = (15.9, 183.9, 7.4, 22.7, 18)
EXPECT_DIR = (268.5, 46.4, 7.9, 20.2)
EXPECT_DV_DIR = (302.8, 58.0, 9.5, 34.8)
# Table 1 tilt-corrected site means of the added sites: dec, inc, k, a95, vgp_lat, vgp_lon, n
EXPECT_ADDED = {'CB4': (261.3, 58.7, 37.1, 10.0, 16.9, 196.9, 7),
                'CB11-CBS1': (268.3, 69.5, 93.2, 4.3, 27.2, 206.5, 13)}

# U-Pb zircon CA-ID-TIMS dates of Mohr et al. (2024): (date, 95% internal uncertainty,
# location, sample and description)
DATES = {
    'CS1': (1097.91, 0.29, 'Death Valley',
            'F2020-5, a felsic segregation in the coarse-grained interior of a diabase sill in '
            'Warm Spring Canyon, Panamint Mountains, interpreted as correlative with sill CS1'),
    'CS4': (1098.27, 0.27, 'Death Valley',
            'CS-4, a felsic dike parallel to the strike of sill CS4, Warm Spring Canyon, '
            'Panamint Mountains'),
    'CS7': (1098.09, 0.91, 'Death Valley',
            'CS-7, a felsic dike cutting obliquely through sill CS7, Ibex Range'),
    'UI4': (1098.16, 0.59, 'Grand Canyon',
            'MS17-107-01, a granophyre pod near the margin of the Hotauta Canyon sill (UI4), '
            'river mile 107'),
    'UI5': (1098.09, 0.34, 'Grand Canyon',
            'K12-132L, a granophyre segregation within the Stone Creek Canyon sill (UI5), river '
            'mile 132'),
    'CB3': (1082.18, 1.25, 'Grand Canyon',
            'MM21-R52-CB3Z, the pegmatoidal interior of Cardenas Basalt lava flow CB3, Nankoweap '
            'Canyon, river mile 52'),
}
DV_BRACKET = (1097.2, 1099.0)          # envelope of the three Death Valley dates (2 sigma)
CARDENAS = (1082.18, 1080.93, 1083.43)  # CB3 date, 2 sigma bounds
UNDATED_UI = ('UI1', 'UI2', 'UI3')
UI_BRACKET = (1080.9, 1099.0)          # spans the ca. 1082 and ca. 1098 Ma episodes

B_SERIES = ('Fits from the b-series specimens of this sill (thermal demagnetization after a '
            'liquid-nitrogen bath).')
A_SERIES = ('Fits from the a-series specimens of this sill (thermal demagnetization without a '
            'liquid-nitrogen bath).')
REJECTED = {
    ('CS7', 'b'): B_SERIES + ' Zhang et al. (2024) use the a-series mean of the same two '
                             'samples, which gives cleaner data.',
    ('CS9', 'b'): B_SERIES + ' Zhang et al. (2024) use the a-series mean, which has five '
                             'interpretable specimens.',
    ('CS13', 'b'): B_SERIES + ' Zhang et al. (2024) use the a-series mean, which has three '
                              'interpretable specimens.',
    ('CS12', 'a'): A_SERIES + ' Zhang et al. (2024) use the b-series mean, in which the '
                              'liquid-nitrogen bath removed more of the overprint and more '
                              'specimens gave interpretable fits.',
    ('CS5', 'a'): 'Not used in the mean direction: only two specimens give a small, noisy '
                  'characteristic component with a large dispersion (Zhang et al., 2024).',
    ('CS3', 'b'): 'Not used in the mean direction: the high-temperature directions of this sill '
                  'differ little from its present-field overprint and its remanence decays little '
                  'near the magnetite Curie temperature, consistent with alteration (Zhang et '
                  'al., 2024).',
    ('CS14', 'a'): 'Not used in the mean direction: apart from its low-temperature overprint '
                   'the directions of this sill are inconsistent (Zhang et al., 2024).',
}


def read_blocks(path):
    """Return {table: body} of a combined MagIC file; body is the raw text after the marker."""
    with open(path, encoding='utf-8-sig', newline='') as f:
        text = f.read()
    blocks = {}
    for chunk in text.split(SEP):
        chunk = chunk.strip('\r\n')
        if chunk:
            marker, _, body = chunk.partition('\n')
            blocks[marker.strip().split('\t')[-1]] = body
    return blocks


def to_df(body):
    return pd.read_csv(io.StringIO(body), sep='\t', dtype=str, keep_default_na=False)


def fmt(x, nd=1):
    return f'{x:.{nd}f}'


def natural(name):
    """Sort key: CS1..CS15, CB1..CB18 (CB11-CBS1 after CB11), CBS1, UI1..UI5."""
    base = name.split('-')[0]
    letters = base.rstrip('0123456789')
    return ({'CS': 0, 'CB': 1, 'CBS': 2, 'UI': 3}[letters], int(base[len(letters):]), name)


def series(row):
    """'a' or 'b' demagnetization series of a Death Valley site row (from its specimens)."""
    tags = {s[-1] for s in row['specimens'].split(':') if s}
    return tags.pop() if len(tags) == 1 else ''


def angle(dec1, inc1, dec2, inc2):
    return pmag.angle([dec1, inc1], [dec2, inc2])[0]


def pooled_site(specimens, parts, lat, lon, tilt):
    """Mean direction and Fisher mean of the specimen VGPs of pooled specimen fits."""
    sel = pd.concat([specimens[(specimens['site'] == s) & (specimens['dir_comp'] == c)
                               & (pd.to_numeric(specimens['dir_tilt_correction']) == tilt)]
                     for s, c in parts])
    dec = pd.to_numeric(sel['dir_dec']).to_numpy()
    inc = pd.to_numeric(sel['dir_inc']).to_numpy()
    direction = ipmag.fisher_mean(dec=dec.tolist(), inc=inc.tolist())
    vgps = np.array([pmag.dia_vgp(d, i, 0, lat, lon)[:2] for d, i in zip(dec, inc)])
    pole = ipmag.fisher_mean(vgps[:, 0].tolist(), vgps[:, 1].tolist())
    _, _, dp, dm = pmag.dia_vgp(direction['dec'], direction['inc'], direction['alpha95'], lat, lon)
    codes = sorted({c for m in sel['method_codes'] for c in m.split(':') if c})
    return sel, direction, pole, dp, dm, codes


def added_sites(sites, specimens):
    """Site rows for CB4 and CB11-CBS1 (component 'mt+ht') in both coordinate systems."""
    template = {
        'CB4': dict(parts=[('CB4', 'ht'), ('CB4', 'mt')], coords='CB4', lithologies='Basalt:Basaltic Andesite',
                    geologic_classes='Extrusive', geologic_types='Lava Flow',
                    description=('Site mean of lava flow CB4 from the normal-polarity hematite (ht) '
                                 'fits of six specimens and the titanomagnetite (mt) fit of specimen '
                                 'CB4-2a; the antipodal mht directions of these specimens are '
                                 'interpreted as a self-reversal (Zhang et al., 2024). The VGP is the '
                                 'Fisher mean of the specimen VGPs.')),
        'CB11-CBS1': dict(parts=[('CB11', 'mt'), ('CBS1', 'ht')], coords='CB11',
                          lithologies='Basalt:Basaltic Andesite:Sandstone',
                          geologic_classes='Extrusive:Sedimentary',
                          geologic_types='Lava Flow:Burnt Sediment',
                          description=('Site mean of lava flow CB11 and the baked interflow sandstone '
                                       'CBS1 within 0.2 m of its base, grouped as one site: the '
                                       'titanomagnetite (mt) fits of CB11 and the hematite (ht) fits '
                                       'of CBS1 (Zhang et al., 2024). The VGP is the Fisher mean of '
                                       'the specimen VGPs.')),
    }
    rows = []
    for name, t in template.items():
        ref = sites[(sites['site'] == t['coords']) & (sites['dir_tilt_correction'] == '100')].iloc[0]
        lat, lon = float(ref['lat']), float(ref['lon'])
        for tilt in (100, 0):
            sel, d, p, dp, dm, codes = pooled_site(specimens, t['parts'], lat, lon, tilt)
            codes = [c for c in codes if not c.startswith('DA-DIR')] + ['LP-DC4', 'DE-FM', 'DA-DIR-GEO']
            if tilt == 100:
                codes.append('DA-DIR-TILT')
                got = (round(d['dec'], 1), round(d['inc'], 1), round(d['k'], 1), round(d['alpha95'], 1),
                       round(p['inc'], 1), round(p['dec'], 1), d['n'])
                assert got == EXPECT_ADDED[name], (name, got)
            rows.append({
                'site': name, 'location': 'Grand Canyon',
                'samples': ':'.join(sel['sample']), 'specimens': ':'.join(sel['specimen']),
                'result_quality': 'g', 'method_codes': ':'.join(codes),
                'citations': f'This study:{MOHR2024}',
                'geologic_classes': t['geologic_classes'], 'geologic_types': t['geologic_types'],
                'lithologies': t['lithologies'], 'lat': ref['lat'], 'lon': ref['lon'],
                'age_unit': 'Ma', 'dir_tilt_correction': str(tilt),
                'dir_dec': fmt(d['dec']), 'dir_inc': fmt(d['inc']), 'dir_alpha95': fmt(d['alpha95']),
                'dir_r': fmt(d['r'], 2), 'dir_k': fmt(d['k']),
                'dir_n_samples': str(d['n']), 'dir_n_specimens': str(d['n']),
                'dir_n_specimens_lines': str(d['n']), 'dir_comp_name': 'mt+ht',
                'vgp_lat': fmt(p['inc']), 'vgp_lon': fmt(p['dec']), 'vgp_dp': fmt(dp), 'vgp_dm': fmt(dm),
                'description': t['description']})
    return pd.DataFrame(rows)


def nrm_origin(site, comp):
    """dir_nrm_origin of a site row, from the interpretations of Zhang et al. (2024).

    'p' for the titanomagnetite remanence of the sills, intrusions and lava flows ('a primary
    thermal remanent magnetization'), for the hematite of the lava flows ('formed due to early
    oxidation of the lava flows and acquired remanent magnetization soon after the eruption'),
    for the baked interflow sandstone CBS1 (magnetized when CB11 was erupted on it) and for
    the pooled mt+ht site means; 's' for the low-temperature present-field overprint; empty
    for the CB4 mht component (a tentative self-reversal) and the fits of the sills the
    authors did not interpret (CS3, CS5, CS14).
    """
    if comp == 'lt':
        return 's'
    if comp == 'mht' or site in ('CS3', 'CS5', 'CS14'):
        return ''
    return 'p'


def rock_age(site):
    """Age columns and a sentence for the rock age of a site."""
    if site in DATES:
        value, err, _, _ = DATES[site]
        return ({'age': f'{value:.2f}', 'age_sigma': f'{err / 2:g}'},
                f'{value:.2f} +/- {err:.2f} Ma (95%), U-Pb zircon date of Mohr et al. (2024)')
    if site.startswith('CS'):
        return ({'age_low': fmt(DV_BRACKET[0]), 'age_high': fmt(DV_BRACKET[1])},
                f'{DV_BRACKET[0]:.1f}-{DV_BRACKET[1]:.1f} Ma, by correlation with the dated '
                'Death Valley sills (Mohr et al., 2024)')
    if site in UNDATED_UI:
        return ({'age_low': fmt(UI_BRACKET[0]), 'age_high': fmt(UI_BRACKET[1])},
                f'undated, {UI_BRACKET[0]:.1f}-{UI_BRACKET[1]:.1f} Ma (the ca. 1098 Ma and '
                'ca. 1082 Ma magmatic episodes)')
    return ({'age': f'{CARDENAS[0]:.2f}', 'age_low': f'{CARDENAS[1]:.2f}',
             'age_high': f'{CARDENAS[2]:.2f}'},
            f'{CARDENAS[0]:.2f} +/- 1.25 Ma (95%), U-Pb zircon date of Cardenas Basalt lava flow '
            'CB3 (Mohr et al., 2024)')


def revise_sites(sites, specimens):
    sites = sites.copy()
    sites['description'] = ''
    added = added_sites(sites, specimens)
    # archived rows grouped by site in natural order; CB4 mt+ht after the other CB4 rows
    after = {'CB4': 'CB4', 'CB11-CBS1': 'CBS1'}
    parts = []
    for site, group in sites.groupby('site', sort=False):
        parts.append(group)
        parts += [added[added['site'] == name] for name, anchor in after.items() if anchor == site]
    sites = pd.concat(parts, ignore_index=True).fillna('')
    sites = sites.iloc[sorted(range(len(sites)), key=lambda i: natural(sites.at[i, 'site']))]
    sites = sites.reset_index(drop=True)

    notes = {i: [] for i in sites.index}
    for i, r in sites.iterrows():
        site, comp = r['site'], r['dir_comp_name']
        # rejected series and sills
        key = (site, series(r)) if site.startswith('CS') else None
        if key in REJECTED and (comp in CHARACTERISTIC):
            sites.at[i, 'result_quality'] = 'b'
            notes[i].append(REJECTED[key])
        # geology (Table 1)
        if site.startswith('CS') or site.startswith('UI'):
            sites.at[i, 'geologic_classes'] = 'Intrusive'
            sites.at[i, 'geologic_types'] = 'Volcanic Dike' if site == 'UI2' else 'Sill'
        elif site == 'CBS1':
            sites.at[i, 'geologic_classes'] = 'Sedimentary'
            sites.at[i, 'geologic_types'] = 'Burnt Sediment'
        elif comp != 'mt+ht':  # Cardenas Basalt lava flows (added rows are set above)
            sites.at[i, 'geologic_classes'] = 'Extrusive'
            sites.at[i, 'lithologies'] = 'Basalt:Basaltic Andesite'
        # origin of the magnetization (Zhang et al., 2024)
        sites.at[i, 'dir_nrm_origin'] = nrm_origin(site, comp)
        if comp == 'mht':
            notes[i].append('Zhang et al. (2024) tentatively interpret this component, antipodal '
                            'to the hematite and titanomagnetite directions of the same specimens, '
                            'as a self-reversal associated with the oxidation of magnetite to '
                            'maghemite that subsequently inverted to hematite.')
        # ages: the rock age on every row, including the present-field overprint rows
        for c in ('age', 'age_sigma', 'age_low', 'age_high'):
            sites.at[i, c] = ''
        sites.at[i, 'age_unit'] = 'Ma'
        columns, rock_text = rock_age(site)
        for c, v in columns.items():
            sites.at[i, c] = v
        if comp == 'lt':
            offset = (' Its geographic direction lies ca. 35 degrees from the present local '
                      'field direction.' if site == 'CS15' else '')
            notes[i].append('Low-temperature overprint interpreted by Zhang et al. (2024) as a '
                            'geologically recent viscous remanence acquired in the present field '
                            '(Brunhes Chron); the age given is that of the rock.' + offset)
        if site.startswith('CS') and site not in DATES:
            notes[i].append('Undated sill; age bracket by correlation with the dated Death '
                            'Valley sills (Mohr et al., 2024), not a measured age.')
        elif site in UNDATED_UI:
            notes[i].append('Undated intrusion; the age bracket spans the ca. 1098 Ma and ca. '
                            '1082 Ma magmatic episodes, as Zhang et al. (2024) consider it a '
                            'possible feeder of the Cardenas Basalt or part of the older '
                            'episode. Not a measured age.')
        sites.at[i, 'citations'] = f'This study:{MOHR2024}'

    # polarity from the tilt-corrected direction of the characteristic components
    sites['dir_polarity'] = ''
    tc = sites[sites['dir_tilt_correction'] == '100']
    for i, r in sites.iterrows():
        if r['dir_comp_name'] not in CHARACTERISTIC or r['site'] == 'CS3':
            continue
        match = tc[(tc['site'] == r['site']) & (tc['dir_comp_name'] == r['dir_comp_name'])
                   & (tc['specimens'] == r['specimens'])].iloc[0]
        normal = angle(float(match['dir_dec']), float(match['dir_inc']), 270.0, 50.0) < 90
        sites.at[i, 'dir_polarity'] = 'n' if normal else 'r'
    for i, n in notes.items():
        if n and not sites.at[i, 'description']:
            sites.at[i, 'description'] = ' '.join(n)
        elif n:
            sites.at[i, 'description'] += ' ' + ' '.join(n)
    return sites


def revise_samples(samples):
    samples = samples.copy()
    for i, r in samples.iterrows():
        site = r['site']
        if site.startswith('CS') or site.startswith('UI'):
            samples.at[i, 'geologic_classes'] = 'Intrusive'
            samples.at[i, 'geologic_types'] = 'Volcanic Dike' if site == 'UI2' else 'Sill'
        elif site == 'CBS1':
            samples.at[i, 'geologic_classes'] = 'Sedimentary'
            samples.at[i, 'geologic_types'] = 'Burnt Sediment'
        else:
            samples.at[i, 'geologic_classes'] = 'Extrusive'
            samples.at[i, 'lithologies'] = 'Basalt:Basaltic Andesite'
    return samples


def bbox(sites, names):
    s = sites[sites['site'].isin(names)]
    lat, lon = pd.to_numeric(s['lat']), pd.to_numeric(s['lon'])
    return dict(lat_s=f'{lat.min():.4f}', lat_n=f'{lat.max():.4f}',
                lon_w=f'{lon.min():.4f}', lon_e=f'{lon.max():.4f}')


def mean_rows(sites, names, comp_filter):
    """Tilt-corrected 'g' characteristic rows of the given sites (one per site)."""
    sel = sites[sites['site'].isin(names) & (sites['dir_tilt_correction'] == '100')
                & (sites['result_quality'] == 'g') & comp_filter(sites)]
    assert sorted(sel['site']) == sorted(names), sorted(sel['site'])
    return sel


def build_locations(sites):
    common = dict(location_type='Region', continent_ocean='North America',
                  country='United States of America', age_unit='Ma', dir_tilt_correction='')
    dv_all = sorted(sites.loc[sites['location'] == 'Death Valley', 'site'].unique(), key=natural)
    gc_all = sorted(sites.loc[sites['location'] == 'Grand Canyon', 'site'].unique(), key=natural)

    # Death Valley mean direction (8 sills, tilt corrected)
    dv = mean_rows(sites, DV_MEAN_SITES, lambda s: s['dir_comp_name'] == 'mt')
    dvd = ipmag.fisher_mean(dec=pd.to_numeric(dv['dir_dec']).tolist(),
                            inc=pd.to_numeric(dv['dir_inc']).tolist())
    got = tuple(round(dvd[k], 1) for k in ('dec', 'inc', 'alpha95', 'k'))
    assert got == EXPECT_DV_DIR, got
    dvp = ipmag.fisher_mean(pd.to_numeric(dv['vgp_lon']).tolist(), pd.to_numeric(dv['vgp_lat']).tolist())

    # Cardenas Basalt pole (18 sites, tilt corrected)
    gc = mean_rows(sites, CARDENAS_POLE_SITES,
                   lambda s: (s['dir_comp_name'] == 'mt+ht')
                   | ((s['dir_comp_name'] == 'mt') & ~s['site'].isin(['CB4'])))
    pole = ipmag.fisher_mean(pd.to_numeric(gc['vgp_lon']).tolist(), pd.to_numeric(gc['vgp_lat']).tolist())
    direction = ipmag.fisher_mean(dec=pd.to_numeric(gc['dir_dec']).tolist(),
                                  inc=pd.to_numeric(gc['dir_inc']).tolist())
    rows = [
        dict(location='Death Valley', sites=':'.join(dv_all), **bbox(sites, dv_all), **common,
             state_province='California', geologic_classes='Intrusive', lithologies='Diabase',
             age_low=fmt(DV_BRACKET[0]), age_high=fmt(DV_BRACKET[1]),
             citations=f'This study:{MOHR2024}',
             description=('Mafic sills intruding the Crystal Spring Formation of the Pahrump '
                          'Group, Death Valley region (Panamint Mountains, Ibex Range and Nopah '
                          'Range): all 15 sampled sills. Sills CS3, CS4, CS5, CS10, CS11, CS14 '
                          'and CS15 yielded no stable, consistent and interpretable '
                          'characteristic remanence and are not in the mean direction; for the '
                          'sills demagnetized in two series, the rows of the series not used are '
                          "flagged 'b'. Age bracket: envelope of the U-Pb dates of sills CS1, CS4 "
                          'and CS7 (Mohr et al., 2024).')),
        dict(location='Death Valley', sites=':'.join(DV_MEAN_SITES), **bbox(sites, DV_MEAN_SITES),
             **{**common, 'dir_tilt_correction': '100'},
             state_province='California', geologic_classes='Intrusive', lithologies='Diabase',
             result_name='Death Valley region mafic sills mean direction', result_type='a',
             result_quality='g', method_codes='LP-DIR-T:DE-BFL:DE-FM',
             age_low=fmt(DV_BRACKET[0]), age_high=fmt(DV_BRACKET[1]),
             dir_dec=fmt(dvd['dec']), dir_inc=fmt(dvd['inc']), dir_alpha95=fmt(dvd['alpha95']),
             dir_k=fmt(dvd['k']), dir_r=fmt(dvd['r'], 2), dir_n_sites=str(dvd['n']),
             citations=f'This study:{MOHR2024}',
             description=('Mean of the tilt-corrected characteristic (titanomagnetite) site mean '
                          'directions of the eight Death Valley region sills with stable, '
                          'consistent and interpretable results, interpreted by Zhang et al. '
                          '(2024) as a primary remanence acquired during initial cooling, before '
                          'tilting of the Crystal Spring Formation. The Fisher mean of their VGPs '
                          f"({dvp['inc']:.1f} N, {dvp['dec']:.1f} E, A95 {dvp['alpha95']:.1f}) is "
                          'not entered as a pole: Zhang et al. (2024) recommend that it not be '
                          'included in curated paleogeographic databases because Neogene '
                          'vertical-axis rotations of the range blocks are unconstrained. Age '
                          'bracket: envelope of the U-Pb dates of sills CS1, CS4 and CS7 (Mohr et '
                          'al., 2024).')),
        dict(location='Grand Canyon', sites=':'.join(gc_all), **bbox(sites, gc_all), **common,
             state_province='Arizona', geologic_classes='Extrusive:Intrusive:Sedimentary',
             lithologies='Basalt:Basaltic Andesite:Sandstone:Diabase',
             age_low=f'{CARDENAS[1]:.2f}', age_high=fmt(UI_BRACKET[1]),
             citations=f'This study:{MOHR2024}',
             description=('Cardenas Basalt lava flows (Nankoweap Canyon, Lava Chuar Canyon and '
                          'Basalt Canyon sections), the baked interflow sandstone CBS1, and mafic '
                          'intrusions of the Unkar Group, Grand Canyon: all sites. Not in a pole: '
                          'the dated ca. 1098 Ma Hotauta Canyon (UI4) and Stone Creek Canyon (UI5) '
                          'sills; the undated Red Canyon sill (UI1), Hance dike (UI2) and Hance '
                          'sill (UI3), whose VGPs are close to the Cardenas Basalt pole; and the '
                          'rows of CB4, CB11 and CBS1 whose fits make up the site means CB4 and '
                          'CB11-CBS1 (component mt+ht). Age bracket: from the lower bound of the '
                          'CB3 date to the upper bound of the ca. 1098 Ma dates (Mohr et al., '
                          '2024).')),
        dict(location='Grand Canyon', sites=':'.join(CARDENAS_POLE_SITES),
             **bbox(sites, CARDENAS_POLE_SITES), **{**common, 'dir_tilt_correction': '100'},
             state_province='Arizona', geologic_classes='Extrusive:Sedimentary',
             lithologies='Basalt:Basaltic Andesite:Sandstone',
             result_name='Cardenas Basalt pole', result_type='a', result_quality='g',
             method_codes='LP-DIR-T:DE-BFL:DE-FM:DE-VGP',
             age=f'{CARDENAS[0]:.2f}', age_low=f'{CARDENAS[1]:.2f}', age_high=f'{CARDENAS[2]:.2f}',
             dir_dec=fmt(direction['dec']), dir_inc=fmt(direction['inc']),
             dir_alpha95=fmt(direction['alpha95']), dir_k=fmt(direction['k']),
             dir_r=fmt(direction['r'], 2), dir_n_sites=str(direction['n']),
             pole_lat=fmt(pole['inc']), pole_lon=fmt(pole['dec']), pole_alpha95=fmt(pole['alpha95']),
             pole_k=fmt(pole['k']), pole_n_sites=str(pole['n']), pole_reversed_perc='0',
             citations=f'This study:{MOHR2024}',
             description=('Paleomagnetic pole of the Cardenas Basalt, eastern Grand Canyon: the '
                          'Fisher mean of the tilt-corrected VGPs of 18 lava-flow sites from the '
                          'Basalt Canyon, Lava Chuar Canyon and Nankoweap Canyon sections, from '
                          'the titanomagnetite characteristic remanence (sites CB4 and CB11-CBS1 '
                          'pooled with hematite fits), interpreted by Zhang et al. (2024) as a '
                          'primary remanence acquired at eruption and initial cooling (the hematite '
                          'from early oxidation soon after eruption). All flows are of normal '
                          'polarity. Age: U-Pb '
                          'zircon date on lava flow CB3 (Mohr et al., 2024).')),
    ]
    return pd.DataFrame(rows).fillna(''), pole, direction


def build_ages():
    rows = []
    for site, (value, err, location, text) in DATES.items():
        rows.append(dict(site=site, location=location, age=f'{value:.2f}', age_sigma=f'{err / 2:g}',
                         age_unit='Ma', method_codes='GM-UPB', citations=MOHR2024,
                         timescale_eon='Proterozoic', timescale_era='Mesoproterozoic',
                         timescale_period='Stenian',
                         description=(f'CA-ID-TIMS U-Pb zircon weighted mean 206Pb/238U date of '
                                      f'sample {text}: {value:.2f} +/- {err:.2f} Ma (95% '
                                      f'internal uncertainty; Mohr et al., 2024).')))
    return pd.DataFrame(rows)


def check(pole, direction):
    got_pole = tuple(float(round(pole[k], 1)) for k in ('inc', 'dec', 'alpha95', 'k')) + (
        int(pole['n']),)
    got_dir = tuple(float(round(direction[k], 1)) for k in ('dec', 'inc', 'alpha95', 'k'))
    assert got_pole == EXPECT_POLE, got_pole
    assert got_dir == EXPECT_DIR, got_dir
    nordic = pd.read_csv(NORDIC, encoding='utf-8-sig').iloc[0]
    assert (nordic['PLAT'], nordic['PLONG'], nordic['A95'], nordic['B']) == (
        got_pole[0], got_pole[1], got_pole[2], got_pole[4]), nordic[['PLAT', 'PLONG', 'A95', 'B']]
    for col, value in (('nominal age', CARDENAS[0]), ('lomagage', CARDENAS[1]),
                       ('himagage', CARDENAS[2])):
        assert abs(nordic[col] - value) <= 0.5, col  # the Nordic table rounds to whole Ma
    print(f'-I- compilation pole reproduced: {got_pole}; direction {got_dir}')


def table_text(name, df):
    return f'tab delimited\t{name}\n' + df.to_csv(sep='\t', index=False, lineterminator='\n')


def main():
    blocks = read_blocks(SOURCE)
    sites = to_df(blocks['sites'])
    samples = to_df(blocks['samples'])
    specimens = to_df(blocks['specimens'])
    specimens['site'] = specimens['specimen'].str.split('-').str[0]
    assert to_df(blocks['locations'])['location'].tolist() == ['Death Valley', 'Grand Canyon']

    sites = revise_sites(sites, specimens)
    samples = revise_samples(samples)
    locations, pole, direction = build_locations(sites)
    ages = build_ages()
    check(pole, direction)

    texts = {'locations': table_text('locations', locations), 'sites': table_text('sites', sites),
             'samples': table_text('samples', samples), 'ages': table_text('ages', ages)}
    for table in PASSTHROUGH:
        body = blocks[table]
        texts[table] = f'tab delimited\t{table}\n' + body + ('' if body.endswith('\n') else '\n')
    for name, text in texts.items():
        with open(os.path.join(POLE_DIR, f'{name}.txt'), 'w', encoding='utf-8', newline='') as f:
            f.write(text)

    # append the Central Arizona compilation (Zhang et al., 2024, Section 5.4)
    az_dir = os.path.join(REPO, 'data', '1098_Central_Arizona_sills')
    az = {k: pd.read_csv(os.path.join(az_dir, f'{k}.txt'), sep='\t', header=1, dtype=str,
                         keep_default_na=False) for k in ('locations', 'sites', 'ages')}
    assert not set(az['sites']['site']) & set(sites['site'])
    full = {'locations': pd.concat([locations.astype(str).replace('nan', ''), az['locations']], ignore_index=True).fillna(''),
            'sites': pd.concat([sites.astype(str).replace('nan', ''), az['sites']], ignore_index=True).fillna(''),
            'ages': pd.concat([ages.astype(str).replace('nan', ''), az['ages']], ignore_index=True).fillna('')}
    upload_texts = dict(texts)
    for k, df in full.items():
        upload_texts[k] = table_text(k, df)

    order = ['locations', 'sites', 'samples', 'specimens', 'measurements', 'ages']
    stamp = date.today().strftime('%d.%b.%Y')
    upload = os.path.join(POLE_DIR, f'Zhang2024_Death_Valley_Cardenas_Central_Arizona_{stamp}.txt')
    with open(upload, 'w', encoding='utf-8', newline='') as f:
        f.write((SEP + '\n').join(upload_texts[t] for t in order))
    print(f'-I- wrote {upload}: {len(full["locations"])} location rows, {len(full["sites"])} sites, '
          f'{len(samples)} samples rows, {len(full["ages"])} ages; specimens and measurements from 20009')

    sys.path.insert(0, os.path.join(REPO, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    if not validate_upload_file(upload, tables=['locations', 'sites', 'samples', 'ages'],
                                server=True):
        sys.exit('-E- validation failed')


if __name__ == '__main__':
    main()
