"""Build the MagIC contribution for the Melville Bugt dyke swarm (Halls et al., 2011).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Halls, H. C., Hamilton, M. A., & Denyszyn, S. W. (2011). The Melville Bugt Dyke Swarm of
Greenland: A Connection to the 1.5-1.6 Ga Fennoscandian Rapakivi Granite Province? In
R. K. Srivastava (Ed.), Dyke Swarms: Keys for Geodynamic Interpretation (pp. 509-535).
Springer. doi:10.1007/978-3-642-12496-9_27

Additional age: Klausen, M. B., & Nilsson, M. K. M. (2019). The Melville Bugt Dyke Swarm
across SE Greenland: A closer link to Mesoproterozoic AMCG-complexes. Precambrian Research
329, 108-123. doi:10.1016/j.precamres.2018.06.001

Sources and checks
------------------
- ``Halls2011_MelvilleBugt_magic_source.txt`` holds a transcription of Table 27.1 (p. 517:
  site coordinates, primary and secondary site means, VGPs, dp/dm). Every number used here
  was checked against the page image. Dyke width, strike and dip are entered below from the
  same table (``ATTITUDE``) and go in the site descriptions; they are not tilt data and are
  not stored in the bedding columns.
- The VGPs are the authors' tabulated values. Table 27.1 gives them in one polarity (north
  poles for SW-directed, south poles for NE-directed remanences); each follows from the
  stored direction and site coordinates within 0.3 deg (asserted below).
- Halls et al. (2011) call the SW-and-down remanence 'normal' and the NE-and-up remanence
  'reverse' (pp. 521-526); dir_polarity follows that convention.
- Sun-compass orientations are lacking at sites MB6-MB9, MB11 and MB12 (p. 511), which carry
  SO-MAG; the other sites carry SO-SM.
- The U-Pb date assigned to MB2 is on sample GGU-463142 from the same dyke on the north
  shore of Torsukattak (p. 525). Published U-Pb uncertainties are 2 sigma; age_sigma is
  1 sigma.

Structure and interpretation
----------------------------
- One location: a row listing every site (no result), then the pole row. The pole is the
  Fisher mean of the VGPs of the nine dykes with a primary remanence (MB1, MB2, MB4, MB5,
  MB7, MB9, QT, JP, OF), with the OF dyke represented by its chilled-margin result (OF
  Margin), as in the published mean pole of Halls et al. (2011) (5.0 N, 273.8 E, A95 8.7,
  N = 9; GPMDB 9495), which it reproduces (asserted). Halls et al. sampled chilled margins
  because fresh margins tend to preserve the primary remanence better than dyke interiors.
  The OF interior site mean is a 'b' row; with it instead, the pole is 4.0 N, 274.5 E, A95
  9.3 (the previous compilation pole; asserted).
- Sites MB3, MB6, MB8 and MB11 carry only secondary or present-field components and MB12 no
  reliable component; they are entered with result_quality 'b'.
- Polarity: with the north pole at ca. 5 N, 274 E the dykes were at ca. 18 N, where a
  normal field points SW and down, the polarity Halls et al. call normal; five of the nine
  pole dykes (NE and up) are reversed (pole_reversed_perc 56). The location mean direction
  is the Fisher mean of the nine site directions in normal polarity, at the individual site
  localities.
- dir_nrm_origin: p on the primary rows, s on the secondary and present-field-like rows
  (MB3, MB6, MB8, MB11), blank on MB12.
- Age: nominal 1630 Ma on the pole row, the mean of the four dated dykes in the pole (OF
  1622.1 +/- 3.2, MB2 1629.4 +/- 0.8, QT 1632.0 +/- 1.1, MB9 1635.0 +/- 2.7 Ma, 2 sigma),
  with the 2-sigma envelope of those dates (1619-1638 Ma) as the bracket. Site rows carry
  brackets only: a dated dyke its own date +/- 2 sigma, the others the swarm bracket.
- Both polarities are present but the reversal test is equivocal, and no baked-contact
  test was attempted (p. 519), so no field-test column is set.
"""
import io
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
SRC = os.path.join(HERE, 'Halls2011_MelvilleBugt_magic_source.txt')
DOI = '10.1007/978-3-642-12496-9_27'
KLAUSEN_DOI = '10.1016/j.precamres.2018.06.001'
LOCATION = 'Melville Bugt'

# the OF dyke enters through its chilled-margin result, as in the published mean pole
POLE_SITES = ['MB1', 'MB2', 'MB4', 'MB5', 'MB7', 'MB9', 'QT', 'JP', 'OF Margin']
# published mean pole of Table 27.1 (= GPMDB 9495) and the mean direction (normal polarity)
EXPECT = dict(pole_lat=5.0, pole_lon=273.8, pole_alpha95=8.7, pole_k=35.7, n=9,
              dir_dec=209.5, dir_inc=32.7, dir_alpha95=11.5, dir_k=21.1)
# alternative with the OF interior site mean (the previous compilation pole)
WITH_OF_INTERIOR = dict(pole_lat=4.0, pole_lon=274.5, pole_alpha95=9.3)

# Table 27.1 dyke width (m), strike and dip, as printed
ATTITUDE = {
    'MB1': ('7.5', '345', '90'), 'MB2': ('110', 'NW', '>80 SW'),
    'MB3': ('50', '330', '90'), 'MB4': ('60', 'NW', '90'),
    'MB5': ('50', '308', '80 SW'), 'MB6': ('55', '340', '90'),
    'MB7': ('70', 'NW', '90'), 'MB8': ('45', '315', '90'),
    'MB9': ('135', '320', '90'), 'MB11': ('45', '325', '80 SW'),
    'MB12': ('210', 'NW', '~90'), 'QT': ('100', '307', '80 NE'),
    'JP': ('70', '325', None), 'OF': ('200', '330', '85 SW'),
}
NO_SUN = {'MB6', 'MB7', 'MB8', 'MB9', 'MB11', 'MB12'}
# Table 27.1 primary direction at the common locality 75 N, 55 W (D', I')
COMMON = {'MB1': (33.1, -40.1), 'MB2': (22.2, -7), 'MB4': (31.6, -28.3),
          'MB5': (210.3, 46), 'MB7': (53.1, -7.2), 'MB9': (202.1, 48.8),
          'QT': (208.9, 30.9), 'JP': (222.5, 44.8), 'OF Margin': (31.5, -24.2)}
# U-Pb baddeleyite dates (Halls et al., 2011), 2 sigma
DATED = {'MB9': 1635.0, 'QT': 1632.0, 'MB2': 1629.4, 'OF': 1622.1, 'OF Margin': 1622.1}
TWO_SIGMA = {'MB9': 2.7, 'QT': 1.1, 'MB2': 0.8, 'OF': 3.2, 'OF Margin': 3.2}
BRACKET = (1619, 1638)
# MB9: concordia upper intercept; QT, MB2, OF: weighted-mean 207Pb/206Pb dates
UPB_CODE = {'MB9': 'GM-UPB-CC-T0', 'QT': 'GM-UPB', 'MB2': 'GM-UPB', 'OF': 'GM-UPB'}

# ---- read the Table 27.1 transcription ---------------------------------------
data = open(SRC, encoding='utf-8').read()
src = {}
for b in data.split('>>>>>>>>>>'):
    b = b.strip()
    if b:
        lines = b.splitlines()
        src[lines[0].split('\t')[1].strip()] = pd.read_csv(
            io.StringIO('\n'.join(lines[1:])), sep='\t')
s = src['sites']


def attitude_text(site):
    key = 'OF' if site == 'OF Margin' else site
    width, strike, dip = ATTITUDE[key]
    if dip:
        return f'Dyke {width} m wide, strike {strike}, dip {dip} (Table 27.1).'
    return (f"Dyke {width} m wide, strike {strike}; the dip column of Table 27.1 reads "
            f"'NO CM'.")


def site_description(r):
    site, comp = r['site'], r['dir_comp_name']
    parts = []
    if site == 'OF Margin':
        parts.append('Chilled-margin samples of the OF dyke (Table 27.1). Halls et al. '
                     '(2011) sampled chilled margins because fresh margins tend to preserve '
                     'the primary remanence better than dyke interiors; their mean pole uses '
                     'this result for the OF dyke, as does the location pole.')
    else:
        parts.append(attitude_text(site))
    if site == 'OF':
        parts.append('Interior of the OF dyke. Not in the location pole, which uses the '
                     'chilled-margin result of this dyke (site OF Margin), as in Halls et al. '
                     '(2011).')
    if comp == 'primary':
        if r['dir_inc'] > 0:
            parts.append("Primary remanence down to the SW ('normal' polarity of Halls et "
                         'al., 2011).')
        else:
            parts.append("Primary remanence up to the NE ('reverse' polarity of Halls et "
                         'al., 2011).')
        if site in COMMON:
            d, i = COMMON[site]
            parts.append(f"Table 27.1 gives this direction at the common locality 75 N, "
                         f"55 W as D' {d}, I' {i}.")
    elif site == 'MB3':
        parts.append('No primary component; the site mean is a secondary component of '
                     'unknown origin.')
    elif site == 'MB6':
        parts.append('Primary component erratic; the site mean is a steep up-to-the-SW '
                     'secondary component that may be an overprint from the nearby '
                     'Tertiary volcanic province.')
    elif site == 'MB8':
        parts.append('Intense, nearly vertical present-field-like overprint; low-temperature '
                     '(liquid nitrogen) treatment did not recover an underlying component.')
    elif site == 'MB11':
        parts.append('No primary component; the site mean is a secondary component.')
    elif site == 'MB12':
        parts.append('Erratic demagnetization behaviour; no reliable component.')
    if site == 'MB2':
        parts.append('The U-Pb date is on sample GGU-463142 from the same dyke on the north '
                     'shore of Torsukattak.')
    return ' '.join(parts)


rows = []
for _, r in s.iterrows():
    site = r['site']
    comp = r['dir_comp_name'] if site != 'MB12' else ''
    primary = comp == 'primary'
    methods = ['LP-DIR-AF', 'LP-DIR-T', 'LP-DC4', 'DE-BFL', 'DE-FM', 'FS-FD',
               'SO-MAG' if site in NO_SUN else 'SO-SM']
    if site == 'MB8':
        methods.append('LT-LT-Z')
    if site in UPB_CODE:
        methods.append(UPB_CODE[site])
    row = {
        'site': site, 'location': LOCATION, 'result_type': 'i',
        'result_quality': 'g' if (primary and site != 'OF') else 'b',
        'method_codes': ':'.join(methods), 'citations': DOI,
        'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike',
        'lithologies': 'Diabase',
        'lat': r['lat'], 'lon': r['lon'],
        'age_low': '', 'age_high': '', 'age_unit': 'Ma',
        'dir_tilt_correction': 0,
        'dir_dec': r['dir_dec'], 'dir_inc': r['dir_inc'],
        'dir_alpha95': r['dir_alpha95'], 'dir_k': r['dir_k'],
        'dir_n_samples': '' if pd.isna(r['dir_n_samples']) else int(r['dir_n_samples']),
        'dir_comp_name': comp,
        'dir_nrm_origin': 'p' if primary else ('s' if comp else ''),
        'dir_polarity': ('n' if r['dir_inc'] > 0 else 'r') if primary else '',
        'vgp_lat': r['vgp_lat'], 'vgp_lon': r['vgp_lon'],
        'vgp_dp': r['vgp_dp'], 'vgp_dm': r['vgp_dm'],
        'description': site_description(r),
    }
    if site in DATED:  # the dyke's own U-Pb date, 2-sigma bracket
        row['age_low'] = round(DATED[site] - TWO_SIGMA[site], 1)
        row['age_high'] = round(DATED[site] + TWO_SIGMA[site], 1)
    else:
        row['age_low'], row['age_high'] = BRACKET
    rows.append(row)
sites = pd.DataFrame(rows).replace({np.nan: ''})

# ---- checks: stored VGPs follow from the directions ---------------------------
for _, r in sites[sites['vgp_lat'] != ''].iterrows():
    plon, plat, dp, dm = pmag.dia_vgp(float(r['dir_dec']), float(r['dir_inc']),
                                      float(r['dir_alpha95']), float(r['lat']),
                                      float(r['lon']))
    if float(r['dir_inc']) < 0:  # NE-directed: Table 27.1 gives the antipode
        plat, plon = -plat, (plon + 180) % 360
    assert abs(plat - float(r['vgp_lat'])) < 0.31, r['site']
    assert abs(((plon - float(r['vgp_lon']) + 180) % 360) - 180) < 0.31, r['site']

# ---- pole and mean direction --------------------------------------------------
nine = sites[sites['site'].isin(POLE_SITES)]
assert len(nine) == 9
p = pmag.fisher_mean(ipmag.make_di_block(nine['vgp_lon'].astype(float).tolist(),
                                         nine['vgp_lat'].astype(float).tolist()))
d_all = ipmag.make_di_block(nine['dir_dec'].astype(float).tolist(),
                            nine['dir_inc'].astype(float).tolist())
# normal polarity (SW and down): with the north pole at ca. 5 N, 274 E the dykes were at
# ca. 18 N, where a normal field points SW and down ('normal' of Halls et al., 2011)
d_norm = [[(dd + 180) % 360, -ii, 1] if ii < 0 else [dd, ii, 1] for dd, ii, _ in d_all]
dm = pmag.fisher_mean(d_norm)
got = dict(pole_lat=round(p['inc'], 1), pole_lon=round(p['dec'], 1),
           pole_alpha95=round(p['alpha95'], 1), pole_k=round(p['k'], 1), n=int(p['n']),
           dir_dec=round(dm['dec'], 1), dir_inc=round(dm['inc'], 1),
           dir_alpha95=round(dm['alpha95'], 1), dir_k=round(dm['k'], 1))
assert got == EXPECT, got

alt = sites[sites['site'].isin(POLE_SITES[:-1] + ['OF'])]
pa = pmag.fisher_mean(ipmag.make_di_block(alt['vgp_lon'].astype(float).tolist(),
                                          alt['vgp_lat'].astype(float).tolist()))
assert (round(pa['inc'], 1), round(pa['dec'], 1), round(pa['alpha95'], 1)) == \
    (WITH_OF_INTERIOR['pole_lat'], WITH_OF_INTERIOR['pole_lon'], WITH_OF_INTERIOR['pole_alpha95'])
n_rev = int((nine['dir_inc'].astype(float) < 0).sum())  # NE and up: reverse
assert n_rev == 5

# ---- location -----------------------------------------------------------------
all_row = {
    'location': LOCATION, 'sites': ':'.join(sites['site']), 'location_type': 'Region',
    'method_codes': ('LP-DIR-AF:LP-DIR-T:LP-DC4:LT-LT-Z:DE-BFL:DE-FM:GM-UPB:GM-UPB-CC-T0:'
                     'FS-FD:SO-SM:SO-MAG'),
    'citations': f'{DOI}:{KLAUSEN_DOI}',
    'geologic_classes': 'Intrusive', 'lithologies': 'Diabase',
    'lat_s': sites['lat'].astype(float).min(), 'lat_n': sites['lat'].astype(float).max(),
    'lon_w': sites['lon'].astype(float).min(), 'lon_e': sites['lon'].astype(float).max(),
    'continent_ocean': 'Greenland', 'country': 'Greenland',
    'age_low': BRACKET[0], 'age_high': BRACKET[1], 'age_unit': 'Ma',
    'description': (
        'All sites of the contribution: the site means of Table 27.1 of Halls et al. (2011). '
        'Sites in no pole: MB3, MB6 and MB11 (secondary components only), MB8 (present-field-'
        'like overprint), MB12 (no reliable component) and the interior of the OF dyke, which '
        'enters the pole through its chilled-margin result (OF Margin). Age bracket: the '
        '2-sigma envelope of the U-Pb dates on the four dated dykes (ages table).'),
}
locs = pd.DataFrame([all_row, {
    'location': LOCATION, 'sites': ':'.join(POLE_SITES), 'location_type': 'Region',
    'result_name': 'Melville Bugt dyke swarm ca. 1630 Ma pole',
    'result_type': 'a', 'result_quality': 'g',
    'method_codes': ('LP-DIR-AF:LP-DIR-T:LP-DC4:DE-BFL:DE-FM:DE-VGP:GM-UPB:GM-UPB-CC-T0:'
                     'FS-FD:SO-SM:SO-MAG'),
    'citations': f'{DOI}:{KLAUSEN_DOI}',
    'geologic_classes': 'Intrusive', 'lithologies': 'Diabase',
    'lat_s': sites['lat'].astype(float).min(), 'lat_n': sites['lat'].astype(float).max(),
    'lon_w': sites['lon'].astype(float).min(), 'lon_e': sites['lon'].astype(float).max(),
    'continent_ocean': 'Greenland', 'country': 'Greenland',
    'age': 1630, 'age_low': BRACKET[0], 'age_high': BRACKET[1], 'age_unit': 'Ma',
    'dir_tilt_correction': 0,
    'dir_dec': got['dir_dec'], 'dir_inc': got['dir_inc'],
    'dir_alpha95': got['dir_alpha95'], 'dir_k': got['dir_k'], 'dir_n_sites': got['n'],
    'pole_lat': got['pole_lat'], 'pole_lon': got['pole_lon'],
    'pole_alpha95': got['pole_alpha95'], 'pole_k': got['pole_k'],
    'pole_n_sites': got['n'], 'pole_reversed_perc': round(100 * n_rev / got['n']),
    'external_database_ids': 'GPMDB[9495]',
    'description': (
        'Melville Bugt dyke swarm, a ~1000 km long NNW-trending swarm of diabase dykes '
        'along the west coast of Greenland (Halls et al., 2011). Site means and VGPs are '
        'from Table 27.1 of Halls et al. (2011); the VGPs are the authors\' values, given '
        'in one polarity. The pole is the Fisher mean of the VGPs of the nine dykes with '
        'a primary remanence (four down to the SW, five up to the NE), with the OF dyke '
        'represented by its chilled-margin result, and is the published mean pole of Halls '
        'et al. (2011) (5.0 N, 273.8 E, A95 8.7). With the OF interior site mean instead, '
        'the pole is 4.0 N, 274.5 E (A95 9.3). With this north pole the dykes were at a '
        'paleolatitude of ca. 18 N, where a normal-polarity field points SW and down, the '
        'polarity Halls et al. (2011) call normal; five of the nine dykes are reversed. The '
        'mean direction is the Fisher mean of the nine site directions in normal polarity '
        'at the individual site localities. The '
        'age is the mean of the U-Pb baddeleyite dates on the four dated dykes of the '
        'pole (OF, MB2, QT, MB9; ages table) and the bracket is the 2-sigma envelope of '
        'those dates; a fifth dyke ~1000 km to the SE (Snehatten) gives 1629.7 +/- 3.9 '
        'Ma (Klausen and Nilsson, 2019). Both polarities are present, but the reversal '
        'test is equivocal; no baked-contact test was attempted.'),
}])
for c in ('pole_n_sites', 'dir_n_sites', 'pole_reversed_perc', 'dir_tilt_correction', 'age'):
    locs[c] = locs[c].astype('Int64')

# ---- ages table: the four U-Pb-dated dykes -------------------------------------
AGE_COLS = ['location', 'site', 'age', 'age_sigma', 'age_unit', 'method_codes',
            'citations', 'timescale_eon', 'timescale_era', 'timescale_period',
            'description']
_where = {'MB9': 'Ryder Isfjord, sample HMB08-013', 'QT': 'Qeqertat Island, sample QT-1',
          'MB2': 'north shore of Torsukattak, sample GGU-463142 (same dyke as site MB2)',
          'OF': 'Olrik Fjord, sample OF-2'}
ages = pd.DataFrame([{
    'location': LOCATION, 'site': site, 'age': DATED[site],
    'age_sigma': round(TWO_SIGMA[site] / 2, 2), 'age_unit': 'Ma',
    'method_codes': UPB_CODE[site], 'citations': DOI,
    'timescale_eon': 'Proterozoic', 'timescale_era': 'Paleoproterozoic',
    'timescale_period': 'Statherian',
    'description': 'U-Pb baddeleyite %s %.1f +/- %.1f Ma (2 sigma), %s (Halls et al., 2011)'
                   % ('upper intercept' if site == 'MB9' else 'weighted-mean 207Pb/206Pb',
                      DATED[site], TWO_SIGMA[site], _where[site]),
} for site in ['MB9', 'QT', 'MB2', 'OF']], columns=AGE_COLS)


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)


write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
print(f'-I- wrote sites.txt ({len(sites)}), locations.txt, ages.txt ({len(ages)}); '
      f'pole {got["pole_lat"]}/{got["pole_lon"]} A95 {got["pole_alpha95"]} '
      f'K {got["pole_k"]} N {got["n"]}')

# ---- combined upload file (locations + sites + ages) ---------------------------
stamp = date.today().strftime('%d.%b.%Y')
out_upload = os.path.join(OUT, f'Halls2011_MelvilleBugt_{stamp}.txt')
with open(out_upload, 'w', encoding='utf-8') as f:
    for i, (kind, df) in enumerate([('locations', locs), ('sites', sites),
                                    ('ages', ages)]):
        if i:
            f.write('>>>>>>>>>>\n')
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)
print(f'-I- wrote {out_upload}')

repo_root = os.path.dirname(os.path.dirname(OUT))
sys.path.insert(0, os.path.join(repo_root, 'scripts'))
try:
    from validate_magic_contribution import validate_upload_file
    if not validate_upload_file(out_upload, tables=['locations', 'sites', 'ages'], server=True):
        print('-W- validation reported problems above; review before uploading')
except Exception as exc:  # pragma: no cover
    print(f'-W- could not run validator ({exc})')
