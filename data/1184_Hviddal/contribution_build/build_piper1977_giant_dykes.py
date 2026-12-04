"""Build the MagIC contribution for the giant dykes of Tugtutoq and the Narssaq gabbro of Piper (1977).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Piper, J. D. A. (1977). Palaeomagnetism of the giant dykes of Tugtutoq and Narssaq Gabbro,
Gardar Igneous Province, South Greenland. Bulletin of the Geological Society of Denmark 26,
85-94. doi:10.37570/bgsd-1976-26-06

Dates: Upton, B. G. J., Emeleus, C. H., Heaman, L. M., Goodenough, K. M., & Finch, A. A.
(2003). Magmatism of the mid-Proterozoic Gardar Province, South Greenland: chronology,
petrogenesis and geological setting. Lithos 68, 43-65. doi:10.1016/S0024-4937(03)00030-6
(Table 1, U-Pb baddeleyite dates). Upton, B. G. J. (2013). Tectono-magmatic evolution of the
younger Gardar southern rift, South Greenland. Geological Survey of Denmark and Greenland
Bulletin 29. doi:10.34194/geusb.v29.4692 (Table 1, U-Pb and Rb-Sr dates). Finch, A. A., et al.
(2026). Biography of a multiphase continental rift: timing and geodynamics in the Gardar
Province. Geochemistry, Geophysics, Geosystems. doi:10.1029/2026GC013255 (Table 1: the same
U-Pb dates re-expressed with decay-constant uncertainty, and the field sequence). Uncertainties
are 2 sigma; age_sigma is 1 sigma.

Sources and checks
------------------
- Table 2 (p. 91; site means, site VGPs and group means of the three units) was transcribed
  from the page image. Footnote marks: * ultrabasic or gabbroic marginal facies, ** syenite
  facies, *** ultramafic intrusions in gabbro, + sites excluded by the author.
- Gabbro giant dyke site 20: Table 2 prints D = 217.7. The tabulated VGP (235E, 23N) and the
  published 13-site mean (292.2/56.5, R 12.6, k 30, alpha95 7.6) are reproduced only by
  D = 271.7 (asserted below), which is stored. With D = 217.7 the VGP would be 280E 1N and the
  13-site mean 288.2/58.3 (R 12.35, k 18).
- Gabbro giant dyke site 25: the printed VGP (257E, 42N) has the longitude of the VGP calculated
  from the direction (257E, 62N), so the printed latitude is taken as the slip.
- The VGPs printed for gabbro giant dyke site 25 (257E, 42N), Hviddal site 7 (238E, 32N) and
  Narssaq sites 28 (1E, 75N) and 32 (220E, 13N) do not follow from the site directions; for
  these the VGP is calculated from the direction and the printed value is given in the site
  description. Narssaq site 30: the printed R (5.78) is not possible for N = 5 and is not
  stored.
- All other VGPs are the author's tabulated values; each agrees with the VGP calculated from
  the site direction at the approximate unit coordinate within 1.5 deg (asserted below).
- The three published group-mean directions are reproduced from the site directions
  (asserted below).
- The paper gives no coordinates; the sites are shown on a sketch map (Fig. 1). Sites carry
  approximate unit coordinates: Hviddal dyke 60.88N 46.34W, gabbro giant dykes 60.85N 46.37W
  (Tugtutoq) and Narssaq gabbro 60.92N 46.06W (Narsaq peninsula).

Structure and interpretation
----------------------------
- Two locations: the Hviddal giant dyke (the Older giant dyke complex) and the Younger giant
  dyke complex (the gabbro giant dykes of Tugtutoq and the Narssaq gabbro). Each has a row
  listing all its sites (no result), then its pole rows: the Fisher mean of the author's site
  VGPs of the accepted sites, in present-day Greenland coordinates. The Younger giant dyke
  complex location carries the Gardar Younger Giant Dyke Complex pole of the compilation (the
  13 gabbro giant dyke and 4 Narssaq gabbro sites; their site means share a common mean,
  Watson V 6.5 against a critical 6.9) and the author's two unit poles, recalculated from the
  site VGPs. Sites excluded by the author are entered with result_quality 'b' and the author's
  reason.
- dir_nrm_origin: 'p' on the accepted sites (the author uses their mean as the pole of the
  unit at its emplacement age); empty on the sites the author excludes.
- Site and all-sites rows carry the rock-age bracket only; the pole rows (poles of the
  Swanson-Hysell et al., 2026, compilation) add the nominal age.
- The Narssaq gabbro is the mainland continuation of the gabbro giant dyke system (Piper,
  1977, p. 86), a component of the Younger giant dyke complex (Upton, 2013, p. 34). The
  complex is dated by two U-Pb baddeleyite dates, 1163 +/- 2 and 1165.7 +/- 1.2 Ma, whose
  ranges together give the bracket 1161-1167 Ma (nominal age 1164 Ma); Finch et al. (2026)
  place it in a window between ~1165 and 1162 Ma. The Hviddal dyke is the Older giant dyke
  complex, 1184 +/- 5 Ma, which the Younger complex cuts.
- The ages table holds the measured dates on the two dated complexes.
"""
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.pmag as pmag

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, '..', '..'))
REPO = os.path.dirname(DATA)
OUT = {'HV': os.path.join(DATA, '1184_Hviddal'),
       'YG': os.path.join(DATA, '1164_Gardar_Younger_Giant_Dykes')}
FOLDER = {'HV': 'HV', 'GG': 'YG', 'NG': 'YG'}

CIT = '10.37570/bgsd-1976-26-06'
UPTON2003 = '10.1016/S0024-4937(03)00030-6'
UPTON2013 = '10.34194/geusb.v29.4692'
FINCH2026 = '10.1029/2026GC013255'
GEOG = dict(continent_ocean='Greenland', country='Greenland', terranes='Laurentia')
SITE_MC = 'SO-SUN:LP-DIR-AF:DE-FM'
LOC_MC = 'SO-SUN:LP-DIR-AF:DE-FM:DE-VGP'

LOC_YG = 'Younger giant dyke complex, Tugtutoq and Narsaq'
LOC = {'HV': 'Hviddal giant dyke', 'GG': LOC_YG, 'NG': LOC_YG}
COORD = {'HV': (60.88, 313.66), 'GG': (60.85, 313.63), 'NG': (60.92, 313.94)}
AGE = {'HV': dict(age=1184, age_low=1179, age_high=1189),
       'YG': dict(age=1164, age_low=1161, age_high=1167)}
BRACKET = {'HV': dict(age_low=1179, age_high=1189), 'GG': dict(age_low=1161, age_high=1167),
           'NG': dict(age_low=1161, age_high=1167), 'YG': dict(age_low=1161, age_high=1167)}
GPMDB = {'HV': 2132, 'GG': 2131, 'NG': 2133}

# Table 2 (p. 91): site, unit, footnote marks, N, D, I, R, k, alpha95, VGP lon (E), VGP lat (N),
# Curie point (C)
TABLE2 = [
    ('1', 'HV', '*', 6, 295.8, 25.5, 5.84, 30, 12.3, 207, 24, 520),
    ('2', 'HV', '', 6, 281.9, 39.7, 5.89, 44, 10.3, 225, 25, 485),
    ('3', 'HV', '', 6, 293.0, 36.5, 5.89, 47, 9.9, 214, 29, 500),
    ('4', 'HV', '***', 5, 301.4, 60.6, 4.93, 59, 10.1, 223, 50, 515),
    ('5', 'HV', '', 4, 286.0, 44.0, 3.96, 73, 10.8, 223, 30, 540),
    ('6', 'HV', '', 6, 313.9, 49.0, 5.81, 27, 13.2, 200, 47, 480),
    ('7', 'HV', '*+', 5, 155.9, 74.0, 4.97, 141, 6.5, 238, 32, 510),
    ('8', 'HV', '*', 5, 293.0, 41.2, 4.96, 98, 7.8, 216, 32, 495),
    ('9', 'GG', '', 6, 298.5, 61.0, 5.94, 82, 7.4, 225, 49, 510),
    ('10', 'GG', '', 4, 303.5, 67.9, 3.86, 21, 20.5, 232, 58, 500),
    ('11', 'GG', '**+', 6, 200.9, 48.9, 4.46, 3, 44.2, 296, 2, 530),
    ('12', 'GG', '+', 6, 94.3, 36.7, 5.77, 22, 14.8, 30, 16, 525),
    ('13', 'GG', '', 6, 274.9, 66.2, 5.75, 20, 15.4, 249, 43, 500),
    ('14', 'GG', '', 5, 276.5, 40.7, 4.96, 99, 7.7, 230, 23, 480),
    ('15', 'GG', '', 6, 268.4, 45.6, 5.36, 8, 25.6, 239, 23, 485),
    ('16', 'GG', '+', 6, 96.3, 13.6, 5.90, 52, 9.3, 35, 3, 495),
    ('17', 'GG', '+', 6, 80.1, 4.5, 5.88, 41, 10.6, 51, 7, 505),
    ('18', 'GG', '', 7, 315.8, 46.0, 6.67, 18, 14.6, 196, 45, 550),
    ('19', 'GG', '', 6, 285.2, 45.8, 5.95, 120, 6.1, 225, 31, 515),
    ('20', 'GG', '', 5, 217.7, 43.3, 4.92, 48, 11.2, 235, 23, 515),
    ('21', 'GG', '', 4, 302.1, 51.1, 3.90, 30, 17.1, 213, 43, 505),
    ('22', 'GG', '', 6, 303.6, 54.4, 5.83, 30, 12.4, 214, 46, 525),
    ('23', 'GG', '', 6, 298.1, 63.3, 5.91, 53, 9.3, 229, 51, 475),
    ('24', 'GG', '', 6, 319.9, 58.2, 5.83, 30, 12.5, 201, 57, 515),
    ('25', 'GG', '', 6, 298.3, 76.1, 5.89, 49, 9.6, 257, 42, None),
    ('26', 'NG', '+', 6, 50.4, 19.7, 5.66, 15, 17.9, 75, 27, 555),
    ('27', 'NG', '***', 6, 280.8, 47.4, 5.97, 176, 5.1, 230, 30, 505),
    ('28', 'NG', '***+', 6, 61.8, -26.5, 5.77, 22, 14.7, 1, 75, 455),
    ('29', 'NG', '***', 6, 285.1, 39.5, 5.97, 186, 4.9, 222, 27, 495),
    ('30', 'NG', '', 5, 298.0, 46.8, 5.78, 157, 6.1, 214, 38, 525),
    ('31', 'NG', '***', 5, 276.4, 52.4, 4.96, 91, 8.1, 236, 31, 425),
    ('32', 'NG', '+', 5, 266.2, -23.5, 3.48, None, None, 220, 13, 510),
]
# Group means (Table 2): N sites, D, I, R, k, alpha95; author's pole from the mean direction
GROUP = {'HV': (7, 294.3, 42.7, 6.84, 38, 9.8, '215.3E 33.2N (dp/dm 7.6/12.2)'),
         'GG': (13, 292.2, 56.5, 12.6, 30, 7.6, '226.1E 42.3N (dp/dm 8.0/11.1)'),
         'NG': (4, 285.3, 46.8, 3.97, 97, 9.4, '225.4E 31.6N (dp/dm 7.8/12.1)')}
# Table 1 (p. 88), Narssaq gabbro: thermomagnetic curve type, magnetite + ilmenite (vol. %),
# sulphides, hematite
TABLE1 = {'26': ('A', '3.4', 'trace', 'none'),
          '27': ('B', '36.0', 'trace', 'lamellae in ilmenite and grains'),
          '28': ('A', '26.4', 'none', 'trace, discrete grains'),
          '29': ('B', '29.2', 'none', 'lamellae in ilmenite and grains'),
          '30': ('A', '6.6', 'trace', 'trace, discrete grains'),
          '31': ('A', '10.6', 'none', 'none'),
          '32': ('A', '0.8', '5.2 % of opaques', 'none')}

DEC_CORRECTED = {'20': 271.7}
VGP_CALCULATED = {'7': '238E, 32N', '25': '257E, 42N', '28': '1E, 75N', '32': '220E, 13N'}
R_NOT_STORED = {'30'}
INTERMEDIATE = ('Excluded from the group mean by the author: one of the shallow easterly '
                'directions that the author relates to an intermediate field direction also '
                'recorded by the NE-trending minor dykes of the region.')
EXCLUDED = {'7': 'Excluded from the group mean by the author: steep SE direction.',
            '11': 'Excluded from the group mean by the author: anomalous SW direction of low '
                  'precision.',
            '12': INTERMEDIATE, '16': INTERMEDIATE, '17': INTERMEDIATE,
            '26': INTERMEDIATE, '28': INTERMEDIATE,
            '32': 'Excluded from the group mean by the author: unstable remanence (highest '
                  'sulphide content).'}


def rock(unit, marks):
    """geologic_classes, geologic_types, lithologies and a short description."""
    if '***' in marks:
        host = {'HV': 'Hviddal giant dyke', 'NG': 'Narssaq gabbro'}[unit]
        return ('Intrusive', 'Pluton', 'Not Specified',
                f'Ultramafic intrusion (marked *** in Table 2), {host}')
    if unit == 'HV':
        if marks.startswith('*'):
            return ('Intrusive', 'Volcanic Dike', 'Monzogabbro',
                    'Syeno-gabbro marginal facies (marked * in Table 2), Hviddal giant dyke')
        return ('Intrusive', 'Volcanic Dike', 'Syenite', 'Syenite, Hviddal giant dyke')
    if unit == 'GG':
        if marks.startswith('**'):
            return ('Intrusive', 'Volcanic Dike', 'Syenite',
                    'Syenite facies (marked ** in Table 2), gabbro giant dyke')
        return ('Intrusive', 'Volcanic Dike', 'Gabbro', 'Gabbro giant dyke')
    return ('Intrusive', 'Sill', 'Gabbro', 'Narssaq gabbro, a sill-like body')


rows = []
for site, unit, marks, N, D, I, R, k, a95, vlon, vlat, curie in TABLE2:
    lat, lon = COORD[unit]
    cls, typ, lith, what = rock(unit, marks)
    place = 'Narsaq peninsula' if unit == 'NG' else 'Tugtutoq'
    desc = [f'{what}, {place}.']
    if unit == 'NG':
        curve, mt_il, sulph, hem = TABLE1[site]
        desc.append(f'Thermomagnetic curve type {curve}, Curie point {curie} C; magnetite + '
                    f'ilmenite {mt_il} % of rock volume; sulphides {sulph}; hematite {hem} '
                    f'(Table 1).')
    elif curie:
        desc.append(f'Curie point {curie} C.')
    if site in DEC_CORRECTED:
        desc.append(f'Table 2 prints D = {D}; the tabulated VGP and the published group mean '
                    f'are reproduced by D = {DEC_CORRECTED[site]}, which is stored (D = {D} '
                    f'would give a VGP of 280E 1N).')
        D = DEC_CORRECTED[site]
    if site in R_NOT_STORED:
        desc.append(f'Table 2 prints R = {R}, which is not possible for N = {N}; R is not '
                    f'stored.')
        R = None
    if site in VGP_CALCULATED:
        plon, plat, _, _ = pmag.dia_vgp(D, I, 1, lat, lon)
        vlon, vlat = round(plon % 360, 1), round(plat, 1)
        desc.append(f'VGP calculated from the site direction; Table 2 prints '
                    f'{VGP_CALCULATED[site]}.')
        if site == '25':
            desc.append('The printed longitude matches the calculated VGP; the printed '
                        'latitude is taken as a misprint.')
    else:
        desc.append('VGP as tabulated by the author.')
    desc.append('Coordinates are approximate (the paper shows the sites on a sketch map).')
    if site in EXCLUDED:
        desc.append(EXCLUDED[site])
    r = {'site': site, 'location': LOC[unit], 'result_type': 'i',
         'result_quality': 'b' if '+' in marks else 'g',
         'method_codes': SITE_MC, 'citations': CIT, 'geologic_classes': cls,
         'geologic_types': typ, 'lithologies': lith, 'lat': lat, 'lon': lon,
         **BRACKET[unit], 'age_unit': 'Ma', 'dir_tilt_correction': 0,
         'dir_dec': D, 'dir_inc': I, 'dir_alpha95': a95,
         'dir_nrm_origin': '' if '+' in marks else 'p',
         'dir_k': None if k is None else float(k), 'dir_r': R, 'dir_n_samples': N,
         'vgp_lat': float(vlat), 'vgp_lon': float(vlon)}
    if a95:
        _, _, dp, dm = pmag.dia_vgp(D, I, a95, lat, lon)
        r.update(vgp_dp=round(dp, 1), vgp_dm=round(dm, 1))
    r['description'] = ' '.join(desc)
    r['_unit'] = unit
    rows.append(r)
sites = pd.DataFrame(rows)

# stored VGPs agree with the site directions at the unit coordinates
for _, r in sites.iterrows():
    plon, plat, _, _ = pmag.dia_vgp(r['dir_dec'], r['dir_inc'], 1, r['lat'], r['lon'])
    assert pmag.angle([r['vgp_lon'], r['vgp_lat']], [plon, plat])[0] < 1.5, r['site']

LOC_DESC = {
    'HV': ('Paleomagnetic pole for the Hviddal giant dyke (Older giant dyke complex), a '
           '0.4-0.7 km wide syenite dyke that runs for 22 km along the axis of Tugtutoq, '
           'Gardar Province, South Greenland, with syeno-gabbro margins c. 0.1 km wide '
           '(Piper, 1977). Remanence was isolated by AF demagnetization and is carried by '
           'titanomagnetite (Curie points 480-540 C). One marginal-facies site with a steep SE '
           'direction is excluded. The pole is the Fisher mean of the author\'s site VGPs, in '
           'present-day Greenland coordinates; the author\'s pole calculated from the group '
           'mean direction is 215.3E 33.2N (dp/dm 7.6/12.2). Single polarity, no tilt '
           'correction and no field tests. The age is the U-Pb baddeleyite date on the Older '
           'giant dyke complex, which the Younger giant dyke complex and the Tugtutoq central '
           'complex cut (Upton, 2013; Finch et al., 2026).'),
    'YG': ('Gardar Younger Giant Dyke Complex pole: the Fisher mean of the in-situ VGPs of the '
           '13 accepted sites of the gabbro giant dykes of Tugtutoq and the 4 accepted sites of '
           'the Narssaq gabbro (Piper, 1977), Gardar Province, South Greenland. Upton (2013) '
           'treats the Narssaq gabbro as an integral component of the Younger giant dyke '
           'complex, and Piper (1977) regards it as the mainland continuation of the gabbro '
           'giant dykes at a higher erosional level; the site means of the two units share a '
           'common mean (Watson V 6.5 against a critical 6.9). Remanence was isolated by AF '
           'demagnetization and is carried by titanomagnetite (Curie points 425-550 C). Sites '
           '20 and 25 carry the corrections given in their descriptions. Single polarity, no '
           'tilt correction and no field tests. Age bracket 1161-1167 Ma: the ranges of the '
           'two U-Pb baddeleyite dates on the Younger giant dyke complex, 1163 +/- 2 and '
           '1165.7 +/- 1.2 Ma (ages table), which Finch et al. (2026) place in a window between '
           '~1165 and 1162 Ma; the complex cuts the Older giant dyke complex (Hviddal dyke).'),
    'GG': ('Pole of the gabbro giant dykes of Tugtutoq (Younger giant dyke complex), which cut '
           'the Hviddal dyke and are cut by swarms of minor dykes (Piper, 1977). Four sites are '
           'excluded: three with shallow easterly directions, which the author relates to an '
           'intermediate field direction, and one syenite-facies site with an anomalous SW '
           'direction. The pole is the Fisher mean of the author\'s site VGPs, in present-day '
           'Greenland coordinates, with the corrections to sites 20 and 25 given in their '
           'descriptions; the author\'s pole calculated from the group mean direction is '
           '226.1E 42.3N (dp/dm 8.0/11.1).'),
    'NG': ('Pole of the Narssaq gabbro, a sill-like body along the unconformity between '
           'granitic basement and the Eriksfjord supracrustal succession, intruded by small '
           'ultramafic bodies (Piper, 1977). Thermomagnetic curves (Curie points 425-555 C) and '
           'opaque petrology indicate titanomagnetite, with hematite at four of the five most '
           'stable sites. Two sites with shallow easterly directions and one unstable site are '
           'excluded. The pole is the Fisher mean of the author\'s site VGPs, in present-day '
           'Greenland coordinates; the author\'s pole calculated from the group mean direction '
           'is 225.4E 31.6N (dp/dm 7.8/12.1).'),
}
RESULT = {'HV': 'Hviddal giant dyke pole', 'YG': 'Gardar Younger Giant Dyke Complex pole',
          'GG': 'Tugtutoq gabbro giant dykes pole', 'NG': 'Narssaq gabbro pole'}
CITS = {'HV': f'{CIT}:{UPTON2003}:{UPTON2013}:{FINCH2026}',
        'YG': f'{CIT}:{UPTON2003}:{UPTON2013}:{FINCH2026}', 'GG': CIT, 'NG': CIT}

ALL_DESC = {
    'HV': ('All sites of the Hviddal giant dyke (Piper, 1977, Table 2). Site 7, a '
           'marginal-facies site with a steep SE direction, is excluded from the pole by the '
           'author. Age bracket: the U-Pb baddeleyite date on the Older giant dyke complex '
           '(ages table).'),
    'YG': ('All sites of the gabbro giant dykes of Tugtutoq (sites 9-25) and of the Narssaq '
           'gabbro (sites 26-32), both of the Younger giant dyke complex (Piper, 1977, Table 2). '
           'Excluded from the poles by the author: gabbro giant dyke sites 12, 16 and 17 and '
           'Narssaq sites 26 and 28, with shallow easterly directions that the author relates '
           'to an intermediate field direction; the syenite-facies site 11, with an anomalous '
           'SW direction; and the unstable Narssaq site 32. The Gardar Younger Giant Dyke '
           'Complex pole and the author\'s two unit poles follow. Age bracket: the U-Pb '
           'baddeleyite dates on the Younger giant dyke complex (ages table).'),
}
LOC_COORD = {'HV': dict(lat_s=60.88, lat_n=60.88, lon_w=313.66, lon_e=313.66),
             'YG': dict(lat_s=60.85, lat_n=60.92, lon_w=313.63, lon_e=313.94)}
UNITS = {'HV': ('HV',), 'YG': ('GG', 'NG')}


def pole_row(key, sub, loc_key, graded):
    p = pmag.fisher_mean(sub[['vgp_lon', 'vgp_lat']].values.tolist())
    d = pmag.fisher_mean(sub[['dir_dec', 'dir_inc']].values.tolist())
    r = {'location': LOC_YG if loc_key == 'YG' else LOC[loc_key], 'location_type': 'Region',
         'result_name': RESULT[key], 'result_type': 'a', 'result_quality': 'g',
         'sites': ':'.join(sub['site']), 'method_codes': LOC_MC, 'citations': CITS[key],
         'geologic_classes': 'Intrusive', 'lithologies': ':'.join(dict.fromkeys(sub['lithologies'])),
         **LOC_COORD[loc_key]}
    r.update(AGE[loc_key] if graded else BRACKET[loc_key])
    r.update({'age_unit': 'Ma', 'dir_tilt_correction': 0,
              'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
              'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
              'dir_n_sites': int(d['n']),
              'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
              'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
              'pole_n_sites': int(p['n']), 'pole_reversed_perc': 0})
    if key in GPMDB:
        r['external_database_ids'] = f'GPMDB[{GPMDB[key]}]'
    r.update(**GEOG, description=LOC_DESC[key], _folder=loc_key)
    return r, p, d


loc_rows, poles = [], {}
for loc_key, units in UNITS.items():
    allsub = sites[sites['_unit'].isin(units)]
    loc_rows.append({
        'location': allsub['location'].iloc[0], 'location_type': 'Region',
        'sites': ':'.join(allsub['site']), 'method_codes': SITE_MC, 'citations': CITS[loc_key],
        'geologic_classes': 'Intrusive',
        'lithologies': ':'.join(dict.fromkeys(allsub['lithologies'])), **LOC_COORD[loc_key],
        **BRACKET[loc_key], 'age_unit': 'Ma', **GEOG, 'description': ALL_DESC[loc_key],
        '_folder': loc_key})
    if loc_key == 'YG':
        sub = sites[sites['_unit'].isin(units) & (sites['result_quality'] == 'g')]
        r, p, d = pole_row('YG', sub, 'YG', graded=True)
        loc_rows.append(r)
        poles['YG'] = (p, d, sub)
    for unit in units:
        sub = sites[(sites['_unit'] == unit) & (sites['result_quality'] == 'g')]
        r, p, d = pole_row(unit, sub, loc_key, graded=(unit == 'HV'))
        n, D, I, R, k, a95, _ = GROUP[unit]
        assert int(d['n']) == n and round(d['dec'], 1) == D and round(d['inc'], 1) == I, unit
        # alpha95 within 0.1 deg (Hviddal: 9.9 recalculated, as in the abstract; 9.8 in Table 2)
        assert abs(d['r'] - R) < 0.01 and abs(d['alpha95'] - a95) < 0.15, unit
        loc_rows.append(r)
        poles[unit] = (p, d, sub)
locs = pd.DataFrame(loc_rows)
sites['_folder'] = sites['_unit'].map(FOLDER)

TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic',
          timescale_period='Stenian')
AGE_ROWS = [
    ('HV', 1184, 2.5, 'GM-UPB', f'{UPTON2003}:{UPTON2013}:{FINCH2026}',
     'U-Pb baddeleyite, Older giant dyke complex (Hviddal dyke), Tugtutoq: 1184 +/- 5 Ma '
     '(2 sigma; L. M. Heaman, unpublished, in Upton et al., 2003, Table 1, and Upton, 2013, '
     'Table 1). Finch et al. (2026, Table 1) re-express it as 1183 +/- 7 Ma, including the '
     'decay-constant uncertainty.'),
    ('HV', 1150, 4.5, 'GM-RBSR-I', UPTON2013,
     'Rb-Sr whole-rock isochron, Older giant dyke complex gabbros, syenites and nepheline '
     'syenites, Tugtutoq: 1150 +/- 9 Ma (2 sigma; Blaxland et al., 1978, as compiled in Upton, '
     '2013, Table 1), calculated with the 87Rb decay constant 1.42e-11 /yr; with 1.3972e-11 /yr '
     '(Villa et al., 2015) it is c. 1169 Ma. The paleomagnetic paper quotes these data as '
     '1175 +/- 9 Ma, calculated with 1.39e-11 /yr.'),
    ('YG', 1163, 1.0, 'GM-UPB', f'{UPTON2003}:{UPTON2013}:{FINCH2026}',
     'U-Pb baddeleyite, Younger giant dyke complex, Tugtutoq: 1163 +/- 2 Ma (2 sigma; M. A. '
     'Hamilton, unpublished, in Upton et al., 2003, Table 1, and Upton, 2013, Table 1). Finch '
     'et al. (2026, Table 1) re-express it as 1162 +/- 5 Ma, including the decay-constant '
     'uncertainty.'),
    ('YG', 1165.7, 0.6, 'GM-UPB', f'{UPTON2003}:{UPTON2013}:{FINCH2026}',
     'U-Pb baddeleyite, Younger giant dyke complex, Tugtutoq: 1165.7 +/- 1.2 Ma (2 sigma; '
     'L. M. Heaman, unpublished, in Upton et al., 2003, Table 1, and Upton, 2013, Table 1). '
     'Finch et al. (2026, Table 1) re-express it as 1165 +/- 5 Ma, including the '
     'decay-constant uncertainty.'),
]
ages = pd.DataFrame([{'location': LOC_YG if u == 'YG' else LOC[u], 'age': a, 'age_sigma': s,
                      'age_unit': 'Ma', 'method_codes': mc, 'citations': cit, **TS,
                      'description': desc, '_folder': u}
                     for u, a, s, mc, cit, desc in AGE_ROWS])


def fmt(df):
    df = df.drop(columns=[c for c in ('_unit', '_folder') if c in df]).dropna(axis=1, how='all').copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return df.fillna('')


def table_text(df, kind):
    return f'tab delimited\t{kind}\n' + fmt(df).to_csv(sep='\t', index=False)


TABLES = (('locations', locs), ('sites', sites), ('ages', ages))
for key, folder in OUT.items():
    os.makedirs(folder, exist_ok=True)
    for kind, df in TABLES:
        sub = df[df['_folder'] == key]
        path = os.path.join(folder, f'{kind}.txt')
        if len(sub):
            with open(path, 'w', encoding='utf-8') as f:
                f.write(table_text(sub, kind))
        elif os.path.exists(path):
            os.remove(path)

stamp = date.today().strftime('%d.%b.%Y')
upload = os.path.join(OUT['HV'], f'Piper1977_Tugtutoq_giant_dykes_Narssaq_gabbro_{stamp}.txt')
with open(upload, 'w', encoding='utf-8') as f:
    f.write('>>>>>>>>>>\n'.join(table_text(df, kind) for kind, df in TABLES))
print(f'-I- wrote {upload}')

for key, (p, d, sub) in poles.items():
    print(f'  {RESULT[key]:40s} B {int(p["n"]):2d} N {int(sub["dir_n_samples"].sum()):2d} '
          f'pole {p["inc"]:.1f}/{p["dec"]:.1f} A95 {p["alpha95"]:.1f} K {p["k"]:.1f} | dir '
          f'{d["dec"]:.1f}/{d["inc"]:.1f} k {d["k"]:.1f} a95 {d["alpha95"]:.1f}')

# poles (lat, lon, A95, B, N); HV and YG are poles of the Swanson-Hysell et al. (2026) compilation
EXPECT = {'HV': (34.1, 215.6, 9.6, 7, 38), 'YG': (40.9, 226.4, 7.6, 17, 95), 'GG': (43.7, 226.7, 9.4, 13, 73),
          'NG': (31.8, 225.7, 10.6, 4, 22)}
for key, (p, d, sub) in poles.items():
    got = (round(p['inc'], 1), round(p['dec'], 1), round(p['alpha95'], 1), int(p['n']),
           int(sub['dir_n_samples'].sum()))
    if key in EXPECT:
        assert got == EXPECT[key], (key, got)
print('-I- poles match')

sys.path.insert(0, os.path.join(REPO, 'scripts'))
from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(upload, tables=['locations', 'sites', 'ages'], server=True)
