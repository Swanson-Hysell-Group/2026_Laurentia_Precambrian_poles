"""Build the MagIC contribution for the Gardar intrusions and lavas of Piper (1992).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data. Three of the
poles are in the compilation: the NE-SW trending dyke swarm (1160 Ma), the South Qoroq
complex (1163 Ma) and the North Qoroq complex (1269 Ma).

Piper, J. D. A. (1992). The palaeomagnetism of major (Middle Proterozoic) igneous complexes,
South Greenland and the Gardar apparent polar wander track. Precambrian Research 54,
153-172. doi:10.1016/0301-9268(92)90068-Y

Dates: Upton, B. G. J., Emeleus, C. H., Heaman, L. M., Goodenough, K. M., & Finch, A. A.
(2003). Lithos 68, 43-65. doi:10.1016/S0024-4937(03)00030-6 (Table 1, U-Pb dates). Upton,
B. G. J. (2013). Tectono-magmatic evolution of the younger Gardar southern rift, South
Greenland. Geological Survey of Denmark and Greenland Bulletin 29.
doi:10.34194/geusb.v29.4692 (Table 1, U-Pb and Rb-Sr dates). The Rb-Sr dates of Blaxland et
al. (1978) are cited through Upton (2013), because their DOI contains a colon. Uncertainties
are 2 sigma; age_sigma is 1 sigma.

Sources and checks
------------------
- Tables 2-5 (pp. 160-165; site means and group means) were transcribed from the page
  images. Printed k and alpha95 are checked against n and R below.
- North Qoroq site 31: Table 3 prints alpha95 = 2; n = 8, R = 7.68 and k = 22 imply 12, which
  is stored (the printed value is given in the site description).
- Eriksfjord lavas (Table 2): site 48(i) is printed with alpha95 20, whereas n = 7 and
  R = 6.83 imply about 10; the printed value is stored. The printed in-situ mean of the
  primary sites (292/3) differs from the mean of the tabulated in-situ directions
  (289.8/-3.8); the tilt-adjusted mean (290/1), which the pole uses, is reproduced.
- The paper gives no coordinates; the sites are shown on a sketch map (Fig. 2) of the
  Narssarssuaq and Qagssiarssuk districts. All sites carry the representative coordinate
  61.2N 314.6E, and the site VGPs are calculated from the site directions at that coordinate.
- The site-VGP poles of the NE-SW dykes, South Qoroq and North Qoroq equal the poles of the
  compilation (asserted below); the location mean directions reproduce the author's group
  means within 0.2 deg.

Structure and interpretation
----------------------------
- Six locations, one per unit, with the paper's poles (GPMDB results 6604-6610): the NE-SW
  dyke swarm, South Qoroq, North Qoroq, the Narssarssuaq Stock, the Motzfeldt complex margin
  and the basal Eriksfjord Formation lavas (primary remanence and late Gardar overprint).
- Poles are Fisher means of the site VGPs, in present-day Greenland coordinates (with
  polarity unified for North Qoroq). The Motzfeldt result is a sample-level mean without
  site statistics, so its location row carries the author's direction and pole.
- Site names carry a unit prefix (NE, SQ, NQ, NS, EF) because the paper's site numbers are not
  unique across units; the paper's number is in site_alternatives.
- Sites excluded by the author are entered with result_quality 'b' and the author's reason.
  The contact sites included in the author's means (South Qoroq 9, Eriksfjord lavas at the
  pluton contact; North Qoroq 40, an amphibolite lens in basement at the contact) are kept.
- Basal lava sites carry in-situ and tilt-adjusted rows; the VGP is on the row the author
  uses (tilt-adjusted for the primary remanence, in situ for the overprint).
- Locations with sites in no pole (NE-SW dykes, North Qoroq, Eriksfjord lavas) have a row
  listing all their sites (no result) before their pole rows.
- dir_nrm_origin: 'p' where the author interprets the remanence as acquired on emplacement
  or cooling (the units' characteristic remanence); 's' for the late Gardar overprint rows and
  for the two contact sites remagnetized by the plutons (South Qoroq 9, a lava; North Qoroq
  40, a basement amphibolite); empty for the sites the author excludes.
- Ages are rock ages. Sites, all-sites rows and the non-compilation pole rows carry brackets
  only; the three compilation pole rows add the compilation's nominal age: NE-SW dykes 1160
  Ma (1155-1165), South Qoroq 1163 Ma (1161-1165), North Qoroq 1269 Ma (1266-1271). The two
  contact sites carry the ages of their host rocks (Eriksfjord Formation, Ketilidian
  basement), and the overprint rows and pole the Eriksfjord Formation bracket, with the
  author's interpretation of the overprint age in the description. The ages table holds the
  measured dates on the units of this contribution.
- North Qoroq age (Finch et al., 2026, Geochem. Geophys. Geosyst. 27, e2026GC013255,
  doi:10.1029/2026GC013255): field relations place the North Qooroq centre after the Motzfeldt
  So centre (CA-ID-TIMS U-Pb zircon 207Pb/206Pb dates of 1268.19 +/- 0.45 and 1268.58 +/- 0.50
  Ma) and before the North Motzfeldt centre (1269.95 +/- 0.95 Ma); the bracket 1266-1271 Ma
  covers both and the ca. 2 Myr offset of the 206Pb/238U dates. The earlier Motzfeldt date of
  1275.3 +/- 1.1 Ma (Salmon, in Upton et al., 2003) is reassessed as 1274 +/- 5 Ma by Finch et
  al. (2026). The Motzfeldt margin and the Eriksfjord lavas cut by the Motzfeldt complex take
  their young limit from the Motzfeldt So dates.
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
OUT_NE = os.path.join(DATA, '1160_NE-SW')
OUT_SQ = os.path.join(DATA, '1163_South_Qoroq')
OUT_NQ = os.path.join(DATA, '1269_North_Qoroq')

CIT = '10.1016/0301-9268(92)90068-Y'
UPTON2013 = '10.34194/geusb.v29.4692'
UPTON2003 = '10.1016/S0024-4937(03)00030-6'
FINCH2026 = '10.1029/2026GC013255'
LAT, LON = 61.2, 314.6              # representative coordinate (see docstring)

NE = 'NE-SW trending dyke swarm'
SQ = 'South Qoroq complex'
NQ = 'North Qoroq complex'
NS = 'Narssarssuaq Stock'
MZ = 'Motzfeldt complex margin'
EF = 'Eriksfjord Formation basal lavas'
CHRM = 'characteristic'
OVP = 'late Gardar overprint'

GEOG = dict(continent_ocean='Greenland', country='Greenland', terranes='Laurentia')
SO = 'SO-SUN:SO-MAG:SO-SIGHT'
LP = 'LP-DIR-AF:LP-DIR-T'
SITE_MC = f'{SO}:{LP}:DE-BFL:DE-FM'
LOC_MC = f'{SO}:{LP}:DE-BFL:DE-FM:DE-VGP'

# ---- Table 4 (p. 163): NE trending basic dyke swarms --------------------------
# paper site, district, N (collected), n (used), R, k, a95, D, I, flag
# flag: '' included; 'T' trachyte dyke (*); 'C' '(contact)'; 'X' excluded (+)
TABLE4 = [
    ('10', 'N', 10, 10, 9.79, 43, 8, 280, 48, ''),
    ('17', 'N', 5, 5, 4.99, 304, 4, 276, 43, 'T'),
    ('18', 'N', 3, 3, 2.94, 34, 21, 288, 58, 'C'),
    ('19', 'N', 7, 6, 5.99, 435, 3, 302, 69, 'T'),
    ('20', 'N', 6, 6, 5.87, 38, 11, 280, 53, ''),
    ('21', 'N', 5, 5, 4.98, 196, 6, 282, 38, ''),
    ('24', 'N', 6, 6, 5.99, 379, 4, 280, 49, ''),
    ('26', 'N', 4, 4, 3.99, 603, 4, 283, 61, ''),
    ('28', 'N', 7, 7, 6.91, 70, 7, 268, 54, ''),
    ('30', 'N', 7, 7, 6.98, 290, 4, 277, 51, ''),
    ('33', 'N', 7, 7, 6.97, 199, 4, 276, 60, ''),
    ('35', 'N', 6, 6, 5.98, 331, 4, 260, 64, ''),
    ('38', 'N', 6, 5, 4.89, 36, 13, 67, 4, 'X'),
    ('39 (i)', 'N', 6, 3, 2.92, 25, 25, 29, 24, 'X'),
    ('39 (ii)', 'N', 6, 2, 1.93, 19, None, 90, 25, 'X'),
    ('41', 'N', 6, 6, 5.96, 122, 6, 274, 42, ''),
    ('43', 'N', 6, 3, 2.97, 68, 15, 282, 44, ''),
    ('44', 'N', 6, 5, 4.89, 36, 13, 298, 51, ''),
    ('49', 'Q', 6, 4, 3.94, 48, 14, 309, 48, ''),
    ('51', 'Q', 6, 5, 4.96, 111, 7, 279, 43, ''),
    ('53', 'Q', 7, 7, 6.79, 28, 12, 295, 31, ''),
]
# group mean (Table 4): 18 sites R 17.63 k 46 a95 5 D 282.9 I 50.9; pole 230.8E 33.4N dp/dm 4.7/6.9

# ---- Table 5 (p. 165): South Qoroq Intrusion ----------------------------------
TABLE5 = [
    ('1', 7, 7, 6.89, 52, 8, 275, 47, ''),
    ('2', 7, 7, 6.86, 43, 9, 275, 58, ''),
    ('3', 8, 8, 7.70, 23, 12, 298, 47, ''),
    ('4', 7, 6, 5.80, 26, 14, 265, 54, ''),
    ('5', 9, 8, 7.80, 35, 10, 346, 43, ''),
    ('6', 8, 8, 7.72, 25, 11, 304, 66, ''),
    ('7', 7, 7, 6.86, 44, 9, 303, 41, ''),
    ('8', 7, 5, 4.77, 17, 19, 315, 45, ''),
    ('9', 14, 11, 10.72, 36, 8, 308, 40, 'C'),   # '9+': contact site in Eriksfjord lavas
]
# group mean: 9 sites R 8.60 k 20 a95 12 D 299.9 I 51.2; pole 215.9E 41.8N dp/dm 10.8/15.9
#             67 samples R 62.30 k 14 a95 5 D 301.2 I 50.7; pole 214.3E 42.1N dp/dm 4.4/6.5

# ---- Table 3 (p. 161): (i) Narssarssuaq Stock, (ii) North Qoroq Intrusion ----
TABLE3_NS = [
    ('11', 8, 7, 6.89, 53, 8, 283, -4, ''),
    ('12', 9, 9, 8.55, 18, 13, 286, -1, ''),
    ('13', 7, 7, 6.63, 16, 15, 296, 7, ''),
]
# group: 3 sites R 2.98 k 84 a95 14 D 288.2 I 0.8; pole 209.0E 9.0N dp/dm 6.8/13.6
#        23 samples R 21.90 k 20 a95 7 D 288.0 I 0.6; pole 207.2E 8.8N dp/dm 3.5/6.9
# NW component, sites 12 & 13, 4 samples R 3.86 k 22 a95 20 D 307 I -34; pole 184E 0S dp/dm 13/23
TABLE3_NQ = [
    ('16', 7, 6, 5.75, 20, 16, 293, 4, ''),
    ('17', 7, 5, 4.55, 9, 27, 308, 4, ''),
    ('22', 6, 3, 2.91, 23, 26, 90, -15, ''),
    ('23', 6, 5, 4.73, 15, 21, 285, 4, ''),
    ('25', 7, 7, 6.93, 87, 7, 285, 37, 'X'),
    ('27', 7, 4, 3.79, 14, 25, 319, -4, ''),
    ('29', 6, 5, 4.88, 34, 13, 268, 10, ''),
    ('31', 9, 8, 7.68, 22, 2, 313, -3, 'A'),      # alpha95 printed 2 (see docstring)
    ('32', 5, 5, 4.94, 74, 9, 313, -1, ''),
    ('34', 7, 6, 5.84, 30, 12, 312, 5, ''),
    ('36', 7, 6, 5.71, 17, 17, 300, 24, ''),
    ('37 (a)', 7, 6, 5.96, 111, 6, 44, 57, 'X'),
    ('37 (b)', 7, 5, 4.63, 11, 24, 296, -3, ''),
    ('40', 7, 7, 6.90, 58, 8, 269, -18, 'C'),     # '40 (contact)': amphibolite lens
]
# group: 12 sites R 11.25 k 15 a95 12 D 295.7 I 2.5; pole 202.6E 13.2N dp/dm 5.9/11.7
#        65 samples R 57.50 k 9 a95 6 D 297.4 I 1.6; pole 200.8E 13.5N dp/dm 3.2/6.4
# (iii) Motzfeldt Intrusion: 25 samples R 21.43 k 6 a95 12 D 286.0 I 4.3; pole 211.8E 9.6N dp/dm 6.1/12.2
#       late Gardar overprint: 8 samples R 7.81 k 37 a95 9 D 311.1 I 50.9; pole 204.6E 46.8N dp/dm 8.4/12.5

# ---- Table 2 (p. 160): basal lavas of the Eriksfjord Formation ---------------
# site, district, N, n, R, k, a95, D, I (in situ), D, I (tilt adjusted), use
# use: 'P' primary (+, tilt-adjusted mean); 'O' overprint (*, in-situ mean); 'R' not used
TABLE2 = [
    ('42', 'N', 10, 8, 7.54, 15, 15, 277, 50, 259, 56, 'O'),
    ('44', 'N', 6, 2, 1.99, 220, 17, 269, 38, 257, 42, 'O'),
    ('45', 'N', 6, 5, 4.98, 176, 6, 271, 39, 259, 45, 'O'),
    ('46', 'N', 8, 5, 4.72, 14, 21, 284, 32, 274, 40, 'O'),
    ('47', 'N', 8, 8, 7.62, 18, 13, 281, 47, 265, 54, 'O'),
    ('48 (i)', 'Q', 7, 7, 6.83, 35, 20, 288, 5, 287, 10, 'P'),
    ('48 (ii)', 'Q', 7, 7, 6.80, 30, 11, 292, 45, 287, 50, 'O'),
    ('50', 'Q', 7, 7, 6.55, 13, 17, 303, -15, 304, -9, 'P'),
    ('52', 'Q', 8, 8, 7.93, 97, 6, 283, 1, 283, 5, 'P'),
    ('54', 'Q', 8, 3, 2.76, 8, 46, 294, 8, 293, 13, 'P'),
    ('55', 'Q', 12, 11, 10.77, 42, 7, 281, -18, 282, -13, 'P'),
    ('56', 'Q', 6, 3, 2.97, 80, 14, 68, -22, 65, -22, 'R'),
    ('57', 'Q', 6, 5, 4.72, 14, 21, 55, -24, 52, -23, 'R'),
]
# primary (+), 5 sites: R 4.87 k 31 a95 14.1, in situ 292/3, tilt adjusted 290/1; pole 207.4E 9.8N dp/dm 7.0/14.1
# overprint (*), 6 sites: R 5.94 k 78 a95 7.6, in situ 279/42, tilt adjusted 267/48; pole 229.3E 25.3N dp/dm 5.8/9.4

DISTRICT = {'N': 'Narssarssuaq district', 'Q': 'Qagssiarssuk district'}


def a95_from(n, R):
    """alpha95 (deg) from n unit vectors with resultant length R."""
    if n < 2 or R >= n:
        return np.nan
    x = 1 - (n - R) / R * (20 ** (1 / (n - 1)) - 1)
    return float(np.degrees(np.arccos(x)))


def check_stats(label, n, R, k, a95):
    """Report printed k or alpha95 values that are inconsistent with n and R."""
    msgs = []
    if R < n and k:
        kc = (n - 1) / (n - R)
        if abs(kc - k) / k > 0.25 and abs(kc - k) > 3:
            msgs.append(f'k {k} vs (n-1)/(n-R) {kc:.1f}')
    ac = a95_from(n, R)
    if a95 is not None and not np.isnan(ac) and abs(ac - a95) > max(1.5, 0.15 * ac):
        msgs.append(f'a95 {a95} vs implied {ac:.1f}')
    if msgs:
        print(f'   check {label}: ' + '; '.join(msgs))


def vgp(dec, inc, a95):
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95 if a95 else 0, LAT, LON)
    return round(plat, 1), round(plon % 360, 1), round(dp, 1), round(dm, 1)


COORD_NOTE = (' Coordinates are a representative coordinate for the study area (the paper '
              'shows the sites on a sketch map); the VGP is calculated from the site direction '
              'at that coordinate.')
COORD_NOTE_NOVGP = (' Coordinates are a representative coordinate for the study area (the '
                    'paper shows the sites on a sketch map). The VGP is on the row with the '
                    'tilt correction used by the author.')


def base_row(site, alt, location, n_tot, n, R, k, a95, dec, inc, tc, comp, quality,
             gclass, gtype, lith, age, desc, with_vgp=True, origin='p'):
    age = {k_: v for k_, v in age.items() if k_ != 'age'}     # sites: rock-age bracket only
    if quality == 'b':
        origin = ''
    r = {'site': site, 'site_alternatives': alt, 'location': location,
         'result_type': 'i', 'result_quality': quality, 'dir_nrm_origin': origin,
         'method_codes': SITE_MC,
         'citations': CIT, 'geologic_classes': gclass, 'geologic_types': gtype,
         'lithologies': lith, 'lat': LAT, 'lon': LON, **age, 'age_unit': 'Ma',
         'dir_tilt_correction': tc, 'dir_comp_name': comp,
         'dir_dec': float(dec), 'dir_inc': float(inc),
         'dir_alpha95': a95, 'dir_k': float(k) if k else None, 'dir_r': R,
         'dir_n_samples': n, 'dir_n_total_samples': n_tot}
    if with_vgp:
        plat, plon, dp, dm = vgp(dec, inc, a95)
        r.update({'vgp_lat': plat, 'vgp_lon': plon,
                  'vgp_dp': dp if a95 else None, 'vgp_dm': dm if a95 else None})
        r['description'] = desc + COORD_NOTE
    else:
        r['description'] = desc + COORD_NOTE_NOVGP
    return r


# nominal ages only on the three compilation pole rows (NE, SQ, NQ)
AGE = {NE: dict(age=1160, age_low=1155, age_high=1165),
       SQ: dict(age=1163, age_low=1161, age_high=1165),
       NQ: dict(age=1269, age_low=1266, age_high=1271),
       NS: dict(age_low=1140, age_high=1300),
       MZ: dict(age_low=1266, age_high=1279),         # Motzfeldt So centre dates (Finch et al., 2026)
       EF: dict(age_low=1266, age_high=1600),
       OVP: dict(age_low=1266, age_high=1600)}       # rock age of the overprinted lavas
BASEMENT = dict(age_low=1600, age_high=1850)          # Ketilidian basement (Piper, 1992, Table 1)

rows = []
# NE-SW dykes
for alt, dist, N, n, R, k, a95, D, I, flag in TABLE4:
    check_stats(f'NE {alt}', n, R, k, a95)
    site = 'NE' + alt.replace(' (', '').replace(')', '')
    lith = 'Trachyte' if flag == 'T' else 'Diabase'
    kind = 'trachyte dyke' if flag == 'T' else 'basic dyke'
    desc = f'NE-SW trending {kind} of the late Gardar swarm, {DISTRICT[dist]}.'
    if flag == 'C':
        desc += " Tabulated by the author as '18 (contact)'."
    q = 'g'
    if flag == 'X':
        q = 'b'
        desc += ' Multi-component site with a divergent E to NE positive direction'
        if '(' in alt:
            desc += ' (sample group ' + alt.split(' ')[1] + ' of site 39)'
        desc += ('; the author notes that such directions occur in a minority of dykes of the '
                 'swarm to the south-west and may record an early episode of dyke injection or '
                 'a sporadic later overprint. Excluded from the group mean by the author.')
    rows.append(base_row(site, alt, NE, N, n, R, k, a95, D, I, 0, CHRM, q,
                         'Intrusive', 'Volcanic Dike', lith, AGE[NE], desc))

# South Qoroq
for alt, N, n, R, k, a95, D, I, flag in TABLE5:
    check_stats(f'SQ {alt}', n, R, k, a95)
    if flag == 'C':
        g = ('Extrusive', 'Baked Contact', 'Basalt')
        desc = ('Eriksfjord Formation lavas at the western contact of the South Qoroq '
                'nepheline syenite complex, with a single magnetite-resident NW positive '
                'component closest to that of pluton sites 3, 7 and 8; the author notes '
                'possible faulting along the contact here. Included by the author in the group '
                'mean of the complex. Age bracket: that of the Eriksfjord Formation (rock age).')
    else:
        g = ('Intrusive', 'Pluton', 'Nepheline syenite')
        unit = ('interior unit SQ3' if D > 300 else 'marginal unit SQ2')
        desc = (f'Nepheline syenite (foyaite) of the South Qoroq complex, {unit} of Emeleus '
                'and Harry (as given by the author).')
    rows.append(base_row('SQ' + alt, alt, SQ, N, n, R, k, a95, D, I, 0, CHRM, 'g', *g,
                         AGE[EF] if flag == 'C' else AGE[SQ], desc,
                         origin='s' if flag == 'C' else 'p'))

# Narssarssuaq Stock
for alt, N, n, R, k, a95, D, I, flag in TABLE3_NS:
    check_stats(f'NS {alt}', n, R, k, a95)
    desc = ('Syenite of the Narssarssuaq Stock, an undated satellite body of the Igaliko '
            'syenite complexes; single shallow westerly magnetite-resident component after '
            'removal of a viscous component.')
    if alt in ('12', '13'):
        desc += (' Four samples from sites 12 and 13 also define a NW-directed component '
                 '(307/-34, alpha95 20; pole 184E 0N), which the author does not interpret.')
    rows.append(base_row('NS' + alt, alt, NS, N, n, R, k, a95, D, I, 0, CHRM, 'g',
                         'Intrusive', 'Pluton', 'Syenite', AGE[NS], desc))

# North Qoroq
for alt, N, n, R, k, a95, D, I, flag in TABLE3_NQ:
    check_stats(f'NQ {alt}', n, R, k, a95)
    site = 'NQ' + alt.split(' ')[0]
    comp, q = CHRM, 'g'
    g = ('Intrusive', 'Pluton', 'Nepheline syenite')
    desc = 'Nepheline syenite of the North Qoroq complex.'
    if alt == '22':
        desc += ' Reversed polarity (the only reversed site mean in the complex).'
    if flag == 'A':
        a95 = 12
        desc += (' Table 3 prints alpha95 = 2, inconsistent with n = 8, R = 7.68 and k = 22; '
                 'the alpha95 implied by n and R (12) is stored.')
    if flag == 'C':
        g = ('Metamorphic', 'Baked Contact', 'Amphibolite')
        desc = ("Amphibolite lens in granitic basement close to the contact with the North "
                "Qoroq pluton (tabulated as '40 (contact)'), with a high and narrow "
                'blocking-temperature magnetite component close to the characteristic '
                'remanence of the pluton, which the author takes to support a primary cooling '
                'origin. Included by the author in the group mean of the complex. Age bracket: '
                'that of the Ketilidian basement, 1850-1600 Ma (Piper, 1992, Table 1; rock '
                'age).')
    if alt == '25':
        q = 'b'
        desc += ' Excluded from the group mean by the author.'
    if alt == '37 (a)':
        comp, q = 'secondary component (a)', 'b'
        desc += (' Component (a) of site 37, NE and steeply down; excluded from the group '
                 'mean by the author.')
    if alt == '37 (b)':
        desc += ' Component (b) of site 37, used in the group mean.'
    rows.append(base_row(site, alt, NQ, N, n, R, k, a95, D, I, 0, comp, q, *g,
                         BASEMENT if flag == 'C' else AGE[NQ], desc,
                         origin='s' if flag == 'C' else 'p'))

# Eriksfjord Formation basal lavas: in-situ and tilt-adjusted rows
for alt, dist, N, n, R, k, a95, D0, I0, D1, I1, use in TABLE2:
    check_stats(f'EF {alt}', n, R, k, a95)
    site = 'EF' + alt.split(' ')[0]
    if alt in ('50', '55'):
        g = ('Intrusive', 'Pluton', 'Carbonatite')
        what = 'Carbonatite'
    elif alt == '54':
        g = ('Intrusive', 'Volcanic Vent', 'Tuffisite')
        what = 'Tuffisite pipe'
    else:
        g = ('Extrusive', 'Lava Flow', 'Basalt')
        what = 'Basal Eriksfjord Formation basaltic lava'
    if use == 'O':
        comp, q = OVP, 'g'
        desc = (f'{what}, {DISTRICT[dist]}, within the aureole of the South Qoroq pluton: '
                'late Gardar overprint (W, positive inclination) similar to the South Qoroq '
                'remanence; the author uses the in-situ direction.')
        if alt == '48 (ii)':
            desc = (f'{what}, {DISTRICT[dist]}: component (ii), a late Gardar overprint with a '
                    'W positive direction; the author uses the in-situ direction.')
    elif use == 'P':
        comp, q = CHRM, 'g'
        if alt in ('50', '54', '55'):
            desc = (f'{what}, {DISTRICT[dist]}: magnetite-resident westerly shallow '
                    'magnetization, of similar declination but shallower inclination than the '
                    'lavas; the author uses the tilt-adjusted direction.')
        else:
            desc = (f'{what}, {DISTRICT[dist]}: westerly shallow characteristic component, '
                    'dominated by single high blocking-temperature components resident at '
                    'least in part in hematite; the author uses the tilt-adjusted direction.')
        if alt == '48 (i)':
            desc = desc.replace(':', ': component (i),', 1)
            desc += (' Table 2 prints alpha95 = 20, whereas n = 7 and R = 6.83 imply about 10; '
                     'the printed value is stored.')
    else:
        comp, q = CHRM, 'b'
        desc = (f'{what}, {DISTRICT[dist]}, one of the two highest members of the '
                'south-easterly dipping Qagssiarssuk succession: ENE shallow negative '
                'magnetization in a lower blocking-temperature magnetite phase, which the '
                'author regards as an incomplete, asymmetric reversal. Not used in the group '
                'means.')
    for tc, D, I in ((0, D0, I0), (100, D1, I1)):
        used_row = (use == 'O' and tc == 0) or (use in 'PR' and tc == 100)
        rows.append(base_row(site, alt, EF, N, n, R, k, a95, D, I, tc, comp, q, *g,
                             AGE[EF], desc, with_vgp=used_row,
                             origin='s' if use == 'O' else 'p'))

sites = pd.DataFrame(rows)


# ---- location means -------------------------------------------------------------
def unify(block):
    """Put all [dec, inc] or [lon, lat] into the mode of the majority.

    The reference axis is the principal direction oriented toward the majority of the
    vectors; vectors more than 90 degrees from it are replaced by their antipodes.
    """
    p = pmag.doprinc([list(b) for b in block])
    ref = [p['dec'], p['inc']]
    close = sum(pmag.angle(list(b), ref)[0] <= 90 for b in block)
    if close < len(block) / 2:
        ref = [(ref[0] + 180) % 360, -ref[1]]
    out = []
    for b in block:
        if pmag.angle(list(b), ref)[0] > 90:
            out.append([(b[0] + 180) % 360, -b[1]])
        else:
            out.append([b[0], b[1]])
    return out


def pole_and_dir(sub):
    p = pmag.fisher_mean(unify(sub[['vgp_lon', 'vgp_lat']].values.tolist()))
    if p['inc'] < 0:                      # report in the northern hemisphere
        p['dec'], p['inc'] = (p['dec'] + 180) % 360, -p['inc']
    d = pmag.fisher_mean(unify(sub[['dir_dec', 'dir_inc']].values.tolist()))
    obs = sub[['dir_dec', 'dir_inc']].values.tolist()
    nrev = sum(pmag.angle(list(o), [d['dec'], d['inc']])[0] > 90 for o in obs)
    return p, d, round(100 * nrev / len(obs), 1)


def used(loc, tc, comp=CHRM):
    return sites[(sites['location'] == loc) & (sites['result_quality'] == 'g')
                 & (sites['dir_tilt_correction'] == tc) & (sites['dir_comp_name'] == comp)]


DESC = {
    NE: ("Paleomagnetic pole for NE-SW to ENE-WSW trending late Gardar dykes (basic dykes and "
         "two trachytes) cutting the Motzfeldt and North Qoroq complexes and the Eriksfjord "
         "Formation in the Narssarssuaq and Qagssiarssuk districts, north-eastern Gardar "
         "Province, South Greenland (Piper, 1992). The remanence is of high stability with W "
         "to WNW intermediate positive directions and one polarity; the author infers that the "
         "dykes were emplaced and magnetised over a short interval. Two multi-component sites "
         "with divergent E to NE directions (38, 39) are excluded. The pole is the Fisher mean "
         "of the in-situ site VGPs, in present-day Greenland coordinates; the author's pole, "
         "calculated from the group mean direction, is 230.8E 33.4N (dp/dm 4.7/6.9). The "
         "author states that members of the swarm cut the Older (Hviddal) giant dyke and are "
         "cut by the Ilimaussaq intrusion. The age bracket places the swarm after the Younger "
         "giant dyke complex (U-Pb baddeleyite 1163 +/- 2 and 1165.7 +/- 1.2 Ma) and before "
         "the Tugtutoq central complex (U-Pb zircon 1156 +/- 1.1 Ma), as for the Main dyke "
         "swarm of Upton (2013); it is not a measured age of the dykes."),
    SQ: ("Paleomagnetic pole for the South Qoroq complex, concentric nepheline syenite "
         "(foyaite) intrusions of the Igaliko syenite complexes, north-eastern Gardar "
         "Province, South Greenland (Piper, 1992). After removal of a steep component at "
         "initial steps, single convergent vectors with intermediate positive inclinations "
         "were isolated by both AF and thermal demagnetization; site declinations swing from W "
         "in the marginal unit to NW in the interior unit, which the author attributes to "
         "migration of the field during cooling rather than to block rotation. One sample is "
         "reversed. The sites include one contact site in Eriksfjord Formation lavas. The "
         "author reports positive contact tests: Eriksfjord lavas within about 1.5 km of the "
         "pluton are remagnetised in a South Qoroq-like direction, whereas lavas remote from "
         "later intrusions retain a different shallow westerly direction. The pole is the "
         "Fisher mean of the in-situ site VGPs, in present-day Greenland coordinates; the "
         "author's pole from the group mean direction is 215.9E 41.8N (dp/dm 10.8/15.9). The "
         "only date on the complex is a Rb-Sr whole-rock age; the complex is cut by dykes of "
         "the Main swarm (Upton, 2013). The assigned age follows the U-Pb baddeleyite date of "
         "the Younger giant dyke complex."),
    NQ: ("Paleomagnetic pole for the North Qoroq complex, five concentric nepheline syenite "
         "intrusions of the older Igaliko syenite complexes, north-eastern Gardar Province, "
         "South Greenland (Piper, 1992). The characteristic remanence has shallow W to NW "
         "directions and is predominantly of one polarity; one site and isolated cores are "
         "reversed, which the author takes to indicate remanence acquisition during protracted "
         "cooling. An amphibolite lens in the basement at the contact (site 40, included) "
         "carries a direction close to that of the pluton. The pole is the Fisher mean of the "
         "in-situ site VGPs after polarity unification, in present-day Greenland coordinates; "
         "the author's pole from the group mean direction is 202.6E 13.2N (dp/dm 5.9/11.7). "
         "The complex is not dated directly (Rb-Sr biotite regression 1268 +/- 60 Ma). Field "
         "relations place the North Qooroq centre after the Motzfeldt So centre and before the "
         "North Motzfeldt centre of the Motzfeldt-North Qooroq complex, which have CA-ID-TIMS "
         "U-Pb zircon dates of 1268.19 +/- 0.45 and 1268.58 +/- 0.50 Ma, and 1269.95 +/- 0.95 Ma, "
         "respectively (Finch et al., 2026); the age bracket covers these dates and the ca. 2 "
         "Myr offset of their 206Pb/238U dates."),
    NS: ("Paleomagnetic pole for the Narssarssuaq Stock, an undated satellite syenite body of "
         "the Igaliko complexes near North Qoroq (Piper, 1992). All samples have the same "
         "polarity, with shallow westerly magnetite-resident directions; the author infers an "
         "age of remanence similar to that of the Motzfeldt and North Qoroq complexes from the "
         "similarity of directions. The pole is the Fisher mean of the in-situ site VGPs, in "
         "present-day Greenland coordinates; the author's pole from the group mean direction "
         "is 209.0E 9.0N (dp/dm 6.8/13.6). The age bracket is the span of Gardar magmatism, "
         "not a measured age."),
    MZ: ("Characteristic remanence of the western margin of the Motzfeldt nepheline syenite "
         "complex at Qoroq Fjord, from 25 samples at two sites (60 in syenite and 59 in an E-W "
         "BD0 dolerite dyke cut by the pluton at its contact; Piper, 1992, Tables 3 and 6). The "
         "paper gives the sample-level mean only, so the direction and pole are the author's "
         "(the pole calculated from the mean direction). Single magnetite-resident components "
         "with easterly or westerly declinations and shallow inclinations record a reversal "
         "during protracted cooling. The author notes that the samples come from the margin "
         "and cannot be taken as representative of the whole pluton. Eight samples also carry "
         "a late Gardar overprint (311.1/50.9, alpha95 9; pole 204.6E 46.8N). The age bracket "
         "covers the U-Pb zircon dates on syenite pegmatites of the Motzfeldt So centre: "
         "CA-ID-TIMS 1268.19 +/- 0.45 and 1268.58 +/- 0.50 Ma, and the earlier date reassessed "
         "as 1274 +/- 5 Ma (Finch et al., 2026)."),
    EF: ("Paleomagnetic pole for the westerly shallow characteristic remanence of basal lavas, "
         "carbonatite and a tuffisite pipe of the Eriksfjord Formation at Qagssiarssuk, remote "
         "from later intrusions (Piper, 1992). The lava remanence is dominated by single high "
         "blocking-temperature components only fully removed above the Curie point of "
         "magnetite, and so resident at least in part in hematite; the carbonatite and "
         "tuffisite magnetizations are magnetite-resident with shallower inclinations, which "
         "the author suggests may record a minor difference in emplacement age or a "
         "post-eruptive origin of the hematite-held remanence in the lavas. Two higher lavas "
         "(56, 57) with ENE shallow negative directions, an incomplete asymmetric reversal, "
         "are excluded. The pole is the Fisher mean of the tilt-adjusted site VGPs (bedding "
         "dips of 15 degrees or less), in present-day Greenland coordinates; the author's pole "
         "from the group mean direction is 207.4E 9.8N (dp/dm 7.0/14.1). Age bracket: the "
         "Eriksfjord Formation outliers are cut by the Motzfeldt complex and overlie basement "
         "that cooled at about 1600 Ma, as stated by the author; not a measured age."),
    OVP: ("Pole for the late Gardar overprint in basal Eriksfjord Formation lavas within about "
          "1.5 km of the South Qoroq pluton at Narssarssuaq, and a steep component at "
          "Qagssiarssuk site 48 (Piper, 1992). Remagnetisation is complete in most samples, "
          "with a westerly positive direction similar to that of the South Qoroq complex. The "
          "pole is the Fisher mean of the in-situ site VGPs, as used by the author, in "
          "present-day Greenland coordinates; the author's pole is 229.3E 25.3N (dp/dm "
          "5.8/9.4). The age columns give the age bracket of the overprinted Eriksfjord "
          "Formation rocks; the author links the overprint to the emplacement of the South "
          "Qoroq complex (Rb-Sr 1160 +/- 8 Ma, ages table)."),
}
# key: (location, result_name, tilt correction, component, classes, lithologies, citations,
#       GPMDB result, method codes, contact test)
POLES = {
    NE: (NE, 'NE-SW trending dyke swarm pole', 0, CHRM, 'Intrusive', 'Diabase:Trachyte',
         f'{CIT}:{UPTON2003}:{UPTON2013}', 6609, LOC_MC, None),
    SQ: (SQ, 'South Qoroq complex pole', 0, CHRM, 'Intrusive:Extrusive',
         'Nepheline syenite:Basalt', f'{CIT}:{UPTON2003}:{UPTON2013}', 6610,
         LOC_MC + ':ST-C', 'C+'),
    NQ: (NQ, 'North Qoroq complex pole', 0, CHRM, 'Intrusive:Metamorphic',
         'Nepheline syenite:Amphibolite', f'{CIT}:{UPTON2013}:{FINCH2026}', 6607, LOC_MC,
         None),
    NS: (NS, 'Narssarssuaq Stock pole', 0, CHRM, 'Intrusive', 'Syenite', CIT, 6606, LOC_MC,
         None),
    EF: (EF, 'Eriksfjord Formation basal lavas pole', 100, CHRM, 'Extrusive:Intrusive',
         'Basalt:Carbonatite:Tuffisite', CIT, 6604, LOC_MC, None),
    OVP: (EF, 'Eriksfjord Formation basal lavas late Gardar overprint pole', 0, OVP,
          'Extrusive', 'Basalt', f'{CIT}:{UPTON2013}', 6605, LOC_MC, None),
}

ALL_DESC = {
    NE: ("All sites of the NE-SW trending dyke swarm (Piper, 1992, Table 4). The "
         "multi-component sites 38 and 39, with divergent E to NE directions, are excluded from "
         "the pole by the author. Age bracket: after the Younger giant dyke complex and before "
         "the Tugtutoq central complex (see the pole row); not a measured age."),
    NQ: ("All sites of the North Qoroq complex (Piper, 1992, Table 3), with the amphibolite "
         "lens in basement at the contact (site 40). Site 25 and component (a) of site 37 are "
         "excluded from the pole by the author. Age bracket: that of the pole row (U-Pb date on "
         "the adjacent Motzfeldt complex, ages table); site 40 carries the age of the Ketilidian "
         "basement."),
    EF: ("All sites of the basal Eriksfjord Formation (Piper, 1992, Table 2), with in-situ and "
         "tilt-adjusted rows: the westerly shallow characteristic remanence (sites 48 (i), 50, "
         "52, 54, 55), the late Gardar overprint near the South Qoroq pluton (sites 42-47 and 48 "
         "(ii)), and two higher lavas (56, 57) with ENE shallow negative directions that the "
         "author excludes from the group means. Age bracket: the Eriksfjord Formation outliers "
         "are cut by the Motzfeldt complex and overlie basement that cooled at about 1600 Ma "
         "(Piper, 1992); not a measured age."),
}
GCL = {NE: 'Intrusive', NQ: 'Intrusive:Metamorphic', EF: 'Extrusive:Intrusive'}
loc_rows, poles = [], {}
for key, (loc, name, tc, comp, gcl, lith, cit, gpmdb, mc, contact) in POLES.items():
    if key in ALL_DESC:
        allsub = sites[sites['location'] == loc]
        ages_all = AGE[EF] if key == EF else {k_: v for k_, v in AGE[key].items() if k_ != 'age'}
        if key == NQ:
            ages_all = dict(age_low=1266, age_high=1850)
        loc_rows.append({
            'location': loc, 'location_type': 'Region',
            'sites': ':'.join(dict.fromkeys(allsub['site'])), 'method_codes': SITE_MC,
            'citations': cit, 'geologic_classes': GCL[key],
            'lithologies': ':'.join(dict.fromkeys(allsub['lithologies'])),
            'lat_s': LAT, 'lat_n': LAT, 'lon_w': LON, 'lon_e': LON, **ages_all,
            'age_unit': 'Ma', 'description': ALL_DESC[key], **GEOG})
    sub = used(loc, tc, comp)
    p, d, rev = pole_and_dir(sub)
    poles[key] = (p, d, sub)
    r = {'location': loc, 'location_type': 'Region', 'result_name': name,
         'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(sub['site']),
         'method_codes': mc, 'citations': cit, 'geologic_classes': gcl, 'lithologies': lith,
         'lat_s': LAT, 'lat_n': LAT, 'lon_w': LON, 'lon_e': LON, **AGE[key],
         'age_unit': 'Ma', 'dir_tilt_correction': tc,
         'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
         'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
         'dir_n_sites': int(d['n']), 'pole_comp_name': comp,
         'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
         'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
         'pole_n_sites': int(p['n']), 'pole_reversed_perc': rev,
         'contact_test': contact, 'external_database_ids': f'GPMDB[{gpmdb}]',
         'description': DESC[key], **GEOG}
    loc_rows.append(r)

# Motzfeldt: sample-level mean (Table 3), direction and pole as published
loc_rows.append({
    'location': MZ, 'location_type': 'Region', 'result_name': 'Motzfeldt complex margin pole',
    'result_type': 'a', 'result_quality': 'g', 'method_codes': f'{SO}:{LP}:DE-BFL:DE-FM',
    'citations': f'{CIT}:{UPTON2003}:{UPTON2013}', 'geologic_classes': 'Intrusive',
    'lithologies': 'Nepheline syenite:Diabase', 'lat_s': LAT, 'lat_n': LAT, 'lon_w': LON,
    'lon_e': LON, **AGE[MZ], 'age_unit': 'Ma', 'dir_tilt_correction': 0, 'dir_dec': 286.0,
    'dir_inc': 4.3, 'dir_alpha95': 12, 'dir_k': 6, 'pole_comp_name': CHRM, 'pole_lat': 9.6,
    'pole_lon': 211.8, 'pole_dp': 6.1, 'pole_dm': 12.2,
    'external_database_ids': 'GPMDB[6608]', 'description': DESC[MZ], **GEOG})
locs = pd.DataFrame(loc_rows)

# ---- ages table: measured dates on the units of this contribution -----------------
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic')
AGE_ROWS = [
    (SQ, 1160, 4.0, 'GM-RBSR-I', 'Stenian', UPTON2013,
     'Rb-Sr whole-rock regression, South Qoroq syenites and nepheline syenites: 1160 +/- 8 Ma '
     '(2 sigma; Blaxland et al., 1978, as compiled in Upton, 2013, Table 1).'),
    (NQ, 1268, 30.0, 'GM-RBSR', 'Ectasian', UPTON2013,
     'Rb-Sr biotite regression, North Qoroq nepheline syenites and lujavrite: 1268 +/- 60 Ma '
     '(2 sigma; Blaxland et al., 1978, as compiled in Upton, 2013, Table 1). The '
     'paleomagnetic paper quotes 1291 +/- 61 Ma, calculated with an earlier decay constant.'),
    (MZ, 1275.3, 0.55, 'GM-UPB', 'Ectasian', f'{UPTON2003}:{UPTON2013}:{FINCH2026}',
     'U-Pb zircon, Motzfeldt syenite pegmatite: 1275.3 +/- 1.1 Ma (2 sigma; Salmon et al., in '
     'Upton et al., 2003, Table 1, and Salmon, 2013, in Upton, 2013, Table 1); reassessed as '
     '1274 +/- 5 Ma (95% CI including decay-constant uncertainty) by Finch et al. (2026).'),
    (NQ, 1268.19, 0.23, 'GM-UPB', 'Ectasian', FINCH2026,
     'CA-ID-TIMS U-Pb zircon, weighted mean 207Pb/206Pb date of 1268.19 +/- 0.45 Ma (2 sigma) on '
     'zircon aegirine pegmatite GJM06-18 of the Motzfeldt So centre, which field relations place '
     'before the North Qooroq centre (Finch et al., 2026).'),
    (NQ, 1268.58, 0.25, 'GM-UPB', 'Ectasian', FINCH2026,
     'CA-ID-TIMS U-Pb zircon, weighted mean 207Pb/206Pb date of 1268.58 +/- 0.50 Ma (2 sigma) on '
     'zircon aegirine pegmatite GJM06-29 of the Motzfeldt So centre (Finch et al., 2026, '
     'supporting information summary table; 1269.32 +/- 0.48 Ma in its text).'),
    (NQ, 1269.95, 0.48, 'GM-UPB', 'Ectasian', FINCH2026,
     'CA-ID-TIMS U-Pb zircon, lower intercept 207Pb/206Pb date of 1269.95 +/- 0.95 Ma (2 sigma) on '
     'sample AF-95-101 of the North Motzfeldt centre, which field relations place after the '
     'North Qooroq centre (Finch et al., 2026).'),
    (MZ, 1273, 3.0, 'GM-UPB', 'Ectasian', UPTON2013,
     'U-Pb zircon and pyrochlore, Motzfeldt nepheline syenite: 1273 +/- 6 Ma (2 sigma; '
     'McCreath et al., 2012, as compiled in Upton, 2013, Table 1).'),
    (MZ, 1282, 15.0, 'GM-RBSR', 'Ectasian', UPTON2013,
     'Rb-Sr biotite regression, early Motzfeldt complex gabbro, nepheline syenite and '
     'lujavrite: 1282 +/- 30 Ma (2 sigma; Blaxland et al., 1978, as compiled in Upton, 2013, '
     'Table 1). The paleomagnetic paper quotes 1291 +/- 31 Ma, calculated with an earlier '
     'decay constant.'),
]
ages = pd.DataFrame([{
    'location': loc, 'age': a, 'age_sigma': s, 'age_unit': 'Ma', 'method_codes': mc,
    'citations': cit, **TS, 'timescale_period': per, 'description': desc}
    for loc, a, s, mc, per, cit, desc in AGE_ROWS])


# ---- write ---------------------------------------------------------------------
def table_text(df, kind):
    df = df.dropna(axis=1, how='all').copy()
    for c in df.columns:                  # 1275.0 -> 1275; keep significant decimals
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return f'tab delimited\t{kind}\n' + df.fillna('').to_csv(sep='\t', index=False)


for out, loc in ((OUT_NE, NE), (OUT_SQ, SQ), (OUT_NQ, NQ)):
    for kind, df in (('sites', sites), ('locations', locs), ('ages', ages)):
        sub = df[df['location'] == loc]
        path = os.path.join(out, f'{kind}.txt')
        if len(sub):
            with open(path, 'w', encoding='utf-8') as f:
                f.write(table_text(sub, kind))
        elif os.path.exists(path):
            os.remove(path)

stamp = date.today().strftime('%d.%b.%Y')
upload = os.path.join(OUT_NE, f'Piper1992_Gardar_intrusions_{stamp}.txt')
with open(upload, 'w', encoding='utf-8') as f:
    f.write('>>>>>>>>>>\n'.join(table_text(df, kind) for kind, df in
                                 (('locations', locs), ('sites', sites), ('ages', ages))))
print(f'-I- wrote {upload}')

# ---- report and checks -------------------------------------------------------------
for key, (p, d, sub) in poles.items():
    print(f'  {POLES[key][1]:60s} B {int(p["n"]):2d} N {int(sub["dir_n_samples"].sum()):3d} '
          f'pole {p["inc"]:.1f}/{p["dec"]:.1f} A95 {p["alpha95"]:.1f} K {p["k"]:.1f} | '
          f'dir {d["dec"]:.1f}/{d["inc"]:.1f} a95 {d["alpha95"]:.1f} k {d["k"]:.1f}')

# author's group means (Tables 2-5): D, I
GROUP = {NE: (282.9, 50.9), SQ: (299.9, 51.2), NQ: (295.7, 2.5), NS: (288.2, 0.8),
         EF: (290, 1), OVP: (279, 42)}
for key, (D, I) in GROUP.items():
    d = poles[key][1]
    assert pmag.angle([d['dec'], d['inc']], [D, I])[0] < 1.0, key

# poles of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B, N)
EXPECT = {NE: (34.1, 231.3, 5.8, 18, 102), SQ: (42.2, 217.0, 14.9, 9, 67),
          NQ: (13.5, 202.5, 10.6, 12, 65)}
for key, (plat, plon, a95, nsite, nsamp) in EXPECT.items():
    p, d, sub = poles[key]
    assert (round(p['inc'], 1), round(p['dec'], 1), round(p['alpha95'], 1)) == \
        (plat, plon, a95), key
    assert int(p['n']) == nsite and int(sub['dir_n_samples'].sum()) == nsamp, key
print('-I- NE-SW, South Qoroq and North Qoroq poles match the compilation')

sys.path.insert(0, os.path.join(REPO, 'scripts'))
from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(upload, tables=['locations', 'sites', 'ages'], server=True)
