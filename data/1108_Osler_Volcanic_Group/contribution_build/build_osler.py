"""Build the MagIC contribution for the Osler Volcanic Group poles (three reversed, one normal).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Swanson-Hysell, N. L., Vaughan, A. A., Mustain, M. R., & Asp, K. E. (2014). Confirmation of
progressive plate motion during the Midcontinent Rift's early magmatic stage from the Osler
Volcanic Group, Ontario, Canada. G-cubed 15, 2039-2047. doi:10.1002/2013GC005180

This is a new version of the authors' MagIC contribution for that paper (same reference
DOI; ../previous_MagIC/magic_contribution_18693.txt). It keeps the Simpson Island
measurement-level data and adds the site means of the two other studies whose flows enter
the poles, citing their own DOIs:
  - Halls, H. C. (1974). A paleomagnetic reversal in the Osler Volcanic Group, northern Lake
    Superior. CJES 11, 1200-1207. doi:10.1139/e74-113 (all 30 sites);
  - Swanson-Hysell, N. L., Ramezani, J., Fairchild, L. M., & Rose, I. R. (2019). Failed
    rifting and fast drifting. GSA Bulletin 131, 913-940. doi:10.1130/B31944.1 (Agate Point
    AP1-AP5, Puff Island Puf1-Puf2). Their measurement-level data are in the MagIC
    contribution of Swanson-Hysell et al. (2019), which carries the same seven site rows; this
    build asserts that the rows are identical (../../1095_North_Shore_Volcanic_Group/sites.txt,
    written by build_nsvg.py).
Dates: Davis, D. W., & Sutcliffe, R. H. (1985). U-Pb ages from the Nipigon plate and northern
Lake Superior. GSA Bulletin 96, 1572-1579. Davis, D. W., & Green, J. C. (1997). CJES 34,
476-488. doi:10.1139/e17-039. Swanson-Hysell et al. (2019) Table 1. Uncertainties are 2 sigma
or 95% confidence; age_sigma is 1 sigma.

Structure and interpretation
----------------------------
  Osler reverse lower   Simpson Island flows with composite height < 1041 m (30): the lower
                        third of Swanson-Hysell et al. (2014)
  Osler reverse middle  Simpson Island flows 1041-2083 m (20): the middle third
  Osler reverse upper   Simpson Island flows > 2083 m (34) + Halls (1974) reversed sites 6-30
                        (25) + Agate Point AP1-AP5 (5) = 64 (Swanson-Hysell et al., 2019,
                        Table 3)
  Osler normal          Halls (1974) normal sites combined into their two flows (1+2+5 and
                        3+4, from the mapping reported by Swanson-Hysell et al., 2019) +
                        Puf1, Puf2 = 4 (Swanson-Hysell et al., 2019, Table 3)
  Simpson Island intrusions  five diabase dike and sill sites with measurement-level data and
                        no published site mean; not used in any pole.
The three reversed poles are the compilation poles; their stratigraphic succession records
progressive plate motion (Swanson-Hysell et al., 2014). The normal pole is a published result
(Portage Lake normal-polarity zone, ca. 1095 Ma) of only four flows. Not entered as poles: the
superseded upper-third (34 flows) and upper-third + Halls (59 flows) poles of
Swanson-Hysell et al. (2014) (named in the upper-pole description) and Halls' (1974) own
poles. The normal-polarity location has a row listing all of its sites (no result) before its
pole row, because Halls' normal sites 1-5 enter the pole through their two flow means.
Poles: Fisher mean of the polarity-unified tilt-corrected site VGPs, reported in the
northern hemisphere as in the papers. Location mean directions: Fisher mean of the
tilt-corrected site directions in the observed polarity. Each flow has a tilt-corrected row
(with VGP) and a geographic row; dir_nrm_origin 'p' (the authors interpret the remanence as
primary). Ages are rock ages. The three reversed poles carry the compilation ages
(Swanson-Hysell et al., 2019, Table 3; the middle pole bracketed between the lower and upper
ones): lower 1108 (1105.15-1110), middle 1107 (1105.48-1110), upper 1105.15
(1104.82-1105.48) Ma; the normal pole the Table 3 age 1095 (1080-1100) Ma. Site rows carry the
bracket of their pole only. The undated intrusions are younger than the lavas they cut and
carry the span of Midcontinent Rift magmatism, 1083-1110 Ma, as a bracket. The ages table
holds the measured dates. GPMDB[9515] and GPMDB[10017] are on the lower and middle pole rows,
which are those results. The upper pole carries fold_test F+ (ST-F): a bootstrap fold test
(Tauxe and Watson, 1994) on its 64 flows gives the tightest grouping at 100-135% untilting
(5000 pseudosamples; pole notebook). The lower and middle poles have no field test.

Sources and checks
------------------
- Simpson Island (84 flows): supporting-information table 'Simpson Island paleomagnetic site
  mean data' of the published article (vector PDF) -> SH2014b_TableS1_verified.csv. The table
  has no alpha95 column; alpha95 and bedding are from the authors' MagIC data (previous
  version). Geographic directions reproduce from the tilt-corrected ones with that bedding
  (asserted). The printed VGPs of these reversed flows are their northern-hemisphere
  antipodes; they are stored as the VGP of the observed direction. All reproduce from the
  printed direction and coordinates to <= 0.15 deg except SI3(20.1 to 28.9) (0.4 deg; the
  printed value is kept and the row says so). dir_k is not published and is left blank.
- Halls (1974) Table 1, transcribed from the 300-dpi page image (HALLS_T1). Table 1 prints
  site 18 k = 1224. Table 2 prints the tilt-corrected reversed mean inclination as -75.5; the
  site data (115.0/-57.6), Fig. 4C (I = -57.5) and the pole latitude (43.1 N) give -57.5.
  Tilt corrections reproduce from D1/I1 and strike/dip with dip direction = strike + 90
  (asserted). alpha95 is computed from k and N. The paper gives one locality coordinate
  (48.7 N, 88.1 W); site coordinates are those digitised from Halls' site map in his MagIC
  contribution (FS-LOC-GOOGLE). Methods: pilot AF demagnetization to 400 Oe, site means at the
  optimum blanket field; sun-compass cores, except the seven '*' sites (20, 22-26, 30), which
  are oriented blocks (magnetic compass). Normal sites 1-5 are result_quality 'b': they sample
  two flows, whose means (Fisher mean of the site-mean directions, VGP at Halls site 1 and 3)
  are result_type 'a' rows.
- Swanson-Hysell et al. (2019) Table 2 (tilt-corrected n, dec, inc, k, R, alpha95, VGP;
  checked against the page image); geographic means, coordinates, heights and bedding from
  the authors' MagIC data.
- Measurement-level tables (samples, specimens, measurements) are copied from the previous
  version with the edits MagIC's current validation requires: geologic_types 'Dike' ->
  'Volcanic Dike' (samples, specimens); method codes for the 31 specimen records without an
  interpretation (the protocol codes of their measurements, or LP-NONE where none are
  archived); and 'T-NO' -> 'LT-NO' in two NRM measurement records.
- Lab: Institute for Rock Magnetism (Swanson-Hysell et al., 2014, Methods).

Outputs: ../sites.txt, ../locations.txt, ../ages.txt and the combined upload file
../Swanson-Hysell2014_Osler_Volcanic_Group_<DD.Mon.YYYY>.txt (locations, sites, samples,
specimens, measurements, ages; MagIC adds the contribution table).
Run: ~/miniforge3/envs/pmagpy-dev/bin/python build_osler.py (after build_nsvg.py of
../../1095_North_Shore_Volcanic_Group).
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
OUT = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(OUT))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
PREV = os.path.join(OUT, 'previous_MagIC', 'magic_contribution_18693.txt')
SEP = '>>>>>>>>>>'

DOI14 = '10.1002/2013GC005180'
DOI74 = '10.1139/e74-113'
DOI19 = '10.1130/B31944.1'
DOI97 = '10.1139/e17-039'
DOI85 = '10.1130/0016-7606(1985)96<1572:UAFTNP>2.0.CO;2'

LOWER, MIDDLE, UPPER, NORMAL = ('Osler reverse lower', 'Osler reverse middle',
                                'Osler reverse upper', 'Osler normal')
SIMPSON = 'Simpson Island intrusions'
NSVG_SITES = os.path.join(os.path.dirname(OUT), '1095_North_Shore_Volcanic_Group', 'sites.txt')
# nominal age, age_low, age_high (compilation = Swanson-Hysell et al., 2019 Table 3; the
# middle pole is not in Table 3 -- it is bracketed between the lower and upper poles)
AGES = {LOWER: (1108, 1105.15, 1110), MIDDLE: (1107, 1105.48, 1110),
        UPPER: (1105.15, 1104.82, 1105.48), NORMAL: (1095, 1080, 1100),
        SIMPSON: (None, 1083, 1110)}
GPMDB = {LOWER: 'GPMDB[9515]', MIDDLE: 'GPMDB[10017]'}   # exactly these published results
# poles of the Swanson-Hysell et al. (2026) compilation and Swanson-Hysell et al. (2019)
# Table 3 (pole lon, pole lat, A95, number of sites, number of samples)
TARGET = {LOWER: (218.6, 40.9, 4.8, 30, 179), MIDDLE: (211.3, 42.7, 8.2, 20, 139),
          UPPER: (203.4, 42.3, 3.7, 64, 386), NORMAL: (171.9, 32.0, 9.7, 4, None)}

# ---- Halls (1974) Table 1 (page image, 300 dpi) -----------------------------------
# site, N samples, D1, I1 (in situ), H optimum AF field (Oe), k, strike, dip,
# D2, I2 (tilt corrected), angular deviation from mean (deg), J0, J200/J0 (%),
# J400/J200 (%), magnetic compass (block samples; '*' in Table 1)
HALLS_T1 = [
    ('1', 5, 293.1, 34.5, 200, 517, 45, 10, 289.8, 43.6, 8, 1.95, 67.2, 54.2, False),
    ('2', 5, 290.6, 31.9, 150, 243, 50, 12, 285.7, 42.0, 10, 3.57, 38.9, 28.1, False),
    ('3', 5, 310.0, 24.6, 100, 2485, 56, 14, 307.4, 37.9, 7, 2.22, 92.4, 83.2, False),
    ('4', 5, 303.9, 18.2, 150, 331, 45, 12, 302.8, 29.9, 10, 1.11, 92.4, 82.0, False),
    ('5', 5, 297.3, 33.1, 300, 130, 45, 10, 294.7, 42.5, 4, 3.33, 40.7, 36.3, False),
    ('6', 5, 112.6, -18.1, 100, 70, 41, 28, 106.1, -44.2, 14, 2.01, 11.4, 38.5, False),
    ('7', 6, 124.5, -45.3, 250, 351, 59, 20, 109.8, -62.4, 6, 4.08, 87.9, 73.4, False),
    ('8', 5, 144.3, -47.0, 400, 679, 60, 18, 140.7, -64.8, 15, 12.28, 41.6, 40.3, False),
    ('9', 3, 121.0, -39.1, 150, 321, 55, 20, 110.0, -56.6, 3, 4.12, 55.5, 32.3, False),
    ('10', 5, 129.7, -12.1, 150, 59, 44, 30, 128.2, -42.0, 17, 3.75, 52.7, 40.0, False),
    ('11', 3, 106.7, -33.9, 400, 456, 42, 30, 88.3, -59.1, 14, 11.86, 27.9, 19.8, False),
    ('12', 5, 123.2, -9.6, 250, 240, 42, 40, 118.6, -48.9, 8, 5.32, 47.0, 47.2, False),
    ('13', 3, 126.4, -3.3, 250, 886, 30, 35, 128.1, -38.0, 21, 4.01, 42.4, 43.1, False),
    ('14', 6, 111.9, -36.2, 200, 121, 30, 20, 108.2, -55.8, 4, 1.31, 28.2, 11.2, False),
    ('15', 6, 117.6, -16.1, 300, 402, 25, 30, 118.5, -46.0, 11, 1.87, 40.5, 31.4, False),
    ('16', 6, 107.7, -9.3, 150, 125, 20, 45, 106.0, -54.2, 6, 9.25, 24.6, 28.8, False),
    ('17', 4, 99.1, -29.8, 300, 362, 20, 25, 93.7, -54.1, 12, 4.25, 31.7, 19.9, False),
    ('18', 4, 123.8, -43.2, 200, 1224, 65, 12, 116.0, -53.0, 4, 3.08, 89.2, 69.0, False),
    ('19', 4, 132.1, -53.0, 200, 871, 43, 12, 131.7, -64.9, 11, 2.89, 36.3, 42.2, False),
    ('20', 4, 122.3, -46.0, 250, 108, 42, 10, 119.9, -55.8, 3, 10.19, 66.1, 51.0, True),
    ('21', 5, 100.8, -45.9, 300, 84, 20, 20, 94.3, -65.5, 13, 11.97, 32.9, 33.7, False),
    ('22', 5, 97.9, -38.9, 200, 94, 20, 20, 91.8, -58.2, 12, 4.93, 87.2, 42.9, True),
    ('23', 4, 122.1, -55.1, 300, 69, 55, 10, 114.3, -64.0, 7, 0.76, 61.2, 26.3, True),
    ('24', 3, 122.2, -22.3, 400, 77, 55, 20, 116.8, -40.4, 17, 0.047, 94.1, 88.2, True),
    ('25', 3, 130.9, -39.2, 150, 166, 50, 20, 126.3, -58.7, 6, 0.037, 86.7, 72.3, True),
    ('26', 3, 127.6, -56.2, 300, 3634, 50, 20, 112.0, -75.1, 18, 4.29, 63.4, 42.2, True),
    ('27', 3, 122.3, -60.5, 400, 729, 40, 10, 118.6, -70.3, 13, 7.90, 77.4, 72.0, False),
    ('28', 3, 132.3, -47.2, 150, 1039, 40, 7, 132.6, -54.1, 11, 25.80, 22.8, 49.1, False),
    ('29', 3, 129.3, -47.5, 250, 1149, 40, 7, 129.1, -54.5, 9, 18.00, 61.4, 67.5, False),
    ('30', 5, 98.7, -75.8, 300, 267, 39, 6, 80.5, -80.4, 26, 46.74, 71.1, 36.4, True),
]
# site coordinates digitised from Halls (1974) Figs. 2-3 (Halls' MagIC contribution)
HALLS_COORDS = {
    '1': (48.626429, 271.894142), '2': (48.637185, 271.913846), '3': (48.640811, 271.928039),
    '4': (48.655732, 271.959099), '5': (48.661489, 271.958187), '6': (48.661051, 271.948459),
    '7': (48.678061, 271.97532), '8': (48.680014, 271.973994), '9': (48.676652, 271.940536),
    '10': (48.664307, 271.930409), '11': (48.657548, 271.928069), '12': (48.65743, 271.921876),
    '13': (48.651106, 271.914755), '14': (48.648101, 271.917061), '15': (48.646972, 271.90239),
    '16': (48.639491, 271.89768), '17': (48.634582, 271.887024), '18': (48.605248, 271.835216),
    '19': (48.607343, 271.825585), '20': (48.590795, 271.807852), '21': (48.636336, 271.88093),
    '22': (48.643347, 271.880385), '23': (48.615971, 271.842478), '24': (48.678789, 271.942681),
    '25': (48.692757, 271.951564), '26': (48.711501, 271.93353), '27': (48.674874, 271.903443),
    '28': (48.677416, 271.898722), '29': (48.679736, 271.897319), '30': (48.593955, 271.782033)}
HALLS_FLOWS = {'H74-N1-2-5': ['1', '2', '5'], 'H74-N3-4': ['3', '4']}

# ---- Swanson-Hysell et al. (2019) Table 2 (tilt corrected; page image) ------------
# site, n, dec, inc, k, R, alpha95, VGP lat, VGP lon
SH19_T2 = [
    ('AP1', 8, 102.9, -73.3, 535, 7.9869, 2.4, -46.0, 45.6),
    ('AP2', 8, 94.4, -64.7, 562, 7.9875, 2.3, -35.4, 34.6),
    ('AP3', 8, 105.4, -59.0, 358, 7.9804, 2.9, -37.9, 21.8),
    ('AP4', 8, 89.5, -69.1, 177, 7.9603, 4.2, -36.3, 42.9),
    ('AP5', 8, 53.9, -75.4, 75, 7.9062, 6.5, -29.0, 66.5),
    ('Puf1', 8, 303.4, 25.2, 219, 7.9680, 3.8, 31.7, 164.8),
    ('Puf2', 7, 296.9, 24.7, 293, 6.9795, 3.5, 27.3, 170.1),
]
# from the authors' MagIC data (Swanson-Hysell et al., 2019): lat, lon, section height (m), geographic dec,
# inc, k, R, alpha95, bedding dip, dip direction (samples table)
SH19_16645 = {
    'AP1': (48.61012, 271.80139, 2.30625, 126.8, -64.0, 535, 7.9869, 2.4, 13, 160.3),
    'AP2': (48.60986, 271.80161, 12.425, 114.0, -57.3, 567, 7.9876, 2.3, 13, 160.3),
    'AP3': (48.60952, 271.802, 38.3, 119.1, -50.2, 356, 7.9803, 2.9, 13, 160.3),
    'AP4': (48.60881, 271.80184, 47.85625, 114.2, -62.1, 177, 7.9604, 4.2, 13, 160.3),
    'AP5': (48.60831, 271.80218, 61.3125, 102.0, -73.6, 75, 7.9061, 6.5, 13, 160.3),
    'Puf1': (48.65753, 271.96054, 2.3125, 305.7, 16.1, 218, 7.9678, 3.8, 11, 159.1),
    'Puf2': (48.65744, 271.96056, 4.94286, 299.6, 16.4, 291, 6.9794, 3.5, 11, 159.1),
}
# (the authors' tilt-corrected site means agree with Table 2 in n, dec, inc, k, R, alpha95)

INTRUSIONS = {   # intrusion sites with measurement data but no published site mean
    'SI1(69.7 to 87.6)': ('Sill', 'Diabase sill'),
    'SI3(D1 to D10)': ('Volcanic Dike', 'Diabase dike'),
    'SI8(D1-D9)': ('Volcanic Dike', 'Diabase dike'),
    'SI9(D1-D9)': ('Volcanic Dike', 'Diabase dike'),
    'SI9(D10 to D18)': ('Volcanic Dike', 'Diabase dike'),
}

MC_SI = 'FS-FD:SO-SM:LP-DIR-AF:DE-BFL:DE-FM:LP-DC4'
CHRM = 'characteristic'
MC_SH19 = 'LP-DIR-T:LT-LT-Z:DE-BFL:DE-FM:LP-DC4'
MC_H74 = 'LP-DIR-AF:DE-BLANKET:DE-FM:LP-DC2:FS-LOC-GOOGLE'
GEOG = dict(continent_ocean='North America', country='Canada', state_province='Ontario',
            terranes='Laurentia')


# ---- helpers ---------------------------------------------------------------------
def read_blocks(path):
    """Split a combined MagIC file into {table: (marker_line, raw_body)} preserving text."""
    raw = open(path, encoding='utf-8').read()
    blocks = {}
    for chunk in raw.split(SEP):
        c = chunk.lstrip('\n')
        if not c.strip():
            continue
        marker, _, body = c.partition('\n')
        blocks[marker.split('\t')[1].strip()] = (marker, body)
    return blocks


def a95_from_k(k, n):
    """Fisher alpha95 from the precision k = (N-1)/(N-R) and N."""
    r = n - (n - 1) / k
    return float(np.degrees(np.arccos(1 - (n - r) / r * (20 ** (1 / (n - 1)) - 1))))


def vgp(dec, inc, a95, lat, lon):
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    return round(float(plat), 1), round(float(plon), 1), round(float(dp), 1), round(float(dm), 1)


def ang(d1, i1, d2, i2):
    """Angle (deg) between two directions (or two poles given as lon, lat)."""
    x1, x2 = pmag.dir2cart([d1, i1, 1.]), pmag.dir2cart([d2, i2, 1.])
    return float(np.degrees(np.arccos(np.clip(np.dot(x1, x2), -1, 1))))


def fmt_a95(x):
    return round(x, 1)


blocks = read_blocks(PREV)
prev_sites = pd.read_csv(io.StringIO(blocks['sites'][1]), sep='\t', dtype=str,
                         keep_default_na=False)
prev_samples = pd.read_csv(io.StringIO(blocks['samples'][1]), sep='\t', dtype=str,
                           keep_default_na=False)

rows = []


def add(**kw):
    rows.append(kw)


def location_of_height(h):
    if h < 1041:
        return LOWER
    if h < 2083:
        return MIDDLE
    return UPPER


# ---- Simpson Island flows (Swanson-Hysell et al., 2014) ---------------------------
si = pd.read_csv(os.path.join(HERE, 'SH2014b_TableS1_verified.csv'))
assert len(si) == 84
si['loc'] = si['strat_height'].apply(location_of_height)
# the paper's grouping is by table index 0:30, 30:50, 50:84 -- check equivalence
assert list(si['loc']) == [LOWER] * 30 + [MIDDLE] * 20 + [UPPER] * 34
for r in si.itertuples():
    lat, lon = r.site_lat, round(360 + r.site_lon, 4)
    # geographic direction reproduces from the tilt-corrected one with the bedding
    d0, i0 = pmag.dotilt(r.dec_tc, r.inc_tc, (r.bed_dip_direction_magic18693 + 180) % 360,
                         r.bed_dip_magic18693)
    assert ang(d0, i0, r.dec_geo, r.inc_geo) < 0.6, (r.site_magic, d0, i0)
    # authors' VGP (northern antipode) -> VGP of the observed reversed direction
    vlat, vlon = -r.vgp_lat, round((r.vgp_lon + 180) % 360, 1)
    plat, plon, dp, dm = vgp(r.dec_tc, r.inc_tc, r.alpha95_magic18693, lat, lon)
    dev = ang(plon, plat, vlon, vlat)
    note = ''
    if dev > 0.2:
        note = (f' The tabulated VGP differs by {dev:.1f} degrees from that recomputed from '
                f'the tabulated direction and site coordinates; the tabulated value is kept.')
    age, lo, hi = AGES[r.loc]
    base = dict(site=r.site_magic, location=r.loc, result_type='i', result_quality='g',
                method_codes=MC_SI, citations=DOI14, geologic_classes='Extrusive',
                geologic_types='Lava Flow', lithologies='Basalt', lat=lat, lon=lon,
                height=r.strat_height, bed_dip=r.bed_dip_magic18693,
                bed_dip_direction=r.bed_dip_direction_magic18693,
                age_low=lo, age_high=hi, age_unit='Ma', dir_comp_name=CHRM,
                dir_nrm_origin='p', dir_polarity='r', dir_alpha95=r.alpha95_magic18693,
                dir_n_samples=r.n)
    desc = ('Tholeiitic basalt lava flow of the Osler Volcanic Group, east shore of Simpson '
            'Island (measured section ' + r.site_magic.split('(')[0].strip() + '); height is '
            'the composite stratigraphic height above the base of section SI1. Site mean of '
            'the characteristic remanence (low-Ti magnetite) isolated by alternating-field '
            'demagnetization with line fits; n = oriented samples in the mean.')
    add(**base, dir_tilt_correction=100, dir_dec=r.dec_tc, dir_inc=r.inc_tc,
        vgp_lat=vlat, vgp_lon=vlon, vgp_dp=dp, vgp_dm=dm,
        description=desc + ' Tilt-corrected direction; the VGP is that tabulated by the '
        'authors (printed there as its northern-hemisphere antipode).' + note)
    add(**base, dir_tilt_correction=0, dir_dec=r.dec_geo, dir_inc=r.inc_geo,
        description=desc + ' Geographic (in situ) direction.')

# ---- Simpson Island intrusions in 18693 (no published site mean) ------------------
for site, (gtype, what) in INTRUSIONS.items():
    smp = prev_samples[prev_samples['site'] == site]
    lats = smp['lat'].replace('', np.nan).astype(float).dropna()
    lons = smp['lon'].replace('', np.nan).astype(float).dropna()
    height = prev_sites.loc[prev_sites['site'] == site, 'height'].replace('', np.nan).dropna()
    age, lo, hi = AGES[SIMPSON]
    add(site=site, location=SIMPSON, method_codes='FS-FD:SO-SM', citations=DOI14,
        geologic_classes='Intrusive', geologic_types=gtype, lithologies='Diabase',
        lat=round(lats.mean(), 4), lon=round(lons.mean(), 4),
        height=float(height.iloc[0]) if len(height) else np.nan, age_low=lo,
        age_high=hi, age_unit='Ma',
        description=(f'{what} cutting the Osler Volcanic Group lavas on Simpson Island, '
                     'sampled with the Simpson Island flows; the samples, specimens and '
                     'measurements are archived in this contribution, but no site mean was '
                     'published and the site is not used in any pole. Undated; younger than '
                     'the lavas it cuts.'))

# ---- Halls (1974) -------------------------------------------------------------------
halls = {}
for (site, n, d1, i1, H, k, strike, dip, d2, i2, dev, j0, j200, j400, magc) in HALLS_T1:
    dipdir = (strike + 90) % 360
    dt, it = pmag.dotilt(d1, i1, dipdir, dip)
    assert ang(dt, it, d2, i2) < 0.3, (site, dt, it)
    lat, lon = HALLS_COORDS[site]
    a95 = fmt_a95(a95_from_k(k, n))
    plat, plon, dp, dm = vgp(d2, i2, a95, lat, lon)
    normal = int(site) <= 5
    halls[site] = dict(n=n, d1=d1, i1=i1, d2=d2, i2=i2, lat=lat, lon=lon)
    loc = NORMAL if normal else UPPER
    age, lo, hi = AGES[loc]
    orient = 'FS-H:SO-MAG' if magc else 'FS-FD:SO-SUN'
    otext = ('oriented block samples (magnetic compass)' if magc
             else 'drill cores oriented with a sun compass')
    desc = (f'Basalt lava flow of the Osler Volcanic Group, Nipigon Strait area, Halls (1974) '
            f'site {site} ({"above" if normal else "below"} the Puff Island angular '
            f'unconformity); {otext}. Site mean after blanket alternating-field cleaning at '
            f'the optimum field of {H} Oe (chosen from pilot stepwise demagnetization as the '
            f'field giving the highest k). Site coordinates were digitised from the site map '
            f'of Halls (1974), which gives only the locality coordinate; alpha95 is computed '
            f'from the tabulated k and N.')
    if normal:
        flow = [f for f, s in HALLS_FLOWS.items() if site in s][0]
        desc += (f' Not used as an independent site in a pole: Swanson-Hysell et al. (2019) '
                 f'report that Halls sites {", ".join(HALLS_FLOWS[flow])} sample a single '
                 f'flow, whose mean is row {flow}.')
    base = dict(site=site, location=loc, result_type='i',
                result_quality='b' if normal else 'g',
                method_codes=orient + ':' + MC_H74, citations=DOI74,
                geologic_classes='Extrusive', geologic_types='Lava Flow', lithologies='Basalt',
                lat=lat, lon=lon, bed_dip=dip, bed_dip_direction=dipdir,
                age_low=lo, age_high=hi, age_unit='Ma', dir_comp_name=CHRM,
                dir_nrm_origin='p', dir_polarity='n' if normal else 'r', dir_k=k, dir_alpha95=a95,
                dir_n_samples=n)
    add(**base, dir_tilt_correction=100, dir_dec=d2, dir_inc=i2, vgp_lat=plat, vgp_lon=plon,
        vgp_dp=dp, vgp_dm=dm, description=desc + ' Tilt-corrected direction.')
    add(**base, dir_tilt_correction=0, dir_dec=d1, dir_inc=i1,
        description=desc + ' Geographic (in situ) direction.')

# Halls normal sites combined into their two flows (Swanson-Hysell et al., 2019)
for flow, members in HALLS_FLOWS.items():
    # VGP located at the first-listed site of the flow (site 1 / site 3), as done by
    # Swanson-Hysell et al. (2019, Keweenawan_Track notebook of their repository)
    lat, lon = halls[members[0]]['lat'], halls[members[0]]['lon']
    age, lo, hi = AGES[NORMAL]
    for tc, dk, ik in [(100, 'd2', 'i2'), (0, 'd1', 'i1')]:
        f = pmag.fisher_mean([[halls[s][dk], halls[s][ik]] for s in members])
        r = dict(site=flow, location=NORMAL, result_type='a', result_quality='g',
                 method_codes='FS-FD:SO-SUN:' + MC_H74, citations=f'{DOI74}:{DOI19}',
                 geologic_classes='Extrusive', geologic_types='Lava Flow',
                 lithologies='Basalt', lat=lat, lon=lon, age_low=lo, age_high=hi,
                 age_unit='Ma', dir_comp_name=CHRM, dir_nrm_origin='p', dir_polarity='n',
                 dir_tilt_correction=tc,
                 dir_dec=round(f['dec'], 1), dir_inc=round(f['inc'], 1),
                 dir_k=round(f['k'], 1), dir_alpha95=round(f['alpha95'], 1),
                 dir_r=round(f['r'], 4),
                 dir_n_samples=int(sum(halls[s]['n'] for s in members)))
        desc = (f'Normal-polarity basalt lava flow above the Puff Island angular unconformity '
                f'(Osler Volcanic Group). Field mapping reported by Swanson-Hysell et al. '
                f'(2019) shows that Halls (1974) sites {", ".join(members)} sample this one '
                f'flow; the flow mean is the Fisher mean of those site-mean directions (unit '
                f'weight; dir_k and dir_alpha95 refer to the site means, dir_n_samples to the '
                f'samples in them), located at the digitised coordinates of Halls site {members[0]} as '
                f'in Swanson-Hysell et al. (2019).')
        if tc == 100:
            plat, plon, dp, dm = vgp(f['dec'], f['inc'], f['alpha95'], lat, lon)
            r.update(vgp_lat=plat, vgp_lon=plon, vgp_dp=dp, vgp_dm=dm,
                     description=desc + ' Tilt-corrected direction.')
        else:
            r.update(description=desc + ' Geographic (in situ) direction.')
        add(**r)

# ---- Swanson-Hysell et al. (2019): Agate Point and Puff Island --------------------
for (site, n, dec, inc, k, R, a95, vlat, vlon) in SH19_T2:
    lat, lon, h, dg, ig, kg, Rg, a95g, bdip, bdd = SH19_16645[site]
    d0, i0 = pmag.dotilt(dec, inc, (bdd + 180) % 360, bdip)
    assert ang(d0, i0, dg, ig) < 0.3, (site, d0, i0)
    plat, plon, dp, dm = vgp(dec, inc, a95, lat, lon)
    assert ang(plon, plat, vlon, vlat) < 0.2, (site, plat, plon)
    agate = site.startswith('AP')
    loc = UPPER if agate else NORMAL
    age, lo, hi = AGES[loc]
    if agate:
        desc = ('Basalt lava flow of the upper reversed-polarity Osler Volcanic Group at Agate '
                'Point, in the stratigraphic section containing the dated rhyolite flow AP71 '
                '(height within the Agate Point section).')
    else:
        desc = ('Normal-polarity basalt lava flow above the Puff Island angular unconformity '
                '(Osler Volcanic Group), one of the two flows on Puff Island not sampled by '
                'Halls (1974) (height within the Puff Island section).')
    desc += (' Site mean of line fits to thermal demagnetization data (after low-temperature '
             'treatment in liquid nitrogen); measurement-level data are in the MagIC '
             'contribution of Swanson-Hysell et al. (2019).')
    base = dict(site=site, location=loc, result_type='i', result_quality='g',
                method_codes=MC_SH19, citations=DOI19, geologic_classes='Extrusive',
                geologic_types='Lava Flow', lithologies='Basalt', lat=lat, lon=lon, height=h,
                bed_dip=bdip, bed_dip_direction=bdd, age_low=lo, age_high=hi,
                age_unit='Ma', dir_comp_name=CHRM, dir_nrm_origin='p',
                dir_polarity='r' if agate else 'n',
                dir_n_samples=n)
    add(**base, dir_tilt_correction=100, dir_dec=dec, dir_inc=inc, dir_k=k, dir_r=R,
        dir_alpha95=a95, vgp_lat=vlat, vgp_lon=vlon, vgp_dp=dp, vgp_dm=dm,
        description=desc + ' Tilt-corrected direction; VGP as tabulated by the authors.')
    add(**base, dir_tilt_correction=0, dir_dec=dg, dir_inc=ig, dir_k=kg, dir_r=Rg,
        dir_alpha95=a95g, description=desc + ' Geographic (in situ) direction (not '
        'tabulated in the paper).')

SITE_COLS = ['site', 'location', 'result_type', 'result_quality', 'method_codes', 'citations',
             'geologic_classes', 'geologic_types', 'lithologies', 'lat', 'lon', 'height',
             'bed_dip', 'bed_dip_direction', 'age_low', 'age_high', 'age_unit',
             'dir_comp_name', 'dir_nrm_origin', 'dir_tilt_correction', 'dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k', 'dir_r',
             'dir_n_samples', 'dir_polarity', 'vgp_lat', 'vgp_lon', 'vgp_dp', 'vgp_dm',
             'description']
sites = pd.DataFrame(rows)[SITE_COLS]
sites['dir_tilt_correction'] = sites['dir_tilt_correction'].astype('Int64')
sites['dir_n_samples'] = sites['dir_n_samples'].astype('Int64')
sites['dir_k'] = pd.to_numeric(sites['dir_k'])

# every site referenced by the pass-through samples table must be present
assert set(prev_samples['site']) <= set(sites['site']), set(prev_samples['site']) - set(sites['site'])
assert not sites.duplicated(['site', 'dir_tilt_correction']).any()

# ---- poles ---------------------------------------------------------------------------
tc = sites[(sites['dir_tilt_correction'] == 100) & (sites['result_quality'] == 'g')]


def pole_of(sub):
    blk = pmag.flip(ipmag.make_di_block(sub['vgp_lon'].tolist(), sub['vgp_lat'].tolist()),
                    combine=True)
    return ipmag.fisher_mean(di_block=blk)


def dir_of(sub):
    """Fisher mean in the observed polarity (all sites of each pole share one polarity)."""
    assert sub['dir_polarity'].nunique() == 1
    return ipmag.fisher_mean(dec=sub['dir_dec'].tolist(), inc=sub['dir_inc'].tolist())


LOC_INFO = {
    LOWER: dict(
        ltype='Stratigraphic Section', rname='Osler Volcanic Group lower reversed-polarity pole',
        cit=DOI14, mc=MC_SI, desc=(
            'Paleomagnetic pole for the lower third of the reversed-polarity (Alona Bay '
            'polarity zone) Osler Volcanic Group exposed along the east shore of Simpson '
            'Island, Lake Superior archipelago, Ontario (Swanson-Hysell et al., 2014): '
            'tholeiitic, dominantly pahoehoe basalt flows from the base of the measured '
            'composite section to 1041 m. Each site is one flow; directions are corrected for '
            'bedding tilt measured on interflow sediments and flow tops. The pole is the '
            'Fisher mean of the site virtual geomagnetic poles, reported in the northern '
            'hemisphere as in the paper. The remanence is carried by low-Ti magnetite. The '
            'flows are older than the dated Agate Point rhyolite near the top of the reversed '
            'sequence; Swanson-Hysell et al. (2014) argue that the quartz-feldspar porphyry '
            'dated by Davis and Sutcliffe (1985) near the base of the group is intrusive, so '
            'that its date is a minimum age for the first flows. The lower third can be '
            'distinguished from the upper third of the section at the 95% level, which the '
            'authors interpret as progressive plate motion during eruption.')),
    MIDDLE: dict(
        ltype='Stratigraphic Section', rname='Osler Volcanic Group middle reversed-polarity pole',
        cit=DOI14, mc=MC_SI, desc=(
            'Paleomagnetic pole for the middle third of the reversed-polarity (Alona Bay '
            'polarity zone) Osler Volcanic Group on Simpson Island, Lake Superior '
            'archipelago, Ontario (Swanson-Hysell et al., 2014): basalt flows between 1041 and '
            '2083 m in the measured composite section. Each site is one flow; directions are '
            'corrected for bedding tilt. The pole is the Fisher mean of the site virtual '
            'geomagnetic poles, reported in the northern hemisphere as in the paper. The '
            'authors report that the middle-third directions cannot be distinguished from '
            'those of either the lower or the upper third, and interpret its intermediate mean '
            'as part of a progressive change. The flows lie stratigraphically between the '
            'lower third and the upper reversed flows dated at Agate Point; their age is '
            'bracketed, not directly dated.')),
    UPPER: dict(
        ltype='Region', rname='Osler Volcanic Group upper reversed-polarity pole',
        cit=f'{DOI19}:{DOI14}:{DOI74}', mc=f'{MC_SI}:{MC_SH19}:{MC_H74}:FS-H:SO-MAG:SO-SUN',
        desc=(
            'Paleomagnetic pole for the upper part of the reversed-polarity (Alona Bay '
            'polarity zone) Osler Volcanic Group, northern Lake Superior, Ontario, as compiled '
            'by Swanson-Hysell et al. (2019, Table 3): the flows of the upper third (above '
            '2083 m) of the Simpson Island section (Swanson-Hysell et al., 2014), the '
            'reversed-polarity flows sampled by Halls (1974) in the Nipigon Strait area within '
            'ca. 800 m below the Puff Island angular unconformity, and five flows at Agate Point '
            'in the section of the rhyolite flow dated by CA-ID-TIMS (Swanson-Hysell et al., '
            '2019). Each site is one flow; directions are tilt-corrected. The pole is the '
            'Fisher mean of the site virtual geomagnetic poles, reported in the northern '
            'hemisphere as in the paper. Halls (1974) site coordinates are digitised from his '
            'map. Swanson-Hysell et al. (2014) showed that the Halls (1974) reversed directions '
            'share a common mean with the upper third of the Simpson Island section, and '
            'reported the combined pole without the Agate Point flows (42.5 N, 201.6 E, A95 '
            '3.7, N = 59) and an upper-third Simpson Island pole (41.6 N, 205.4 E, A95 4.8, '
            'N = 34); this pole supersedes them. Halls (1974) noted that the site directions '
            'cluster markedly better after structural correction and interpreted the '
            'remanence as predating the tilting and probably primary. A bootstrap fold test '
            '(Tauxe and Watson, 1994) on the 64 flows of this pole, which differ in bedding '
            'attitude, is positive: with 5000 pseudosamples the tightest grouping is at '
            '100-135% untilting (95% bounds), and k increases from 20.1 to 42.8 on tilt '
            'correction (documented in the Swanson-Hysell et al. (2026) notebook). '
            'The remanence is carried '
            'by (titano)magnetite. The age is that of the Agate Point rhyolite flow AP71, '
            'which Swanson-Hysell et al. (2019) take as the age of the pole given its close '
            'stratigraphic proximity to the flows.')),
    NORMAL: dict(
        ltype='Region', rname='Osler Volcanic Group normal-polarity pole',
        cit=f'{DOI19}:{DOI74}', mc=f'{MC_SH19}:{MC_H74}:FS-FD:SO-SUN', desc=(
            'Paleomagnetic pole for the normal-polarity (Portage Lake polarity zone) basalt '
            'flows above the Puff Island angular unconformity, northern Lake Superior, Ontario '
            '(Swanson-Hysell et al., 2019, Table 3): the two flows sampled by Halls (1974), each '
            'represented by the mean of the Halls sites that sample it, and the two remaining '
            'exposed flows sampled by Swanson-Hysell et al. (2019). Only four flows are exposed '
            'above the unconformity at present lake level; the authors note that this low '
            'number of cooling units makes the pole of little use other than revealing that '
            'the direction is consistent with poles from normally magnetized volcanics across '
            'the rift that erupted during the Portage Lake normal-polarity zone. The pole is '
            'the Fisher mean of the site virtual geomagnetic poles. There is no direct date; '
            'the age bracket is that assigned by Swanson-Hysell et al. (2019). The '
            'unconformity marks a hiatus in Osler volcanism; the change of polarity across it '
            'is not a field test of the magnetization age.')),
}

loc_rows = []
for loc in [LOWER, MIDDLE, UPPER, NORMAL]:
    sub = tc[tc['location'] == loc]
    p, d = pole_of(sub), dir_of(sub)
    tlon, tlat, tA95, tN, tS = TARGET[loc]
    print(f'{loc:22s} pole {p["inc"]:.1f} N / {p["dec"]:.1f} E  A95 {p["alpha95"]:.1f} '
          f'K {p["k"]:.1f} N {p["n"]}  (target {tlat}/{tlon}/{tA95}/{tN}); dir '
          f'{d["dec"]:.1f}/{d["inc"]:.1f} a95 {d["alpha95"]:.1f} k {d["k"]:.1f}; '
          f'samples {int(sub["dir_n_samples"].sum())}; mean site lat/lon '
          f'{sub["lat"].mean():.2f}/{sub["lon"].mean():.2f}')
    assert (round(p['dec'], 1), round(p['inc'], 1), round(p['alpha95'], 1), p['n']) == \
        (tlon, tlat, tA95, tN), loc
    assert tS is None or int(sub['dir_n_samples'].sum()) == tS, loc
    all_rows = sites[sites['location'] == loc]
    age, lo, hi = AGES[loc]
    info = LOC_INFO[loc]
    if loc == NORMAL:
        loc_rows.append(dict(
            location=loc, location_type=info['ltype'],
            sites=':'.join(dict.fromkeys(all_rows['site'])),
            method_codes=info['mc'], citations=info['cit'], geologic_classes='Extrusive',
            lithologies='Basalt', tectonic_settings='Continental Rift',
            lat_s=all_rows['lat'].min(), lat_n=all_rows['lat'].max(),
            lon_w=all_rows['lon'].min(), lon_e=all_rows['lon'].max(),
            age_low=lo, age_high=hi, age_unit='Ma',
            description=('All sites of the normal-polarity basalt flows above the Puff Island '
                         'angular unconformity in this contribution: Halls (1974) sites 1-5, '
                         'their two flow means, and flows Puf1 and Puf2 of Swanson-Hysell et '
                         'al. (2019). Halls sites 1-5 enter the pole only through the flow '
                         'means, because they sample two flows (Swanson-Hysell et al., 2019). '
                         'The flows are not directly dated; the age bracket is that of '
                         'Swanson-Hysell et al. (2019, Table 3).'),
            **GEOG))
    mc = ':'.join(dict.fromkeys(info['mc'].split(':') + ['DE-VGP']
                                + (['ST-F'] if loc == UPPER else [])))
    loc_rows.append(dict(
        location=loc, location_type=info['ltype'], result_name=info['rname'],
        result_type='a', result_quality='g', sites=':'.join(sub['site']),
        method_codes=mc, citations=info['cit'], geologic_classes='Extrusive',
        lithologies='Basalt', tectonic_settings='Continental Rift',
        lat_s=all_rows['lat'].min(), lat_n=all_rows['lat'].max(),
        lon_w=all_rows['lon'].min(), lon_e=all_rows['lon'].max(),
        age=age, age_low=lo, age_high=hi, age_unit='Ma', dir_tilt_correction=100,
        dir_dec=round(d['dec'], 1), dir_inc=round(d['inc'], 1),
        dir_alpha95=round(d['alpha95'], 1), dir_k=round(d['k'], 1), dir_n_sites=int(d['n']),
        pole_comp_name='characteristic', pole_lat=round(p['inc'], 1),
        pole_lon=round(p['dec'], 1), pole_alpha95=round(p['alpha95'], 1),
        pole_k=round(p['k'], 1), pole_n_sites=int(p['n']),
        pole_reversed_perc=0 if loc == NORMAL else 100,
        external_database_ids=GPMDB.get(loc, ''),
        **(dict(fold_test='F+') if loc == UPPER else {}),
        description=info['desc'], **GEOG))

intr = sites[sites['location'] == SIMPSON]
age, lo, hi = AGES[SIMPSON]
loc_rows.append(dict(
    location=SIMPSON, location_type='Region',
    sites=':'.join(intr['site']), method_codes='FS-FD:SO-SM', citations=DOI14,
    geologic_classes='Intrusive', lithologies='Diabase', tectonic_settings='Continental Rift',
    lat_s=intr['lat'].min(), lat_n=intr['lat'].max(),
    lon_w=intr['lon'].min(), lon_e=intr['lon'].max(), age_low=lo, age_high=hi,
    age_unit='Ma',
    description=(
        'Diabase dikes and a sill that cut the reversed-polarity Osler Volcanic Group basalt '
        'flows in the measured sections SI1-SI9 along the east shore of Simpson Island, Lake '
        'Superior archipelago, Ontario, sampled with the flows of Swanson-Hysell et al. '
        '(2014). The samples, specimens and measurements are archived in this contribution; '
        'no site means were published and the intrusions are not used in any pole. They are '
        'undated: younger than the lavas they cut; the age bracket is the span of Midcontinent '
        'Rift magmatism.'),
    **GEOG))
LOC_COLS = ['location', 'location_type', 'result_name', 'result_type', 'result_quality',
            'sites', 'method_codes', 'citations', 'geologic_classes', 'lithologies', 'tectonic_settings', 'continent_ocean', 'country', 'state_province',
            'terranes', 'lat_s', 'lat_n', 'lon_w', 'lon_e', 'age', 'age_low', 'age_high',
            'age_unit', 'dir_tilt_correction', 'dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k',
            'dir_n_sites', 'pole_comp_name', 'pole_lat', 'pole_lon', 'pole_alpha95', 'pole_k',
            'pole_n_sites', 'pole_reversed_perc', 'fold_test', 'external_database_ids',
            'description']
locs = pd.DataFrame(loc_rows)[LOC_COLS]
for c in ['dir_tilt_correction', 'dir_n_sites', 'pole_n_sites', 'pole_reversed_perc']:
    locs[c] = locs[c].astype('Int64')

# ---- ages table: measured dates only ----------------------------------------------
AP71 = ('CA-ID-TIMS weighted mean 206Pb/238U zircon date of sample AP71, a quartz-feldspar '
        'phyric rhyolite flow at Agate Point near the top of the reversed-polarity Osler '
        'Volcanic Group (48.6072 N, 88.1987 W): 1105.15 +/- 0.33 Ma (2 sigma, internal; '
        '+/- 0.56 Ma with tracer calibration, +/- 1.3 Ma with decay-constant uncertainty), '
        'MSWD 1.4, n = 9 (Swanson-Hysell et al., 2019, Table 1). age_sigma is the 1-sigma '
        'internal uncertainty.')
STENIAN = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic',
               timescale_period='Stenian')
AGE_ROWS = [
    dict(location=UPPER, age=1105.15, age_sigma=0.165, method_codes='GM-UPB', citations=DOI19,
         description=AP71 + ' The Agate Point basalt flows of this pole are in the same '
         'section; the authors take this date as the age of the pole.'),
    dict(location=UPPER, age=1105.3, age_sigma=1.05, method_codes='GM-PBPB', citations=DOI97,
         description='Weighted average 207Pb/206Pb date of four abraded zircon fractions from '
         'sample DD81-5, Agate Point rhyolite (Davis and Green, 1997, Table 2): 1105.3 +/- 2.1 '
         'Ma (95% confidence); supersedes the 1098 +/- 4 Ma lower-intercept date of Davis and '
         'Sutcliffe (1985), which was affected by inheritance.'),
    dict(location=LOWER, age=1107.5, age_low=1105.5, age_high=1111.5, method_codes='GM-PBPB',
         citations=DOI85,
         description='Average 207Pb/206Pb date of the three youngest zircon fractions of a '
         'quartz-feldspar porphyry at the base of the Osler Group, Black Bay Peninsula, ca. 40 '
         'km west of Simpson Island: 1107.5 +4/-2 Ma (95% confidence; Davis and Sutcliffe, '
         '1985). Davis and Sutcliffe interpreted the unit as probably a flow; Swanson-Hysell '
         'et al. (2014) present field evidence that the equivalent unit on Simpson Island '
         'intrudes the basal basalt flows, in which case the date is a minimum age for the '
         'first Osler flows.'),
    dict(location=LOWER, age=1105.15, age_sigma=0.165, method_codes='GM-UPB', citations=DOI19,
         description=AP71 + ' Minimum-age constraint: the flows of this pole lie '
         'stratigraphically below the dated rhyolite.'),
    dict(location=MIDDLE, age=1105.15, age_sigma=0.165, method_codes='GM-UPB', citations=DOI19,
         description=AP71 + ' Minimum-age constraint: the flows of this pole lie '
         'stratigraphically below the dated rhyolite.'),
    dict(location=NORMAL, age=1105.15, age_sigma=0.165, method_codes='GM-UPB', citations=DOI19,
         description=AP71 + ' Maximum-age constraint: the flows of this pole lie above the '
         'Puff Island angular unconformity, stratigraphically above the dated rhyolite.'),
]
ages = pd.DataFrame([{**r, 'age_unit': 'Ma', **STENIAN} for r in AGE_ROWS])
AGE_COLS = ['location', 'age', 'age_sigma', 'age_low', 'age_high', 'age_unit', 'timescale_eon',
            'timescale_era', 'timescale_period', 'method_codes', 'citations', 'description']
ages = ages.reindex(columns=AGE_COLS)


# ---- the Agate Point and Puff Island rows equal those of Swanson-Hysell et al. (2019) ----
nsvg = pd.read_csv(NSVG_SITES, sep='\t', skiprows=1, dtype=str, keep_default_na=False)
SH19_SITES = [r[0] for r in SH19_T2]
mine = sites[sites['site'].isin(SH19_SITES)].copy()
theirs = nsvg[nsvg['site'].isin(SH19_SITES)].copy()
assert len(mine) == len(theirs) == 14
key = ['site', 'dir_tilt_correction']
mine['dir_tilt_correction'] = mine['dir_tilt_correction'].astype(str)
mine, theirs = mine.set_index(key).sort_index(), theirs.set_index(key).sort_index()
for col in [c for c in SITE_COLS if c not in key + ['location']]:
    for idx in mine.index:
        a, b = mine.at[idx, col], theirs.at[idx, col]
        if pd.isna(a) or a == '':
            assert b == '', (idx, col, a, b)
        elif isinstance(a, str):
            assert a == b, (idx, col, a, b)
        else:
            assert abs(float(a) - float(b)) < 1e-9, (idx, col, a, b)


# ---- measurement-level tables: edits required by MagIC's current validation -----------
def edit_column(body, col, func):
    """Apply func(row_dict) -> new value of `col` (or None) to each row of a raw table body.

    Only that field is rewritten, so the rest of the text is unchanged.
    """
    lines = body.split('\n')
    head = lines[0].split('\t')
    ic, n = head.index(col), 0
    for i, line in enumerate(lines[1:], 1):
        f = line.split('\t')
        if len(f) != len(head):
            continue
        new = func(dict(zip(head, f)))
        if new is not None and new != f[ic]:
            f[ic] = new
            lines[i] = '\t'.join(f)
            n += 1
    return '\n'.join(lines), n


prev_meas = pd.read_csv(io.StringIO(blocks['measurements'][1]), sep='\t', dtype=str,
                        keep_default_na=False)
LP = {spec: ':'.join(sorted({c for mc in g['method_codes'] for c in mc.split(':')
                             if c.startswith('LP-')}))
      for spec, g in prev_meas.groupby('specimen')}
fixed, n_edit = {}, {}
fixed['samples'], n_edit['samples'] = edit_column(
    blocks['samples'][1], 'geologic_types',
    lambda r: 'Volcanic Dike' if r['geologic_types'] == 'Dike' else None)
body, n1 = edit_column(blocks['specimens'][1], 'geologic_types',
                       lambda r: 'Volcanic Dike' if r['geologic_types'] == 'Dike' else None)
body, n2 = edit_column(body, 'method_codes',
                       lambda r: (LP.get(r['specimen']) or 'LP-NONE')
                       if r['method_codes'] == '' else None)
assert n2 == 31, n2
fixed['specimens'], n_edit['specimens'] = body, None
fixed['measurements'], n_edit['measurements'] = edit_column(
    blocks['measurements'][1], 'method_codes',
    lambda r: 'LT-NO' + r['method_codes'][4:] if r['method_codes'].startswith('T-NO') else None)
assert n_edit['measurements'] == 2
# rows changed in each table (a specimens row can carry both edits)
n_edit['specimens'] = sum(x != y for x, y in zip(blocks['specimens'][1].split('\n'),
                                                  fixed['specimens'].split('\n')))


# ---- write ---------------------------------------------------------------------------
def fmt(df):
    """Format numbers as MagIC text (no trailing '.0'); keep text unchanged."""
    out = df.copy()
    for c in out.columns:
        if out[c].dtype.kind == 'f':
            out[c] = out[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return out


def table_text(df, kind):
    return f'tab delimited\t{kind}\n' + fmt(df).to_csv(sep='\t', index=False)


txt = {'locations': table_text(locs, 'locations'), 'sites': table_text(sites, 'sites'),
       'ages': table_text(ages, 'ages')}
for kind, t in txt.items():
    with open(os.path.join(OUT, f'{kind}.txt'), 'w', encoding='utf-8') as f:
        f.write(t)

stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Swanson-Hysell2014_Osler_Volcanic_Group_{stamp}.txt')
parts = [txt['locations'], txt['sites']]
for kind in ['samples', 'specimens', 'measurements']:
    marker, body = blocks[kind]
    parts.append(marker + '\n' + fixed[kind])
parts.append(txt['ages'])
with open(combined, 'w', encoding='utf-8') as f:
    for i, p in enumerate(parts):
        if i:
            f.write(SEP + '\n')
        f.write(p if p.endswith('\n') else p + '\n')

# verify the pass-through blocks differ from the previous version only by the edits above
out_blocks = read_blocks(combined)
for kind in ['samples', 'specimens', 'measurements']:
    a = blocks[kind][1].rstrip('\n').split('\n')
    b = out_blocks[kind][1].rstrip('\n').split('\n')
    assert len(a) == len(b), kind
    assert sum(x != y for x, y in zip(a, b)) == n_edit[kind], kind
for kind in ['locations', 'sites', 'ages']:
    assert (out_blocks[kind][0] + '\n' + out_blocks[kind][1]).rstrip('\n') == \
        txt[kind].rstrip('\n'), kind
print(f'wrote {combined}: {len(locs)} locations, {len(sites)} site rows, {len(ages)} ages; '
      f'measurement-level tables as in the previous version except {n_edit}')

from validate_magic_contribution import validate_upload_file  # noqa: E402
if not validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True):
    raise SystemExit('MagIC validation failed')
