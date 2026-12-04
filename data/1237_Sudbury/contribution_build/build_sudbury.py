"""Build the ca. 1235 Ma Sudbury Dike Swarm MagIC contribution (data/1237_Sudbury).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Sources (each row cites its own DOI):
  Palmer, H. C., Merz, B. A. & Hayatsu, A. (1977), The Sudbury dikes of the Grenville Front
  region: paleomagnetism, petrochemistry, and K-Ar age studies, Can. J. Earth Sci. 14,
  1867-1887 (doi:10.1139/e77-158). Reference DOI of the contribution. Table 1 (site means
  after AF cleaning and site poles, pp. 1872-1873) and Table 4 (p. 1886, published means).
  Larochelle, A. (1967), The palaeomagnetism of the Sudbury diabase dyke swarm, Can. J.
  Earth Sci. 4, 323-332 (doi:10.1139/e67-015). Table II (p. 327) and Fig. 1 (p. 324).
  Stupavsky, M. & Symons, D. T. A. (1982), Extent of Grenvillian remanence components in
  rocks of the Southern Province, Can. J. Earth Sci. 19, 698-708 (doi:10.1139/e82-059).
  Table 1 (p. 701), sites 15, 16 and 29.
  Dudas, F. O., Davidson, A. & Bethune, K. M. (1994), GSC Current Research 1994-F, 97-106
  (doi:10.4095/195175): baddeleyite upper intercept 1235 +7/-3 Ma; it also reports the
  1238 +/- 4 Ma date of Krogh et al. (1987) on a dyke near Espanola.

Sources and checks
------------------
- All tables were transcribed from page images. Palmer et al. Table 1: 64 site rows with a
  usable direction; site coordinates are not tabulated and were georeferenced from their
  sampling maps (Figs. 1-5); the stored VGPs are Palmer's (whole degrees), which the
  coordinates reproduce to within 0.7 degrees (median 0.3; asserted below). The 38 Sudbury-direction sites reproduce
  Table 4 (264.8/+1.7, k 27.5; 166.9 W, 2.9 S, A95 3.3).
- Larochelle Table II: 16 sites on 13 dykes; sites 11 and 13 gave no stable direction and
  are not entered. dir_n_samples is n (homogeneously magnetized cores after 150 Oe),
  dir_n_total_samples N (cores collected); alpha95 is calculated from n and k (Larochelle
  tabulates the average angular deviation instead); VGPs and their semi-axes are as
  tabulated. Coordinates are read from Fig. 1 (georeferenced on its graticule; checked
  against Espanola and Chelmsford, ca. 1 km). Dykes I, J and C were each sampled at two
  sites (3-4, 5-6, 7-10); Larochelle's own analysis uses the 11 dyke means (his Fig. 3), so
  each two-site dyke also has a dyke-mean row (core-weighted mean of the two sites, VGP
  calculated at the mean site position).
- Stupavsky & Symons Table 1: sites 15 and 16 are Sudbury olivine diabase dikes; site 29 is
  highly altered Nipissing diabase that may have been baked by an adjacent Sudbury dike (p.
  705). k is calculated from n and R; coordinates are estimated from their Fig. 2.
- Outcrops sampled twice: Palmer sites 6, 54 and 55 are the outcrops of Larochelle sites 3,
  9 and 7, which Palmer et al. re-list as 3L, 9L and 7L.

Structure
---------
- Location 'Sudbury Dike Swarm': a row listing every site of the swarm (no result), then
  the pole rows: the compilation pole, Palmer et al.'s 38-site pole (GPMDB 2174) and the
  pole of the 23 Grenville Front sites (Palmer Table 4; GPMDB 2173).
- Location 'Grenville dyke swarm (probable), tholeiitic dikes': sites 46, 68 and 69 and their
  pole (Palmer Table 4).
- COMPOSITION selects the sites of the compilation pole. 'per_dyke' (adopted): one VGP per
  dyke -- Palmer's 38 Sudbury-direction sites except site 55, the Larochelle (1967) dykes
  (two-site dykes I, J and C as dyke means) except dykes I and D, whose outcrops Palmer
  resampled as sites 6 and 54, and Stupavsky & Symons sites 15 and 16. Where both studies
  sampled a dyke, the better-defined direction is used: Palmer 6 and 54 (k 129, 350) over
  Larochelle 3 and 9 (k 57, 73); the Larochelle dyke C mean (7 cores, alpha95 6.8) over
  Palmer 55 (4 cores, alpha95 10). Alternatives: 'compilation' (the earlier table pole) and
  'palmer_combined' (Palmer et al.'s published 38 + 14 combination; GPMDB 2175), both of
  which count the shared outcrops twice.
- dir_nrm_origin: 'p' for the Sudbury direction (primary per Palmer et al., Larochelle and
  Stupavsky & Symons), for the McGregor Bay dikes (interpreted by Palmer et al. as intruded
  with this direction at ca. 1.0 Ga); empty for the tholeiitic dikes (origin unresolved); 's' for
  the remagnetized Sudbury dikes and metadiabase of the Grenville Front group and for
  Stupavsky & Symons site 29.
- Ages are rock ages: Sudbury dikes (including the Grenville Front group, which Dudas et al.
  (1994) date as part of the swarm) 1232-1242 Ma; the compilation pole row 1235 (1232-1242);
  tholeiitic dikes 576-592 Ma (U-Pb dates on the Grenville dyke swarm, to which they are
  assigned; their K-Ar ages are apparent); site 29 (Nipissing diabase)
  2140-2190 Ma (2165 +/- 25 Ma as quoted by Stupavsky & Symons, 1982).
- No structured contact test: Palmer's site-90 baked-contact study has no unbaked host, and
  the positive tests of Sopher (1963) and Schwarz (1977) are described, not entered.
"""
import os, sys
from datetime import date
import numpy as np
import pandas as pd
import pmagpy.pmag as pmag, pmagpy.ipmag as ipmag

COMPOSITION = 'per_dyke'      # or 'compilation', 'palmer_combined'

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(OUT))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

CIT_P, CIT_L, CIT_S = '10.1139/e77-158', '10.1139/e67-015', '10.1139/e82-059'
CIT_DUDAS = '10.4095/195175'
SUD = 'Sudbury Dike Swarm'
EPZ = 'Grenville dyke swarm (probable), tholeiitic dikes'
PRIMARY, GFDIR = 'characteristic', 'Grenville Front direction'
AGE_SUD = dict(age_low=1232, age_high=1242)                 # rock age (U-Pb)
AGE_EPZ = dict(age_low=576, age_high=592)   # U-Pb on the Grenville dyke swarm (Kamo et al., 1995; Halls et al., 2015)
CIT_KAMO, CIT_HALLS = '10.1139/e95-022', '10.1016/j.precamres.2014.11.029'
AGE_NIP = dict(age_low=2140, age_high=2190)                 # Nipissing diabase, as quoted

# ---- Palmer et al. (1977) Table 1, after AF treatment ------------------------
# site, AF (Oe), N, D, I, R, k, a95, pole long., pole lat.
T1 = [
    ('1', '150', 4, 274, -2, 3.994, 499, 4, '175W', '2N'),
    ('2', '200', 4, 271, -15, 3.994, 529, 4, '177W', '5S'),
    ('3', '200', 4, 274, 7, 3.996, 843, 3, '172W', '5N'),
    ('5', '150', 2, 270, -4, 1.987, 76, 29, '173W', '1S'),
    ('6', '300', 4, 272, 7, 3.977, 129, 8, '171W', '4N'),
    ('8', '300', 4, 261, 8, 3.999, 3487, 2, '163W', '3S'),
    ('9', '300', 4, 263, 0, 3.998, 1582, 2, '167W', '5S'),
    ('10', '200', 4, 96, 27, 3.965, 85, 10, '6W', '6N'),
    ('14', '300', 2, 133, 14, 1.976, 42, 40, '29W', '22S'),
    ('16', '100', 4, 97, 14, 3.963, 82, 10, '1W', '0N'),
    ('17', '200', 4, 122, 51, 3.839, 19, 22, '35W', '4N'),
    ('18', '150', 4, 97, 7, 3.702, 10, 31, '1E', '2S'),
    ('19', '300', 4, 145, 30, 3.941, 51, 13, '45W', '20S'),
    ('21', '200', 4, 277, -4, 3.961, 77, 11, '178W', '3N'),
    ('22', '200', 4, 258, -11, 3.997, 924, 3, '167W', '12S'),
    ('23', '300', 4, 105, 18, 3.977, 133, 8, '9W', '4S'),
    ('24', '250', 4, 97, 16, 3.999, 6914, 1, '2W', '1N'),
    ('25', '200', 4, 111, 28, 3.954, 65, 12, '17W', '3S'),
    ('26', '250', 4, 103, 22, 3.999, 7316, 1, '9W', '1S'),
    ('27', '300', 4, 105, 30, 3.987, 240, 6, '14W', '2N'),
    ('28', '400', 4, 243, 16, 3.967, 90, 10, '146W', '12S'),
    ('29', '200', 4, 264, 3, 3.967, 92, 10, '166W', '3S'),
    ('34', '250', 4, 239, -10, 3.880, 25, 19, '151W', '25S'),
    ('35', '400', 4, 264, -8, 3.953, 64, 12, '170W', '7S'),
    ('36', '300', 4, 251, -23, 3.834, 18, 22, '166W', '22S'),
    ('37', '150', 4, 253, 8, 3.994, 510, 4, '156W', '9S'),
    ('38', '300, 900', 4, 248, 0, 3.875, 24, 19, '155W', '15S'),
    ('40', '300', 4, 122, 47, 3.978, 135, 8, '33W', '1N'),
    ('46', '400', 4, 116, 69, 3.996, 714, 3, '45W', '23N'),
    ('47', '150', 4, 256, 30, 3.963, 80, 10, '150W', '2N'),
    ('48r', '150', 4, 281, 33, 3.780, 14, 26, '166W', '20N'),
    ('49', '150', 4, 271, 12, 3.757, 12, 27, '168W', '5N'),
    ('50', '200', 4, 270, -5, 3.992, 371, 5, '173W', '2S'),
    ('51', '150', 3, 264, -1, 2.998, 881, 4, '167W', '5S'),
    ('52', '250', 4, 263, 7, 3.988, 255, 6, '164W', '2S'),
    ('53', '250', 4, 272, -14, 3.960, 76, 11, '178W', '4S'),
    ('54', '200', 4, 261, -5, 3.991, 350, 5, '167W', '8S'),
    ('55', '150', 4, 264, 2, 3.964, 83, 10, '167W', '3S'),
    ('56', '150', 4, 258, 0, 3.987, 233, 6, '162W', '8S'),
    ('57', '250', 4, 260, 22, 3.957, 69, 11, '157W', '2N'),
    ('58', '200', 4, 261, 6, 3.859, 21, 20, '163W', '4S'),
    ('59', '150', 4, 271, -4, 3.968, 93, 10, '175W', '1S'),
    ('60', '400', 4, 260, -5, 3.995, 646, 4, '167W', '9S'),
    ('61', '400', 4, 112, 33, 3.975, 118, 9, '17W', '1S'),
    ('62', '300', 4, 140, 36, 3.950, 60, 12, '41W', '14S'),
    ('63', '350', 4, 130, 25, 3.991, 344, 5, '29W', '15S'),
    ('65', '250', 4, 91, 31, 3.954, 65, 12, '4W', '11N'),
    ('66', '200', 4, 270, 11, 3.980, 149, 8, '167W', '4N'),
    ('68', '300', 6, 130, 58, 5.561, 11, 21, '44W', '6N'),
    ('69', '400', 4, 127, 50, 3.954, 66, 11, '38W', '1N'),
    ('72', '250', 4, 120, 3, 3.834, 18, 22, '15W', '19S'),
    ('73', '500', 4, 119, 32, 3.981, 159, 7, '24W', '6S'),
    ('74', '400', 3, 111, 19, 2.975, 81, 14, '13W', '7S'),
    ('75', '400', 4, 107, 23, 3.983, 182, 7, '12W', '3S'),
    ('76', '500', 4, 124, 27, 3.955, 67, 11, '26W', '11S'),
    ('77', '400', 3, 94, 23, 2.979, 97, 13, '2W', '6N'),
    ('79', '200', 4, 268, -6, 3.988, 255, 6, '172W', '4S'),
    ('80', '300', 4, 269, -4, 3.978, 137, 8, '172W', '2S'),
    ('84', '400', 4, 264, -10, 3.972, 107, 9, '169W', '8S'),
    ('85', '350', 4, 88, 35, 3.852, 20, 21, '3W', '15N'),
    ('90', '300', 4, 270, 10, 3.984, 186, 7, '167W', '4N'),
    ('91', '300', 4, 272, 29, 3.984, 187, 7, '161W', '13N'),
    ('92', '200', 3, 276, -7, 2.996, 582, 5, '177W', '2N'),
    ('93', '300', 4, 278, -6, 3.965, 85, 10, '178W', '3N'),
]
# Site coordinates read from the site symbols on the sampling maps of Palmer et al. (1977),
# pixel positions on a 300 dpi rendering of the article PDF (pages 2-5; the scans are 150 ppi),
# converted with each map's own graticule. The coordinates of the earlier student
# contribution (20644) mirrored east and west on Fig. 2 (up to 2 deg in longitude) and are
# not used. Checks: the three outcrops Palmer et al. share with Larochelle (1967) (sites
# 6, 54, 55 = Larochelle 3, 9, 7) fall within 4 km of the Larochelle positions (asserted
# below), and the VGPs calculated at these positions agree with Palmer's tabulated VGPs.
PALMER_PIX = {   # site: (map, x, y)
    # Fig. 2 (subregion B)
    '55': ('B', 718, 242), '29': ('B', 705, 287), '54': ('B', 697, 341), '53': ('B', 805, 310),
    '57': ('B', 348, 370), '58': ('B', 275, 385), '6': ('B', 375, 402), '8': ('B', 370, 497),
    '9': ('B', 555, 531), '38': ('B', 847, 104), '5': ('B', 910, 153), '50': ('B', 1027, 170),
    '3': ('B', 1037, 206), '1': ('B', 1068, 222), '52': ('B', 843, 215), '51': ('B', 917, 250),
    '2': ('B', 1034, 276), '48r': ('B', 1385, 45), '49': ('B', 1418, 62), '47': ('B', 1456, 78),
    '56': ('B', 1368, 207), '36': ('B', 1066, 440), '37': ('B', 1002, 472), '35': ('B', 1060, 541),
    '34': ('B', 1060, 603), '72': ('B', 1310, 658), '19': ('B', 1290, 728), '14': ('B', 1355, 728),
    '16': ('B', 1402, 758), '40': ('B', 1193, 740), '46': ('B', 1288, 773), '69': ('B', 1168, 811),
    '17': ('B', 1212, 808), '18': ('B', 1265, 826), '68': ('B', 1180, 838), '73': ('B', 1330, 843),
    '21': ('B', 695, 594), '22': ('B', 742, 636), '28': ('B', 530, 731), '27': ('B', 335, 754),
    '26': ('B', 390, 738), '10': ('B', 447, 758), '65': ('B', 282, 790), '23': ('B', 480, 805),
    '24': ('B', 507, 805), '25': ('B', 552, 870),
    # Fig. 3a (subregion D, Sudbury)
    '80': ('D', 393, 300), '79': ('D', 482, 328), '66': ('D', 465, 413), '85': ('D', 800, 315),
    # Fig. 3b (subregion C): four unnumbered symbols, assigned 74-77 along the traverse from SW
    '74': ('C', 362, 1785), '75': ('C', 395, 1713), '76': ('C', 435, 1677), '77': ('C', 642, 1603),
    # Fig. 4 (subregion F)
    '93': ('F', 495, 325), '92': ('F', 297, 777), '91': ('F', 623, 1153), '84': ('F', 260, 2345),
    # Fig. 1 insets: E (Obabika Lake), H (unnumbered symbols, assigned 61-63 from W), A
    '90': ('E', 400, 566),
    '61': ('H', 1438, 1187), '62': ('H', 1484, 1140), '63': ('H', 1534, 1140),
    '59': ('A', 586, 1075), '60': ('A', 833, 1135),
}
# per map: lat0 (deg) at y0, px per arc-minute of latitude; lonW0 (deg) at x0, px per
# minute of longitude (graticule ticks or labels; D is anchored on Ramsey Lake and the
# scale bar because its graticule labels are illegible in the scan; A has one label of
# each kind and its 10 km scale bar)
MAPGEO = {
    'B': (46.375, 185, 282.5 / 7.5, 81.5, 745, 410 / 15),
    'C': (46 + 10 / 60, 1405, 185.0, 80 + 59 / 60, 470, 130.5),
    'D': (46.467, 405, 1.853 * 51.0, 80.950, 497, 1.283 * 51.0),
    'F': (47 + 8 / 60, 366, 223.0, 79.8, 266, 154.5),
    'E': (47.15, 362, 153.0, 80 + 19 / 60, 330, 106.0),
    'H': (47.0, 1100, 106.7, 79.375, 1718, 72.8),
    'A': (46.0, 1398, 1.853 * 15.3, 82.5, 836, 1.283 * 15.3),
}
MAP_NOTE = {
    'B': 'Fig. 2', 'C': 'Fig. 3b (symbol not numbered on the map; assigned in sequence)',
    'D': 'Fig. 3a (located against Ramsey Lake and the scale bar; about 2 km)',
    'F': 'Fig. 4', 'E': 'Fig. 1, inset E',
    'H': 'Fig. 1, inset H (symbol not numbered on the map; assigned in sequence)',
    'A': 'Fig. 1, inset A',
}


def map_coord(m, x, y):
    lat0, y0, ppm_lat, lonw0, x0, ppm_lon = MAPGEO[m]
    lat = lat0 - (y - y0) / ppm_lat / 60
    lon_w = lonw0 + (x0 - x) / ppm_lon / 60
    return round(lat, 3), round(360 - lon_w, 3)


COORDS = {s: map_coord(*v) for s, v in PALMER_PIX.items()}

GF_SITES = ['10', '14', '16', '17', '18', '19', '23', '24', '25', '26', '27', '40', '61', '62',
            '63', '65', '72', '73', '74', '75', '76', '77', '85']          # Table 4, N 23
EPZ_SITES = ['46', '68', '69']                                             # Table 4, N 3
MCGREGOR = {'10', '23', '24', '25', '26', '27', '65'}   # dikes north of McGregor Bay (p. 1875, 1881)
METADIABASE = {'74', '75', '76', '77'}                  # subregion C, Grenville Province
GF_REGION = {'61', '62', '63'}                          # subregion H, Grenville Front region

rows = []
MC_P = 'LP-DIR-AF:DE-BLANKET:DE-FM'
def pole_coord(lonstr, latstr):
    lon = float(lonstr[:-1]) * (-1 if lonstr[-1] == 'W' else 1) % 360
    lat = float(latstr[:-1]) * (-1 if latstr[-1] == 'S' else 1)
    return lat, lon


def dpdm(dec, inc, a95, lat, lon):
    _, _, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    return round(float(dp), 1), round(float(dm), 1)


for (site, af, n, dec, inc, r, k, a95, plon_s, plat_s) in T1:
    lat, lon = COORDS[site]
    vlat, vlon = pole_coord(plon_s, plat_s)
    dp, dm = dpdm(dec, inc, a95, lat, lon)
    af_txt = (f'AF-cleaned direction at {af} Oe peak field' if ',' not in af
              else f'AF-cleaned direction (optimum fields tabulated as {af} Oe)')
    base = (f'Palmer et al. (1977) Table 1 site {site}; {af_txt}, the minimum-dispersion '
            'step within a stable end point. VGP as tabulated (whole degrees). Site '
            f'coordinates read from the site symbol on {MAP_NOTE[PALMER_PIX[site][0]]}; not tabulated.')
    origin = 'p'
    if site in GF_SITES:
        loc, comp, ages = SUD, GFDIR, AGE_SUD
        origin = 'p' if site in MCGREGOR else 's'
        if site in MCGREGOR:
            gtxt = ('Alkali olivine diabase dike north of McGregor Bay carrying the ESE-down '
                    'direction, interpreted by Palmer et al. as intruded at ca. 1.0 Ga; Dudas et '
                    'al. (1994) date dikes of this area as part of the Sudbury swarm.')
        elif site in METADIABASE:
            gtxt = ('Small body of recrystallized, cataclastic metadiabase of Sudbury type well '
                    'within the Grenville Province (subregion C), carrying the ESE-down direction.')
        else:
            gtxt = ('Sudbury alkali olivine diabase dike near or within the Grenville Front, '
                    'remagnetized to the ESE-down (Grenville Front) direction.')
    elif site in EPZ_SITES:
        loc, comp, ages = EPZ, PRIMARY, AGE_EPZ
        origin = None
        gtxt = ('Olivine tholeiite diabase dike in the Grenville Front region, petrographically '
                'and chemically distinct from the Sudbury dikes, with early Paleozoic apparent '
                'K-Ar ages (Palmer et al., 1977). Assigned here to the Ediacaran Grenville dyke '
                'swarm, which reaches the Georgian Bay area (Kamo et al., 1995); the age bracket '
                'spans the U-Pb dates on the swarm (Kamo et al., 1995; Halls et al., 2015). '
                'Origin of the ESE-down remanence unresolved (see the location description).')
    else:
        loc, comp, ages = SUD, PRIMARY, AGE_SUD
        gtxt = ('Sudbury alkali olivine diabase dike (Southern Province or Cobalt Plate) '
                'carrying the westerly, shallow Sudbury dike direction.')
        if site == '48r':
            gtxt += (' Resampled location of lightning-affected site 48 in a less disturbed '
                     'local field.')
        if site in ('36', '38'):
            gtxt += (' Partially remagnetized by lightning; AF demagnetization removes most, if '
                     'not all, of this component (authors).')
        if site == '90':
            gtxt += (' Dike intruding Gowganda Formation argillites; baked argillites within 0.5 '
                     'dike widths are close to the dike direction (baked-contact study, Fig. 9).')
        if site in ('59', '60'):
            gtxt += ' Dike dated by Rb-Sr at 1225 +/- 25 Ma (Van Schmus, 1965).'
    geo_class, geo_type, lith = 'Intrusive', 'Volcanic Dike', 'Diabase'
    if site in METADIABASE:
        geo_class, geo_type, lith = 'Metamorphic', 'Volcanic Dike', 'Metadolerite'
    rows.append({
        'site': site, 'location': loc, 'result_type': 'i', 'result_quality': 'g',
        'method_codes': MC_P,
        'citations': f'{CIT_P}:{CIT_KAMO}:{CIT_HALLS}' if site in EPZ_SITES else CIT_P,
        'geologic_classes': geo_class, 'geologic_types': geo_type, 'lithologies': lith,
        'lat': lat, 'lon': lon, **ages, 'age_unit': 'Ma',
        'dir_tilt_correction': 0, 'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95,
        'dir_k': k, 'dir_r': r, 'dir_n_samples': n, 'dir_comp_name': comp,
        'dir_nrm_origin': origin,
        'vgp_lat': vlat, 'vgp_lon': vlon, 'vgp_dp': dp, 'vgp_dm': dm,
        'description': f'{gtxt} {base}',
    })


# ---- Larochelle (1967) Table II, after cleaning at 150 Oe ---------------------
# site, dyke, N, n, k, D, I, pole long (W), pole lat, dchi, dpsi; coordinates from Fig. 1
L67 = [
    (1, 'K', 3, 3, 557, 273, 2, 173, 3, 5, 3),
    (2, 'L', 2, 2, 377, 265, 6, 165, -1, 13, 6),
    (3, 'I', 4, 4, 57, 272, 0, 173, 2, 12, 6),
    (4, 'I', 5, 5, 315, 268, 15, 165, 4, 4, 2),
    (5, 'J', 5, 4, 158, 265, 5, 167, -2, 7, 4),
    (6, 'J', 3, 3, 279, 269, 12, 166, 3, 7, 4),
    (7, 'C', 4, 2, 44, 266, 4, 168, -1, 38, 19),
    (8, 'E', 5, 5, 195, 262, -5, 167, -7, 5, 3),
    (9, 'D', 5, 5, 73, 261, -1, 165, -6, 9, 4),
    (10, 'C', 5, 5, 526, 274, -8, 177, -1, 3, 2),
    (12, 'B', 5, 5, 168, 271, -7, 174, -2, 6, 3),
    (14, 'H', 3, 3, 2077, 267, -10, 173, -5, 3, 1),
    (15, 'F', 5, 5, 52, 272, -13, 177, -4, 11, 6),
    (16, 'M', 2, 2, 738, 270, -9, 174, -3, 9, 5),
]
L67_COORD = {1: (46.611, 278.766), 2: (46.537, 278.662), 3: (46.287, 278.225),
             4: (46.300, 278.205), 5: (46.286, 278.181), 6: (46.276, 278.200),
             7: (46.348, 278.440), 8: (46.340, 278.418), 9: (46.324, 278.444),
             10: (46.318, 278.493), 12: (46.330, 278.562), 14: (46.386, 278.561),
             15: (46.404, 278.546), 16: (46.406, 278.543)}
L67_SAME_OUTCROP = {3: '6', 9: '54', 7: '55'}      # Palmer et al. (1977) Table 1 note
MULTI = {'I': (3, 4), 'J': (5, 6), 'C': (7, 10)}


def a95_from(n, k):
    if n < 2:
        return None
    R = n - (n - 1) / k
    return round(float(np.degrees(np.arccos(1 - (n - R) / R * (20 ** (1 / (n - 1)) - 1)))), 1)


l67 = {}
for (s, dyke, N, n, k, dec, inc, plonw, plat, dchi, dpsi) in L67:
    lat, lon = L67_COORD[s]
    extra = ''
    if s in L67_SAME_OUTCROP:
        extra = (f' Same outcrop as Palmer et al. (1977) site {L67_SAME_OUTCROP[s]}, which '
                 f're-lists this result as {s}L.')
    if dyke in MULTI:
        extra += (f' Dyke {dyke} was sampled at sites {MULTI[dyke][0]} and {MULTI[dyke][1]}; '
                  f'the dyke mean is row L67-{dyke}.')
    row = {
        'site': f'L67-{s}', 'location': SUD, 'result_type': 'i', 'result_quality': 'g',
        'method_codes': 'LP-DIR-AF:DE-BLANKET:DE-FM', 'citations': CIT_L,
        'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike',
        'lithologies': 'Diabase', 'lat': lat, 'lon': lon, **AGE_SUD, 'age_unit': 'Ma',
        'dir_tilt_correction': 0, 'dir_dec': dec, 'dir_inc': inc,
        'dir_alpha95': a95_from(n, k), 'dir_k': k, 'dir_n_samples': n,
        'dir_n_total_samples': N, 'dir_comp_name': PRIMARY, 'dir_nrm_origin': 'p',
        'vgp_lat': plat, 'vgp_lon': 360 - plonw, 'vgp_dp': dpsi, 'vgp_dm': dchi,
        'description': (
            f'Sudbury diabase dyke {dyke}, Larochelle (1967) site {s}; direction after AF '
            'cleaning at 150 Oe (Table II); alpha95 calculated from n and k; VGP and its '
            'semi-axes as tabulated. Coordinates read from Larochelle Fig. 1.' + extra)}
    l67[s] = row
    rows.append(row)
# dyke means of the three dykes sampled at two sites (core-weighted)
for dyke, (s1, s2) in MULTI.items():
    vec = np.zeros(3); n_tot = 0
    for s in (s1, s2):
        _, _, N, n, k, dec, inc, *_ = [t for t in L67 if t[0] == s][0]
        R = n - (n - 1) / k
        vec += R * np.array(pmag.dir2cart([dec, inc, 1.0]))
        n_tot += n
    R = float(np.linalg.norm(vec)); dec, inc, _ = pmag.cart2dir(vec)
    k = (n_tot - 1) / (n_tot - R)
    lat = round((L67_COORD[s1][0] + L67_COORD[s2][0]) / 2, 3)
    lon = round((L67_COORD[s1][1] + L67_COORD[s2][1]) / 2, 3)
    a95 = a95_from(n_tot, k)
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    rows.append({
        'site': f'L67-{dyke}', 'location': SUD, 'result_type': 'a', 'result_quality': 'g',
        'method_codes': 'LP-DIR-AF:DE-BLANKET:DE-FM', 'citations': CIT_L,
        'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike',
        'lithologies': 'Diabase', 'lat': lat, 'lon': lon, **AGE_SUD, 'age_unit': 'Ma',
        'dir_tilt_correction': 0, 'dir_dec': round(float(dec), 1), 'dir_inc': round(float(inc), 1),
        'dir_alpha95': a95, 'dir_k': round(float(k), 1), 'dir_r': round(R, 3),
        'dir_n_samples': n_tot, 'dir_comp_name': PRIMARY, 'dir_nrm_origin': 'p',
        'vgp_lat': round(float(plat), 1), 'vgp_lon': round(float(plon), 1),
        'vgp_dp': round(float(dp), 1), 'vgp_dm': round(float(dm), 1),
        'description': (
            f'Mean of Sudbury diabase dyke {dyke} (Larochelle, 1967, sites {s1} and {s2}): '
            'core-weighted mean of the two site means; VGP calculated at the mean site '
            'position. Larochelle analyses the swarm by dyke means (his Fig. 3).')})

# ---- Stupavsky & Symons (1982) Table 1 ------------------------------------------
# site, lat, lon, n, AF (mT), R, D, I, a95
SS82 = [
    ('15', 47.07, 279.82, 4, 10, 3.9820, 267, 17, 7),
    ('16', 47.08, 279.82, 5, 10, 4.9746, 270, 18, 6),
    ('29', 46.88, 279.64, 5, 20, 4.9915, 264, 4, 4),
]
for (s, lat, lon, n, af, R, dec, inc, a95) in SS82:
    k = round((n - 1) / (n - R), 1)
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    if s == '29':
        what = ('Highly altered Nipissing diabase that may have been baked by an adjacent '
                'Sudbury dike (Stupavsky & Symons, 1982), carrying the Sudbury dike direction. '
                'This baked host rock is not included in a pole.')
        origin, lith, ages = 's', 'Diabase', AGE_NIP
    else:
        what = 'Sudbury olivine diabase dike (identified in thin section by Stupavsky & Symons, 1982).'
        origin, lith, ages = 'p', 'Diabase', AGE_SUD
    rows.append({
        'site': f'SS82-{s}', 'location': SUD, 'result_type': 'i', 'result_quality': 'g',
        'method_codes': 'LP-DIR-AF:DE-BLANKET:DE-FM', 'citations': CIT_S,
        'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike' if s != '29' else 'Sill',
        'lithologies': lith, 'lat': lat, 'lon': lon, **ages, 'age_unit': 'Ma',
        'dir_tilt_correction': 0, 'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95,
        'dir_k': k, 'dir_r': R, 'dir_n_samples': n, 'dir_comp_name': PRIMARY,
        'dir_nrm_origin': origin,
        'vgp_lat': round(float(plat), 1), 'vgp_lon': round(float(plon), 1),
        'vgp_dp': round(float(dp), 1), 'vgp_dm': round(float(dm), 1),
        'description': (f'{what} Stupavsky & Symons (1982) Table 1 site {s}; AF-cleaned at '
                        f'{af} mT; k calculated from n and R. Coordinates estimated from their '
                        'Fig. 2; VGP calculated from the site direction.')})

sites = pd.DataFrame(rows)
for c in ['dir_k', 'dir_alpha95', 'dir_r', 'vgp_lat', 'vgp_lon']:
    sites[c] = pd.to_numeric(sites[c])
DUP_NOTE = {
    '55': (' Same outcrop as Larochelle (1967) site 7 (dyke C); not in the compilation pole, '
           'which uses the better-defined Larochelle dyke C mean (row L67-C).'),
    'L67-I': (' Not in the compilation pole: Palmer et al. (1977) resampled this dyke at '
              'Larochelle site 3 as their site 6, with a better-defined direction.'),
    'L67-9': (' Not in the compilation pole: Palmer et al. (1977) resampled this outcrop as '
              'their site 54, with a better-defined direction.'),
}
if COMPOSITION == 'per_dyke':
    for s_, note in DUP_NOTE.items():
        sites.loc[sites['site'] == s_, 'description'] += note
by = {s: g for s, g in sites.groupby('site')}
# Palmer's tabulated VGPs follow from the site directions at the map positions
for _, r in sites[sites['citations'] == CIT_P].iterrows():
    plon, plat, _, _ = pmag.dia_vgp(r['dir_dec'], r['dir_inc'], 1, r['lat'], r['lon'])
    assert pmag.angle([plon, plat], [r['vgp_lon'], r['vgp_lat']])[0] < 1.0, r['site']
# the outcrops sampled by both Palmer et al. and Larochelle fall within 4 km of each other
for ps, ls in (('6', 'L67-3'), ('54', 'L67-9'), ('55', 'L67-7')):
    a = sites.loc[sites['site'] == ps, ['lon', 'lat']].values[0]
    b = sites.loc[sites['site'] == ls, ['lon', 'lat']].values[0]
    km = pmag.angle(list(a), list(b))[0] * 111.2
    assert km < 4.0, (ps, ls, km)
pal_sites = [r[0] for r in T1 if r[0] not in GF_SITES + EPZ_SITES]
assert len(pal_sites) == 38
if COMPOSITION == 'per_dyke':
    comp_sites = [s for s in pal_sites if s != '55'] + \
        [f'L67-{s}' for s in ('1', '2', 'J', '8', 'C', '12', '14', '15', '16')] + ['SS82-15', 'SS82-16']
elif COMPOSITION == 'compilation':
    comp_sites = pal_sites + [f'L67-{s}' for s in (1, 2, 3, 5, 8, 9, 10, 12, 14, 15, 16)] + \
        ['SS82-15', 'SS82-16', 'SS82-29']
else:
    comp_sites = pal_sites + [f'L67-{s}' for s in l67]
SETS = {
    'combined': sites.set_index('site').loc[comp_sites].reset_index(),
    'palmer': sites.set_index('site').loc[pal_sites].reset_index(),
    'gfr': sites[sites['site'].isin(GF_SITES)],
    'epz': sites[sites['site'].isin(EPZ_SITES)],
}
assert len(SETS['combined']) == (48 if COMPOSITION == 'per_dyke' else 52) and len(SETS['gfr']) == 23 and len(SETS['epz']) == 3


def fisher(df, lon_col, lat_col):
    return ipmag.fisher_mean(dec=df[lon_col].tolist(), inc=df[lat_col].tolist())


GEOG = dict(continent_ocean='North America', country='Canada', terranes='Laurentia',
            state_province='Ontario')
SUD_MC = 'LP-DIR-AF:DE-BLANKET:DE-FM:DE-VGP:SO-SUN:SO-MAG'
TESTS_TXT = (
    'A baked-contact study at Palmer site 90 (Gowganda argillites, without unbaked material) '
    'and earlier contact tests against the Sudbury norite (Sopher, 1963; Schwarz, 1977) are '
    'taken by Palmer et al. as strong evidence for a primary magnetization.')
COMP_TXT = {
    'per_dyke': (
        "The pole is the Fisher mean of the virtual geomagnetic poles, without polarity "
        "inversion, of one direction per dyke: the 38 Palmer et al. (1977) sites with the "
        "Sudbury direction except site 55, the stably magnetized dykes of Larochelle (1967) "
        "(dyke means for the two-site dykes) except dykes I and D, and Stupavsky & Symons "
        "(1982) sites 15 and 16. Palmer et al. resampled Larochelle's outcrops 3, 9 and 7 "
        "(dykes I, D and C) as their sites 6, 54 and 55; for each of these dykes the better-"
        "defined direction is used (Palmer 6 and 54; the Larochelle dyke C mean)."),
    'compilation': (
        "The pole is the Fisher mean of the site virtual geomagnetic poles, without polarity "
        "inversion, of the 38 Palmer et al. (1977) sites with the Sudbury direction, one site "
        "for each of the 11 stably magnetized dykes of Larochelle (1967) (sites 3, 5 and 10 "
        "for the two-site dykes I, J and C) and Stupavsky & Symons (1982) sites 15, 16 and 29."),
    'palmer_combined': (
        "The pole is the Fisher mean of the site virtual geomagnetic poles, without polarity "
        "inversion, of the 38 Palmer et al. (1977) sites with the Sudbury direction and the 14 "
        "Larochelle (1967) sites, the combination of Palmer et al. (1977), which gives 167.8 W, "
        "2.5 S (A95 2.5)."),
}[COMPOSITION]
DESC_ALL = (
    'All sites of the Sudbury Dike Swarm in this contribution: northwest-trending, vertical '
    'alkali olivine diabase dikes of the Southern Province, Cobalt Plate and Grenville Front '
    'region, central Ontario (Palmer et al., 1977; Larochelle, 1967; Stupavsky & Symons, '
    '1982). Sites with the Sudbury direction away from the front, and the 23 Grenville Front '
    'sites with an east-southeast and downward direction, each have a pole below. Sites in no '
    'pole: the individual sites of the three Larochelle dykes sampled twice (I, J and C), which '
    'enter through their dyke means; Larochelle dykes I and D, whose outcrops Palmer et al. '
    'resampled with better-defined directions (their sites 6 and 54); and Stupavsky & Symons '
    'site 29, baked Nipissing diabase. Palmer site 55, which resamples Larochelle dyke C, is in '
    'the Palmer et al. pole but not the compilation pole. Age bracket: U-Pb baddeleyite dates on the swarm (Dudas et al., '
    '1994; ages table).')
DESC_SUD = (
    'Primary pole of the Sudbury Dike Swarm: northwest-trending, vertical alkali olivine '
    'diabase dikes of the Southern Province and Cobalt Plate, central Ontario, carrying a '
    'westerly, shallow magnetization of single polarity (the Sudbury dike direction). '
    + COMP_TXT + ' In-situ directions (vertical dikes). Palmer et al. isolated the remanence by '
    'AF demagnetization with site-by-site selection of the optimum cleaning field; remanence '
    'is carried by titanomagnetite. ' + TESTS_TXT + ' Palmer sites 6, 54 and 55 are the '
    'outcrops of Larochelle sites 3, 9 and 7. Age from U-Pb baddeleyite (Dudas et al., 1994; '
    'Krogh et al., 1987).')
DESC_PALMER = (
    'Primary Sudbury Dike Swarm pole from the 38 Palmer et al. (1977) sites with the Sudbury '
    'dike direction away from the Grenville Front (their Table 4): Fisher mean of the '
    'tabulated site virtual geomagnetic poles, without polarity inversion. ' + TESTS_TXT +
    ' Age bracket from U-Pb baddeleyite (Dudas et al., 1994); the paper estimated ca. 1250 Ma.')
DESC_GFR = (
    'Pole for the east-southeast and downward (Grenville Front) magnetization of 23 dike '
    'sites near and within the Grenville Front southeast of Sudbury (Palmer et al., 1977, '
    'Table 4): Sudbury dikes remagnetized within 2-8 km northwest of the front and in the '
    'Grenville Province, without mineralogical expression of metamorphism, together with '
    'chemically similar dikes north of McGregor Bay that the authors interpret, from baked '
    'Gowganda argillites at sites 23 and 24 and K-Ar ages, as intruded during reheating at ca. '
    '1.0 Ga. Palmer et al. found no criteria to separate the two populations. Dudas et al. '
    '(1994) interpret the Whitefish Falls-area dikes as reversely magnetized Sudbury dikes of '
    'the swarm age. Fisher mean of the tabulated site VGPs without polarity inversion. The age '
    'columns give the age of the Sudbury dikes; the magnetization is interpreted as acquired '
    'at ca. 1.0 Ga.')
DESC_EPZ = (
    'Pole for three olivine tholeiite diabase dike sites in the Grenville Front region '
    'southwest of Sudbury (sites 46, 68, 69; Palmer et al., 1977, Table 4), petrographically '
    'and chemically distinct from the Sudbury dikes. Palmer et al. report early Paleozoic '
    '(Ordovician-Silurian) apparent whole-rock K-Ar ages, note that the pole is unlike '
    'Ordovician-Silurian poles for North America, do not choose between an older age with '
    'excess argon and an Ordovician-Silurian age, and suggest that such tholeiites may be '
    'more abundant within the Grenville Province, comparing their direction with the Group A '
    'directions of Murthy (1971) from Grenville Province dikes. Here the dikes are assigned to '
    'the Ediacaran Grenville dyke swarm, tholeiitic to transitional dykes traced from the '
    'Georgian Bay area eastward (Kamo et al., 1995); the age bracket spans the U-Pb dates on '
    'the swarm, 590 +/- 2 Ma (Kamo et al., 1995) to 576.6 +/- 0.7 Ma (Mattawa dyke; Halls et '
    'al., 2015). The ESE-down direction resembles the steep ESE-down component A that Halls et '
    'al. (2015) find in many western Grenville dykes and interpret as a probable overprint '
    'similar to the ca. 575 Ma Callander complex direction, so its origin is left unresolved.')

sud_all = sites[sites['location'] == SUD]
loc_rows = [{
    'location': SUD, 'location_type': 'Region', 'sites': ':'.join(sud_all['site']),
    'method_codes': 'LP-DIR-AF:DE-BLANKET:DE-FM:SO-SUN:SO-MAG',
    'citations': f'{CIT_P}:{CIT_L}:{CIT_S}:{CIT_DUDAS}',
    'geologic_classes': ':'.join(sorted(set(':'.join(sud_all['geologic_classes']).split(':')))),
    'lithologies': ':'.join(sorted(set(':'.join(sud_all['lithologies']).split(':')))),
    'lat_s': sud_all['lat'].min(), 'lat_n': sud_all['lat'].max(),
    'lon_w': sud_all['lon'].min(), 'lon_e': sud_all['lon'].max(),
    'age_low': 1232, 'age_high': 1242, 'age_unit': 'Ma', **GEOG, 'description': DESC_ALL}]
LOCS = [
    dict(location=SUD, rname='Sudbury Dike Swarm ca. 1235 Ma pole', sub=SETS['combined'],
         comp=PRIMARY, ages=dict(age=1235, **AGE_SUD), mc=SUD_MC,
         cit=f'{CIT_P}:{CIT_L}' + (f':{CIT_S}' if COMPOSITION != 'palmer_combined' else '') + f':{CIT_DUDAS}',
         ext='GPMDB[2175]' if COMPOSITION == 'palmer_combined' else None, desc=DESC_SUD),
    dict(location=SUD, rname='Sudbury Dike Swarm pole, Palmer et al. (1977) sites',
         sub=SETS['palmer'], comp=PRIMARY, ages=AGE_SUD, mc=SUD_MC,
         cit=f'{CIT_P}:{CIT_DUDAS}', ext='GPMDB[2174]', desc=DESC_PALMER),
    dict(location=SUD, rname='Sudbury dikes Grenville Front direction pole',
         sub=SETS['gfr'], comp=GFDIR, ages=AGE_SUD, mc=SUD_MC, cit=f'{CIT_P}:{CIT_DUDAS}',
         ext='GPMDB[2173]', desc=DESC_GFR),
    dict(location=EPZ, rname='Tholeiitic dikes (probable Grenville dyke swarm) pole',
         sub=SETS['epz'], comp=PRIMARY, ages=AGE_EPZ, mc=SUD_MC, cit=f'{CIT_P}:{CIT_KAMO}:{CIT_HALLS}',
         ext=None, desc=DESC_EPZ),
]
for L in LOCS:
    sub = L['sub']
    p = fisher(sub, 'vgp_lon', 'vgp_lat')
    d = fisher(sub, 'dir_dec', 'dir_inc')
    loc_rows.append({
        'location': L['location'], 'location_type': 'Region', 'result_name': L['rname'],
        'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(sub['site']),
        'method_codes': L['mc'], 'citations': L['cit'],
        'geologic_classes': ':'.join(sorted(set(':'.join(sub['geologic_classes']).split(':')))),
        'lithologies': ':'.join(sorted(set(':'.join(sub['lithologies']).split(':')))),
        'lat_s': sub['lat'].min(), 'lat_n': sub['lat'].max(),
        'lon_w': sub['lon'].min(), 'lon_e': sub['lon'].max(),
        **L['ages'], 'age_unit': 'Ma', 'dir_tilt_correction': 0,
        'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
        'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
        'dir_n_sites': int(d['n']), 'pole_comp_name': L['comp'],
        'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
        'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
        'pole_n_sites': int(p['n']), 'pole_reversed_perc': 0,
        'external_database_ids': L['ext'], **GEOG, 'description': L['desc']})
locs = pd.DataFrame(loc_rows)
for c in ('age',):
    locs[c] = locs[c].map(lambda x: '' if pd.isna(x) else str(int(x)))

# ---- ages table: measured U-Pb dates on the swarm ------------------------------
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic', timescale_period='Ectasian')
ages = pd.DataFrame([
    dict(location=SUD, age=1235, age_low=1232, age_high=1242, age_unit='Ma',
         method_codes='GM-UPB-CC-T0', citations=CIT_DUDAS, **TS,
         description=('U-Pb baddeleyite upper-intercept age of Sudbury diabase dykes of the '
                      'Southern Province, 1235 +7/-3 Ma, from the four best baddeleyite '
                      'fractions of dykes at Whitefish Falls, Lake Panache and Bell Lake Road '
                      '(Dudas et al., 1994); uncertainty level not stated for the intercept.')),
    dict(location=SUD, age=1238, age_low=1234, age_high=1242, age_unit='Ma',
         method_codes='GM-UPB', citations=CIT_DUDAS, **TS,
         description=('U-Pb baddeleyite age of a Sudbury dyke 5 km north of Espanola, '
                      '1238 +/- 4 Ma (Krogh et al., 1987, Geological Association of Canada '
                      'Special Paper 34, p. 147-152, as reported by Dudas et al., 1994; '
                      'uncertainty level not stated).')),
])


INT_COLS = ['dir_n_sites', 'pole_n_sites', 'dir_n_samples', 'dir_n_total_samples', 'age',
            'age_low', 'age_high', 'pole_reversed_perc']


def as_int_text(df):
    df = df.copy()
    for c in INT_COLS:
        if c in df:
            df[c] = df[c].map(lambda x: '' if (x is None or x == '' or pd.isna(x)) else str(int(float(x))))
    return df


sites, locs = as_int_text(sites), as_int_text(locs)


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)


write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Palmer1977_Sudbury_Dike_Swarm_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    for i, (kind, df) in enumerate([('locations', locs), ('sites', sites), ('ages', ages)]):
        if i:
            f.write('>>>>>>>>>>\n')
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)

print(f'-I- {COMPOSITION}: sites {len(sites)}, locations {len(locs)}, ages {len(ages)} -> {combined}')
for r in loc_rows[1:]:
    print(f"  {r['result_name'][:52]:52s} pole {r['pole_lat']}/{r['pole_lon']} A95 {r['pole_alpha95']} "
          f"K {r['pole_k']} N {r['pole_n_sites']}; dir {r['dir_dec']}/{r['dir_inc']} a95 {r['dir_alpha95']}")
print(f"  compilation pole sample count N = {int(SETS['combined']['dir_n_samples'].sum())}")
# checks against the published means (Palmer et al. 1977 Table 4)
pp = fisher(SETS['palmer'], 'vgp_lon', 'vgp_lat')
assert (round(pp['inc'], 1), round(pp['dec'], 1), round(pp['alpha95'], 1)) == (-2.9, 193.1, 3.3)
if COMPOSITION == 'per_dyke':
    EXPECT = (-2.4, 192.4, 2.7, 48)
elif COMPOSITION == 'compilation':
    EXPECT = (-2.5, 192.3, 2.5, 52)
else:
    EXPECT = (-2.5, 192.2, 2.5, 52)
pc = fisher(SETS['combined'], 'vgp_lon', 'vgp_lat')
got = (round(pc['inc'], 1), round(pc['dec'], 1), round(pc['alpha95'], 1), int(pc['n']))
assert got == EXPECT, got

from validate_magic_contribution import validate_upload_file
validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True)
