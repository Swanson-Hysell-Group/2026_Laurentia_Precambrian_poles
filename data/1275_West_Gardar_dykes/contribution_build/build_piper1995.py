"""Build the MagIC contribution for the Gardar and Mesozoic dykes of SW Greenland of Piper (1995),
with the West Gardar Dykes pole of the Swanson-Hysell et al. (2026) compilation.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data. Its West Gardar
Dykes pole combines the early Gardar dykes of this paper (BD1 dykes and the dykes cutting the
Gronnedal-Ika complex) with the West Gardar dolerite and lamprophyre dykes and the Kungnat ring
dyke of Piper & Stearn (1977). So that all the site-level data of that pole are in one
contribution, the West Gardar sites of Piper & Stearn (1977) are included here as well, as built
by data/1275_West_Gardar_dolerite/contribution_build/build_gardar_dykes.py (their own
contribution holds all the data of that paper). The pole is calculated and discussed in
pole_notebooks/1275_West_Gardar_dykes.ipynb.

Piper, J. D. A., & Stearn, J. E. F. (1977). Palaeomagnetism of the dyke swarms of the Gardar
Igneous Province, south Greenland. Physics of the Earth and Planetary Interiors 14, 345-358.
doi:10.1016/0031-9201(77)90167-4

Piper, J. D. A. (1995). The palaeomagnetism of middle Proterozoic dyke swarms of the Gardar
Province and Mesozoic dykes in SW Greenland. Geophysical Journal International 120, 339-355.
doi:10.1111/j.1365-246X.1995.tb01823.x

Measurements: Geomagnetism Laboratory, Department of Earth Sciences, University of Liverpool.

Sources and checks
------------------
- Table 1 (pp. 346-347; Gardar dykes) and Table 2 (p. 350; Mesozoic coast-parallel dykes)
  were transcribed from the page images, including the unstable sites and the two
  components resolved at some dykes ((i) and (ii) in the table).
- Group means: the site lists printed under Table 1 contain slips (a '15(ii)' and a '41(ii)'
  that are not in the table, and 45(ii) and 59(ii) listed in two groups). The site sets below
  reproduce every printed group mean (declination, inclination and R to 0.1) and every
  printed pole to 0.2 deg at the study-area coordinate 61.2 N, 311.7 E (asserted below):
    (a) BD1 dykes, NW area: 3, 6(ii), 7, 9, 12, 14, 17, 18(i), 18(ii), 20, 21 (both components
        of dyke 18 enter the printed mean);
    (b) BD2-BD3 dykes, NW area: 2, 4(i), 5, 6(i), 8, 10(i), 10(ii), 13, 15, 16, 23, 24, 25;
    (c) dykes cutting the Gronnedal-Ika complex: 28, 29, 30, 31, 34;
    (d) BD1 dykes, SE area: 33, 35, 39, 40, 42(ii), 45(i), 46, 47, 49, 59(ii);
    (e) BD2-BD3 dykes, SE area: 26, 27, 36, 37(i), 41, 42(i), 43, 44, 45(ii), 48, 51, 52, 54,
        56, 57, 58, 59(i).
  The paper's A1 pole is (a) + (d), A2 is (c) and A3 is (b) + (e).
- Site coordinates: the paper gives none. They are read from Fig. 2 (p. 341), georeferenced
  from its 61.25 N and 48 W ticks and its 5 km scale bar (the Ivigtut box falls within 1 km of
  Ivittuut). Sites in the four inset maps are mapped through the boxes that outline the insets
  on the main map. Dykes 42-44 are not marked individually; they carry the centre of the
  Ivigtut box. The Mesozoic sites are at the arrows of Fig. 2, which are not keyed to site
  numbers; the text places two on the north shore of Arsuk Island and three near Gardar dykes
  54-59, with site 4 next to dyke 57. The Qaqortoq (Julianehab) BD0 dyke is placed at the
  town. Positions are approximate (about 1 km within the main map; the inset boxes are drawn
  approximately). The pixel picks are in SITE_PIXELS below and are mapped by
  plot_site_coordinates.py.

Structure and interpretation
----------------------------
- Site names: P95-<dyke> for Piper (1995), PS77-<site> for Piper & Stearn (1977), whose sites
  carry the single study-area coordinate of that paper (61.2 N, 311.7 E).
- West Gardar Dykes pole (the compilation pole): Fisher mean of 58 VGPs: the 24 dolerite and 9
  lamprophyre dykes accepted by Piper & Stearn (1977); the Kungnat ring dyke as one VGP (the
  site PS77-Kungnat, the mean of its four sites, which sample one ~100 m wide cooling unit);
  19 BD1 dykes of Piper (1995) (his BD1 groups less dyke 45, whose component (i) he interprets
  as a partial TRM acquired in the aureole of the Ivigtut granite, and with the characteristic
  component of dyke 18 only); and the 5 dykes cutting the Gronnedal-Ika complex. The steeper
  BD2-BD3 dykes are a younger population and are not included. Age 1275 (1270-1284) Ma: the
  sampled dykes are cut by the Kungnat complex (U-Pb 1275 +/- 5 Ma), BD0 dykes elsewhere in the
  province are dated at ca. 1278-1284 Ma (unpublished), and dykes in SE Greenland that correlate
  geochemically with the BD1-BD2 generations are dated at 1277-1268 Ma (Bartels et al., 2016).
- Three locations: West Gardar dykes of the Arsuk-Ivigtut-Gronnedal area (an all-sites row, the
  West Gardar Dykes pole and the paper's three poles A1, A2 and A3 as published, poles of the
  mean directions with dp/dm);
  the BD0 dyke at Qaqortoq (one site, of opposite polarity; no pole); and the Mesozoic
  coast-parallel dykes (five sites; no pole, as the paper's TD1 and TD2 poles combine these
  with other studies).
- Dyke generations (BD0-BD3) follow the paper: the E-W BD1 dykes carry shallow westerly
  directions, and the directions steepen and rotate as dyke trends swing to NE-SW (BD2-BD3),
  which the paper interprets as the record of apparent polar wander during emplacement.
- Two-component dykes: site rows carry 'component (i)' and 'component (ii)' as in Table 1.
  dir_nrm_origin: 'p' on single-component dykes and on the components the paper interprets as
  the characteristic remanence; 's' on the steeper components of dykes 6, 18, 37 and 42, which
  the paper interprets as partial overprinting later in Gardar time (and uses as records of
  that later field in the BD2-BD3 means), and on the low blocking-temperature component of
  dyke 45, interpreted as a partial TRM acquired in the aureole of the Ivigtut granite; empty
  where the paper does not interpret the components (dykes 4, 10, 11 and 59).
- Lithology: dolerite (Diabase), except the lamprophyre dykes 7 and 9.
- Ages (rock-age brackets, not measured ages): BD1 dykes, the dykes cutting the Gronnedal-Ika
  complex and the Piper & Stearn (1977) dolerite and lamprophyre dykes 1270-1284 Ma (the age of
  the West Gardar Dykes pole); the Kungnat ring dyke 1273-1277 Ma (its U-Pb date); BD2-BD3 and unassigned Gardar dykes 1140-1312 Ma (Gardar magmatism
  after the Gronnedal-Ika complex; the paper relates the BD2-BD3 dykes to later Gardar
  activity); the Qaqortoq BD0 dyke 1272-1289 Ma (U-Pb dates on BD0 dykes, as reassessed by
  Finch et al. 2026); Mesozoic dykes 75-212 Ma (younger than a 212 Ma camptonite sill and
  older than sea-floor spreading at 75 Ma, as discussed in the paper).
"""
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.pmag as pmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(OUT))

DOI = '10.1111/j.1365-246X.1995.tb01823.x'
DOI_FINCH = '10.1029/2026GC013255'
DOI_PS77 = '10.1016/0031-9201(77)90167-4'
DOI_UPTON03 = '10.1016/S0024-4937(03)00030-6'
DOI_BARTELS = '10.1080/11035897.2015.1125386'
LOC_G = 'West Gardar dykes, Arsuk-Ivigtut-Gronnedal area'
LOC_Q = 'BD0 dyke, Qaqortoq'
LOC_T = 'Mesozoic coast-parallel dykes, Arsuk area'

# ---- Table 1 (Gardar dykes): site, area, N, n, D, I, R, k, a95 --------------------------
TABLE1 = [
    ('1', 'Q', 8, 8, 83.5, 18.9, 7.94, 113.7, 5.2),
    ('2', 'NAF', 6, 6, 300.7, 58.2, 5.91, 53.6, 9.2),
    ('3', 'NAF', 6, 5, 286.2, 1.8, 4.87, 31.3, 13.9),
    ('4(i)', 'NAF', 7, 6, 270.7, 66.2, 5.86, 36.8, 11.2),
    ('4(ii)', 'NAF', 7, 7, 187.5, 79.6, 6.96, 143.3, 5.1),
    ('5', 'NAF', 6, 3, 279.0, 50.3, 2.94, 33.8, 21.8),
    ('6(i)', 'NAF', 6, 6, 293.7, 50.6, 5.94, 88.4, 7.2),
    ('6(ii)', 'NAF', 6, 6, 291.8, 20.5, 5.94, 81.0, 7.5),
    ('7', 'NAF', 6, 5, 270.1, 0.5, 4.99, 377.8, 3.9),
    ('8', 'NAF', 6, 4, 314.1, 52.2, 3.96, 64.3, 11.1),
    ('9', 'NAF', 6, 6, 258.7, -14.9, 6.00, 1170.0, 2.0),
    ('10(i)', 'NAF', 6, 6, 311.6, 43.1, 5.88, 42.3, 10.4),
    ('10(ii)', 'NAF', 6, 6, 99.4, -69.7, 5.99, 412.5, 3.3),
    ('11(i)', 'NAF', 6, 4, 95.0, 63.1, 3.98, 166.9, 7.1),
    ('11(ii)', 'NAF', 6, 3, 326.9, -28.2, 2.96, 56.5, 16.6),
    ('12', 'NAF', 5, 5, 267.2, 11.9, 4.93, 54.3, 10.5),
    ('13', 'NAF', 5, 5, 266.3, 46.4, 4.99, 334.3, 4.2),
    ('14', 'NAF', 7, 7, 244.7, -15.2, 6.96, 154.0, 4.9),
    ('15', 'NAF', 6, 5, 262.0, 51.8, 4.80, 19.9, 17.6),
    ('16', 'NAF', 7, 7, 70.8, -69.9, 6.95, 123.4, 5.5),
    ('17', 'NAF', 5, 3, 269.7, -4.4, 2.90, 19.6, 28.6),
    ('18(i)', 'NAF', 6, 6, 260.8, 13.8, 5.97, 188.2, 4.9),
    ('18(ii)', 'NAF', 6, 6, 260.8, 2.3, 5.96, 122.4, 6.1),
    ('19', 'NAI', 6, 0, None, None, None, None, None),
    ('20', 'NAI', 9, 9, 289.1, 7.6, 8.87, 60.6, 6.7),
    ('21', 'NAI', 8, 8, 284.1, 26.7, 7.84, 43.2, 8.5),
    ('22', 'NAI', 6, 0, None, None, None, None, None),
    ('23', 'NAI', 6, 5, 288.4, 72.0, 4.84, 25.2, 15.5),
    ('24', 'NAI', 6, 6, 285.6, 46.2, 5.83, 30.1, 12.4),
    ('25', 'NAI', 6, 6, 305.0, 26.7, 5.84, 31.3, 12.2),
    ('26', 'GRO', 7, 7, 278.1, 51.2, 6.90, 57.6, 8.0),
    ('27', 'GRO', 6, 5, 286.2, 49.3, 4.91, 44.5, 11.6),
    ('28', 'GRO', 6, 6, 276.5, 0.3, 5.83, 28.7, 12.7),
    ('29', 'GRO', 6, 5, 276.1, 22.6, 4.80, 20.1, 17.3),
    ('30', 'GRO', 7, 7, 276.6, 6.2, 6.76, 25.5, 12.2),
    ('31', 'GRO', 6, 6, 272.1, 14.5, 5.57, 11.6, 20.6),
    ('32', 'GRO', 6, 6, 252.0, 30.5, 5.91, 57.9, 8.9),
    ('33', 'GRO', 6, 6, 299.9, 12.3, 5.95, 92.4, 7.0),
    ('34', 'GRO', 8, 8, 272.8, 14.4, 7.74, 26.5, 11.0),
    ('35', 'GRO', 6, 5, 245.4, -20.4, 4.87, 30.9, 14.0),
    ('36', 'GRO', 6, 5, 286.0, 36.3, 4.85, 25.8, 15.3),
    ('37(i)', 'IVI', 5, 3, 285.1, 66.2, 2.98, 96.5, 12.6),
    ('37(ii)', 'IVI', 5, 2, 320.7, -22.5, 2.00, 794.8, None),
    ('38', 'IVI', 5, 3, 334.0, -55.4, 2.98, 93.8, 12.8),
    ('39', 'IVI', 6, 6, 298.0, -25.6, 6.00, 2042.0, 1.5),
    ('40', 'IVI', 6, 6, 295.9, 2.4, 3.88, 24.4, 19.0),
    ('41', 'IVI', 6, 4, 279.3, 51.0, 5.79, 24.2, 13.9),
    ('42(i)', 'IVI', 6, 3, 288.8, 29.9, 2.99, 227.3, 8.2),
    ('42(ii)', 'IVI', 6, 3, 299.2, -9.2, 2.99, 168.9, 9.5),
    ('43', 'IVI', 5, 5, 281.7, 31.5, 4.93, 61.5, 9.8),
    ('44', 'IVI', 6, 5, 273.9, 36.5, 4.98, 244.3, 4.9),
    ('45(i)', 'IVI', 6, 6, 294.5, -5.4, 5.71, 17.3, 16.6),
    ('45(ii)', 'IVI', 6, 6, 297.7, 32.6, 5.95, 33.9, 11.7),
    ('46', 'IVI', 6, 6, 266.3, -27.5, 5.98, 232.2, 4.4),
    ('47', 'IVI', 6, 4, 280.7, -23.1, 3.97, 96.7, 9.4),
    ('48', 'IVI', 7, 7, 290.1, 54.7, 6.92, 78.6, 6.9),
    ('49', 'IVI', 6, 4, 284.4, 26.2, 3.77, 12.9, 26.6),
    ('50', 'IVI', 6, 6, 227.3, 80.3, 5.82, 27.5, 13.0),
    ('51', 'IVI', 6, 5, 288.9, 36.4, 4.97, 117.5, 7.1),
    ('52', 'IVI', 6, 5, 306.5, 58.6, 4.96, 97.9, 7.8),
    ('53', 'IVI', 6, 6, 132.6, 42.6, 5.96, 119.1, 6.2),
    ('54', 'IVI', 7, 7, 282.5, 42.5, 6.82, 34.0, 10.5),
    ('55', 'IVI', None, 0, None, None, None, None, None),
    ('56', 'IVI', 7, 7, 275.0, 34.5, 6.90, 59.5, 7.9),
    ('57', 'IVI', 6, 4, 299.9, 22.6, 3.92, 39.4, 14.8),
    ('58', 'IVI', 6, 6, 281.2, 44.3, 5.97, 166.2, 5.2),
    ('59(i)', 'IVI', 5, 5, 299.7, 38.1, 4.91, 43.1, 11.8),
    ('59(ii)', 'IVI', 5, 2, 271.6, 5.0, 1.99, 129.3, 22.1),
]
AREA = {'Q': 'Qaqortoq (Julianehab)', 'NAF': 'North Arsuk Fjord', 'NAI': 'North Arsuk Island',
        'GRO': 'Gronnedal district', 'IVI': 'Ivigtut district'}

# ---- Table 2 (Mesozoic coast-parallel dykes) --------------------------------------------
TABLE2 = [('TD1', 6, 6, 323.8, 78.6, 5.97, 164.8, 5.2), ('TD2', 7, 7, 332.4, 61.0, 6.98, 391.2, 3.1),
          ('TD3', 7, 7, 303.5, 61.4, 6.78, 27.3, 11.8), ('TD4', 6, 6, 308.9, 64.6, 5.97, 143.1, 5.6),
          ('TD5', 6, 6, 312.6, 77.4, 5.93, 68.0, 8.2)]

# ---- group means and poles of Table 1, as printed -----------------------------------------
GROUPS = {
    'a': ['3', '6(ii)', '7', '9', '12', '14', '17', '18(i)', '18(ii)', '20', '21'],
    'b': ['2', '4(i)', '5', '6(i)', '8', '10(i)', '10(ii)', '13', '15', '16', '23', '24', '25'],
    'c': ['28', '29', '30', '31', '34'],
    'd': ['33', '35', '39', '40', '42(ii)', '45(i)', '46', '47', '49', '59(ii)'],
    'e': ['26', '27', '36', '37(i)', '41', '42(i)', '43', '44', '45(ii)', '48', '51', '52', '54',
          '56', '57', '58', '59(i)'],
}
# printed: D, I, R, k, a95, pole lon, pole lat, dp, dm, number of dykes
PRINTED = {
    'a': (271.1, 4.7, 10.41, 16.9, 11.4, 222.0, 2.6, 5.7, 11.5, 11),
    'b': (287.8, 55.6, 12.47, 22.8, 8.9, 226.8, 39.5, 9.1, 12.7, 13),
    'c': (274.8, 11.6, 4.95, 84.3, 8.4, 220.4, 7.4, 4.3, 8.5, 5),
    'd': (284.1, -6.9, 9.24, 10.7, 15.5, 207.7, 3.7, 7.8, 15.6, 10),
    'e': (287.1, 42.5, 16.57, 36.9, 6.0, 219.6, 29.6, 4.5, 7.3, 17),
    'f': (277.2, -0.7, 19.34, 12.1, 9.6, 215.3, 3.1, 4.8, 9.6, 21),
    'g': (287.3, 48.1, 28.91, 25.2, 5.3, 222.3, 33.5, 4.5, 7.0, 30),
}
GROUPS['f'] = GROUPS['a'] + GROUPS['d']
GROUPS['g'] = GROUPS['b'] + GROUPS['e']
GEN = {}
for s in GROUPS['a'] + GROUPS['d']:
    GEN[s] = 'BD1'
for s in GROUPS['b'] + GROUPS['e']:
    GEN[s] = 'BD2-BD3'
for s in GROUPS['c']:
    GEN[s] = 'Gronnedal'

ORIGIN_S = {'6(i)', '18(i)', '37(i)', '42(i)', '45(i)'}
ORIGIN_EMPTY = {'4(i)', '4(ii)', '10(i)', '10(ii)', '11(i)', '11(ii)', '59(i)', '59(ii)'}
LAMPROPHYRE = {'7', '9'}

# ---- site coordinates read from Fig. 2 ----------------------------------------------------
# Main map: 48 W tick at x = 1851.5 px, 61.25 N tick at y = 1309 px, 5 km = 259 px (page image
# of p. 341 rendered at 400 dpi).
X48W, Y6125, PX_PER_KM = 1851.5, 1309.0, 259.0 / 5.0
# Inset frames (left, top, right, bottom) and the boxes outlining them on the main map.
INSETS = {
    'NAF': ((603, 578, 1185, 1254), (1403, 788, 1692, 1101)),
    'GRO': ((2756, 581, 3134, 1122), (1530, 1291, 1847, 1714)),
    'IVI': ((1498, 2366, 1909, 2697), (1352, 1534, 1428, 1605)),
    'NAI': ((556, 2290, 1315, 2664), (827, 1721, 1180, 1821)),
}
# (frame, x, y): frame is an inset key or 'main'.
SITE_PIXELS = {
    '2': ('NAF', 680, 653), '3': ('NAF', 648, 722), '4': ('NAF', 652, 750), '5': ('NAF', 910, 675),
    '6': ('NAF', 892, 710), '7': ('NAF', 836, 765), '8': ('NAF', 815, 828), '9': ('NAF', 730, 947),
    '10': ('NAF', 780, 960), '11': ('NAF', 790, 980), '12': ('NAF', 845, 1010),
    '13': ('NAF', 860, 1030), '14': ('NAF', 835, 1140), '15': ('NAF', 1040, 875),
    '16': ('NAF', 985, 1020), '17': ('NAF', 1020, 1032), '18': ('NAF', 1090, 1005),
    '19': ('NAI', 790, 2455), '20': ('NAI', 785, 2480), '21': ('NAI', 800, 2525),
    '22': ('NAI', 805, 2612), '23': ('NAI', 930, 2425), '24': ('NAI', 1145, 2435),
    '25': ('NAI', 1190, 2450),
    '26': ('GRO', 2775, 845), '27': ('GRO', 2820, 745), '28': ('GRO', 2992, 710),
    '29': ('GRO', 3025, 700), '30': ('GRO', 3060, 710), '31': ('GRO', 3060, 785),
    '32': ('GRO', 2995, 820), '33': ('GRO', 2980, 875), '34': ('GRO', 2950, 885),
    '35': ('GRO', 3005, 915), '36': ('GRO', 2950, 960),
    '37': ('IVI', 1825, 2455), '38': ('IVI', 1770, 2505), '39': ('IVI', 1845, 2535),
    '40': ('IVI', 1640, 2620), '41': ('IVI', 1635, 2560), '42': ('main', 1390, 1570),
    '43': ('main', 1390, 1570), '44': ('main', 1390, 1570), '45': ('IVI', 1620, 2510),
    '46': ('main', 1475, 1620), '47': ('main', 1408, 1650), '48': ('main', 1400, 1690),
    '49': ('main', 1385, 1825), '50': ('main', 1405, 1885), '51': ('main', 1405, 1915),
    '52': ('main', 1405, 1948), '53': ('main', 1590, 2265), '54': ('main', 1880, 2235),
    '55': ('main', 1850, 2210), '56': ('main', 1860, 2232), '57': ('main', 2170, 2370),
    '58': ('main', 2175, 2405), '59': ('main', 2175, 2440),
    'TD1': ('NAI', 850, 2395), 'TD2': ('NAI', 1025, 2390), 'TD3': ('main', 1770, 2165),
    'TD4': ('main', 2271, 2379), 'TD5': ('main', 1975, 2255),
}
QAQORTOQ = (60.718, 313.964)


def main_xy_to_latlon(x, y):
    lat = 61.25 - (y - Y6125) / PX_PER_KM / 111.19
    lon = -48.0 + (x - X48W) / PX_PER_KM / (111.32 * np.cos(np.radians(lat)))
    return round(lat, 4), round(lon % 360, 4)


def site_latlon(site):
    dyke = site.split('(')[0]
    if dyke == '1':
        return QAQORTOQ
    frame, x, y = SITE_PIXELS[dyke]
    if frame != 'main':
        (L, T, R, B), (l, t, r, b) = INSETS[frame]
        x = l + (x - L) / (R - L) * (r - l)
        y = t + (y - T) / (B - T) * (b - t)
    return main_xy_to_latlon(x, y)


# ---- checks: group means and poles reproduce the paper ------------------------------------
T1 = {r[0]: r for r in TABLE1}
STUDY = (61.2, 311.7)


def unify(dis, ref=(280.0, 0.0)):
    out = []
    for d, i in dis:
        if pmag.angle([d, i], list(ref))[0] > 90:
            d, i = (d + 180) % 360, -i
        out.append([d, i])
    return out


for g, sites_g in GROUPS.items():
    m = pmag.fisher_mean(unify([[T1[s][4], T1[s][5]] for s in sites_g]))
    D, I, R, k, a95, plon, plat, dp, dm, n = PRINTED[g]
    assert abs(m['dec'] - D) < 0.15 and abs(m['inc'] - I) < 0.15 and abs(m['r'] - R) < 0.1, (g, m)
    vlon, vlat, _, _ = pmag.dia_vgp(m['dec'], m['inc'], m['alpha95'], *STUDY)
    assert pmag.angle([vlon, vlat], [plon, plat])[0] < 0.2, (g, vlon, vlat)
print('-I- the site sets reproduce the printed group means and poles of Table 1')


# ---- sites table ----------------------------------------------------------------------------
def gardar_age(site):
    if site == '1':
        return 1272, 1289
    if GEN.get(site) in ('BD1', 'Gronnedal'):
        return 1270, 1284
    return 1140, 1312


def site_row(site, area, N, n, D, I, R, k, a95):
    dyke = site.split('(')[0]
    comp = site[len(dyke):]
    lat, lon = site_latlon(site)
    gen = GEN.get(site)
    loc = LOC_Q if site == '1' else LOC_G
    lith = 'Lamprophyre' if dyke in LAMPROPHYRE else 'Diabase'
    lo, hi = gardar_age(site)
    if site == '1':
        what = 'BD0 dolerite dyke at Qaqortoq (Julianehab), eastern Gardar Province'
    else:
        what = f"{'lamprophyre' if dyke in LAMPROPHYRE else 'dolerite'} dyke, {AREA[area]}"
    desc = f'Gardar {what} (paper site {dyke}).'
    if comp:
        desc += f' Component {comp.strip("()")} of a two-component remanence (Table 1).'
    if gen == 'BD1':
        desc += ' Included in the BD1 (E-W dyke) group mean and the A1 pole of the paper.'
    elif gen == 'BD2-BD3':
        desc += ' Included in the BD2-BD3 (NE-trending dyke) group mean and the A3 pole of the paper.'
    elif gen == 'Gronnedal':
        desc += (' Dolerite of the dykes cutting the Gronnedal-Ika complex, included in the A2 '
                 'pole of the paper.')
    elif site != '1' and D is not None:
        desc += ' Not included in a group mean of the paper.'
    if site in ORIGIN_S:
        if dyke == '45':
            desc += (' Low blocking-temperature component interpreted as a partial TRM acquired '
                     'in the aureole of the Ivigtut granite.')
        else:
            desc += (' The steeper component, interpreted as partial overprinting later in '
                     'Gardar time.')
    if D is None:
        desc += ' Unstable; no direction.'
    desc += (' Site coordinates are approximate, read from Fig. 2 of the paper'
             + (' (the town of Qaqortoq).' if site == '1' else '.'))
    row = {'site': f'P95-{dyke}', 'site_alternatives': dyke, 'location': loc,
           'result_type': 'i', 'result_quality': 'g' if D is not None else 'b',
           'method_codes': 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM', 'citations': DOI,
           'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike',
           'lithologies': lith, 'lat': lat, 'lon': lon,
           'age_low': lo, 'age_high': hi, 'age_unit': 'Ma', 'description': desc}
    if comp:
        row['dir_comp_name'] = f'component {comp.strip("()")}'
    if D is not None:
        plon, plat, dp, dm = pmag.dia_vgp(D, I, a95 if a95 else 0.0, lat, lon)
        polarity = 'r' if pmag.angle([D, I], [285.0, 20.0])[0] > 90 else 'n'
        row.update({'dir_tilt_correction': 0, 'dir_dec': D, 'dir_inc': I, 'dir_alpha95': a95,
                    'dir_k': k, 'dir_r': R, 'dir_n_samples': n, 'dir_n_total_samples': N,
                    'dir_polarity': polarity,
                    'dir_nrm_origin': '' if site in ORIGIN_EMPTY else ('s' if site in ORIGIN_S else 'p'),
                    'vgp_lat': round(plat, 1), 'vgp_lon': round(plon % 360, 1),
                    'vgp_dp': None if a95 is None else round(dp, 1),
                    'vgp_dm': None if a95 is None else round(dm, 1)})
    elif N is not None:
        row['dir_n_total_samples'] = N
    return row


rows = [site_row(*r) for r in TABLE1]
for name, N, n, D, I, R, k, a95 in TABLE2:
    lat, lon = site_latlon(name)
    plon, plat, dp, dm = pmag.dia_vgp(D, I, a95, lat, lon)
    rows.append({'site': f'P95-{name}', 'site_alternatives': name, 'location': LOC_T,
                 'result_type': 'i', 'result_quality': 'g',
                 'method_codes': 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM', 'citations': DOI,
                 'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike',
                 'lithologies': 'Diabase', 'lat': lat, 'lon': lon,
                 'age_low': 75, 'age_high': 212, 'age_unit': 'Ma',
                 'dir_tilt_correction': 0, 'dir_dec': D, 'dir_inc': I, 'dir_alpha95': a95,
                 'dir_k': k, 'dir_r': R, 'dir_n_samples': n, 'dir_n_total_samples': N,
                 'dir_polarity': 'n', 'dir_nrm_origin': 'p',
                 'vgp_lat': round(plat, 1), 'vgp_lon': round(plon % 360, 1),
                 'vgp_dp': round(dp, 1), 'vgp_dm': round(dm, 1),
                 'description': ('Mesozoic dyke of the coast-parallel swarm (paper Table 2, site '
                                 f'{name[2:]}), single normal-polarity component. Site coordinates '
                                 'are approximate, at an arrow of Fig. 2 of the paper; the arrows '
                                 'are not keyed to site numbers.')})
sites = pd.DataFrame(rows)

# ---- Piper & Stearn (1977) West Gardar sites, from the tables written by build_gardar_dykes.py
PS_FOLDERS = ['1275_West_Gardar_lamprophyre', '1275_West_Gardar_dolerite', '1275_Kungnat']
ps = pd.concat([pd.read_csv(os.path.join(REPO, 'data', f, 'sites.txt'), sep='\t', skiprows=1)
                for f in PS_FOLDERS], ignore_index=True)
assert len(ps) == 48, len(ps)
ps['site'] = 'PS77-' + ps['site_alternatives'].astype(str)
ps['location'] = LOC_G
ps['description'] = 'Piper & Stearn (1977), Table I. ' + ps['description']
kun = ps[ps['lithologies'] == 'Gabbro']
assert len(kun) == 4
km = pmag.fisher_mean(kun[['dir_dec', 'dir_inc']].values.tolist())
kplon, kplat, kdp, kdm = pmag.dia_vgp(km['dec'], km['inc'], km['alpha95'], *STUDY)
kun_mean = {k: kun.iloc[0][k] for k in ('location', 'geologic_classes', 'geologic_types', 'lithologies',
                                         'lat', 'lon', 'age_low', 'age_high', 'age_unit', 'method_codes',
                                         'citations', 'dir_tilt_correction', 'dir_nrm_origin')}
kun_mean.update({'site': 'PS77-Kungnat', 'site_alternatives': '33-36', 'result_type': 'a',
                 'result_quality': 'g', 'dir_dec': round(km['dec'], 1), 'dir_inc': round(km['inc'], 1),
                 'dir_alpha95': round(km['alpha95'], 1), 'dir_k': round(km['k'], 1),
                 'dir_r': round(km['r'], 2),
                 'dir_n_samples': int(kun['dir_n_samples'].sum()), 'dir_polarity': 'n',
                 'vgp_lat': round(kplat, 1), 'vgp_lon': round(kplon % 360, 1),
                 'vgp_dp': round(kdp, 1), 'vgp_dm': round(kdm, 1),
                 'description': ('Mean of the four Kungnat ring-dyke sites of Piper & Stearn (1977), '
                                 'PS77-33 to PS77-36, which sample one ~100 m wide ring dyke across its '
                                 'width; the dyke enters the West Gardar Dykes pole as this single VGP.')})
sites = pd.concat([sites, ps, pd.DataFrame([kun_mean])], ignore_index=True)

# ---- the West Gardar Dykes pole of the compilation
POLE_P95 = ['3', '6(ii)', '7', '9', '12', '14', '17', '18(ii)', '20', '21',        # BD1, NW area
            '33', '35', '39', '40', '42(ii)', '46', '47', '49', '59(ii)',          # BD1, SE area (not 45)
            '28', '29', '30', '31', '34']                                          # Gronnedal-Ika swarm


def p95_row(label):
    dyke = label.split('(')[0]
    r = sites[sites['site'] == f'P95-{dyke}']
    if '(' in label:
        r = r[r['dir_comp_name'] == 'component ' + label.split('(')[1].rstrip(')')]
    assert len(r) == 1, label
    return r


pole_units = pd.concat([ps[(ps['result_quality'] == 'g') & (ps['lithologies'] != 'Gabbro')],
                        pd.DataFrame([kun_mean])] + [p95_row(s) for s in POLE_P95], ignore_index=True)
assert len(pole_units) == 58
POLE = pmag.fisher_mean(unify(pole_units[['vgp_lon', 'vgp_lat']].values.tolist(), ref=(205.0, 5.0)))
DIR = pmag.fisher_mean(unify(pole_units[['dir_dec', 'dir_inc']].values.tolist()))
print(f"-I- West Gardar Dykes pole: {POLE['inc']:.1f}/{POLE['dec']:.1f} A95 {POLE['alpha95']:.1f} "
      f"K {POLE['k']:.1f} N {POLE['n']}; samples {int(pole_units['dir_n_samples'].sum())}")
# the pole of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, N)
EXPECT = (5.8, 208.6, 4.0, 58)
assert (round(POLE['inc'], 1), round(POLE['dec'], 1), round(POLE['alpha95'], 1), int(POLE['n'])) == EXPECT

# ---- locations table ------------------------------------------------------------------------
GEO = dict(continent_ocean='Greenland', country='Greenland')
AGE_NOTE = ('Site ages are rock-age brackets, not measured ages. The early dykes (the BD1 dykes, '
            'the dykes cutting the Gronnedal-Ika complex and the dolerite and lamprophyre dykes of '
            'Piper & Stearn, 1977) are given 1270-1284 Ma: they are younger than the '
            'Gronnedal-Ika complex (CA-ID-TIMS zircon 1311.3 Ma; Finch et al., 2026) and are cut '
            'by the Kungnat complex (U-Pb 1275 +/- 5 Ma, unpublished, as reassessed by Finch et '
            'al., 2026); BD0 dykes elsewhere are dated at ca. 1278-1284 Ma (unpublished) and dykes '
            'of SE Greenland correlated with the BD1-BD2 generations at 1277-1268 Ma (Bartels et '
            'al., 2016). The BD2-BD3 and unassigned dykes are given the span of Gardar magmatism '
            'after the Gronnedal-Ika complex (1140-1312 Ma).')


def bbox(df):
    return dict(lat_s=df['lat'].min(), lat_n=df['lat'].max(), lon_w=df['lon'].min(),
                lon_e=df['lon'].max())


def site_names(site_list):
    out = []
    for s in site_list:
        n = f'P95-{s.split("(")[0]}'
        if n not in out:
            out.append(n)
    return ':'.join(out)


g_sites = sites[sites['location'] == LOC_G]
assert g_sites['site'].str.match(r'^(P95-|PS77-)').all()
loc_rows = [dict(location=LOC_G, location_type='Region', citations=f'{DOI}:{DOI_PS77}:{DOI_FINCH}',
                 sites=':'.join(dict.fromkeys(g_sites['site'])), geologic_classes='Intrusive',
                 lithologies='Diabase:Lamprophyre:Gabbro', age_low=1140, age_high=1312, age_unit='Ma',
                 **bbox(g_sites), **GEO,
                 description=('Gardar dolerite and lamprophyre dykes sampled along a 35 km NNW-SSE '
                              'traverse between North Arsuk Fjord and Ivigtut, SW Greenland '
                              '(Piper, 1995), with the West Gardar dolerite, lamprophyre and Kungnat '
                              'ring dyke sites of Piper & Stearn (1977) (PS77-, at the single '
                              'study-area coordinate of that paper). This row lists all sites; the '
                              'West Gardar Dykes pole and the three poles of Piper (1995) follow. Dyke trends range from E-W (BD1) to NE-SW (BD2-BD3), and '
                              'the characteristic directions range from shallow westerly to '
                              'intermediate north-westerly with the change in trend. Three dykes '
                              '(19, 22, 55) were unstable. Directions not in a group mean of the '
                              'paper: dykes 32, 38, 50 and 53, both components of dyke 11, '
                              'component (ii) of dyke 4 and component (ii) of dyke 37. Site '
                              'coordinates are approximate, read from Fig. 2. ' + AGE_NOTE))]
pole_sub = sites[sites['site'].isin(pole_units['site'])]
loc_rows.append(dict(
    location=LOC_G, location_type='Region', result_name='West Gardar Dykes pole', result_type='a',
    result_quality='g', citations=f'{DOI}:{DOI_PS77}:{DOI_UPTON03}:{DOI_FINCH}:{DOI_BARTELS}',
    sites=':'.join(dict.fromkeys(pole_units['site'])),
    method_codes='LP-DIR-AF:LP-DIR-T:DE-BLANKET:DE-BFL:DE-FM:DE-VGP', geologic_classes='Intrusive',
    lithologies='Diabase:Lamprophyre:Gabbro', age=1275, age_low=1270, age_high=1284, age_unit='Ma',
    **bbox(pole_sub), **GEO, dir_tilt_correction=0,
    dir_dec=round(DIR['dec'], 1), dir_inc=round(DIR['inc'], 1), dir_alpha95=round(DIR['alpha95'], 1),
    dir_k=round(DIR['k'], 1), dir_n_sites=int(DIR['n']),
    pole_lat=round(POLE['inc'], 1), pole_lon=round(POLE['dec'], 1), pole_alpha95=round(POLE['alpha95'], 1),
    pole_k=round(POLE['k'], 1), pole_n_sites=int(POLE['n']), pole_reversed_perc=0,
    description=('Paleomagnetic pole for the early Gardar dykes of the Arsuk-Ivigtut-Gronnedal area, '
                 'SW Greenland: the Fisher mean of the in-situ VGPs of the dolerite and lamprophyre '
                 'dykes accepted by Piper & Stearn (1977), the Kungnat ring dyke taken as one VGP (site '
                 'PS77-Kungnat), and the BD1 dykes and dykes cutting the Gronnedal-Ika complex of Piper '
                 '(1995), using component (ii) of dykes 6, 18, 42 and 59 and leaving out dyke 45, whose '
                 'component (i) is interpreted as a partial TRM acquired in the aureole of the Ivigtut '
                 'granite. Piper & Stearn (1977) found their three poles not significantly different at '
                 '95% confidence. All dykes are of one, shallow north-westerly polarity; there is no '
                 'field test. The younger, steeper BD2-BD3 dykes of Piper (1995) are not included. Age '
                 '1275 Ma (1270-1284 Ma): the sampled dykes are cut by the Kungnat complex, whose ring '
                 'dyke has a U-Pb baddeleyite date of 1275.2 +/- 1.8 Ma (L. Heaman, unpublished, in Upton '
                 'et al., 2003; 1275 +/- 5 Ma including decay-constant uncertainty, Finch et al., 2026); '
                 'BD0 dykes elsewhere in the province have unpublished U-Pb dates of ca. 1278-1284 Ma, and '
                 'dykes in SE Greenland that correlate geochemically with the BD1-BD2 generations are '
                 'dated at 1277 +/- 4, 1275 +/- 3 and 1268 +/- 4 Ma (Bartels et al., 2016). The '
                 'lamprophyres pre-date the dolerites that cut them and could be older than the bracket. '
                 'Site coordinates of the Piper (1995) dykes are approximate, read from Fig. 2 of that '
                 'paper; the Piper & Stearn (1977) sites are at its study-area coordinate.')))
POLES = [
    ('f', 'A1 pole, BD1 dykes', 1270, 1284,
     'Paleomagnetic pole A1 of Piper (1995) for the E-W-trending BD1 dykes, the earliest dyke '
     'generation sampled in the area: pole of the mean direction of 21 dyke components '
     '(both components of dyke 18 enter the published mean). '),
    ('c', 'A2 pole, dykes cutting the Gronnedal-Ika complex', 1270, 1284,
     'Paleomagnetic pole A2 of Piper (1995) for the large dolerite body and a parallel dyke that '
     'cut the Gronnedal-Ika complex, where dyke trends are deflected; pole of the mean direction. '),
    ('g', 'A3 pole, BD2-BD3 dykes', 1140, 1312,
     'Paleomagnetic pole A3 of Piper (1995) for the WSW-ENE to NE-SW-trending BD2-BD3 dykes, '
     'which cut the earlier E-W dykes; pole of the mean direction of 30 dyke components, '
     'including later-Gardar overprint components of older dykes 6, 37 and 42. '),
]
for g, name, lo, hi, text in POLES:
    D, I, R, k, a95, plon, plat, dp, dm, n = PRINTED[g]
    sub = g_sites[g_sites['site'].isin([f'P95-{s.split("(")[0]}' for s in GROUPS[g]])]
    loc_rows.append(dict(
        location=LOC_G, location_type='Region', result_name=name, result_type='a',
        result_quality='g', citations=DOI, sites=site_names(GROUPS[g]),
        method_codes='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:DE-DI', geologic_classes='Intrusive',
        lithologies='Diabase:Lamprophyre' if g == 'f' else 'Diabase',
        age_low=lo, age_high=hi, age_unit='Ma', **bbox(sub), **GEO,
        dir_tilt_correction=0, dir_dec=D, dir_inc=I, dir_alpha95=a95, dir_k=k, dir_n_sites=n,
        pole_lat=plat, pole_lon=plon, pole_dp=dp, pole_dm=dm, pole_n_sites=n,
        pole_reversed_perc=round(100 * sum(1 for s in GROUPS[g]
                                           if pmag.angle([T1[s][4], T1[s][5]], [285.0, 20.0])[0] > 90)
                                 / len(GROUPS[g])),
        description=(text + 'Published values (Table 1). Site coordinates are approximate, read '
                     'from Fig. 2. ' + AGE_NOTE)))
q = sites[sites['location'] == LOC_Q]
loc_rows.append(dict(location=LOC_Q, location_type='Outcrop', citations=f'{DOI}:{DOI_FINCH}',
                     sites='P95-1', geologic_classes='Intrusive', lithologies='Diabase',
                     age_low=1272, age_high=1289, age_unit='Ma', **bbox(q), **GEO,
                     description=('A thick BD0 dolerite dyke at Qaqortoq (Julianehab), of opposite '
                                  'polarity to the western dykes; a single dyke, so its virtual '
                                  'geomagnetic pole (11.6 N, 22.8 E as published) is not a pole '
                                  '(Piper, 1995). The age bracket is that of the U-Pb dates on BD0 '
                                  'dykes elsewhere in the province as reassessed by Finch et al. '
                                  '(2026), not a date on this dyke; the dyke has an Rb-Sr date of '
                                  '1203 +/- 91 Ma (Patchett et al., 1978). The site is placed at the '
                                  'town.')))
t = sites[sites['location'] == LOC_T]
loc_rows.append(dict(location=LOC_T, location_type='Region', citations=DOI,
                     sites=':'.join(t['site']), geologic_classes='Intrusive', lithologies='Diabase',
                     age_low=75, age_high=212, age_unit='Ma', **bbox(t), **GEO,
                     description=('Five Mesozoic dykes of the coast-parallel swarm that cut the '
                                  'Gardar dykes (Piper, 1995, Table 2); all of normal polarity. The '
                                  "paper's TD1 and TD2 poles combine them with earlier studies and "
                                  'are not entered here. Age bracket: younger than a 212 Ma '
                                  'camptonite sill and older than sea-floor spreading between '
                                  'Greenland and Labrador at 75 Ma, as discussed in the paper; not '
                                  'a measured age. Site coordinates are approximate.')))
locs = pd.DataFrame(loc_rows)

# ---- ages table -----------------------------------------------------------------------------
ages = pd.DataFrame([
    {'location': LOC_G, 'age': 1275.2, 'age_sigma': 0.9, 'age_unit': 'Ma',
     'method_codes': 'GM-UPB', 'citations': f'{DOI_UPTON03}:{DOI_FINCH}', 'timescale_eon': 'Proterozoic',
     'timescale_era': 'Mesoproterozoic', 'timescale_period': 'Ectasian',
     'description': ('U-Pb baddeleyite date of 1275.2 +/- 1.8 Ma (2 sigma) on the gabbro ring dyke of the '
                     'Kungnat complex, which cuts the West Gardar dolerite and lamprophyre dykes (L. '
                     'Heaman, unpublished, reported by Upton et al., 2003; 1275 +/- 5 Ma including '
                     'decay-constant uncertainty in Finch et al., 2026).')},
    {'location': LOC_G, 'age': 1311.26, 'age_sigma': 0.16, 'age_unit': 'Ma',
     'method_codes': 'GM-UPB', 'citations': DOI_FINCH, 'timescale_eon': 'Proterozoic',
     'timescale_era': 'Mesoproterozoic', 'timescale_period': 'Ectasian',
     'description': ('CA-ID-TIMS U-Pb zircon date (weighted mean 207Pb/206Pb, 1311.26 +/- 0.32 Ma, '
                     '2 sigma analytical) on syenite AF-17-25 of the Gronnedal-Ika complex, which '
                     'is older than the dykes (Finch et al., 2026).')},
    {'location': LOC_G, 'age': 1311.39, 'age_sigma': 0.27, 'age_unit': 'Ma',
     'method_codes': 'GM-UPB', 'citations': DOI_FINCH, 'timescale_eon': 'Proterozoic',
     'timescale_era': 'Mesoproterozoic', 'timescale_period': 'Ectasian',
     'description': ('CA-ID-TIMS U-Pb zircon date (weighted mean 207Pb/206Pb, 1311.39 +/- 0.53 Ma, '
                     '2 sigma) on syenite AF-17-23 of the Gronnedal-Ika complex (Finch et al., '
                     '2026).')},
])


# ---- write ------------------------------------------------------------------------------------
def fmt(df):
    df = df.dropna(axis=1, how='all').copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return df.fillna('')


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
    fmt(df).to_csv(path, sep='\t', index=False, mode='a', encoding='utf-8')


write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Piper1995_West_Gardar_dykes_SW_Greenland_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    f.write('tab delimited\tlocations\n'); fmt(locs).to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tsites\n'); fmt(sites).to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tages\n'); fmt(ages).to_csv(f, sep='\t', index=False)
print(f'-I- {len(sites)} site rows, {len(locs)} location rows; wrote {combined}')

if __name__ == '__main__' and '--no-validate' not in sys.argv:
    sys.path.insert(0, os.path.join(REPO, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True)
