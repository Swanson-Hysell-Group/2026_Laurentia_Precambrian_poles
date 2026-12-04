"""Build the MagIC contribution of Swanson-Hysell et al. (2019) with the North Shore Volcanic Group poles.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Swanson-Hysell, N. L., Ramezani, J., Fairchild, L. M., & Rose, I. R. (2019). Failed rifting
and fast drifting: Midcontinent Rift development, Laurentia's rapid motion and the driver of
Grenvillian orogenesis. GSA Bulletin 131, 913-940. doi:10.1130/B31944.1

This is a new version of the authors' MagIC contribution for that paper (same reference
DOI; ../previous_MagIC/magic_contribution_16645.txt). It keeps all of the paper's
measurement-level data and adds the site means and poles of the North Shore Volcanic Group
(NSVG) from the three studies that make up the compilation pole:

  - Tauxe, L., & Kodama, K. P. (2009). Paleosecular variation models for ancient times:
    clues from Keweenawan lava flows. PEPI 177, 31-45. doi:10.1016/j.pepi.2009.07.006
  - Books, K. G. (1972). Paleomagnetism of some Lake Superior Keweenawan rocks. USGS
    Professional Paper 760. doi:10.3133/pp760
  - Swanson-Hysell et al. (2019), Gooseberry River section.

Dates: Davis, D. W., & Green, J. C. (1997). Geochronology of the North American Midcontinent
rift in western Lake Superior and implications for its geodynamic evolution. CJES 34,
476-488. doi:10.1139/e17-039. Schoene, B., Crowley, J. L., Condon, D. J., Schmitz, M. D., &
Bowring, S. A. (2006). Reassessing the uranium decay constants for geochronology using ID-TIMS
U-Pb data. GCA 70, 426-445. doi:10.1016/j.gca.2005.09.007. Swanson-Hysell et al. (2019)
Table 1. Uncertainties are 2 sigma (Davis & Green: 95% confidence); age_sigma is 1 sigma.

Structure and interpretation
----------------------------
- Measurement-level data (samples, specimens, measurements) of the paper's new sites at
  Copper Falls State Park (Kallander Creek Volcanics, Wisconsin), the Gooseberry River
  (NSVG, Minnesota), Agate Point and Puff Island (Osler Volcanic Group, Ontario) are copied
  from the previous version. Three edits let them pass MagIC's current validation: method
  codes for two specimen records without an interpretation (GB8-3a, GB10-7a; LP-DIR-T, the
  protocol of their measurements) and the citation of GB8-3a; and method codes for the five
  Copper Falls site records without a site mean (CF9, CF22, CF28, CF32, CF34; LP-DIR-AF).
- Copper Falls State Park: site and location rows are those of the previous version (the
  method codes above added). The paper uses these sites for magnetostratigraphy, not a pole.
- Agate Point (AP1-AP5) and Puff Island (Puf1, Puf2): site means of Table 2 in tilt-corrected
  coordinates (VGPs as printed) and the authors' geographic site means, in their section
  locations. These flows enter the upper reversed-polarity and normal-polarity Osler poles of
  Table 3, which are given, with the other sites of those poles, in the MagIC contribution of
  Swanson-Hysell et al. (2014, doi:10.1002/2013GC005180). That contribution carries identical
  copies of these seven site rows (its build asserts it). The sites carry the ages of those
  poles: Agate Point 1105.15 (1104.82-1105.48) Ma, Puff Island 1095 (1080-1100) Ma.
- NSVG: three locations with poles.
    upper SW sequence (Table 3 pole): Tauxe & Kodama nswu sites (Lakewood, Sucker River,
        Larsmont, Two Harbors units; 47) + Gooseberry River GB1-GB32 except GB5 (31) -> 78
    upper NE sequence (Table 3 pole): Tauxe & Kodama nneu sites (15) + Books (1972) Marr
        Island, Kimball Creek, Red Cliff, Croftville, Good Harbor Bay and Onion River sites
        (13) -> 28
    North Shore Volcanic Group: the combined normal-polarity pole of all 106 flows, which is
        the pole of the Swanson-Hysell et al. (2026) compilation.
  Each pole is the Fisher mean of the tilt-corrected site VGPs, one per lava flow. The site
  selection and the unit assignments follow Swanson-Hysell et al. (2019). Not included:
  Tauxe & Kodama sites of the Schroeder-Lutsen basalts (ns006-ns015), the lower NE sequence
  (ns024, ns026), intrusions (ns025, ns027, ns041) and ns017; the Books (1972)
  Schroeder-Lutsen sites. result_quality 'b' rows: GB5 (excursional, excluded by the authors)
  and eight Books (1972) sites in the Terrace Point basalt, a single flow already represented
  by a Tauxe & Kodama site (Swanson-Hysell et al., 2019).
- Gooseberry River sites are in the upper SW sequence location (the section location of the
  previous version is replaced by it). Tauxe & Kodama sites have geographic and tilt-corrected
  rows (both tabulated). Books (1972) sites have tilt-corrected rows only.
- Each of the two sequence locations has a row listing all of its sites (no result) before
  its pole row, because GB5 and the Terrace Point duplicates are in no pole.
- Ages are rock ages. Site rows carry brackets only: upper SW sequence 1093.94-1096.75 Ma
  (between the dated 40th Avenue icelandite below and Palisade rhyolite above), upper NE
  sequence 1092-1098 Ma, Agate Point 1104.82-1105.48 Ma (rhyolite AP71), Puff Island
  1080-1100 Ma (the brackets of Swanson-Hysell et al., 2019, Table 3). The pole rows carry the
  Table 3 ages; the combined pole carries the compilation age, 1095 (1092-1098) Ma. Copper
  Falls rows keep the ages of the previous version. The ages table holds the measured dates.
- dir_nrm_origin: 'p' on all characteristic-remanence rows (interpreted by the authors as
  primary thermoremanence; Tauxe and Kodama's hematite and mixed sites are used in the poles
  by Swanson-Hysell et al., 2019), 's' on the one Copper Falls low-coercivity component row,
  blank on Copper Falls rows without a site mean.

Sources and checks
------------------
- Tauxe & Kodama (2009) Tables 3 (magnetite), 4 (hematite) and 5 (mixed) ->
  TauxeKodama2009_Tables3-5_transcribed.csv (text layer checked against page images,
  pp. 35-36). One row per flow: the 12 Table 5 sites also have a 3-specimen magnetite-only
  interpretation in the MagIC contribution of Tauxe & Kodama, which is not in the paper (it
  fails the paper's >= 4-specimen criterion) and is not used; using both would count 12 flows
  twice. For ns048, ns056 and ns060 the MagIC site mean of Tauxe & Kodama differs from the
  printed one by one specimen; the printed values are used (ns060 is reproduced by specimen
  lines a1, b1, c1, d2 and f1: k 110.3, alpha95 7.3; for ns048 and ns056 alpha95 is computed
  from the printed k and n). The printed VGPs are stored. The printed k is the
  geographic-coordinate k; with a uniform site bedding the tilt correction is a rigid
  rotation, so the same k applies to the tilt-corrected rows. Where Tauxe & Kodama's MagIC
  contribution and the paper assign a site to different map units (ns002, ns005, ns021,
  ns022) the MagIC unit code is used and the Swanson-Hysell et al. (2019) unit is given in
  the description. With the printed site means the upper SW pole is 36.8 N / 179.3 E
  (Table 3 prints 36.9 N, which the MagIC site means of ns048, ns056 and ns060 reproduce);
  the upper NE pole reproduces Table 3 exactly.
- Swanson-Hysell et al. (2019) Table 2 -> SH2019_Table2_Gooseberry_transcribed.csv and the
  SH19_T2 literal below (checked against the page image, p. 10). Site coordinates, heights
  and bedding are those of the authors' data (not tabulated in the paper). At GB8, GB10,
  GB23 and GB26 the specimen interpretations archived with the measurements give slightly
  different means from Table 2 (noted in the rows); the published means are stored. GB
  geographic rows are the Table 2 means rotated back with the site bedding (asserted to
  agree with the authors' geographic means where those use the same specimens).
- Books (1972) Table 12 (scanned; transcribed from 250-dpi page images of p. 29). Books
  tabulates no site statistics, so dir_k/dir_alpha95 are blank. Site coordinates are computed
  from the printed Public Land Survey locations (plss_check.py) and agree with the
  Swanson-Hysell et al. (2019) compilation coordinates within 31 m. NS265 is printed as
  'T. 61 N., R. 1 E.', but section 27 of that township is not a land section; R. 1 W. (Good
  Harbor Bay, next to NS367) is used, as in the 2019 compilation. VGPs are calculated with
  pmag.dia_vgp.
- Method codes. Tauxe & Kodama: stepwise AF and thermal demagnetization, PCA lines, Fisher
  means or lines + great circles (McFadden & McElhinny, 1988); magnetic and sun compass.
  Swanson-Hysell et al. (2019): low-temperature (liquid nitrogen) treatment then stepwise
  thermal demagnetization, PCA, Fisher means. Books (1972): blanket AF cleaning at a
  pilot-determined optimum field (generally 100 Oe), Fisher means, sun-compass checks.

Outputs: ../sites.txt, ../locations.txt, ../ages.txt and the combined upload file
../Swanson-Hysell2019_Midcontinent_Rift_volcanics_<DD.Mon.YYYY>.txt (locations, sites,
samples, specimens, measurements, ages; MagIC adds the contribution table).
Run: ~/miniforge3/envs/pmagpy-dev/bin/python build_nsvg.py
"""
import io
import math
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
PREV = os.path.join(OUT, 'previous_MagIC', 'magic_contribution_16645.txt')
SEP = '>>>>>>>>>>'

CIT_TK, CIT_SH, CIT_B = '10.1016/j.pepi.2009.07.006', '10.1130/B31944.1', '10.3133/pp760'
CIT_DG, CIT_SCH = '10.1139/e17-039', '10.1016/j.gca.2005.09.007'
SW = 'North Shore Volcanic Group upper southwest sequence'
NE = 'North Shore Volcanic Group upper northeast sequence'
ALL = 'North Shore Volcanic Group'
AGATE, PUFF, COPPER = 'Agate Point', 'Puff Island', 'Copper Falls State Park'
CHRM = 'characteristic'
SITE_AGE = (1095, 1092, 1098)           # combined (compilation) pole
AGE_SW = (1096.18, 1093.94, 1096.75)     # Table 3, upper SW sequence pole
AGE_AP = (1105.15, 1104.82, 1105.48)     # Osler reverse upper pole
AGE_PUF = (1095, 1080, 1100)             # Osler normal pole (Table 3)
MC_SH19 = 'LP-DIR-T:LT-LT-Z:DE-BFL:DE-FM:LP-DC4'

# ---- Tauxe & Kodama (2009) --------------------------------------------------
NSWU = ['ns034', 'ns035', 'ns036', 'ns037', 'ns038', 'ns039', 'ns040', 'ns042', 'ns043',
        'ns044', 'ns045', 'ns046', 'ns047', 'ns048', 'ns049', 'ns050', 'ns051', 'ns052',
        'ns053', 'ns054', 'ns055', 'ns056', 'ns057', 'ns058', 'ns059', 'ns060', 'ns061',
        'ns062', 'ns063', 'ns064', 'ns065', 'ns066', 'ns067', 'ns068', 'ns071', 'ns072',
        'ns073', 'ns074', 'ns075', 'ns077', 'ns078', 'ns079', 'ns080', 'ns081', 'ns083',
        'ns085', 'ns087']
NNEU = ['ns002', 'ns003', 'ns004', 'ns005', 'ns016', 'ns018', 'ns019', 'ns020', 'ns021',
        'ns022', 'ns023', 'ns028', 'ns030', 'ns031', 'ns032']
# Minnesota Geological Survey map-unit codes recorded by Tauxe & Kodama in MagIC
# (ns016 has none there; assigned to the Breakwater basalts by Swanson-Hysell et al., 2019)
UNIT = {'nlwb': ('Lakewood lavas', 'Basalt'), 'nsrb': ('Sucker River basalts', 'Basalt'),
        'nlmb': ('Larsmont basalts', 'Basalt'), 'nthb': ('Two Harbors basalts', 'Basalt'),
        'ntpb': ('Terrace Point basalt', 'Basalt'),
        'ngha': ('Good Harbor Bay andesites', 'Andesite'),
        'nbwb': ('Breakwater basalts', 'Basalt'), 'ncvb': ('Croftville basalts', 'Basalt'),
        'nrcb': ('Red Cliff basalts', 'Basalt'), 'ndtr': ("Devil's Track rhyolite", 'Rhyolite'),
        'nnfi': ('undifferentiated felsic to intermediate lavas', 'Felsic Lava'),
        'nmll': ('Marr Island lavas', 'Basalt')}
SH_UNIT_NOTE = {'ns002': 'Good Harbor Bay andesites', 'ns005': 'Terrace Point basalt',
                'ns021': 'Red Cliff basalts', 'ns022': 'Kimball Creek felsites'}
TK_TABLE = {'M': ('Table 3', 'magnetite remanence (less than 10% of NRM remaining after '
                  '180 mT or 600 C)'),
            'H': ('Table 4', 'hematite remanence (more than 10% of NRM remaining after '
                  '180 mT or 600 C)'),
            'MIXED': ('Table 5', 'mixed remanence (site mean from magnetite- and '
                      'hematite-dominated specimens)')}
MIXED_DUP = {'ns003', 'ns030', 'ns032', 'ns038', 'ns042', 'ns047', 'ns051', 'ns057',
             'ns063', 'ns072', 'ns073', 'ns074'}
TK_DIFF = {  # site: note; tilt-corrected (k, a95) override
    'ns048': ('The site mean in the MagIC contribution of Tauxe and Kodama (2009), 305.8/56.3 '
              'from 4 specimens, differs from the published value used here.', None),
    'ns056': ('The site mean in the MagIC contribution of Tauxe and Kodama (2009), 298.4/41.3 '
              'from 4 specimens, differs from the published value used here.', None),
    'ns060': ('The site mean in the MagIC contribution of Tauxe and Kodama (2009), 293.7/45.7 '
              'from 4 specimens, differs from the published value used here, which is '
              'reproduced by the specimen lines a1, b1, c1, d2 and f1 of that contribution.',
              (110.3, 7.3)),
}

# ---- Swanson-Hysell et al. (2019) Table 2 -------------------------------------
GB_EXCLUDED = {'GB5': 'the authors interpret its north and up direction as excursional'}
GB_ARCHIVED = {  # archived specimen interpretations that differ from Table 2
    'GB8': '298.4/38.5 from 8 samples (no interpretation archived for GB8-3a)',
    'GB10': '300.5/41.9 from 9 samples (GB10-7a archived without an interpretation)',
    'GB23': '299.6/44.3', 'GB26': '303.1/37.8'}
# Agate Point and Puff Island: site, n, dec, inc, k, R, alpha95, VGP lat, VGP lon
SH19_T2 = [
    ('AP1', 8, 102.9, -73.3, 535, 7.9869, 2.4, -46.0, 45.6),
    ('AP2', 8, 94.4, -64.7, 562, 7.9875, 2.3, -35.4, 34.6),
    ('AP3', 8, 105.4, -59.0, 358, 7.9804, 2.9, -37.9, 21.8),
    ('AP4', 8, 89.5, -69.1, 177, 7.9603, 4.2, -36.3, 42.9),
    ('AP5', 8, 53.9, -75.4, 75, 7.9062, 6.5, -29.0, 66.5),
    ('Puf1', 8, 303.4, 25.2, 219, 7.9680, 3.8, 31.7, 164.8),
    ('Puf2', 7, 296.9, 24.7, 293, 6.9795, 3.5, 27.3, 170.1),
]

# ---- Books (1972) Table 12 (tilt-corrected) ----------------------------------
# site, N, D, I, remanent intensity (emu/cm3 x 1e-6), flow no. (Grout et al., 1959),
# PLSS location as printed, attitude as printed, unit (Swanson-Hysell et al., 2019),
# lithology, lat, lon (from the PLSS location; see plss_check.py)
BOOKS = [
    ('NS370', 5, 285.0, 54.2, 2890, '81?', '2,250 ft S, 1,350 ft W of NE cor. sec. 12, T. 59 N., R. 4 W.',
     'strike N. 59 E., dip 18 SE', 'Onion River lavas', 'Basalt', 47.60965, 269.22775),
    ('NS372', 4, 288.8, 43.3, 236, '80', '1,850 ft S, 1,600 ft W of NE cor. sec. 12, T. 59 N., R. 4 W.',
     'strike N. 59 E., dip 18 SE', 'Onion River lavas', 'Basalt', 47.61075, 269.22673),
    ('NS371', 4, 285.2, 41.6, 1600, '79', '2,100 ft S, 1,400 ft W of NE cor. sec. 12, T. 59 N., R. 4 W.',
     'strike N. 59 E., dip 18 SE', 'Onion River lavas', 'Basalt', 47.61006, 269.22754),
    ('NS377', 5, 291.8, 32.1, 3230, '64', '4,850 ft S, 1,050 ft E of NW cor. sec. 32, T. 61 N., R. 1 W.',
     'strike S. 87 E., dip 13 SW', 'Terrace Point basalt', 'Basalt', 47.71752, 269.51461),
    ('NS171', 4, 297.4, 37.5, 1220, '64', '450 ft N, 1,950 ft E of SW cor. sec. 32, T. 61 N., R. 1 W.',
     'strike S. 85 E., dip 12.5 SW', 'Terrace Point basalt', 'Basalt', 47.71739, 269.51843),
    ('NS170', 5, 291.1, 34.1, 1420, '63', '450 ft N, 2,000 ft E of SW cor. sec. 32, T. 61 N., R. 1 W.',
     'strike S. 85 E., dip 13 SW', 'Terrace Point basalt', 'Basalt', 47.71739, 269.51863),
    ('NS169', 4, 301.3, 34.7, 2480, '63', '500 ft N, 2,000 ft E of SW cor. sec. 32, T. 61 N., R. 1 W.',
     'strike S. 85 E., dip 13 SW', 'Terrace Point basalt', 'Basalt', 47.71752, 269.51863),
    ('NS376', 5, 296.9, 36.4, 3480, '62', '4,150 ft S, 3,050 ft E of NW cor. sec. 32, T. 61 N., R. 1 W.',
     'strike S. 80 E., dip 13 SW', 'Terrace Point basalt', 'Basalt', 47.71944, 269.52275),
    ('NS374', 5, 294.3, 35.2, 772, '60', '3,300 ft S, 2,500 ft W of NE cor. sec. 33, T. 61 N., R. 1 W.',
     'strike S. 88 E., dip 14 SW', 'Terrace Point basalt', 'Basalt', 47.72190, 269.54285),
    ('NS369', 5, 294.0, 38.5, 558, '60', '3,150 ft S, 1,500 ft W of NE cor. sec. 33, T. 61 N., R. 1 W.',
     'strike N. 87 E., dip 14 SE', 'Terrace Point basalt', 'Basalt', 47.72231, 269.54692),
    ('NS368', 4, 291.7, 34.9, 627, '59', '2,000 ft S, 900 ft E of NW cor. sec. 34, T. 61 N., R. 1 W.',
     'strike N. 76 E., dip 15 SE', 'Terrace Point basalt', 'Basalt', 47.72546, 269.55669),
    ('NS265', 3, 286.0, 47.2, 2150, '58', '600 ft N, 2,700 ft E of SW cor. sec. 27, T. 61 N., R. 1 E. '
     '(printed; R. 1 W. used, see description)', 'strike S. 77 E., dip 11 SW',
     'Good Harbor Bay andesites', 'Andesite', 47.73259, 269.56402),
    ('NS367', 5, 285.5, 56.0, 244, '58?', '3,800 ft S, 100 ft E of NW cor. sec. 26, T. 61 N., R. 1 W.',
     'strike N. 76 E., dip 15 SE', 'Good Harbor Bay andesites', 'Andesite', 47.73482, 269.57498),
    ('NS365', 4, 285.2, 38.7, 237, '57?', '3,000 ft S, 1,200 ft E of NW cor. sec. 16, T. 61 N., R. 1 E.',
     'strike N. 87 E., dip 14 SE', 'Croftville basalts', 'Basalt', 47.76550, 269.66527),
    ('NS362', 5, 292.9, 43.5, 2620, '54', '2,400 ft S, 2,000 ft E of NW cor. sec. 13, T. 61 N., R. 1 E.',
     'strike S. 61 E., dip 11 SW', 'Croftville basalts', 'Basalt', 47.76692, 269.73267),
    ('NS226', 3, 295.5, 25.7, 2330, '50', '4,250 ft S, 2,850 ft W of NE cor. sec. 9, T. 61 N., R. 2 E.',
     'strike N. 86 E., dip 10 SE', 'Red Cliff basalts', 'Basalt', 47.77616, 269.79849),
    ('NS375', 5, 287.9, 53.8, 407, '49', '4,800 ft S, 1,100 ft W of NE cor. sec. 3, T. 61 N., R. 2 E.',
     'strike N. 84 E., dip 10 SE', 'Kimball Creek rhyolite', 'Rhyolite', 47.78913, 269.82696),
    ('NS229', 3, 298.4, 46.9, 534, '47', '2,300 ft S, 1,900 ft W of NE cor. sec. 1, T. 61 N., R. 2 E.',
     'strike S. 71 E., dip 10 SW', 'Kadunce icelandite', 'Icelandite', 47.79593, 269.86667),
    ('NS227', 5, 296.1, 43.6, 3660, '45', '1,300 ft S, 250 ft W of NE cor. sec. 6, T. 61 N., R. 3 E.',
     'strike S. 77 E., dip 11 SW', 'Marr Island lavas', 'Basalt', 47.79869, 269.89479),
    ('NS378', 5, 290.6, 47.9, 356, '42', '4,000 ft S, 2,450 ft W of NE cor. sec. 32, T. 62 N., R. 3 E.',
     'strike N. 90 E., dip 10 S', 'Marr Island lavas', 'Basalt', 47.80570, 269.90728),
    ('NS269', 3, 264.5, 38.2, 257, '33', '1,950 ft N, 50 ft W of SE cor. sec. 28, T. 62 N., R. 3 E.',
     'strike S. 87 E., dip 20 SW', 'Marr Island lavas', 'Basalt', 47.82192, 269.93864),
]
TERRACE_POINT = {'NS377', 'NS171', 'NS170', 'NS169', 'NS376', 'NS374', 'NS369', 'NS368'}

# compilation poles (lat, lon, A95, number of sites, number of samples)
EXPECT = {ALL: (35.3, 180.0, 2.0, 106, 580),
          SW: (36.8, 179.3, 2.1, 78, None),     # Table 3: 36.9/179.3/2.1/78 (see notes)
          NE: (31.1, 181.7, 4.2, 28, None)}     # Table 3: 31.1/181.7/4.2/28


# ---- helpers ------------------------------------------------------------------
def read_blocks(path):
    """Split a combined MagIC file into {table: (marker_line, raw_body)}."""
    raw = open(path, encoding='utf-8').read()
    blocks = {}
    for chunk in raw.split(SEP):
        c = chunk.lstrip('\n')
        if not c.strip():
            continue
        marker, _, body = c.partition('\n')
        blocks[marker.split('\t')[1].strip()] = (marker, body)
    return blocks


def set_blank(body, key_col, keys, col, value):
    """Fill `col` with `value` in the rows whose `key_col` is in `keys` and `col` is blank.

    Edits only those fields of the raw tab-delimited text, so all other text is unchanged.
    """
    lines = body.split('\n')
    head = lines[0].split('\t')
    ik, ic = head.index(key_col), head.index(col)
    done = set()
    for i, line in enumerate(lines[1:], 1):
        f = line.split('\t')
        if len(f) > max(ik, ic) and f[ik] in keys and f[ic] == '':
            f[ic] = value
            lines[i] = '\t'.join(f)
            done.add(f[ik])
    assert done == set(keys), (col, set(keys) - done)
    return '\n'.join(lines)


def table(body):
    return pd.read_csv(io.StringIO(body), sep='\t', dtype=str, keep_default_na=False)


def fisher_a95(k, n):
    """Fisher (1953) alpha95 from precision k and number of directions n."""
    r = n - (n - 1) / k
    return math.degrees(math.acos(1 - (n - r) / r * (20 ** (1 / (n - 1)) - 1)))


def dpdm(dec, inc, a95, lat, lon):
    if a95 is None or (isinstance(a95, float) and np.isnan(a95)):
        return None, None
    _, _, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    return round(dp, 1), round(dm, 1)


def ang(d1, i1, d2, i2):
    x1, x2 = pmag.dir2cart([d1, i1, 1.]), pmag.dir2cart([d2, i2, 1.])
    return float(np.degrees(np.arccos(np.clip(np.dot(x1, x2), -1, 1))))


blocks = read_blocks(PREV)
prev_sites = table(blocks['sites'][1])
prev_samples = table(blocks['samples'][1])
prev_locs = table(blocks['locations'][1])
psite = {(r.site, r.dir_tilt_correction): r for r in prev_sites.itertuples()}
bedding = prev_samples.groupby('site')[['bed_dip', 'bed_dip_direction']].first()
assert (prev_samples.groupby('site')[['bed_dip', 'bed_dip_direction']].nunique() <= 1).all().all()

rows = []


# rock-age brackets of the site rows (no nominal age)
SITE_BRACKET = {SW: AGE_SW[1:], NE: SITE_AGE[1:], AGATE: AGE_AP[1:], PUFF: AGE_PUF[1:]}


def base(site, loc, cit, lat, lon, lith, quality='g'):
    lo, hi = SITE_BRACKET[loc]
    return {'site': site, 'location': loc, 'result_type': 'i', 'result_quality': quality,
            'citations': cit, 'geologic_classes': 'Extrusive', 'geologic_types': 'Lava Flow',
            'lithologies': lith, 'lat': lat, 'lon': lon,
            'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
            'dir_comp_name': CHRM, 'dir_nrm_origin': 'p', 'dir_polarity': 'n'}


# ---- Tauxe & Kodama (2009) ------------------------------------------------------
tk = pd.read_csv(os.path.join(HERE, 'TauxeKodama2009_Tables3-5_transcribed.csv'), comment='#')
tk = tk.set_index('site')
for site in NSWU + NNEU:
    r = tk.loc[site]
    assert not isinstance(r, pd.DataFrame), site  # one table row per flow
    loc = SW if site in NSWU else NE
    code = 'nbwb' if site == 'ns016' else r['unit_19564']
    unit, lith = UNIT[code]
    lon = round(r['lon'] % 360, 5)
    n = int(r['n_lines'] + r['n_planes'])
    tab, carrier = TK_TABLE[r['tk_table']]
    mc = 'LP-DIR-AF:LP-DIR-T:DE-BFL:' + ('DE-BFP:DE-FM-LP' if r['n_planes'] else 'DE-FM') + \
         ':SO-SUN:SO-MAG'
    desc = (f"Lava flow of the {unit} (Minnesota Geological Survey unit {code}), "
            f"{'upper southwest' if loc == SW else 'upper northeast'} sequence of the North "
            f"Shore Volcanic Group. Site mean from Tauxe and Kodama (2009) {tab}: {carrier}.")
    if r['n_planes']:
        desc += (f" Mean combines {int(r['n_lines'])} line(s) and {int(r['n_planes'])} great "
                 "circle(s) (McFadden and McElhinny, 1988).")
    if site in SH_UNIT_NOTE:
        desc += f" Assigned to the {SH_UNIT_NOTE[site]} by Swanson-Hysell et al. (2019)."
    if site in MIXED_DUP:
        desc += (" The MagIC contribution of Tauxe and Kodama (2009) also holds a "
                 "magnetite-only interpretation of this site from 3 specimens that is not in "
                 "the published tables; it is not used.")
    kt = r['k_geo']
    for tc in (0, 100):
        dec, inc = (r['dec_geo'], r['inc_geo']) if tc == 0 else (r['dec_tc'], r['inc_tc'])
        a95 = r['a95_geo_19564'] if tc == 0 else r['a95_tc_19564']
        k = kt
        extra = ''
        if site in TK_DIFF:
            note, over = TK_DIFF[site]
            extra = ' ' + note
            if over is not None and tc == 100:
                k, a95 = over
            else:
                a95 = round(fisher_a95(kt, n), 1)
                extra += ' alpha95 computed from the published k and n.'
        row = base(site, loc, CIT_TK, r['lat'], lon, lith)
        row.update({'method_codes': mc, 'dir_tilt_correction': tc, 'dir_dec': dec,
                    'dir_inc': inc, 'dir_k': k, 'dir_alpha95': a95, 'dir_n_samples': n,
                    'dir_n_specimens_lines': int(r['n_lines']),
                    'dir_n_specimens_planes': int(r['n_planes']),
                    'description': desc + extra +
                    (' Geographic coordinates.' if tc == 0 else ' Tilt-corrected.')})
        if tc == 100:
            dp, dm = dpdm(dec, inc, a95, r['lat'], lon)
            row.update({'vgp_lat': r['vgp_lat'], 'vgp_lon': r['vgp_lon'],
                        'vgp_dp': dp, 'vgp_dm': dm})
        rows.append(row)

# ---- Swanson-Hysell et al. (2019): Gooseberry River ------------------------------
gb = pd.read_csv(os.path.join(HERE, 'SH2019_Table2_Gooseberry_transcribed.csv'), comment='#')
assert len(gb) == 32
for r in gb.itertuples():
    q = 'b' if r.site in GB_EXCLUDED else 'g'
    p100, p0 = psite[(r.site, '100')], psite[(r.site, '0')]
    assert (float(p100.lat), float(p100.lon)) == (r.lat_16645, r.lon_16645), r.site
    bdip, bdd = (float(x) for x in bedding.loc[r.site])
    # geographic mean = Table 2 mean rotated back with the (uniform) site bedding
    dg, ig = pmag.dotilt(r.dec_tc, r.inc_tc, (bdd + 180) % 360, bdip)
    dg, ig = round(float(dg) % 360, 1), round(float(ig), 1)
    if r.site not in GB_ARCHIVED:
        assert ang(dg, ig, float(p0.dir_dec), float(p0.dir_inc)) < 0.25, r.site
        assert ang(r.dec_tc, r.inc_tc, float(p100.dir_dec), float(p100.dir_inc)) < 0.05, r.site
    row = base(r.site, SW, CIT_SH, r.lat_16645, r.lon_16645, 'Basalt', q)
    row.update({'height': float(p100.height), 'bed_dip': bdip, 'bed_dip_direction': bdd})
    desc = ("Lava flow of the Gooseberry River basalts (ophitic basalt and porphyritic ophitic "
            "olivine tholeiite), upper southwest sequence of the North Shore Volcanic Group, "
            "Gooseberry River section (height in the measured section). Site mean of "
            "Swanson-Hysell et al. (2019) Table 2 from line fits to thermal demagnetization "
            "data after low-temperature treatment in liquid nitrogen.")
    if r.site in GB_ARCHIVED:
        desc += (' The specimen interpretations archived in this contribution give '
                 f'{GB_ARCHIVED[r.site]} in tilt-corrected coordinates.')
    if q == 'b':
        desc += f" Not in a pole: {GB_EXCLUDED[r.site]}."
        row['dir_polarity'] = 'e'
    dp, dm = dpdm(r.dec_tc, r.inc_tc, r.alpha95, r.lat_16645, r.lon_16645)
    stats = {'method_codes': MC_SH19, 'dir_k': r.k, 'dir_r': r.R, 'dir_alpha95': r.alpha95,
             'dir_n_samples': r.n}
    rows.append({**row, **stats, 'dir_tilt_correction': 100, 'dir_dec': r.dec_tc,
                 'dir_inc': r.inc_tc, 'vgp_lat': r.vgp_lat, 'vgp_lon': r.vgp_lon,
                 'vgp_dp': dp, 'vgp_dm': dm, 'description': desc + ' Tilt-corrected.'})
    rows.append({**row, **stats, 'dir_tilt_correction': 0, 'dir_dec': dg, 'dir_inc': ig,
                 'description': desc + ' Geographic (in situ) direction: the Table 2 mean '
                 'rotated back with the site bedding.'})

# ---- Swanson-Hysell et al. (2019): Agate Point and Puff Island --------------------
for (site, n, dec, inc, k, R, a95, vlat, vlon) in SH19_T2:
    p100, p0 = psite[(site, '100')], psite[(site, '0')]
    lat, lon, h = float(p100.lat), float(p100.lon), float(p100.height)
    bdip, bdd = (float(x) for x in bedding.loc[site])
    assert ang(dec, inc, float(p100.dir_dec), float(p100.dir_inc)) < 0.05, site
    d0, i0 = pmag.dotilt(dec, inc, (bdd + 180) % 360, bdip)
    assert ang(d0, i0, float(p0.dir_dec), float(p0.dir_inc)) < 0.3, site
    _, _, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    agate = site.startswith('AP')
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
    row = base(site, AGATE if agate else PUFF, CIT_SH, lat, lon, 'Basalt')
    row.update({'method_codes': MC_SH19, 'height': h, 'bed_dip': bdip,
                'bed_dip_direction': bdd, 'dir_polarity': 'r' if agate else 'n',
                'dir_n_samples': n})
    rows.append({**row, 'dir_tilt_correction': 100, 'dir_dec': dec, 'dir_inc': inc,
                 'dir_k': k, 'dir_r': R, 'dir_alpha95': a95, 'vgp_lat': vlat, 'vgp_lon': vlon,
                 'vgp_dp': round(float(dp), 1), 'vgp_dm': round(float(dm), 1),
                 'description': desc + ' Tilt-corrected direction; VGP as tabulated by the '
                 'authors.'})
    rows.append({**row, 'dir_tilt_correction': 0, 'dir_dec': float(p0.dir_dec),
                 'dir_inc': float(p0.dir_inc), 'dir_k': float(p0.dir_k),
                 'dir_r': float(p0.dir_r), 'dir_alpha95': float(p0.dir_alpha95),
                 'description': desc + ' Geographic (in situ) direction (not tabulated in '
                 'the paper).'})

# ---- Books (1972) ------------------------------------------------------------------
for (site, n, dec, inc, jr, flow, plss, att, unit, lith, lat, lon) in BOOKS:
    q = 'b' if site in TERRACE_POINT else 'g'
    plon, plat, _, _ = pmag.dia_vgp(dec, inc, 0, lat, lon)
    desc = (f"Lava flow no. {flow} of Grout et al. (1959) between Grand Portage and Tofte, "
            f"assigned to the {unit} (upper northeast sequence of the North Shore Volcanic "
            f"Group) by Swanson-Hysell et al. (2019). Books (1972) Table 12; location as "
            f"printed: {plss}; flow attitude {att}. Coordinates computed from the Public Land "
            f"Survey location. NRM intensity {jr} x 1e-6 emu/cm3. Direction corrected for "
            f"the flow attitude; no site statistics were published.")
    if site == 'NS265':
        desc += (" Section 27 of T. 61 N., R. 1 E. is not a land section; the printed range "
                 "is read as R. 1 W. (Good Harbor Bay, adjacent to site NS367).")
    if q == 'b':
        desc += (" Not in a pole: the Terrace Point basalt is a single flow, sampled at "
                 "several Books (1972) sites and already represented by a Tauxe and Kodama "
                 "(2009) site (Swanson-Hysell et al., 2019).")
    row = base(site, NE, CIT_B, lat, lon, lith, q)
    row.update({'method_codes': 'LP-DIR-AF:DE-BLANKET:DE-FM:SO-SUN', 'dir_tilt_correction': 100,
                'dir_dec': dec, 'dir_inc': inc, 'dir_n_samples': n,
                'vgp_lat': round(plat, 1), 'vgp_lon': round(plon, 1), 'description': desc})
    rows.append(row)

built = pd.DataFrame(rows)
for c in ['dir_tilt_correction', 'dir_n_samples', 'dir_n_specimens_lines',
          'dir_n_specimens_planes']:
    built[c] = built[c].astype('Int64')
good = built[(built.result_quality == 'g') & (built.dir_tilt_correction == 100) &
             built.location.isin([SW, NE])]
assert good.site.is_unique
assert ((good.location == SW).sum(), (good.location == NE).sum()) == (78, 28)

# ---- Copper Falls State Park: previous-version rows -------------------------------
cf = prev_sites[prev_sites.location == COPPER].copy()
nomc = cf.method_codes == ''
assert sorted(cf.loc[nomc, 'site']) == ['CF22', 'CF28', 'CF32', 'CF34', 'CF9']
assert (cf.loc[nomc, 'dir_dec'] == '').all()
cf.loc[nomc, 'method_codes'] = 'LP-DIR-AF'
cf['dir_nrm_origin'] = cf['dir_comp_name'].map({'HC': 'p', 'LC': 's'}).fillna('')
assert (cf.loc[cf.dir_dec != '', 'dir_nrm_origin'] != '').all()
assert set(prev_sites.location) == {COPPER, AGATE, PUFF, 'Gooseberry River'}
assert set(prev_sites.site) - set(cf.site) == set(built.site) & set(prev_sites.site)


def fmt(df):
    """Format numbers as MagIC text (integers without '.0'); keep text unchanged."""
    out = df.copy()
    for c in out.columns:
        if out[c].dtype.kind == 'f':
            out[c] = out[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
        elif str(out[c].dtype) == 'Int64':
            out[c] = out[c].map(lambda x: '' if pd.isna(x) else str(int(x)))
    return out.fillna('').astype(str)


SITE_COLS = ['site', 'location', 'samples', 'specimens', 'result_type', 'result_quality',
             'method_codes', 'citations', 'geologic_classes', 'geologic_types', 'lithologies',
             'lat', 'lon', 'height', 'bed_dip', 'bed_dip_direction', 'age', 'age_sigma',
             'age_low', 'age_high', 'age_unit', 'dir_comp_name', 'dir_nrm_origin',
             'dir_tilt_correction',
             'dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k', 'dir_r', 'dir_n_samples',
             'dir_n_specimens', 'dir_n_specimens_lines', 'dir_n_specimens_planes',
             'dir_polarity', 'vgp_lat', 'vgp_lon', 'vgp_dp', 'vgp_dm', 'software_packages',
             'description']
sites = pd.concat([fmt(built), cf], ignore_index=True).reindex(columns=SITE_COLS).fillna('')
assert not sites.duplicated(['site', 'dir_tilt_correction', 'dir_comp_name']).any()
assert set(prev_samples.site) <= set(sites.site)

# ---- locations ------------------------------------------------------------------------


def pole_of(sub):
    return ipmag.fisher_mean(sub.vgp_lon.tolist(), sub.vgp_lat.tolist())


def dir_of(sub):
    return ipmag.fisher_mean(sub.dir_dec.tolist(), sub.dir_inc.tolist())


GEOG = dict(continent_ocean='North America', country='United States of America',
            state_province='Minnesota', terranes='Laurentia')
GEOG_ON = dict(continent_ocean='North America', country='Canada', state_province='Ontario',
               terranes='Laurentia')
MC_ALL = ('LP-DIR-AF:LP-DIR-T:LT-LT-Z:DE-BFL:DE-BFP:DE-FM-LP:DE-FM:DE-BLANKET:SO-SUN:'
          'SO-MAG:DE-VGP')
CAVEAT = ("Tauxe and Kodama (2009) distinguish magnetite, hematite and mixed site "
          "remanences and report evidence for a pervasive overprinting by hematite in a "
          "shallower direction; following Swanson-Hysell et al. (2019), sites of all three "
          "remanence classes are used.")
LOCS = [
    dict(location=SW, sub=good[good.location == SW], cit=f'{CIT_SH}:{CIT_TK}',
         age=AGE_SW, liths='Basalt',
         mc='LP-DIR-AF:LP-DIR-T:LT-LT-Z:DE-BFL:DE-BFP:DE-FM-LP:DE-FM:SO-SUN:SO-MAG:DE-VGP',
         rname='North Shore Volcanic Group upper southwest sequence pole',
         desc=("Paleomagnetic pole for the normally magnetized lava flows of the upper "
               "southwest sequence of the North Shore Volcanic Group between Duluth and the "
               "Gooseberry River, Minnesota (Lakewood lavas, Sucker River, Larsmont, Two "
               "Harbors and Gooseberry River basalts), as calculated by Swanson-Hysell et al. "
               "(2019) from the site means of Tauxe and Kodama (2009) and the Gooseberry River "
               "section of Swanson-Hysell et al. (2019). The pole is the Fisher mean of the "
               "tilt-corrected site virtual geomagnetic poles, one per lava flow. The sequence "
               "is stratigraphically bracketed by CA-ID-TIMS 206Pb/238U dates on the 40th "
               "Avenue icelandite (below) and the Palisade rhyolite (above); the age is the "
               "206Pb/238U date of an icelandite within the Two Harbors basalts. " + CAVEAT)),
    dict(location=NE, sub=good[good.location == NE], cit=f'{CIT_SH}:{CIT_TK}:{CIT_B}',
         age=(1095, 1092, 1098), liths='Basalt:Andesite:Rhyolite:Felsic Lava:Icelandite',
         mc='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFP:DE-FM-LP:DE-FM:DE-BLANKET:SO-SUN:SO-MAG:DE-VGP',
         rname='North Shore Volcanic Group upper northeast sequence pole',
         desc=("Paleomagnetic pole for the normally magnetized lava flows of the upper "
               "northeast sequence of the North Shore Volcanic Group between Tofte and the "
               "Marr Island lavas, Minnesota, as calculated by Swanson-Hysell et al. (2019) "
               "from the site means of Tauxe and Kodama (2009) and Books (1972). The flows "
               "are above the Devil's Kettle rhyolite and below the unconformity with the "
               "Schroeder-Lutsen basalts; the Grand Marais rhyolite, near the top of the part "
               "of the sequence with paleomagnetic data, is dated by CA-ID-TIMS 206Pb/238U. "
               "The pole is the Fisher mean of the tilt-corrected site virtual geomagnetic "
               "poles, one per lava flow. Books (1972) used blanket alternating-field "
               "cleaning; Swanson-Hysell et al. (2019) argue that the dominantly "
               "single-component remanence of these flows makes such data usable. Eight "
               "Books (1972) sites in the Terrace Point basalt are excluded as one flow "
               "already represented by a Tauxe and Kodama (2009) site. " + CAVEAT)),
    dict(location=ALL, sub=good, cit=f'{CIT_SH}:{CIT_TK}:{CIT_B}', age=SITE_AGE,
         liths='Basalt:Andesite:Rhyolite:Felsic Lava:Icelandite', mc=MC_ALL,
         rname='North Shore Volcanic Group combined normal-polarity pole',
         desc=("Combined paleomagnetic pole for the normally magnetized lava flows of the "
               "upper southwest and upper northeast sequences of the North Shore Volcanic "
               "Group, Minnesota, which record the Portage Lake normal-polarity zone of the "
               "Midcontinent Rift and are of similar age (the Palisade and Grand Marais "
               "rhyolites near the tops of the two sequences have indistinguishable "
               "206Pb/238U dates). The pole is the Fisher mean of the tilt-corrected site "
               "virtual geomagnetic poles of all flows of the two sequence poles, one per "
               "lava flow, from Tauxe and Kodama (2009), Books (1972) and the Gooseberry River "
               "section of Swanson-Hysell et al. (2019). No field test constrains the age of "
               "magnetization of these flows. " + CAVEAT)),
]
ALL_SITES_DESC = {
    SW: ("All sites of the upper southwest sequence of the North Shore Volcanic Group in this "
         "contribution: the lava flows of Tauxe and Kodama (2009) and of the Gooseberry River "
         "section of Swanson-Hysell et al. (2019). Site GB5 is in no pole: the authors "
         "interpret its north and up direction as excursional. Age bracket: CA-ID-TIMS "
         "206Pb/238U dates on the 40th Avenue icelandite below and the Palisade rhyolite above "
         "the flows (ages table)."),
    NE: ("All sites of the upper northeast sequence of the North Shore Volcanic Group in this "
         "contribution: the lava flows of Tauxe and Kodama (2009) and Books (1972). Eight Books "
         "(1972) sites in the Terrace Point basalt are in no pole: they sample a single flow "
         "already represented by a Tauxe and Kodama (2009) site (Swanson-Hysell et al., 2019). "
         "Age bracket: that of Swanson-Hysell et al. (2019, Table 3), from the dates on the "
         "Devil's Kettle rhyolite below and the Grand Marais rhyolite near the top of the "
         "flows (ages table)."),
}
loc_rows, poles = [], {}
for L in LOCS:
    sub = L['sub']
    if L['location'] in ALL_SITES_DESC:
        allsub = built[built.location == L['location']]
        lo, hi = SITE_BRACKET[L['location']]
        r0 = {'location': L['location'], 'location_type': 'Region',
              'sites': ':'.join(dict.fromkeys(allsub.site)), 'method_codes': L['mc'].replace(':DE-VGP', ''),
              'citations': L['cit'], 'geologic_classes': 'Extrusive', 'lithologies': L['liths'],
              'lat_s': allsub.lat.min(), 'lat_n': allsub.lat.max(), 'lon_w': allsub.lon.min(),
              'lon_e': allsub.lon.max(), 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
              'description': ALL_SITES_DESC[L['location']]}
        r0.update(GEOG)
        loc_rows.append(r0)
    p, d = pole_of(sub), dir_of(sub)
    poles[L['location']] = (p, d, sub)
    age, lo, hi = L['age']
    r = {'location': L['location'], 'location_type': 'Region', 'result_name': L['rname'],
         'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(sub.site),
         'method_codes': L['mc'], 'citations': L['cit'], 'geologic_classes': 'Extrusive',
         'lithologies': L['liths'],
         'lat_s': sub.lat.min(), 'lat_n': sub.lat.max(), 'lon_w': sub.lon.min(),
         'lon_e': sub.lon.max(), 'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
         'dir_tilt_correction': 100, 'dir_dec': round(d['dec'], 1),
         'dir_inc': round(d['inc'], 1), 'dir_alpha95': round(d['alpha95'], 1),
         'dir_k': round(d['k'], 1), 'dir_n_sites': int(d['n']), 'pole_comp_name': CHRM,
         'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
         'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
         'pole_n_sites': int(p['n']), 'pole_reversed_perc': 0, 'description': L['desc']}
    r.update(GEOG)
    loc_rows.append(r)

# Agate Point and Puff Island section locations (no pole here; see docstring)
for loc, age, desc in [
        (AGATE, AGE_AP,
         'Stratigraphic section of reversed-polarity basalt and rhyolite flows of the Osler '
         'Volcanic Group at Agate Point, northern Lake Superior, Ontario, including the rhyolite '
         'flow AP71 dated by CA-ID-TIMS. The five basalt flows enter the upper '
         'reversed-polarity Osler Volcanic Group pole of Swanson-Hysell et al. (2019, Table 3), '
         'which is given with the other sites of that pole in the MagIC contribution of '
         'Swanson-Hysell et al. (2014). The age is that of rhyolite flow AP71.'),
        (PUFF, AGE_PUF,
         'Two normal-polarity basalt flows above the Puff Island angular unconformity of the '
         'Osler Volcanic Group (Halls, 1974), northern Lake Superior, Ontario. They enter the '
         'normal-polarity Osler Volcanic Group pole of Swanson-Hysell et al. (2019, Table 3), '
         'which is given with the other sites of that pole in the MagIC contribution of '
         'Swanson-Hysell et al. (2014). The flows are not directly dated; the age bracket is '
         'that assigned to the pole by Swanson-Hysell et al. (2019).')]:
    sub = built[built.location == loc]
    loc_rows.append(dict(location=loc, location_type='Stratigraphic Section',
                         sites=':'.join(dict.fromkeys(sub.site)), method_codes=MC_SH19,
                         citations=CIT_SH, geologic_classes='Extrusive', lithologies='Basalt',
                         lat_s=sub.lat.min(), lat_n=sub.lat.max(), lon_w=sub.lon.min(),
                         lon_e=sub.lon.max(), age_low=age[1], age_high=age[2],
                         age_unit='Ma', description=desc, **GEOG_ON))
locs = pd.DataFrame(loc_rows)
for c in ['dir_tilt_correction', 'dir_n_sites', 'pole_n_sites', 'pole_reversed_perc']:
    locs[c] = locs[c].astype('Int64')
cf_loc = prev_locs[prev_locs.location == COPPER].copy()
assert len(cf_loc) == 1
for k, v in dict(continent_ocean='North America', country='United States of America',
                 state_province='Wisconsin', terranes='Laurentia').items():
    assert k not in cf_loc or cf_loc[k].iloc[0] == ''
    cf_loc[k] = v
LOC_COLS = ['location', 'location_type', 'result_name', 'result_type', 'result_quality',
            'sites', 'method_codes', 'citations', 'geologic_classes', 'lithologies',
            'continent_ocean', 'country', 'state_province', 'terranes', 'lat_s', 'lat_n',
            'lon_w', 'lon_e', 'age', 'age_sigma', 'age_low', 'age_high', 'age_unit',
            'dir_tilt_correction', 'dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k', 'dir_n_sites',
            'pole_comp_name', 'pole_lat', 'pole_lon', 'pole_alpha95', 'pole_k', 'pole_n_sites',
            'pole_reversed_perc', 'description']
locs = pd.concat([fmt(locs), cf_loc], ignore_index=True).reindex(columns=LOC_COLS).fillna('')

# ---- ages table: measured dates only ---------------------------------------------------
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic', timescale_period='Stenian')
TIMS = ('(2 sigma; analytical / including tracer calibration / including decay-constant '
        'uncertainty)')
AGE_ROWS = [
    (SW, 1096.75, 0.14, 'GM-UPB', CIT_SH,
     'CA-ID-TIMS weighted mean 206Pb/238U zircon date, 40th Avenue icelandite (sample '
     'NSVG-40I; 46.8204 N, 92.0413 W), a red porphyritic icelandite lava flow within the '
     'Lakeside lavas, below the upper southwest sequence flows with paleomagnetic data: '
     f'1096.75 +/- 0.28/0.53/1.3 Ma {TIMS}, n = 7, MSWD = 1.7. age_sigma is half the '
     '2-sigma analytical uncertainty.'),
    (SW, 1098.4, 0.95, 'GM-PBPB', CIT_DG,
     '207Pb/206Pb zircon date, 40th Avenue East icelandite (sample DD88-4), 1098.4 +/- '
     '1.9 Ma (95% confidence), about 1600 m above the base of the southwest limb; '
     'superseded by the 206Pb/238U date of Swanson-Hysell et al. (2019). age_sigma is half '
     'the 95% uncertainty.'),
    (SW, 1096.18, 0.16, 'GM-UPB', CIT_SH,
     'CA-ID-TIMS weighted mean 206Pb/238U zircon date, grayish-pink weakly porphyritic '
     'icelandite within the Two Harbors basalts (sample NSVG-TH1; 47.0703 N, 91.6039 W), '
     f'upper southwest sequence: 1096.18 +/- 0.32/0.54/1.3 Ma {TIMS}, n = 4, MSWD = '
     '0.83. age_sigma is half the 2-sigma analytical uncertainty.'),
    (SW, 1093.94, 0.14, 'GM-UPB', CIT_SH,
     'CA-ID-TIMS weighted mean 206Pb/238U zircon date, Palisade rhyolite (samples NSVG-PR1 '
     'and NSVG-PR2; 47.3445 N, 91.1894 W), a ca. 100 m thick rheoignimbrite near the top '
     'of the southwest sequence, above the flows with paleomagnetic data: 1093.94 +/- '
     f'0.28/0.52/1.3 Ma {TIMS}, n = 7, MSWD = 2.6. age_sigma is half the 2-sigma '
     'analytical uncertainty.'),
    (SW, 1094.2, 0.1, 'GM-UPB', CIT_SCH,
     'ID-TIMS weighted mean 206Pb/238U zircon date (air-abraded and chemically abraded '
     'zircon), Palisade rhyolite (sample MS99-30; 47.346 N, 91.188 W): 1094.2 +/- '
     f'0.2/0.4/1.5 Ma {TIMS}, n = 19, MSWD = 0.7, as compiled in Swanson-Hysell et al. '
     '(2019) Table 1. age_sigma is half the 2-sigma analytical uncertainty.'),
    (SW, 1096.6, 0.85, 'GM-PBPB', CIT_DG,
     '207Pb/206Pb zircon date, Palisade rhyolite (sample DD88-6), 1096.6 +/- 1.7 Ma (95% '
     'confidence), about 8300 m above the base of the southwest limb; superseded by the '
     '206Pb/238U dates of Schoene et al. (2006) and Swanson-Hysell et al. (2019). age_sigma '
     'is half the 95% uncertainty.'),
    (NE, 1093.52, 0.215, 'GM-UPB', CIT_SH,
     'CA-ID-TIMS weighted mean 206Pb/238U zircon date, red-pink quartz-feldspar porphyritic '
     'Grand Marais rhyolite at the top of the Grand Marais felsites (sample NSVG-GMR1; '
     '47.7494 N, 90.3515 W), the stratigraphically highest thick rhyolite in the northeast '
     'limb, near the top of the part of the upper northeast sequence with paleomagnetic '
     f'data: 1093.52 +/- 0.43/0.57/1.3 Ma {TIMS}, n = 6, MSWD = 1.0. age_sigma is half the '
     '2-sigma analytical uncertainty.'),
    (NE, 1097.7, 0.85, 'GM-PBPB', CIT_DG,
     "207Pb/206Pb zircon date, Devil's Kettle rhyolite (sample MI-25), 1097.7 +/- 1.7 Ma "
     "(95% confidence); the upper northeast sequence flows with paleomagnetic data are "
     "stratigraphically above this unit. age_sigma is half the 95% uncertainty."),
    (AGATE, 1105.15, 0.165, 'GM-UPB', CIT_SH,
     'CA-ID-TIMS weighted mean 206Pb/238U zircon date, quartz-feldspar phyric rhyolite flow '
     'AP71 at Agate Point near the top of the reversed-polarity Osler Volcanic Group '
     f'(48.6072 N, 88.1987 W): 1105.15 +/- 0.33/0.56/1.3 Ma {TIMS}, n = 9, MSWD = 1.4. '
     'age_sigma is half the 2-sigma analytical uncertainty.'),
    (COPPER, 1098.24, 0.225, 'GM-UPB', CIT_SH,
     'CA-ID-TIMS weighted mean 206Pb/238U zircon date, Sheep Farm Rhyolite of the Kallander '
     'Creek Volcanics (sample CF1; 46.3755 N, 90.6372 W): 1098.24 +/- 0.45/0.63/1.3 Ma '
     f'{TIMS}, n = 4, MSWD = 1.3. age_sigma is half the 2-sigma analytical uncertainty.'),
]
ages = pd.DataFrame([{'location': loc, 'age': a, 'age_sigma': s, 'age_unit': 'Ma',
                      'method_codes': mc, 'citations': cit, **TS, 'description': desc}
                     for loc, a, s, mc, cit, desc in AGE_ROWS])
ages = fmt(ages)

# ---- pass-through tables with the edits MagIC's current validation requires -----------
spec_marker, spec_body = blocks['specimens']
spec_body = set_blank(spec_body, 'specimen', {'GB8-3a', 'GB10-7a'}, 'method_codes', 'LP-DIR-T')
spec_body = set_blank(spec_body, 'specimen', {'GB8-3a'}, 'citations', 'This study')


# ---- write ---------------------------------------------------------------------------
def table_text(df, kind):
    return f'tab delimited\t{kind}\n' + df.to_csv(sep='\t', index=False)


txt = {'locations': table_text(locs, 'locations'), 'sites': table_text(sites, 'sites'),
       'ages': table_text(ages, 'ages')}
for kind, t in txt.items():
    with open(os.path.join(OUT, f'{kind}.txt'), 'w', encoding='utf-8') as f:
        f.write(t)
parts = [txt['locations'], txt['sites'],
         blocks['samples'][0] + '\n' + blocks['samples'][1],
         spec_marker + '\n' + spec_body,
         blocks['measurements'][0] + '\n' + blocks['measurements'][1],
         txt['ages']]
stamp = date.today().strftime('%d.%b.%Y')
upload = os.path.join(OUT, f'Swanson-Hysell2019_Midcontinent_Rift_volcanics_{stamp}.txt')
with open(upload, 'w', encoding='utf-8') as f:
    for i, p in enumerate(parts):
        if i:
            f.write(SEP + '\n')
        f.write(p if p.endswith('\n') else p + '\n')
out_blocks = read_blocks(upload)
for kind in ['samples', 'measurements']:
    assert out_blocks[kind][1].rstrip('\n') == blocks[kind][1].rstrip('\n'), kind
print(f'-I- wrote {upload}: {len(locs)} locations, {len(sites)} site rows, {len(ages)} ages')

for loc, (p, d, sub) in poles.items():
    print(f'  {loc:52s} B {int(p["n"]):3d} N {int(sub.dir_n_samples.sum()):3d} pole '
          f'{p["inc"]:.1f}/{p["dec"]:.1f} A95 {p["alpha95"]:.1f} K {p["k"]:.1f} | dir '
          f'{d["dec"]:.1f}/{d["inc"]:.1f} a95 {d["alpha95"]:.1f} k {d["k"]:.1f}')
for loc, exp in EXPECT.items():
    p, d, sub = poles[loc]
    got = (round(p['inc'], 1), round(p['dec'], 1), round(p['alpha95'], 1), int(p['n']),
           int(sub.dir_n_samples.sum()) if exp[4] is not None else None)
    assert got == exp, (loc, got)
print('-I- poles match the compilation and Swanson-Hysell et al. (2019) Table 3')

from validate_magic_contribution import validate_upload_file  # noqa: E402
if not validate_upload_file(upload, tables=['locations', 'sites', 'ages'], server=True):
    raise SystemExit('MagIC validation failed')
