"""Build the MagIC contribution for the Gardar dyke swarms of Piper & Stearn (1977).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data. The compilation
combines the West Gardar lamprophyre dykes, dolerite dykes and Kungnat ring dyke of this paper
with the early (BD1) dykes of Piper (1995) in a single West Gardar Dykes pole; that pole and its
site data, including copies of the West Gardar sites below, are in the Piper (1995) contribution
built in data/1275_West_Gardar_dykes/contribution_build/build_piper1995.py. The poles of this
contribution are the paper's units.

Piper, J. D. A., & Stearn, J. E. F. (1977). Palaeomagnetism of the dyke swarms of the Gardar
Igneous Province, south Greenland. Physics of the Earth and Planetary Interiors 14, 345-358.
doi:10.1016/0031-9201(77)90167-4

Dates: Patchett, P. J., Bylund, G., & Upton, B. G. J. (1978). Palaeomagnetism and the Grenville
orogeny: new Rb-Sr ages from dolerites in Canada and Greenland. Earth and Planetary Science
Letters 40, 349-364. doi:10.1016/0012-821X(78)90159-0 (Table 2: the Rb-Sr biotite ages that
Piper & Stearn cite as Patchett & Upton, in press, recalculated with lambda 1.42e-11 /yr).
Upton et al. (2003), Lithos 68, 43-65, doi:10.1016/S0024-4937(03)00030-6, and Upton (2013),
GEUS Bulletin 29, doi:10.34194/geusb.v29.4692 (Table 1: U-Pb dates). Uncertainties are 2 sigma;
age_sigma is 1 sigma.

Sources and checks
------------------
- Table I (p. 348; western region, Arsuk-Ivigtut area) and Table II (pp. 353-354; Tugtutoq)
  were transcribed from the page images, with all sites, including those excluded by the
  authors. The site means of each group reproduce the published group means to 0.25 deg
  (asserted below).
- Printed values that are internally inconsistent are stored as printed (none enters a pole
  differently): lamprophyre site 25 (N 5, R 5.00, k 107, alpha95 2.3); excluded dolerite site
  44 (N 3, k 65, alpha95 14.4); Tugtutoq dyke 7 (N 3, R 2.91, k 11, alpha95 39.9). Table I site
  48 cleaning field is read as 200 Oe. Table II site 65 is not flagged in the table, but the
  BD0 group mean uses two sites and the text (p. 355) excludes dyke 65.
- The paper gives one coordinate per region (Table I 61.2N 311.7E; Table II 60.8N 313.7E) and
  shows the sites on maps; sites carry the regional coordinate and the VGPs are calculated
  from it, as the authors did.

Structure and interpretation
----------------------------
- Five locations, one per result of the paper (GPMDB 2104-2108): West Gardar lamprophyre dykes,
  West Gardar dolerite dykes, Kungnat ring dyke, Tugtutoq NE-SW dykes and Tugtutoq BD0 dykes.
- Poles are Fisher means of the in-situ site VGPs, in present-day Greenland coordinates. The
  accepted sites of each unit are of one polarity; the West Gardar VGPs form one cluster that
  straddles the equator, so no polarity unification is applied.
- Site names are W<n> (Table I) and E<n> (Table II), because both tables number their sites
  from 1; the paper's number is in site_alternatives.
- Table I site means are of all samples after blanket AF cleaning at a field chosen from pilot
  samples (DE-BLANKET); Table II site means average sample directions over the most stable
  range of AF demagnetization. Thermal treatment was used only on residual moments of pilot
  samples.
- Each location with sites in no pole has a row listing all its sites (no result) before its
  pole row.
- dir_nrm_origin: 'p' on the accepted sites (characteristic remanence used for each unit's
  pole); 's' on Tugtutoq dyke 65, which the authors suggest may have been remagnetized by a
  NE-SW dyke (tentative); empty on the sites the authors exclude as intermediate field
  directions or with two samples only.
- Ages: all rows carry rock-age brackets only (lamprophyre and dolerite dykes 1270-1284 Ma,
  the age adopted for the West Gardar Dykes pole: younger than the dated BD0 dykes and cut by
  the Kungnat complex; Kungnat ring dyke 1273-1277 Ma, its U-Pb date). The
  location descriptions give the cross-cutting relations and the dates. The ages table holds
  the measured dates on these units and on the BD0 dyke generation.
"""
import os
import sys
from datetime import date
import numpy as np
import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, '..', '..'))
REPO = os.path.dirname(DATA)
OUT_DOL = os.path.join(DATA, '1275_West_Gardar_dolerite')
OUT_LAM = os.path.join(DATA, '1275_West_Gardar_lamprophyre')
OUT_KUN = os.path.join(DATA, '1275_Kungnat')

DOI = '10.1016/0031-9201(77)90167-4'             # Piper & Stearn 1977, PEPI 14
DOI_PATCHETT = '10.1016/0012-821X(78)90159-0'    # Patchett, Bylund & Upton 1978, EPSL 40
DOI_UPTON03 = '10.1016/S0024-4937(03)00030-6'    # Upton et al. 2003, Lithos 68
DOI_UPTON13 = '10.34194/geusb.v29.4692'          # Upton 2013, GEUS Bull. 29
DOI_FINCH = '10.1029/2026GC013255'               # Finch et al. 2026, G-cubed 27
DOI_BARTELS = '10.1080/11035897.2015.1125386'   # Bartels et al. 2016, GFF 138

W_LAT, W_LON = 61.2, 311.7                       # Table I heading
E_LAT, E_LON = 60.8, 313.7                       # Table II heading

LAM = 'West Gardar Lamprophyre Dykes'
DOL = 'West Gardar Dolerite Dykes'
KUN = 'Kungnat Ring Dyke'
NES = 'Tugtutoq NE-SW Dykes'
BD0 = 'Tugtutoq BD0 Dykes'

# ---------------------------------------------------------------------------
# Table I (p. 348): paper site, excluded (*), N, cleaning field (Oe), I, D, R, k, a95
# NOTE the column order of Table I is I before D.
TABLE1 = {
    LAM: [
        (2, True, 2, '250', 41.8, 279.5, 1.97, None, None),
        (8, False, 6, '250', -0.1, 279.4, 5.95, 94, 7.0),
        (12, True, 6, '150', 16.2, 71.1, 5.68, 15, 17.6),
        (13, True, 6, '200-250', 51.2, 293.5, 5.92, 64, 8.5),
        (15, True, 6, '400', 48.9, 291.7, 5.91, 53, 9.3),
        (16, False, 6, '150', 17.3, 283.7, 5.88, 42, 10.4),
        (17, True, 6, '150', 75.5, 21.1, 5.83, 29, 12.6),
        (19, False, 6, '150', 1.7, 284.8, 5.97, 147, 5.6),
        (23, False, 6, '200', -23.1, 286.8, 5.98, 203, 4.7),
        (25, False, 5, '150-200', -24.5, 288.8, 5.00, 107, 2.3),
        (26, False, 6, '150', -21.4, 287.0, 5.99, 895, 2.2),
        (29, False, 6, '300', -7.2, 288.9, 5.88, 40, 10.7),
        (31, False, 6, '200', -22.7, 286.7, 5.95, 103, 6.7),
        (41, False, 4, '250-500', 3.2, 278.3, 3.97, 90, 9.4),
    ],
    DOL: [
        (1, False, 6, '250', 32.3, 274.8, 5.87, 38, 11.0),
        (3, False, 6, '150', -7.4, 303.0, 5.89, 44, 10.2),
        (4, False, 6, '200', -33.2, 288.9, 5.94, 78, 7.6),
        (5, True, 6, '150', -33.5, 79.9, 5.97, 159, 5.3),
        (6, False, 6, '200', -39.2, 292.5, 5.92, 64, 8.5),
        (7, False, 6, '200', 21.6, 300.8, 5.88, 43, 10.4),
        (9, False, 6, '200-250', -21.1, 316.4, 5.95, 105, 6.6),
        (10, False, 6, '150-200', 41.2, 290.0, 5.91, 55, 9.1),
        (11, False, 5, '150', 11.7, 299.2, 4.98, 247, 4.9),
        (14, True, 5, '200', 20.7, 74.4, 4.93, 58, 10.1),
        (18, False, 6, '300', 11.9, 281.5, 5.98, 241, 4.3),
        (20, True, 6, '100', 66.1, 277.4, 5.93, 75, 7.8),
        (21, True, 5, '150', 66.8, 323.4, 4.97, 119, 7.0),
        (22, False, 5, '150-200', 11.8, 292.7, 4.97, 146, 6.4),
        (24, False, 6, '100', -26.1, 287.3, 5.99, 892, 2.2),
        (27, False, 5, '200', -19.4, 290.7, 4.98, 184, 5.7),
        (28, False, 6, '300', -28.4, 288.2, 5.99, 588, 2.8),
        (30, False, 6, '300', -16.6, 296.8, 5.99, 530, 2.9),
        (32, False, 6, '400', -28.7, 300.4, 5.97, 175, 5.1),
        (37, False, 8, '300', 1.1, 305.3, 7.66, 21, 12.5),
        (38, False, 5, '300-350', -1.6, 296.1, 4.91, 44, 11.7),
        (39, False, 6, '300', 21.1, 285.6, 6.00, 2144, 1.5),
        (40, False, 5, '250', 14.2, 281.6, 4.99, 561, 3.2),
        (42, False, 6, '200-300', -7.3, 288.4, 5.89, 46, 10.0),
        (43, False, 6, '300', 28.0, 296.1, 5.99, 380, 3.4),
        (44, True, 3, '50-100', 30.8, 236.6, 2.97, 65, 14.4),
        (45, False, 5, '200', -13.6, 275.8, 5.00, 1029, 2.4),
        (46, False, 5, '250-300', -30.5, 283.9, 4.99, 359, 4.0),
        (47, True, 6, '300', 86.2, 314.8, 5.99, 347, 3.6),
        (48, False, 5, '200', 4.5, 278.2, 4.87, 32, 13.8),
    ],
    KUN: [
        (33, False, 5, '400', -13.3, 290.4, 4.99, 729, 2.8),
        (34, False, 5, '200-250', -19.7, 295.3, 4.86, 28, 14.8),
        (35, False, 3, '300-350', -15.1, 292.5, 2.97, 65, 15.4),
        (36, False, 5, '200-250', -13.6, 289.8, 4.97, 154, 6.2),
    ],
}
# Table I group means (p. 349): N, I, D, R, k, a95, pole lat, pole lon, dp, dm
TABLE1_MEANS = {LAM: (9, -8.6, 284.8, 8.71, 28, 10.0, 3.2, 206.4, 5.1, 10.1),
                DOL: (24, -3.3, 291.5, 21.88, 11, 9.4, 8.7, 201.7, 4.7, 9.4),
                KUN: (4, -15.4, 292.0, 3.99, 455, 4.3, 3.4, 198.7, 2.3, 4.4)}

# Table II (pp. 353-354): paper site, dyke type, excluded (*1), N, D, I, R, k, a95
# NOTE the column order of Table II is D before I.
TABLE2 = {
    NES: [
        (1, 'ABD', False, 5, 302.8, 41.7, 4.89, 37, 12.7),
        (2, 'FPD', False, 6, 315.4, 40.5, 5.66, 15, 18.0),
        (3, 'ABD', False, 4, 307.6, 50.1, 3.95, 59, 12.1),
        (4, 'TRD', False, 6, 308.8, 21.2, 5.18, 6, 29.6),
        (5, 'TRD', False, 5, 270.4, 72.7, 4.79, 19, 18.0),
        (6, 'TRD', True, 2, 159.3, 65.4, 1.98, None, None),
        (7, 'TRD', False, 3, 309.1, 51.8, 2.91, 11, 39.9),
        (8, 'TRD', True, 5, 100.5, 64.9, 4.81, 21, 16.9),
        (9, 'ABDX', False, 5, 297.7, 60.6, 4.94, 62, 9.8),
        (10, 'BFD', False, 6, 298.9, 56.5, 5.91, 53, 9.3),
        (11, 'ABD', False, 6, 272.8, 45.9, 5.74, 19, 15.7),
        (12, 'ABD', False, 4, 271.4, 39.9, 3.92, 39, 14.8),
        (13, 'ABD', False, 5, 266.6, 43.3, 4.85, 26, 15.1),
        (14, 'ABD', False, 6, 274.3, 38.8, 5.67, 15, 17.7),
        (15, 'ABD', False, 6, 272.7, 45.6, 5.98, 244, 4.3),
        (16, 'ABD', False, 6, 275.6, 39.7, 5.97, 197, 4.8),
        (17, 'ABD', False, 5, 290.4, 48.8, 4.91, 44, 11.6),
        (18, 'ABD', False, 7, 286.9, 50.9, 6.85, 41, 9.5),
        (19, 'TRD', False, 6, 283.7, 35.7, 5.98, 254, 4.2),
        (20, 'ABD', False, 6, 306.8, 30.9, 5.95, 94, 6.9),
        (21, 'ABD', True, 5, 160.0, 72.2, 4.65, 12, 23.5),
        (22, 'ABD', True, 6, 45.3, 44.2, 5.82, 27, 13.1),
        (23, 'ABD', False, 5, 266.2, 39.6, 4.65, 11, 23.8),
        (24, 'ABD', False, 6, 278.1, 19.2, 5.82, 28, 12.9),
        (25, 'BFD', False, 6, 331.8, 59.7, 5.99, 407, 3.3),
        (26, 'BFD', True, 5, 83.4, 4.3, 4.95, 86, 8.3),
        (27, 'FPD', True, 6, 30.3, 42.8, 5.95, 107, 6.5),
        (28, 'TRD', True, 6, 69.5, 34.1, 5.96, 128, 5.9),
        (29, 'ABD', False, 6, 289.2, 48.8, 5.84, 31, 12.2),
        (30, 'BFD', False, 6, 309.3, 63.1, 5.96, 121, 6.1),
        (31, 'ABD', False, 6, 282.9, 47.8, 5.94, 87, 7.2),
        (32, 'TRD', True, 6, 71.5, 49.6, 5.74, 19, 15.7),
        (33, 'FPD', False, 6, 311.0, 60.2, 5.77, 21, 14.8),
        (34, 'BFD', False, 5, 317.0, 46.6, 4.84, 25, 15.5),
        (35, 'BFD', False, 6, 301.7, 47.0, 5.57, 12, 20.5),
        (36, 'BFD', False, 4, 284.6, 40.9, 3.98, 124, 8.3),
        (37, 'ABD', True, 5, 70.8, 51.0, 3.95, 4, 45.4),
        (38, 'ABD', True, 5, 63.3, 13.8, 4.80, 20, 17.6),
        (39, 'FPD', False, 6, 290.1, 33.5, 5.72, 18, 16.2),
        (40, 'ABD', False, 6, 277.5, 33.6, 5.94, 90, 7.1),
        (41, 'BFD', False, 7, 287.8, 33.7, 6.81, 32, 10.2),
        (42, 'FPD', False, 6, 299.2, 71.3, 5.92, 65, 8.4),
        (43, 'ABD', False, 6, 319.8, 58.1, 5.84, 31, 12.2),
        (44, 'ABD', False, 7, 273.4, 71.5, 6.86, 43, 9.3),
        (45, 'ABD', False, 6, 281.2, 62.5, 5.94, 80, 7.6),
        (46, 'ABD', True, 6, 87.2, -3.0, 5.69, 16, 17.1),
        (47, 'TRD', True, 5, 85.1, -9.2, 4.67, 12, 23.0),
        (48, 'ABD', False, 6, 294.0, 64.3, 5.93, 69, 8.1),
        (49, 'ABD', False, 5, 271.8, 42.6, 4.99, 799, 2.7),
        (50, 'ABD', False, 6, 287.9, 51.3, 5.94, 84, 7.3),
        (51, 'ABD', False, 6, 279.1, 46.2, 5.90, 49, 9.7),
        (52, 'ABD', False, 5, 287.7, 45.2, 4.96, 112, 7.3),
        (53, 'ABDX', True, 5, 80.6, 4.8, 4.88, 34, 13.4),
        (54, 'ABD', False, 6, 295.3, 41.9, 5.48, 10, 22.7),
        (55, 'ABD', False, 5, 278.4, 52.9, 4.96, 99, 7.7),
        (56, 'BFD', True, 6, 97.8, -9.2, 5.52, 10, 21.7),
        (57, 'ABD', False, 5, 285.0, 69.8, 4.96, 101, 7.6),
        (58, 'ABD', False, 6, 273.6, 80.7, 5.84, 31, 12.2),
        (59, 'ABD', True, 4, 84.3, 67.5, 3.95, 66, 11.4),
        (60, 'ABD', False, 5, 287.1, 45.4, 4.84, 25, 15.5),
        (61, 'FPD', False, 6, 266.8, 53.0, 5.81, 26, 13.4),
        (62, 'ABD', False, 6, 345.2, 78.3, 5.97, 156, 5.4),
    ],
    BD0: [
        (63, 'ABD', False, 8, 269.5, 22.8, 7.93, 107, 5.4),
        (64, 'ABD', False, 6, 274.9, 19.0, 5.82, 28, 12.8),
        (65, 'ABD', True, 4, 262.8, 69.4, 3.86, 22, 20.2),
    ],
}
# Table II group means (p. 354): N sites, D, I, R, k, a95, pole lat, pole lon, dp, dm
TABLE2_MEANS = {NES: (47, 289.6, 50.6, 44.98, 22, 4.5, 36.4, 223.9, 4.1, 6.1),
                BD0: (2, 272.2, 20.9, 1.99, 329, 13.8, 10.5, 227.1, 7.6, 14.5)}

DYKE_TYPE = {  # Table II footnote
    'ABD': ('aphyric basalt, trachybasalt or dolerite dyke', 'Basalt:Trachybasalt:Diabase'),
    'ABDX': ('xenocryst-bearing aphyric basalt, trachybasalt or dolerite dyke',
             'Basalt:Trachybasalt:Diabase'),
    'FPD': ('feldspar-phyric dyke', 'Porphyritic Basalt'),
    'BFD': ("'big-feldspar' dyke carrying plagioclase (and sometimes anorthosite) "
            "xenocrysts", 'Porphyritic Basalt'),
    'TRD': ('trachyte dyke', 'Trachyte'),
}

# ---------------------------------------------------------------------------
# ages of each location (site and location rows)
AGES = {  # nominal, low, high
    LAM: (None, 1270, 1284),   # West Gardar Dykes pole bracket (notebook 1275_West_Gardar_dykes)
    DOL: (None, 1270, 1284),
    KUN: (None, 1273, 1277),   # U-Pb 1275.2 +/- 1.8 Ma (2 sigma) on the ring dyke
    NES: (None, 1155, 1167),   # younger than YGDC (1165.7 +/- 1.2), older than TCC (1156 +/- 1.1)
    BD0: (None, 1277, 1287),   # span of the three BD0 U-Pb baddeleyite dates (2 sigma)
}
AGE_CIT = {LAM: f'{DOI_PATCHETT}:{DOI_FINCH}', DOL: f'{DOI_PATCHETT}:{DOI_FINCH}:{DOI_BARTELS}',
           KUN: f'{DOI_UPTON03}:{DOI_FINCH}',
           NES: DOI_UPTON13, BD0: DOI_UPTON13}

UNIT_INFO = {
    LAM: dict(gclass='Intrusive', gtype='Volcanic Dike', lith='Lamprophyre',
              what='lamprophyre dyke'),
    DOL: dict(gclass='Intrusive', gtype='Volcanic Dike', lith='Diabase',
              what='dolerite dyke'),
    KUN: dict(gclass='Intrusive', gtype='Volcanic Dike', lith='Gabbro',
              what='locality across the c. 100 m wide syeno-gabbro ring dyke of the Kungnat complex'),
}

EXCL_W = ("Excluded from the group mean by the authors: sample directions moved to "
          "directions remote from the main group, interpreted as intermediate directions "
          "of the palaeofield.")
EXCL_W_UNSTABLE = "Excluded from the group mean by the authors: two samples only."
EXCL_E = ("Excluded from the group mean by the authors: direction 30 degrees or more from "
          "the main group, interpreted as an intermediate (transitional) direction of the "
          "palaeofield.")


def vgp(dec, inc, a95, lat, lon):
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95 if a95 else 0.0, lat, lon)
    if a95 is None:
        dp = dm = None
    return (round(plat, 1), round(plon % 360, 1),
            None if dp is None else round(dp, 1), None if dm is None else round(dm, 1))


def table1_rows():
    rows = []
    for loc, recs in TABLE1.items():
        u = UNIT_INFO[loc]
        age, lo, hi = AGES[loc]
        for n, excl, N, field, inc, dec, R, k, a95 in recs:
            plat, plon, dp, dm = vgp(dec, inc, a95, W_LAT, W_LON)
            oe = field.split('-')
            mt = '-'.join(str(int(x) / 10).rstrip('0').rstrip('.') for x in oe)
            if loc == KUN:
                desc = f'Kungnat ring dyke, sampling {u["what"]} (paper site {n}).'
            else:
                desc = f'West Gardar {u["what"]} of the Arsuk-Ivigtut area (paper site {n}).'
            desc += (f' Site mean of all samples after blanket AF cleaning at {field} Oe '
                     f'({mt} mT), the field chosen from pilot-sample behaviour.')
            desc += (' Site coordinates are the single study-area coordinate of the paper '
                     '(site positions only on its Fig. 1); VGP computed from it.')
            if excl:
                desc += ' ' + (EXCL_W_UNSTABLE if N == 2 else EXCL_W)
            rows.append({
                'site': f'W{n}', 'site_alternatives': str(n), 'location': loc,
                'result_type': 'i', 'result_quality': 'b' if excl else 'g',
                'dir_nrm_origin': '' if excl else 'p',
                'method_codes': 'LP-DIR-AF:DE-BLANKET:DE-FM',
                'citations': f'{DOI}:{AGE_CIT[loc]}',
                'geologic_classes': u['gclass'], 'geologic_types': u['gtype'],
                'lithologies': u['lith'],
                'lat': W_LAT, 'lon': W_LON,
                'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
                'dir_tilt_correction': 0, 'dir_dec': dec, 'dir_inc': inc,
                'dir_alpha95': a95, 'dir_k': None if k is None else float(k), 'dir_r': R,
                'dir_n_samples': N,
                'vgp_lat': plat, 'vgp_lon': plon, 'vgp_dp': dp, 'vgp_dm': dm,
                'description': desc})
    return rows


def table2_rows():
    rows = []
    for loc, recs in TABLE2.items():
        age, lo, hi = AGES[loc]
        for n, dtype, excl, N, dec, inc, R, k, a95 in recs:
            plat, plon, dp, dm = vgp(dec, inc, a95, E_LAT, E_LON)
            text, lith = DYKE_TYPE[dtype]
            swarm = 'NE-SW-trending' if loc == NES else 'WNW-ESE-trending (BD0)'
            desc = (f'{swarm} {text} on Tugtutoq (paper site {n}, type {dtype}). Site mean '
                    'of sample directions averaged over the most stable range of AF '
                    'demagnetization.')
            if n == 10:
                desc += ' Dyke 10 cuts dyke 11.'
            desc += (' Site coordinates are the single study-area coordinate of the paper '
                     '(site positions only on its Fig. 5); VGP computed from it.')
            if excl and loc == NES:
                desc += ' ' + EXCL_E
            if excl and loc == BD0:
                desc += (' Excluded from the group mean by the authors: direction remote '
                         'from dykes 63 and 64 and similar to the NE-SW dykes, suggesting it '
                         'may have been remagnetised by a member of that swarm.')
            rows.append({
                'site': f'E{n}', 'site_alternatives': str(n), 'location': loc,
                'result_type': 'i', 'result_quality': 'b' if excl else 'g',
                'dir_nrm_origin': ('s' if loc == BD0 else '') if excl else 'p',
                'method_codes': 'LP-DIR-AF:DE-FM',
                'citations': f'{DOI}:{AGE_CIT[loc]}',
                'geologic_classes': 'Intrusive', 'geologic_types': 'Volcanic Dike',
                'lithologies': lith,
                'lat': E_LAT, 'lon': E_LON,
                'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
                'dir_tilt_correction': 0, 'dir_dec': dec, 'dir_inc': inc,
                'dir_alpha95': a95, 'dir_k': None if k is None else float(k), 'dir_r': R,
                'dir_n_samples': N,
                'vgp_lat': plat, 'vgp_lon': plon, 'vgp_dp': dp, 'vgp_dm': dm,
                'description': desc})
    return rows


sites = pd.DataFrame(table1_rows() + table2_rows())

# ---- transcription checks ------------------------------------------------
def fisher(decs, incs):
    return pmag.fisher_mean(ipmag.make_di_block(list(decs), list(incs)))


print('-I- internal consistency (k from R, alpha95 from k and N) flags:')
for _, r in sites.iterrows():
    N, R, k, a95 = r['dir_n_samples'], r['dir_r'], r['dir_k'], r['dir_alpha95']
    if pd.isna(k) or N == R:
        if N == R and not pd.isna(k):
            print(f'     {r["site"]}: R = N = {N} (k from R undefined), printed k {k}')
        continue
    k_R = (N - 1) / (N - R)
    R_k = N - (N - 1) / k                      # resultant implied by the printed k
    a95_k = np.degrees(np.arccos(1 - (N - R_k) / R_k * (20 ** (1 / (N - 1)) - 1)))
    if abs(k_R - k) / k > 0.35 or abs(a95_k - a95) > 1.0:
        print(f'     {r["site"]}: N {N} R {R} k {k} (from R {k_R:.0f}) a95 {a95} (from k {a95_k:.1f})')

for loc, (n, inc, dec, R, k, a95, plat, plon, dp, dm) in TABLE1_MEANS.items():
    g = sites[(sites['location'] == loc) & (sites['result_quality'] == 'g')]
    f = fisher(g['dir_dec'], g['dir_inc'])
    assert len(g) == n, loc
    assert abs(f['dec'] - dec) < 0.25 and abs(f['inc'] - inc) < 0.25, (loc, f)
    print(f'-I- {loc}: Table I mean {dec}/{inc} a95 {a95} k {k}; recomputed '
          f'{f["dec"]:.1f}/{f["inc"]:.1f} a95 {f["alpha95"]:.1f} k {f["k"]:.0f}')
for loc, (n, dec, inc, R, k, a95, plat, plon, dp, dm) in TABLE2_MEANS.items():
    g = sites[(sites['location'] == loc) & (sites['result_quality'] == 'g')]
    f = fisher(g['dir_dec'], g['dir_inc'])
    assert len(g) == n, loc
    assert abs(f['dec'] - dec) < 0.25 and abs(f['inc'] - inc) < 0.25, (loc, f)
    print(f'-I- {loc}: Table II mean {dec}/{inc} a95 {a95} k {k}; recomputed '
          f'{f["dec"]:.1f}/{f["inc"]:.1f} a95 {f["alpha95"]:.1f} k {f["k"]:.0f}')

# ---- locations -----------------------------------------------------------
AGE_TEXT = {
    DOL: ("The age bracket (1270-1284 Ma) is that of the dated dykes of the swarm, not a "
          "date on these dykes. The dykes, which belong to the BD0-BD2 generations of the "
          "Ivigtut region, cut the Gronnedal-Ika complex (U-Pb zircon 1311.3 Ma; Finch et "
          "al., 2026) and are cut by the Kungnat Fjeld complex, whose ring dyke has a U-Pb "
          "baddeleyite date of 1275 +/- 5 Ma (L. Heaman, unpublished, reported by Upton et "
          "al., 2003, and reassessed by Finch et al., 2026). BD0 dykes elsewhere in the "
          "province have unpublished U-Pb baddeleyite dates of ca. 1278-1284 Ma, and dykes "
          "of SE Greenland that correlate geochemically with the BD1-BD2 generations are "
          "dated at 1277-1268 Ma (Bartels et al., 2016). Rb-Sr whole-rock-biotite ages on "
          "dolerite dykes of the area (Patchett et al., 1978; cited by the authors in press "
          "as Patchett & Upton, with an older decay constant) are younger than the "
          "cross-cutting U-Pb date and may record cooling or resetting."),
    LAM: ("The age bracket (1270-1284 Ma) is that of the dated dykes of the region, not a "
          "date on these dykes. The lamprophyres postdate the Gronnedal-Ika complex (U-Pb "
          "zircon 1311.3 Ma; Finch et al., 2026), are cut by some members of the dolerite "
          "dyke swarm and are cut by the Kungnat Fjeld complex, whose ring dyke has a U-Pb "
          "baddeleyite date of 1275 +/- 5 Ma (L. Heaman, unpublished, reported by Upton et "
          "al., 2003, and reassessed by Finch et al., 2026); they may be older than the "
          "bracket. Rb-Sr whole-rock-biotite ages on two Arsuk lamprophyres (Patchett et al., "
          "1978) are younger than that cross-cutting date; Patchett et al. note that these "
          "dykes lie only 5 km from the Kungnat complex and may have been affected by it."),
    KUN: ("The age is the U-Pb baddeleyite date on the gabbro ring dyke (L. Heaman, "
          "unpublished, reported by Upton et al., 2003 and Upton, 2013). A Rb-Sr "
          "whole-rock isochron on the gabbros and syenites of the complex (Blaxland et "
          "al., 1978) is appreciably younger."),
    NES: ("The age is bracketed by U-Pb dates on the Younger giant dyke complex, which "
          "the dykes cut, and on the granite of the Tugtutoq central complex, which "
          "postdates them (unpublished dates of L. Heaman and M. Hamilton reported by "
          "Upton, 2013); the paper itself used Rb-Sr ages with an older decay constant."),
    BD0: ("The age is assigned from U-Pb baddeleyite dates on three BD0 dykes of the "
          "province, one of them on Tugtutoq (L. Heaman, unpublished, reported by Upton "
          "et al., 2003 and Upton, 2013); the dated dykes are not necessarily those "
          "sampled. The paper cites Rb-Sr isochrons with large errors on two of the "
          "sampled dykes."),
}
LOC_TEXT = {
    LAM: ("Paleomagnetic pole for thin, impersistent lamprophyre dykes of the Arsuk-"
          "Ivigtut area NW of Kobberminebugt, western Gardar Province, SW Greenland "
          "(Piper & Stearn, 1977), sampled at fourteen sites. Samples with strong NRMs "
          "change little on AF cleaning, others move from near the present field to "
          "shallow westerly directions; five sites whose samples stabilise at directions "
          "remote from the main group (or with only two samples) are excluded by the "
          "authors and interpreted as intermediate field directions."),
    DOL: ("Paleomagnetic pole for the regional WNW- to WSW-trending dolerite dyke swarm "
          "of the Arsuk-Ivigtut area NW of Kobberminebugt, western Gardar Province, SW "
          "Greenland (Piper & Stearn, 1977). WNW-trending members are cut by E-W- and "
          "WSW-trending members; the authors found no significant difference in their "
          "directions and infer that the stress-field reorientation took place during a "
          "stationary field. Six sites with stable but remote (intermediate) directions "
          "are excluded by the authors."),
    KUN: ("Paleomagnetic pole for the c. 100 m wide syeno-gabbro ring dyke of the "
          "Kungnat Fjeld complex, western Gardar Province, SW Greenland (Piper & Stearn, "
          "1977), sampled at four localities across its width. The ring dyke was "
          "emplaced after late faulting of the syenite complex and is intruded by late "
          "fractionates of the syenite; it cuts the lamprophyre and dolerite dyke "
          "swarms of the area."),
    NES: ("Paleomagnetic pole for the NE-SW-trending dyke swarm (trachytes, "
          "trachydolerites, dolerites, feldspar-phyric and 'big-feldspar' dykes) on the "
          "SE part of the island of Tugtutoq, eastern Gardar Province, South Greenland "
          "(Piper & Stearn, 1977), from 62 dykes sampled in coastal sections. The dykes "
          "postdate the Hviddal and gabbro giant dykes and predate the Tugtutoq central "
          "complex. Fifteen dykes with directions 30 degrees or more from the main group "
          "(mostly ENE declinations) are excluded and interpreted by the authors as "
          "intermediate field directions recorded without a complete reversal."),
    BD0: ("Paleomagnetic pole for two early WNW-ESE-trending dolerite dykes (BD0 dykes) "
          "on Tugtutoq, eastern Gardar Province, South Greenland (Piper & Stearn, 1977). "
          "A third dyke has a direction like the NE-SW dykes and is excluded as possibly "
          "remagnetised. The authors caution that, being based on two sites only, the "
          "difference of this pole from those of the western dyke swarms 'probably has "
          "no meaning'."),
}
COMMON_TEXT = (" The pole is the Fisher mean of the in-situ site virtual geomagnetic poles "
               "of the accepted sites, computed at the study-area coordinate given by the "
               "authors, in present-day Greenland coordinates (not restored to North "
               "America). The single-polarity remanence was isolated by AF "
               "demagnetization; thermal treatment of residual moments of pilot samples "
               "showed no further directional change, and single Curie points "
               "(c. 380-560 C) indicate titanomagnetite carriers. No field tests were "
               "reported. ")
LOC_LITH = {LAM: 'Lamprophyre', DOL: 'Diabase', KUN: 'Gabbro',
            NES: 'Basalt:Trachybasalt:Diabase:Porphyritic Basalt:Trachyte', BD0: 'Diabase'}
LOC_ALT = {LAM: 'West Gardar Lamprophyre Dykes', DOL: 'West Gardar Dolerite Dykes',
           KUN: 'Kungnat Ring Dyke', NES: 'NE-SW Dyke swarms, E.Gardar Province',
           BD0: 'BDO Dykes, E.Gardar Province'}
RESULT_NAME = {LAM: 'West Gardar lamprophyre dykes pole', DOL: 'West Gardar dolerite dykes pole',
               KUN: 'Kungnat ring dyke pole', NES: 'Tugtutoq NE-SW dykes pole',
               BD0: 'Tugtutoq BD0 dykes pole'}

GPMDB = {BD0: 2104, NES: 2105, DOL: 2106, KUN: 2107, LAM: 2108}
ALL_TEXT = {
    LAM: ("All sites of the West Gardar lamprophyre dykes (Piper & Stearn, 1977, Table I). "
          "Sites 2, 12, 13, 15 and 17 are excluded from the pole by the authors: four whose "
          "samples stabilise at directions remote from the main group, interpreted as "
          "intermediate field directions, and one with two samples only."),
    DOL: ("All sites of the West Gardar dolerite dykes (Piper & Stearn, 1977, Table I). Sites "
          "5, 14, 20, 21, 44 and 47, with stable directions remote from the main group, are "
          "excluded from the pole by the authors and interpreted as intermediate field "
          "directions."),
    NES: ("All sites of the NE-SW-trending dykes of Tugtutoq (Piper & Stearn, 1977, Table II). "
          "Fifteen dykes with directions 30 degrees or more from the main group are excluded "
          "from the pole by the authors and interpreted as intermediate field directions."),
    BD0: ("All sites of the BD0 dykes of Tugtutoq (Piper & Stearn, 1977, Table II). Dyke 65, "
          "with a direction like the NE-SW dykes, is excluded from the pole by the authors as "
          "possibly remagnetised."),
}
loc_rows = []
for loc in [LAM, DOL, KUN, NES, BD0]:
    g = sites[(sites['location'] == loc) & (sites['result_quality'] == 'g')]
    west = loc in (LAM, DOL, KUN)
    lat, lon = (W_LAT, W_LON) if west else (E_LAT, E_LON)
    _, lo, hi = AGES[loc]
    if loc in ALL_TEXT:
        allsub = sites[sites['location'] == loc]
        loc_rows.append({
            'location': loc, 'location_alternatives': LOC_ALT[loc] if LOC_ALT[loc] != loc else None,
            'location_type': 'Region', 'sites': ':'.join(allsub['site']),
            'method_codes': ('SO-SUN:SO-MAG:LP-DIR-AF:DE-BLANKET:DE-FM' if west
                             else 'SO-SUN:SO-MAG:LP-DIR-AF:DE-FM'),
            'citations': f'{DOI}:{AGE_CIT[loc]}', 'geologic_classes': 'Intrusive',
            'lithologies': LOC_LITH[loc], 'lat_s': lat, 'lat_n': lat, 'lon_w': lon,
            'lon_e': lon, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
            'continent_ocean': 'Greenland', 'country': 'Greenland', 'terranes': 'Laurentia',
            'description': ALL_TEXT[loc] + ' Age bracket: see the pole row.'})
    p = fisher(g['vgp_lon'], g['vgp_lat'])
    assert p['inc'] > 0
    d = fisher(g['dir_dec'], g['dir_inc'])
    age, lo, hi = AGES[loc]
    west = loc in (LAM, DOL, KUN)
    lat, lon = (W_LAT, W_LON) if west else (E_LAT, E_LON)
    mc = ('SO-SUN:SO-MAG:LP-DIR-AF:DE-BLANKET:DE-FM:DE-VGP' if west
          else 'SO-SUN:SO-MAG:LP-DIR-AF:DE-FM:DE-VGP')
    alt = LOC_ALT[loc] if LOC_ALT[loc] != loc else None
    loc_rows.append({
        'external_database_ids': f'GPMDB[{GPMDB[loc]}]',
        'location': loc, 'location_alternatives': alt, 'location_type': 'Region',
        'result_name': RESULT_NAME[loc], 'result_type': 'a', 'result_quality': 'g',
        'sites': ':'.join(g['site']), 'method_codes': mc,
        'citations': f'{DOI}:{AGE_CIT[loc]}',
        'geologic_classes': 'Intrusive',
        'lithologies': LOC_LITH[loc],
        'lat_s': lat, 'lat_n': lat, 'lon_w': lon, 'lon_e': lon,
        'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
        'dir_tilt_correction': 0,
        'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
        'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
        'dir_n_sites': int(d['n']),
        'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
        'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
        'pole_n_sites': int(p['n']), 'pole_reversed_perc': 0,
        'continent_ocean': 'Greenland', 'country': 'Greenland', 'terranes': 'Laurentia',
        'description': LOC_TEXT[loc] + COMMON_TEXT + AGE_TEXT[loc]})
locs = pd.DataFrame(loc_rows)

# ---- ages table: measured dates only -------------------------------------
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic')
AGE_ROWS = [
    # location, age, sigma(1s), low, high, method, citation, period, description
    (KUN, 1275.2, 0.9, None, None, 'GM-UPB', DOI_UPTON03, 'Ectasian',
     'U-Pb baddeleyite date, gabbro ring dyke, Kungnat, 1275.2 +/- 1.8 Ma (2 sigma; '
     'L. Heaman, unpublished; Upton et al., 2003, Table 1; also Upton, 2013, Table 1)'),
    (KUN, 1219, 8.0, None, None, 'GM-RBSR-I', DOI_UPTON03, 'Ectasian',
     'Rb-Sr whole-rock isochron, gabbros and syenites of the Kungnat complex: 1219 +/- 16 Ma '
     '(2 sigma, lambda 1.42e-11/yr; Blaxland et al., 1978, as tabulated by Upton et al., '
     '2003, Table 2). Piper & Stearn (1977) quote 1245 +/- 17 m.y. (lambda 1.39e-11/yr).'),
]
for gg, a in [('161003 (BD0)', 1250), ('161003 (BD0, duplicate biotite)', 1251),
              ('161002 (BD0)', 1245), ('161001 (BD1)', 1238),
              ('161001 (BD1, duplicate biotite)', 1236)]:
    AGE_ROWS.append((DOL, a, 9.0, None, None, 'GM-RBSR', DOI_PATCHETT, 'Ectasian',
                     f'Rb-Sr whole-rock-biotite age, dolerite dyke GGU {gg}, Ivigtut region, '
                     f'{a} +/- 18 Ma (2 sigma, lambda 1.42e-11/yr; Patchett et al., 1978, '
                     'Table 2). Biotite age; may record cooling rather than emplacement.'))
for gg, a in [('86192', 1249), ('81119', 1228)]:
    AGE_ROWS.append((LAM, a, 14.5, None, None, 'GM-RBSR', DOI_PATCHETT, 'Ectasian',
                     f'Rb-Sr whole-rock-biotite age, lamprophyre dyke GGU {gg}, Arsuk, '
                     f'{a} +/- 29 Ma (2 sigma, lambda 1.42e-11/yr; Patchett et al., 1978, '
                     'Table 2). Biotite age; the authors note possible resetting by the '
                     'nearby Kungnat complex.'))
AGE_ROWS += [
    (BD0, 1279, 0.65, None, None, 'GM-UPB', DOI_UPTON13, 'Ectasian',
     'U-Pb baddeleyite date, BD0 dyke, Tugtutoq, 1279 +/- 1.3 Ma (L. Heaman, '
     'unpublished; Upton, 2013, Table 1; 2 sigma per Upton et al., 2003); not '
     'necessarily one of the sampled dykes.'),
    (BD0, 1280, 1.5, None, None, 'GM-UPB', DOI_UPTON13, 'Ectasian',
     'U-Pb baddeleyite date, BD0 dyke, Kangerluarsuk, 1280 +/- 3 Ma (L. Heaman, '
     'unpublished; Upton, 2013, Table 1; 2 sigma per Upton et al., 2003); correlative '
     'dyke, not sampled.'),
    (BD0, 1284, 1.5, None, None, 'GM-UPB', DOI_UPTON13, 'Ectasian',
     'U-Pb baddeleyite date, BD0 dyke, Qaqortoq, 1284 +/- 3 Ma (L. Heaman, '
     'unpublished; Upton, 2013, Table 1; 2 sigma per Upton et al., 2003); correlative '
     'dyke, not sampled.'),
]
ages = pd.DataFrame([{
    'location': loc, 'age': a, 'age_sigma': s, 'age_low': lo, 'age_high': hi,
    'age_unit': 'Ma', 'method_codes': mc, 'citations': cit, **TS,
    'timescale_period': per, 'description': desc}
    for loc, a, s, lo, hi, mc, cit, per, desc in AGE_ROWS])


# ---- write ---------------------------------------------------------------
def fmt(df):
    """Drop empty columns and write floats without a trailing .0 (MagIC integer columns)."""
    df = df.dropna(axis=1, how='all').copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return df


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
    fmt(df).to_csv(path, sep='\t', index=False, mode='a', encoding='utf-8')


OUTS = [(OUT_LAM, [LAM], ''), (OUT_DOL, [DOL], ''), (OUT_KUN, [KUN], '')]
for out, names, prefix in OUTS:
    write_magic(sites[sites['location'].isin(names)], 'sites', os.path.join(out, f'{prefix}sites.txt'))
    write_magic(locs[locs['location'].isin(names)], 'locations', os.path.join(out, f'{prefix}locations.txt'))
    write_magic(ages[ages['location'].isin(names)], 'ages', os.path.join(out, f'{prefix}ages.txt'))

stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT_DOL, f'PiperStearn1977_Gardar_dyke_swarms_{stamp}.txt')
order = [LAM, DOL, KUN, NES, BD0]
key = lambda df: df.assign(_o=df['location'].map(order.index)).sort_values('_o', kind='stable').drop(columns='_o')
with open(combined, 'w', encoding='utf-8') as f:
    f.write('tab delimited\tlocations\n'); fmt(key(locs)).to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tsites\n'); fmt(key(sites)).to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tages\n'); fmt(key(ages)).to_csv(f, sep='\t', index=False)

for r in [r for r in loc_rows if 'pole_lat' in r]:
    print(f"  {r['location']:32s}: pole {r['pole_lat']}/{r['pole_lon']} A95 {r['pole_alpha95']} "
          f"K {r['pole_k']} N {r['pole_n_sites']}; dir {r['dir_dec']}/{r['dir_inc']} "
          f"a95 {r['dir_alpha95']} k {r['dir_k']}; samples "
          f"{int(sites[(sites.location == r['location']) & (sites.result_quality == 'g')]['dir_n_samples'].sum())}")
print(f'-I- wrote {combined}')

# West Gardar poles as recalculated from Table I (lat, lon, A95, B)
EXPECT = {LAM: (3.2, 206.5, 5.5, 9), DOL: (8.6, 201.9, 5.9, 24), KUN: (3.4, 198.6, 3.3, 4)}
for r in [r for r in loc_rows if 'pole_lat' in r]:
    if r['location'] in EXPECT:
        got = (r['pole_lat'], r['pole_lon'], r['pole_alpha95'], r['pole_n_sites'])
        assert got == EXPECT[r['location']], (r['location'], got)
print('-I- the three West Gardar poles match the earlier compilation values')

sys.path.insert(0, os.path.join(REPO, 'scripts'))
from validate_magic_contribution import validate_upload_file
validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True)
