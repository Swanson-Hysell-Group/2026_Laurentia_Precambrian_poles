"""Build the MagIC contribution for the ca. 1.1 Ga diabase sheets of central Arizona.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data. The
contribution holds the site data of two studies of the same sills, grouped into cooling units
following Zhang et al. (2024), with the normal-polarity (N1) pole of the compilation.

Harlan, S. S. (1993). Paleomagnetism of Middle Proterozoic diabase sheets from central Arizona.
Canadian Journal of Earth Sciences 30, 1415-1426. doi:10.1139/e93-122 (reference DOI)

Donadini, F., Pesonen, L. J., Korhonen, K., Deutsch, A., & Harlan, S. S. (2011). Paleomagnetism
and paleointensity of the 1.1 Ga old diabase sheets from central Arizona. Geophysica 47(1-2),
3-30. (No DOI; its rows cite the text reference 'Donadini et al., 2011'.)

Zhang, Y., et al. (2024). Paleomagnetic records from pulsed magmatism in the southwestern
Laurentia large igneous province and Cardenas Basalt support rapid late Mesoproterozoic plate
motion. JGR Solid Earth 129, e2024JB029036. doi:10.1029/2024JB029036 (cooling-unit grouping)

Dates: Mohr, M. T., et al. (2024). High-precision U-Pb geochronology links magmatism in the
southwestern Laurentia large igneous province and Midcontinent Rift. Geology 52, 193-198.
doi:10.1130/G51786.1 (Table 1). Bright, R. M., et al. (2014). U-Pb geochronology of 1.1 Ga
diabase in the southwestern United States. Lithosphere 6, 135-156. doi:10.1130/L335.1
(Table 8). Uncertainties are 2 sigma (95%); age_sigma is 1 sigma.

Sources and checks
------------------
- Harlan (1993) Table 2 (p. 1418; transcribed from the page image): site means from
  principal-component lines anchored to the origin (MAD <= 10 deg), n/N (samples used/collected),
  R, k, alpha95, site coordinates and VGPs; 'Avg.' rows are the author's cooling-unit means of
  two or more sites of one sill. The author calculated the VGPs at the site coordinates, so his
  VGPs are stored (for reverse-polarity sites Table 2 gives the VGP after inversion to normal
  polarity; it is stored here in the observed polarity). His cooling-unit VGPs are the means of
  the member-site VGPs. Directions are in situ except GD25/GD26 (Mescal Mountains; corrected for
  a 30 deg W tilt about a 250 deg axis), and are not corrected for the 5 deg Colorado Plateau
  rotation, which the author applies only to the summary poles (Table 3).
- The tabulated k and alpha95 agree with n and R (checked below), except that GD04's alpha95
  (7.7) is larger than k 81.9 and n 7 imply (ca. 6.7); it is stored as printed. The
  transcription reproduces the author's Table 3 ADn result (17 units, rotation-corrected:
  278.9/45.1, k 17.8 v 17.9; pole 23.0/179.2 A95 7.8 v 22.7/179.3 A95 7.8).
- Also from Harlan (1993): GD21 (suspected remagnetization; lines and planes with Bingham
  statistics) as a 'b' row, and the GD25 secondary component (text p. 1420) as a component row.
  The SR#1/SR#2 means that Harlan recalculated from the data of Sandberg and Butler are another
  study's data and are not included.
- Donadini et al. (2011) Tables 2 and 5 (pp. 9-10, 17; born-digital PDF checked against the page
  image): coordinates (deg E), rock type, directions, specimen counts (lines Nl, planes Np), k,
  alpha95. Table 5 site means average all accepted specimens, so the counts are stored as
  dir_n_specimens (Nl + Np). The Table 5 VGP longitudes do not follow from the tabulated
  coordinates and directions (latitudes do), so the VGPs are calculated from the directions.
  The transcription reproduces the authors' Table 5 means: N 13 sites 279.8/38.7, k 30.4,
  alpha95 7.6; R 5 sites 198.7/-78.7, k 24.7, alpha95 15.7. Site WD is set in italics in Table 5
  but is needed for the reversed-polarity count (5 sites, 55 specimens), so it is in their mean.
- Donadini et al. (2011) reject ND, VD and XD3 ('b' rows) and exclude DF and SD from their means
  as antipodal to the other polarity group ('g' rows). The baked Pioneer quartzite at sill ED
  (p. 23) is a 'b' row; no unbaked host rock was sampled, so no contact_test column is set.

Structure and interpretation
----------------------------
- One location, 'Central Arizona diabases': a row listing every site (no result), then the
  N1 pole row: the Fisher mean of the in-situ
  VGPs of the 20 normal-polarity cooling units of Zhang et al. (2024):
      Harlan: GD01-02 (avg), GD03, GD04, GD05, GD06-07 (avg), GD08, GD09, GD10, GD17,
              GD18-20 (avg), GD22, GD24, GD29, GD30
      Donadini et al.: DF, DG, DJ, KD, MD
      composite GD12_GD13_OD: Fisher mean of the site directions of GD12, GD13 (Harlan) and OD
              (Donadini et al.), one sill, placed at the OD coordinates as in Zhang et al.
  Not used: GD23 (zero inclination), GD25/GD26 (tilt-corrected), the Donadini et al. Salt River
  and Roosevelt Lake sites (AD, DB, DC, ED, FD, GD, ZD; Harlan's sill-resolved sites are used
  there), LD (same sill as KD), and the reversed units GD11, GD15-27, BD and WD.
- Cooling unit GD18-20, which Harlan excludes from his preferred mean, and site DF, which
  Donadini et al. exclude from their N1 mean, are in the Zhang et al. (2024) unit set and in
  the pole.
- The pole is not corrected for the Colorado Plateau rotation.
- dir_nrm_origin: 'p' on the diabase characteristic rows and unit means (both studies
  interpret them as thermoremanence of the sheets, including DF and SD, which Donadini et
  al. regard as possible distinct field states); 's' on GD21 (suspected remagnetization by
  a Tertiary pluton), the GD25 secondary component and the baked Pioneer quartzite at sill
  ED; empty on ND, VD and XD3 (rejected by the authors) and BD (whose reversed component
  the authors attribute to maghemite and possibly to remagnetization).
- Ages: site rows and the all-sites row carry the bracket 1082-1110 Ma without a nominal
  age (the sampled sills are not directly dated); the pole row adds the nominal 1098 Ma of
  the compilation (Mohr et al., 2024). The ages table holds measured dates on central
  Arizona diabase sills.
"""
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(OUT))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

HAR = '10.1139/e93-122'
DON = 'Donadini et al., 2011'
ZHA = '10.1029/2024JB029036'
MOHR = '10.1130/G51786.1'
BRIGHT = '10.1130/L335.1'
LOC = 'Central Arizona diabases'
AGE, AGE_LOW, AGE_HIGH = 1098, 1082, 1110
CHRM = 'characteristic'

# ---- Harlan (1993) Table 2, p. 1418 -------------------------------------------
# site, cooling unit No., n, N, D, I, R, k, a95, Slong, Slat, Plong, Plat
# (Plong/Plat of reverse sites as printed, i.e. after inversion to normal polarity)
H_SITES = [
    ('GD01', 1, 9, 9, 281.3, 58.2, 8.97, 268.2, 3.2, 249.5, 33.7, 189.3, 28.4),
    ('GD02', 1, 8, 8, 277.3, 55.7, 7.96, 165.8, 4.3, 249.5, 33.7, 188.0, 24.4),
    ('GD03', 2, 11, 11, 285.3, 51.4, 10.94, 165.0, 3.6, 249.5, 33.8, 180.7, 28.8),
    ('GD04', 3, 7, 8, 295.5, 56.6, 6.93, 81.9, 7.7, 249.5, 33.8, 182.9, 38.4),
    ('GD05', 4, 7, 7, 283.2, 26.0, 6.94, 108.5, 5.8, 249.5, 33.8, 163.9, 18.4),
    ('GD06', 5, 9, 10, 301.8, 54.9, 8.79, 38.6, 8.4, 249.3, 33.5, 178.9, 42.7),
    ('GD07', 5, 9, 9, 268.6, 40.6, 8.97, 265.4, 3.2, 249.3, 33.5, 179.7, 11.4),
    ('GD08', 6, 13, 14, 318.0, 61.2, 12.79, 56.1, 5.6, 249.3, 33.5, 186.8, 56.1),
    ('GD09', 7, 9, 10, 299.2, 53.8, 8.62, 21.1, 11.5, 249.3, 33.5, 178.3, 40.3),
    ('GD10', 8, 6, 6, 267.5, 38.2, 5.99, 421.5, 3.3, 249.3, 33.5, 178.7, 9.7),
    ('GD12', 9, 4, 7, 283.7, 44.3, 3.97, 94.2, 9.5, 249.3, 33.5, 175.2, 24.8),
    ('GD13', 9, 10, 10, 281.4, 42.7, 9.98, 427.0, 2.3, 249.3, 33.5, 175.0, 22.4),
    ('GD17', 10, 10, 12, 285.9, 17.1, 9.74, 34.5, 8.3, 249.1, 33.6, 157.8, 18.0),
    ('GD18', 11, 8, 9, 345.6, 35.2, 7.98, 386.0, 2.8, 249.2, 33.5, 115.6, 71.0),
    ('GD19', 11, 5, 5, 343.7, 34.1, 4.97, 119.6, 7.0, 249.2, 33.5, 117.8, 69.3),
    ('GD20', 11, 8, 8, 328.8, 38.9, 7.97, 242.4, 3.6, 249.2, 33.5, 144.5, 60.2),
    ('GD22', 12, 8, 9, 270.1, 40.4, 7.94, 120.3, 5.1, 249.5, 33.8, 178.9, 12.7),
    ('GD23', 13, 9, 9, 277.6, 0.0, 8.95, 153.8, 4.2, 249.5, 33.8, 155.3, 6.3),
    ('GD24', 14, 9, 10, 297.9, 58.5, 8.95, 168.0, 4.0, 249.5, 33.8, 184.8, 40.8),
    ('GD25', 15, 9, 11, 272.9, 52.0, 8.62, 21.0, 11.5, 249.2, 33.2, 186.2, 19.3),
    ('GD26', 16, 6, 9, 285.2, 45.6, 5.95, 99.6, 6.8, 249.2, 33.2, 175.6, 26.4),
    ('GD29', 17, 9, 9, 306.9, 66.4, 8.99, 678.5, 2.0, 249.4, 33.6, 197.2, 48.2),
    ('GD30', 18, 6, 6, 264.1, 33.4, 5.97, 157.6, 5.4, 249.4, 33.6, 177.8, 5.3),
    ('GD11', 19, 8, 8, 115.3, -69.9, 7.96, 173.7, 4.2, 249.3, 33.5, 204.3, 41.0),
    ('GD15', 20, 8, 9, 232.7, -71.9, 7.92, 82.8, 6.1, 249.4, 33.6, 289.7, 47.7),
    ('GD27', 20, 8, 10, 215.5, -75.1, 7.99, 484.5, 2.5, 249.4, 33.6, 276.9, 53.8),
]
# 'Avg.' rows: name, cooling unit No., member sites, D, I, Plong, Plat (as printed)
H_AVG = [
    ('GD01-02', 1, ['GD01', 'GD02'], 279.2, 57.0, 188.6, 26.4),
    ('GD06-07', 5, ['GD06', 'GD07'], 282.8, 48.9, 179.4, 27.1),
    ('GD12-13', 9, ['GD12', 'GD13'], 282.5, 43.5, 175.1, 23.6),
    ('GD18-20', 11, ['GD18', 'GD19', 'GD20'], 339.6, 36.3, 128.4, 67.4),
    ('GD15-27', 20, ['GD15', 'GD27'], 224.9, -73.7, 283.8, 50.9),
]
# GD21 (No. 21): 8/12, D 195.7, I -52.4, Bingham k1/k2 -60.8/-0.7, semi-axes 5.9/7.1,
# Slong 249.2, Slat 33.5, VGP (inverted) 336.4/75.4
H_GD21 = ('GD21', 8, 12, 195.7, -52.4, 249.2, 33.5, 336.4, 75.4)
# GD25 secondary component (text p. 1420): in situ D 179.1, I -54.4, k 40.2, a95 8.2, n 9
H_GD25_SEC = (179.1, -54.4, 40.2, 8.2, 9)

# ---- Donadini et al. (2011) Tables 2 and 5 -------------------------------------
# site, lat, lon (deg E), rock type (Table 2), D, I, Nl, Np, k, a95, status
D_SITES = [
    ('AD', 33.80, 249.53, 'db', 272.9, 47.3, 23, 0, 71.9, 3.6, 'N'),
    ('DB', 33.80, 249.51, 'db', 282.5, 24.8, 10, 0, 215.6, 3.3, 'N'),
    ('DC', 33.65, 249.43, 'db', 281.2, 33.8, 9, 0, 91.9, 5.4, 'N'),
    ('DF', 33.65, 249.52, 'db', 332.6, 69.4, 13, 0, 145.1, 3.5, 'antipodal'),
    ('DG', 33.89, 249.03, 'gb', 266.2, 34.4, 6, 1, 58.7, 8.0, 'N'),
    ('DJ', 33.87, 249.02, 'db', 281.9, 52.8, 9, 0, 325.5, 2.9, 'N'),
    ('ED', 33.79, 249.50, 'db', 288.6, 51.6, 11, 0, 71.5, 5.4, 'N'),
    ('FD', 33.79, 249.50, 'db', 279.2, 49.3, 8, 0, 48.5, 8.0, 'N'),
    ('GD', 33.65, 249.43, 'gb', 278.8, 29.0, 7, 0, 102.8, 6.0, 'N'),
    ('KD', 33.81, 249.02, 'db', 293.8, 13.4, 14, 0, 142.3, 3.3, 'N'),
    ('LD', 33.80, 249.02, 'db', 283.4, 18.8, 4, 0, 45.4, 13.8, 'N'),
    ('MD', 33.75, 249.04, 'db', 277.2, 50.7, 12, 0, 110.4, 4.2, 'N'),
    ('ND', 33.46, 249.15, 'db', 341.2, 40.4, 4, 0, 80.9, 10.3, 'rejected'),
    ('OD', 33.55, 249.31, 'mz', 276.8, 50.1, 13, 0, 64.5, 5.2, 'N'),
    ('ZD', 33.81, 249.53, 'gb', 270.5, 42.9, 12, 0, 52.1, 6.1, 'N'),
    ('BD', 33.80, 249.50, 'db', 137.6, -74.0, 2, 5, 66.1, 8.2, 'R'),
    ('CD', 33.80, 249.50, 'db', 138.8, -75.2, 8, 3, 33.4, 8.1, 'R'),
    ('DE', 33.62, 249.40, 'db', 292.1, -74.8, 4, 0, 359.9, 4.8, 'R'),
    ('ID', 33.61, 249.38, 'db', 226.7, -65.0, 9, 0, 52.2, 7.2, 'R'),
    ('SD', 33.66, 248.82, 'db', 95.8, -35.9, 7, 0, 60.7, 7.8, 'antipodal'),
    ('VD', 33.66, 248.83, 'db', 355.9, -31.5, 5, 0, 180.5, 5.7, 'rejected'),
    ('WD', 33.61, 249.39, 'db', 199.2, -71.0, 24, 0, 92.1, 3.1, 'R'),
    ('XD3', 33.81, 249.52, 'fl', 173.2, -55.0, 0, 4, 3034.8, 3.2, 'rejected'),
]
# ED baked Pioneer quartzite (text p. 23): D 286.9, I 50.8, a95 11.6, N 5
D_ED_BAKED = (286.9, 50.8, 11.6)

# ---- Zhang et al. (2024) grouping ---------------------------------------------
POLE_UNITS = ['GD01-02', 'GD03', 'GD04', 'GD05', 'GD06-07', 'GD08', 'GD09', 'GD10',
              'GD12_GD13_OD', 'GD17', 'GD18-20', 'GD22', 'GD24', 'GD29', 'GD30',
              'DF', 'DG', 'DJ', 'MD', 'KD']
REVERSED_UNITS = ['GD11', 'GD15-27', 'BD', 'WD']   # Zhang et al. reversed group (not a location here)

ROCK = {'db': ('Intrusive', 'Sill', 'Diabase', 'Diabase'),
        'gb': ('Intrusive', 'Sill', 'Gabbro', 'Gabbro (rock type of Table 2)'),
        'mz': ('Intrusive', 'Sill', 'Monzonite', 'Monzonite (rock type of Table 2)'),
        'fl': ('Extrusive', 'Lava Flow', 'Felsic Lava', 'Felsic lava (rock type of Table 2)')}

MC_H = 'LP-DIR-AF:LP-DIR-T:DE-BFL-A:DE-FM'
MC_D_LINES = 'SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM'
MC_D_PLANES = 'SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFP:DE-FM-LP'

H_NOTE = ('Diabase sheet (sill) in Gila County, central Arizona (Harlan, 1993, Table 2). '
          'Site mean of principal-component characteristic directions (lines anchored to '
          'the origin; MAD <= 10 deg) after alternating-field or thermal demagnetization. ')
H_ROT = ('Declination not corrected for the ca. 5 deg clockwise rotation of the Colorado '
         'Plateau and transition zone that the author applies to the summary poles. ')
D_NOTE = ('Diabase sheet in Gila County, central Arizona (Donadini et al., 2011, Tables 2 '
          'and 5). Site mean of all accepted specimen characteristic directions '
          '(principal-component analysis) after alternating-field and, in some cases, '
          'thermal demagnetization; magnetic-compass orientation corrected with the IGRF '
          'declination. Not corrected for the ca. 5 deg rotation of the Colorado Plateau. '
          'VGP recomputed from the tabulated direction and coordinates, because the '
          'published VGP longitudes are not reproducible from them. ')

H_SITE_EXTRA = {
    'GD01': 'One of two sites from one sill averaged by the author into cooling unit GD01-02. ',
    'GD02': 'One of two sites from one sill averaged by the author into cooling unit GD01-02. ',
    'GD06': 'One of two sites from one sill averaged by the author into cooling unit GD06-07. ',
    'GD07': 'One of two sites from one sill averaged by the author into cooling unit GD06-07. ',
    'GD12': ('One of two sites from one sill averaged by the author into cooling unit '
             'GD12-13; the same sill was sampled as site OD by Donadini et al. (2011). '),
    'GD13': ('One of two sites from one sill averaged by the author into cooling unit '
             'GD12-13; the same sill was sampled as site OD by Donadini et al. (2011). '),
    'GD18': 'One of three sites averaged by the author into cooling unit GD18-20. ',
    'GD19': 'One of three sites averaged by the author into cooling unit GD18-20. ',
    'GD20': 'One of three sites averaged by the author into cooling unit GD18-20. ',
    'GD23': 'Sheet in Salt River Canyon with a near-zero inclination. ',
    'GD25': ('Mescal Mountains, southwest of Globe (Basin and Range): direction corrected '
             'for a 30 deg westward tilt about a horizontal axis of 250 deg, based on the '
             'attitude of adjacent sedimentary strata. Heavily iron-stained samples; the '
             'characteristic direction is the component isolated at 400-580 C after '
             'removal of a secondary component (separate row). Not corrected for rotation '
             '(outside the Colorado Plateau and transition zone). '),
    'GD26': ('Mescal Mountains, southwest of Globe (Basin and Range): direction corrected '
             'for a 30 deg westward tilt about a horizontal axis of 250 deg. Not corrected '
             'for rotation (outside the Colorado Plateau and transition zone). '),
    'GD11': ('Samples carry at least three components readily isolated by alternating-'
             'field demagnetization; the site mean uses the high-coercivity (>35-40 mT), '
             'steep negative-inclination remanence only. A low-coercivity component '
             'similar to the normal-polarity magnetization is superimposed on it, which the '
             'author notes would make the normal magnetization younger if the '
             'high-coercivity remanence is primary; this could not be confirmed by thermal '
             'demagnetization. '),
    'GD15': 'One of two sites from one sill averaged by the author into cooling unit GD15-27. ',
    'GD27': 'One of two sites from one sill averaged by the author into cooling unit GD15-27. ',
}
H_AVG_EXTRA = {
    'GD18-20': ('The author excludes this cooling unit from his preferred mean because it '
                'records an unusual northerly declination and lies in a structurally complex '
                'area northwest of Globe associated with Late Cretaceous-Tertiary magmatism. '),
    'GD12-13': ('Zhang et al. (2024) combine this sill with site OD of Donadini et al. (2011) '
                'as unit GD12_GD13_OD. '),
}
D_SITE_EXTRA = {
    'DF': ('Steep downward direction that the authors interpret as antipodal to their steep '
           'upward reversed (R2) component and as a possible distinct normal (N2) field '
           'state; excluded from their normal-polarity (N1) mean. Direction isolated '
           'thermally between 200 and 580 C or as a single hard component in alternating '
           'fields. '),
    'SD': ('Reversed direction that the authors interpret as antipodal to their normal (N1) '
           'component, a possible distinct (R1) field state; excluded from their means. '
           'Remanence unblocks between 500 and 580 C. '),
    'ED': ('Site of the baked-contact test of the authors (baked quartzite in a separate '
           'row); they suggest the magnetization at this site can be considered a primary '
           'thermoremanence. '),
    'GD': ('Site GD of Donadini et al. (2011), distinct from the GD-prefixed sites of '
           'Harlan (1993); tabulated at the coordinates of site DC. '),
    'OD': 'Same sill as sites GD12 and GD13 of Harlan (1993) (Zhang et al., 2024). ',
    'LD': 'Interpreted by Zhang et al. (2024) as the same sill as site KD. ',
    'CD': 'Interpreted by Zhang et al. (2024) as the same sill as site BD. ',
    'ID': 'Interpreted by Zhang et al. (2024) as possibly the same sill as site WD. ',
    'BD': ('10 cm wide dyke in the gorge of Salt River Canyon. The reversed component, best '
           'isolated with great circles at 130-160 mT and unblocking at 250-380 C, is '
           'attributed by the authors to maghemite and possibly to remagnetization; a '
           'south-westerly, moderately inclined component unblocking at 500-580 C did not '
           'pass their criteria. '),
    'WD': ('Set in italics in Table 5, but the reversed-polarity mean count of the authors '
           '(5 sites, 55 specimens) requires this site to be included. '),
}
D_REJECT = {'ND': 'very high Koenigsberger ratio (rock magnetic grounds)',
            'VD': 'outlier (rock magnetic or geological grounds)',
            'XD3': 'not a diabase (felsic lava)'}
D_SRA = {'DG', 'DJ', 'KD', 'LD', 'MD'}   # Sierra Ancha sites (lon ~249.02-249.04 E)


def vgp(dec, inc, a95, lat, lon):
    """VGP (lat, lon, dp, dm) of a direction at a site, rounded to 0.1 deg."""
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, np.nan if a95 is None else a95, lat, lon)
    r = lambda x: None if x is None or np.isnan(x) else round(float(x), 1)
    return r(plat), r(plon), r(dp), r(dm)


def check_k(site, n, R, k, a95):
    """Cross-check the tabulated k and a95 against n and R (Fisher, 1953)."""
    k_calc = (n - 1) / (n - R)
    a95_calc = np.degrees(np.arccos(1 - (n - R) / R * (20 ** (1 / (n - 1)) - 1)))
    if abs(k_calc - k) / k > 0.35 or abs(a95_calc - a95) > 1.0:
        print(f'  CHECK {site}: k {k} vs (n-1)/(n-R) {k_calc:.1f}; a95 {a95} vs {a95_calc:.1f}')


rows = []
common = dict(location=LOC, age_low=AGE_LOW, age_high=AGE_HIGH, age_unit='Ma', dir_nrm_origin='p')

# Harlan individual sites
for (s, unit, n, N, D, I, R, k, a95, slon, slat, plon, plat) in H_SITES:
    check_k(s, n, R, k, a95)
    if I < 0:   # author's VGP is inverted; store the observed-polarity VGP
        plat, plon = -plat, round((plon + 180) % 360, 1)
    tc = 100 if s in ('GD25', 'GD26') else 0
    rot = '' if s in ('GD25', 'GD26') else H_ROT
    rows.append(dict(common, site=s, result_type='i', result_quality='g', method_codes=MC_H,
                     citations=HAR, geologic_classes='Intrusive', geologic_types='Sill',
                     lithologies='Diabase', lat=slat, lon=slon, dir_comp_name=CHRM,
                     dir_tilt_correction=tc, dir_dec=D, dir_inc=I, dir_alpha95=a95, dir_k=k,
                     dir_r=R, dir_n_samples=n, dir_n_total_samples=N, vgp_lat=plat,
                     vgp_lon=plon,
                     description=(H_NOTE + H_SITE_EXTRA.get(s, '') + rot +
                                  f'Cooling unit {unit} of the author. VGP as tabulated by the author.').strip()))
# Harlan cooling-unit means
hs = {r[0]: r for r in H_SITES}
for (name, unit, members, D, I, plon, plat) in H_AVG:
    if I < 0:
        plat, plon = -plat, round((plon + 180) % 360, 1)
    m0 = hs[members[0]]
    rows.append(dict(common, site=name, result_type='a', result_quality='g',
                     method_codes='LP-DIR-AF:LP-DIR-T:DE-BFL-A:DE-FM', citations=HAR,
                     geologic_classes='Intrusive', geologic_types='Sill', lithologies='Diabase',
                     lat=m0[10], lon=m0[9], dir_comp_name=CHRM, dir_tilt_correction=0,
                     dir_dec=D, dir_inc=I,
                     dir_n_samples=sum(hs[m][2] for m in members),
                     dir_n_total_samples=sum(hs[m][3] for m in members),
                     vgp_lat=plat, vgp_lon=plon,
                     description=(f'Cooling-unit mean (unit {unit}) of the site-mean directions '
                                  f'of sites {", ".join(members)}, collected from one sill or '
                                  'stratigraphic level and expected to record the same field '
                                  '(Harlan, 1993, Table 2); no statistics are given by the '
                                  'author, who notes that averaging may slightly underestimate '
                                  'the precision of the unit mean. The sample counts are the '
                                  'totals of the member sites. ' + H_AVG_EXTRA.get(name, '') +
                                  H_ROT + 'VGP as tabulated by the author (mean of the site '
                                  'VGPs).').strip()))
# Harlan GD21 (rejected)
s, n, N, D, I, slon, slat, plon, plat = H_GD21
rows.append(dict(common, site=s, result_type='i', result_quality='b', dir_nrm_origin='s',
                 method_codes='LP-DIR-AF:LP-DIR-T:DE-BFL-A:DE-BFP:DE-BS', citations=HAR,
                 geologic_classes='Intrusive', geologic_types='Sill', lithologies='Diabase',
                 lat=slat, lon=slon, dir_comp_name=CHRM, dir_tilt_correction=0,
                 dir_dec=D, dir_inc=I, dir_n_samples=n, dir_n_total_samples=N,
                 vgp_lat=-plat, vgp_lon=round((plon + 180) % 360, 1),
                 description=('Not in the pole: the author suspects remagnetization by a nearby '
                              'Tertiary pluton, and the direction is not related to the reverse-'
                              'polarity diabase magnetization. Site northwest of Globe in a '
                              'structurally complex area. No distinct characteristic remanence '
                              'could be isolated; two components of overlapping coercivity and '
                              'unblocking-temperature spectra gave planar demagnetization '
                              'trajectories, and the mean was calculated from lines and planes '
                              '(Kirschvink, 1980, method two) with Bingham statistics '
                              '(concentration parameters k1/k2 -60.8/-0.7; semi-axes of the '
                              '95% confidence ellipse 5.9/7.1 deg) (Harlan, 1993, Table 2). '
                              'VGP as tabulated by the author, at the observed-polarity '
                              'antipode.')))
# Harlan GD25 secondary component
D, I, k, a95, n = H_GD25_SEC
p = vgp(D, I, a95, 33.2, 249.2)
rows.append(dict(common, site='GD25', result_type='i', result_quality='g', method_codes=MC_H,
                 dir_nrm_origin='s',
                 citations=HAR, geologic_classes='Intrusive', geologic_types='Sill',
                 lithologies='Diabase', lat=33.2, lon=249.2,
                 dir_comp_name='Late Cretaceous or Tertiary secondary', dir_tilt_correction=0,
                 dir_dec=D, dir_inc=I, dir_alpha95=a95, dir_k=k, dir_n_samples=n,
                 dir_n_total_samples=11, vgp_lat=p[0], vgp_lon=p[1], vgp_dp=p[2], vgp_dm=p[3],
                 description=('Secondary magnetization of high coercivity (up to 80 mT) and low '
                              'laboratory unblocking temperature (below 350-400 C) in heavily '
                              'iron-stained samples, in situ (Harlan, 1993, p. 1420). The '
                              'author notes that it is closer to the expected Late Cretaceous '
                              'or Tertiary direction than to the diabase magnetizations and may '
                              'result from alteration by hydrothermal fluids associated with '
                              'Cretaceous and Tertiary intrusions in the Mescal Range, largely '
                              'postdating Laramide or Basin and Range tilting.')))

# Donadini sites
for (s, lat, lon, rt, D, I, nl, npl, k, a95, status) in D_SITES:
    gcls, gtyp, lith, rtdesc = ROCK[rt]
    if s == 'BD':
        gtyp = 'Volcanic Dike'
    p = vgp(D, I, a95, lat, lon)
    q = 'b' if status == 'rejected' else 'g'
    origin = '' if (status == 'rejected' or s == 'BD') else 'p'
    desc = D_NOTE
    if s in D_SRA:
        desc = desc.replace('in Gila County, central Arizona', 'in the Sierra Ancha, Gila County, central Arizona')
    if rt != 'db':
        desc += rtdesc + '. '
    if npl:
        desc += 'Site mean combines best-fit lines and great-circle planes. '
    desc += D_SITE_EXTRA.get(s, '')
    if status == 'rejected':
        desc = f'Not in the pole: excluded by the authors ({D_REJECT[s]}). ' + desc
    rows.append(dict(common, site=s, result_type='i', result_quality=q, dir_nrm_origin=origin,
                     method_codes=MC_D_PLANES if npl else MC_D_LINES, citations=DON,
                     geologic_classes=gcls, geologic_types=gtyp, lithologies=lith,
                     lat=lat, lon=lon, dir_comp_name=CHRM, dir_tilt_correction=0,
                     dir_dec=D, dir_inc=I, dir_alpha95=a95, dir_k=k,
                     dir_n_specimens=nl + npl, dir_n_specimens_lines=nl,
                     dir_n_specimens_planes=npl,
                     vgp_lat=p[0], vgp_lon=p[1], vgp_dp=p[2], vgp_dm=p[3],
                     description=desc.strip()))
# ED baked quartzite
D, I, a95 = D_ED_BAKED
p = vgp(D, I, a95, 33.79, 249.50)
rows.append(dict(common, site='ED-baked', result_type='i', result_quality='b', dir_nrm_origin='s',
                 method_codes='SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM', citations=DON,
                 geologic_classes='Sedimentary', geologic_types='Baked Contact',
                 lithologies='Quartzite', lat=33.79, lon=249.50, dir_comp_name=CHRM,
                 dir_tilt_correction=0, dir_dec=D, dir_inc=I, dir_alpha95=a95,
                 vgp_lat=p[0], vgp_lon=p[1], vgp_dp=p[2], vgp_dm=p[3],
                 description=('Baked host rock of the site ED baked-contact test, not in a '
                              'pole. Quartzite of the ca. 1.4 Ga Pioneer Formation (Pioneer Shale) '
                              'baked by sill ED (Donadini et al., 2011, p. 23; N = 5, count '
                              'unit not stated). The direction agrees with that of the ED '
                              'diabase; samples far from the sill (unbaked) were not collected, '
                              'and the authors note that the baked and unbaked (Pioneer Shale, '
                              'Scott and Paulo, 1976) directions plot very close to each other, '
                              'so the test is incomplete. Whether this direction is corrected '
                              'for the 5 deg rotation is not stated.')))

sites = pd.DataFrame(rows)

# composite unit GD12_GD13_OD (Zhang et al., 2024)
chr_ = sites[(sites['dir_comp_name'] == CHRM)]
sel = chr_[chr_['site'].isin(['GD12', 'GD13', 'OD'])]
fm = ipmag.fisher_mean(sel['dir_dec'].tolist(), sel['dir_inc'].tolist())
p = vgp(fm['dec'], fm['inc'], fm['alpha95'], 33.55, 249.31)
comp = dict(common, site='GD12_GD13_OD', result_type='a', result_quality='g',
            method_codes='SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFL-A:DE-FM',
            citations=f'{HAR}:{DON}:{ZHA}', geologic_classes='Intrusive', geologic_types='Sill',
            lithologies='Diabase:Monzonite', lat=33.55, lon=249.31, dir_comp_name=CHRM,
            dir_tilt_correction=0, dir_dec=round(fm['dec'], 1), dir_inc=round(fm['inc'], 1),
            dir_alpha95=round(fm['alpha95'], 1), dir_k=round(fm['k'], 1),
            vgp_lat=p[0], vgp_lon=p[1], vgp_dp=p[2], vgp_dm=p[3],
            description=('Mean of the site-mean directions of sites GD12 and GD13 (Harlan, '
                         '1993) and site OD (Donadini et al., 2011), interpreted by Zhang et '
                         'al. (2024) as one sill (Fisher mean of three site means); placed at '
                         'the coordinates of site OD. Harlan counts samples and Donadini et '
                         'al. specimens, so no sample count is given. Not corrected for the '
                         'ca. 5 deg rotation of the Colorado Plateau. VGP computed from the '
                         'mean direction.'))
sites = pd.concat([sites, pd.DataFrame([comp])], ignore_index=True)
int_cols = ['dir_n_samples', 'dir_n_total_samples', 'dir_n_specimens',
            'dir_n_specimens_lines', 'dir_n_specimens_planes', 'dir_tilt_correction']
for c in int_cols:
    sites[c] = sites[c].astype('Int64')
col_order = ['site', 'location', 'result_type', 'result_quality', 'method_codes', 'citations',
             'geologic_classes', 'geologic_types', 'lithologies', 'lat', 'lon',
             'age_low', 'age_high', 'age_unit', 'dir_comp_name', 'dir_nrm_origin',
             'dir_tilt_correction',
             'dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k', 'dir_r', 'dir_n_samples',
             'dir_n_total_samples', 'dir_n_specimens', 'dir_n_specimens_lines',
             'dir_n_specimens_planes', 'vgp_lat', 'vgp_lon', 'vgp_dp', 'vgp_dm', 'description']
sites = sites[col_order]

# ---- pole -------------------------------------------------------------------
chr_ = sites[(sites['dir_comp_name'] == CHRM) & (sites['result_quality'] == 'g')]
pole_sites = chr_[chr_['site'].isin(POLE_UNITS)].set_index('site').loc[POLE_UNITS].reset_index()
assert len(pole_sites) == 20 and (pole_sites['dir_inc'] > 0).all()
P = ipmag.fisher_mean(di_block=pole_sites[['vgp_lon', 'vgp_lat']].values.tolist())
Dm = ipmag.fisher_mean(di_block=pole_sites[['dir_dec', 'dir_inc']].values.tolist())
# pole of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B, N samples) and the
# mean direction (dec, inc)
EXPECT = (30.7, 177.4, 8.9, 20, 151)
EXPECT_DIR = (287.6, 47.4)
got = (round(P['inc'], 1), round(P['dec'], 1), round(P['alpha95'], 1), int(P['n']),
       int(pole_sites['dir_n_samples'].sum()))
assert got == EXPECT, got
assert (round(Dm['dec'], 1), round(Dm['inc'], 1)) == EXPECT_DIR

loc_desc = (
    'Paleomagnetic pole for the normal-polarity magnetization (N1 of Donadini et al., 2011; '
    'ADn of Harlan, 1993) of ca. 1.1 Ga diabase sheets of the southwestern Laurentia large '
    'igneous province intruding the Apache Group and underlying basement in Gila County '
    '(Salt River Canyon, Globe, Roosevelt Lake and Sierra Ancha areas), central Arizona. '
    'Site data of Harlan (1993) and Donadini et al. (2011) are grouped into individual '
    'cooling units (sills) following Zhang et al. (2024): sites from one sill are averaged, '
    'and where both studies sampled the same sill the better-resolved site-level data are '
    'used. The pole is the Fisher mean of the in-situ cooling-unit VGPs (no tilt correction; '
    'the Mescal Mountains sites, which need one, are not used). Neither the directions nor '
    'the pole are corrected for the ca. 5 deg clockwise rotation of the Colorado Plateau '
    'and transition zone applied by both studies. Zhang et al. (2024) note that the VGPs are '
    'not Fisher distributed and are elongated along the Keweenawan Track, and hypothesize '
    'that not all sills were emplaced during the same magmatic episode; the unit set '
    'includes site DF, which Donadini et al. (2011) exclude from their N1 mean as a '
    'possible distinct (N2) field state, and cooling unit GD18-20, which Harlan (1993) '
    'excludes from his preferred mean as possibly affected by Late Cretaceous-Tertiary '
    'magmatism. Reversed-polarity sills with steeper inclinations (sites GD11, GD15-27, BD, '
    'WD and others) are not included. Remanence is carried mainly by low-Ti '
    'titanomagnetite (pseudo-single-domain to multidomain magnetite). Donadini et al. (2011) '
    'report agreement between baked Pioneer quartzite and the diabase at sill ED, but no '
    'unbaked host rock was sampled and sill ED is not among the pole sites. The '
    'paleomagnetically sampled sills are not directly dated; the age is based on a CA-ID-TIMS '
    'U-Pb zircon date from a diabase sill in Salt River Canyon (Mohr et al., 2024), and '
    'reversed-polarity sills in the region may be older.')
all_desc = (
    'All sites of the contribution: the site means of Harlan (1993) and Donadini et al. '
    '(2011), the cooling-unit means of Harlan (1993), the composite unit GD12_GD13_OD of '
    'Zhang et al. (2024), the GD25 secondary component and the baked Pioneer quartzite at '
    'sill ED. Sites in no pole: the reversed-polarity sills (GD11, GD15-27, BD, WD and '
    'others); the member sites of the cooling-unit means and of the composite unit, which '
    'enter the pole through those means; the Donadini et al. (2011) Salt River and Roosevelt '
    'Lake sites, where the sill-resolved sites of Harlan (1993) are used, and LD (the same '
    'sill as KD); GD23 (near-zero inclination); the tilt-corrected Mescal Mountains sites '
    'GD25 and GD26; sites excluded by the authors (GD21, ND, VD, XD3); and the baked '
    'quartzite. Age bracket: dates on central Arizona diabase sills (ages table); the '
    'sampled sills are not directly dated.')
all_sites = {
    'location': LOC, 'location_type': 'Region', 'sites': ':'.join(sites['site'].drop_duplicates()),
    'method_codes': 'SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFL-A:DE-BFP:DE-BS:DE-FM-LP:DE-FM',
    'citations': f'{HAR}:{DON}:{ZHA}', 'geologic_classes': 'Intrusive:Extrusive:Sedimentary',
    'lithologies': 'Diabase:Gabbro:Monzonite:Felsic Lava:Quartzite',
    'lat_s': sites['lat'].min(), 'lat_n': sites['lat'].max(),
    'lon_w': sites['lon'].min(), 'lon_e': sites['lon'].max(),
    'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
    'continent_ocean': 'North America', 'country': 'United States of America',
    'state_province': 'Arizona', 'terranes': 'Laurentia', 'description': all_desc}
loc = {
    'location': LOC, 'location_type': 'Region',
    'result_name': 'Central Arizona diabases normal-polarity (N1) pole', 'result_type': 'a',
    'result_quality': 'g', 'sites': ':'.join(POLE_UNITS),
    'method_codes': 'SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFL-A:DE-BFP:DE-FM-LP:DE-FM:DE-VGP',
    'citations': f'{HAR}:{DON}:{ZHA}', 'geologic_classes': 'Intrusive',
    'lithologies': 'Diabase:Gabbro:Monzonite',
    'lat_s': pole_sites['lat'].min(), 'lat_n': pole_sites['lat'].max(),
    'lon_w': pole_sites['lon'].min(), 'lon_e': pole_sites['lon'].max(),
    'age': AGE, 'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
    'dir_tilt_correction': 0, 'dir_dec': round(Dm['dec'], 1), 'dir_inc': round(Dm['inc'], 1),
    'dir_alpha95': round(Dm['alpha95'], 1), 'dir_k': round(Dm['k'], 1),
    'dir_n_sites': int(Dm['n']), 'pole_comp_name': CHRM,
    'pole_lat': round(P['inc'], 1), 'pole_lon': round(P['dec'], 1),
    'pole_alpha95': round(P['alpha95'], 1), 'pole_k': round(P['k'], 1),
    'pole_n_sites': int(P['n']), 'pole_reversed_perc': 0,
    'continent_ocean': 'North America', 'country': 'United States of America',
    'state_province': 'Arizona', 'terranes': 'Laurentia', 'description': loc_desc}
# reversed-polarity mean of Zhang et al. (2024): the four steep reversed cooling units
REV_UNITS = ['GD11', 'GD15-27', 'BD', 'WD']
rev_sites = chr_[chr_['site'].isin(REV_UNITS)].set_index('site').loc[REV_UNITS].reset_index()
assert (rev_sites['dir_inc'] < 0).all()
rv = [[(lon + 180) % 360, -lat] if lat < 0 else [lon, lat]
      for lon, lat in rev_sites[['vgp_lon', 'vgp_lat']].values]
PR = ipmag.fisher_mean(di_block=rv)
DR = ipmag.fisher_mean(di_block=rev_sites[['dir_dec', 'dir_inc']].values.tolist())
assert (round(PR['inc'], 1), round(PR['dec'], 1), round(PR['alpha95'], 1), int(PR['n'])) == \
    (57.5, 240.0, 30.5, 4), PR  # Zhang et al. (2024): 57.5/239.9 A95 30.6 from recomputed VGPs
rev = dict(loc)
rev.update({
    'result_name': 'Central Arizona diabases steep reversed-polarity mean (Zhang et al., 2024)',
    'sites': ':'.join(REV_UNITS), 'age': None,
    'lat_s': rev_sites['lat'].min(), 'lat_n': rev_sites['lat'].max(),
    'lon_w': rev_sites['lon'].min(), 'lon_e': rev_sites['lon'].max(),
    'dir_dec': round(DR['dec'], 1), 'dir_inc': round(DR['inc'], 1),
    'dir_alpha95': round(DR['alpha95'], 1), 'dir_k': round(DR['k'], 1), 'dir_n_sites': int(DR['n']),
    'pole_lat': round(PR['inc'], 1), 'pole_lon': round(PR['dec'], 1),
    'pole_alpha95': round(PR['alpha95'], 1), 'pole_k': round(PR['k'], 1),
    'pole_n_sites': int(PR['n']), 'pole_reversed_perc': 100,
    'description': (
        'Mean of the four reversed-polarity cooling units with steep inclinations (GD11, '
        'GD15-27, BD, WD) of the central Arizona diabase compilation of Zhang et al. (2024), '
        'Fisher mean of the in-situ unit VGPs, reported in the northern hemisphere. Zhang et '
        'al. (2024) note that it plots near the older end of the Keweenawan Track; the '
        'sills are not dated, and the pole is not a pole of the compilation. Age bracket: '
        'dates on central Arizona diabase sills (ages table).')})
locs = pd.DataFrame([all_sites, loc, rev])
for c in ['age', 'dir_tilt_correction', 'dir_n_sites', 'pole_n_sites', 'pole_reversed_perc']:
    locs[c] = locs[c].astype('Int64')

# ---- ages table: measured dates only ---------------------------------------------
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic', timescale_period='Stenian')
AGE_ROWS = [
    (1097.97, 0.06, 'GM-UPB', MOHR,
     'CA-ID-TIMS U-Pb zircon, weighted-mean 206Pb/238U date of sample JT19-AA-01, a ca. 10 cm '
     'wide subplanar vertical felsic dike within a subhorizontal diabase sill intruding the '
     'Apache Group in Salt River Canyon (33.80767 N, 110.47423 W), 1097.97 +/- 0.12 (0.32) '
     '[1.14] Ma (95% confidence: analytical; with tracer calibration; with decay-constant '
     'uncertainty), 13 of 13 grains, MSWD 1.54 (Mohr et al., 2024, Table 1); age_sigma is '
     'half the analytical uncertainty. The locality lies within ca. 1 km of sites AD and ZD '
     'of Donadini et al. (2011); whether the dated sill was sampled paleomagnetically is not '
     'established.'),
    (1080.0, 1.0, 'GM-UPB', BRIGHT,
     'ID-TIMS U-Pb baddeleyite (single grains), weighted-mean 206Pb/238U date of the two '
     'oldest fractions, sample 09SR-3 from a 5 m thick diabase sill in Salt River Canyon, '
     '1080 +/- 2 Ma (2 sigma; MSWD 0.04) (Bright et al., 2014, Table 8). Mohr et al. (2024) '
     'attribute the younger 206Pb/238U dates of Bright et al. (2014) to unmitigated Pb loss.'),
    (1090.0, 2.5, 'GM-UPB', BRIGHT,
     'SHRIMP U-Pb zircon, weighted-mean 206Pb/238U date of the four oldest concordant '
     'analyses, sample 09SR-6m from the middle of a 5 m thick diabase sill in Salt River '
     'Canyon, 1090 +/- 5 Ma (2 sigma; MSWD 0.1); the weighted-mean 207Pb/206Pb date of the '
     'seven analyses is 1088 +/- 11 Ma (MSWD 1.0) (Bright et al., 2014, Table 8).'),
    (1114.0, 6.5, 'GM-UPB', BRIGHT,
     'LA-MC-ICP-MS U-Pb zircon, weighted-mean 206Pb/238U date of the 21 oldest concordant '
     'analyses, sample 09SR-6t from near the upper margin of the same sill as 09SR-6m, Salt '
     'River Canyon, 1114 +/- 13 Ma (2 sigma; MSWD 0.4) (Bright et al., 2014, Table 8).'),
    (1094.0, 1.0, 'GM-UPB', BRIGHT,
     'ID-TIMS U-Pb baddeleyite (three grains per fraction), weighted-mean 206Pb/238U date of '
     'the five oldest fractions, sample 09SANC-8, diabase sill, Sierra Ancha, 1094 +/- 2 Ma '
     '(2 sigma; MSWD 0.86) (Bright et al., 2014, Table 8). Mohr et al. (2024) attribute the '
     'younger 206Pb/238U dates of Bright et al. (2014) to unmitigated Pb loss.'),
]
ages = pd.DataFrame([dict(location=LOC, age=a, age_sigma=s, age_unit='Ma', method_codes=mc,
                          citations=c, description=d, **TS) for a, s, mc, c, d in AGE_ROWS])
ages = ages[['location', 'age', 'age_sigma', 'age_unit', 'method_codes', 'citations',
             'timescale_eon', 'timescale_era', 'timescale_period', 'description']]


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)


write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
# These tables are uploaded as the Central Arizona location of the Zhang et al. (2024)
# contribution (data/1082_Cardenas/contribution_build/build_cardenas.py appends them); here
# they are validated through a temporary combined file.
import tempfile  # noqa: E402
combined = os.path.join(tempfile.mkdtemp(), 'central_arizona_tables.txt')
with open(combined, 'w', encoding='utf-8') as f:
    f.write('tab delimited\tlocations\n'); locs.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tsites\n'); sites.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tages\n'); ages.to_csv(f, sep='\t', index=False)

# ---- Harlan (1993) alone: new version of MagIC 20655, site data only (no pole) ----------
h_sites = sites[sites['citations'] == HAR].copy()
h_sites['description'] = h_sites['description'].str.replace(
    'Not in the pole: the author suspects', 'Excluded by the author: he suspects', regex=False)
h_all = dict(all_sites)
h_all.update({
    'sites': ':'.join(h_sites['site'].drop_duplicates()), 'citations': HAR,
    'geologic_classes': 'Intrusive', 'lithologies': ':'.join(dict.fromkeys(h_sites['lithologies'])),
    'lat_s': h_sites['lat'].min(), 'lat_n': h_sites['lat'].max(),
    'lon_w': h_sites['lon'].min(), 'lon_e': h_sites['lon'].max(),
    'description': (
        'All sites of Harlan (1993): site means of the characteristic magnetizations of ca. '
        '1.1 Ga diabase sheets (sills) of the southwestern Laurentia large igneous province in '
        'Gila County, central Arizona, the normal-polarity (ADn) and reversed-polarity (ADr) '
        'populations of the author, and his cooling-unit means of sites from one sill (Harlan, '
        '1993, Table 2), with the high-coercivity secondary component of site GD25. Site GD21 '
        'is excluded by the author. Sites GD25 and GD26 (Mescal Mountains) are the only '
        'tilt-corrected sites. No pole is given here; poles from these data combined with '
        'those of Donadini et al. (2011), grouped into cooling units, are in the Zhang et al. '
        '(2024) contribution. Age bracket: dates on central Arizona diabase sills (ages table).')})
h_locs = pd.DataFrame([h_all])
harlan_upload = os.path.join(OUT, f"Harlan1993_Central_Arizona_diabases_{date.today().strftime('%d.%b.%Y')}.txt")
with open(harlan_upload, 'w', encoding='utf-8') as f:
    f.write('tab delimited\tlocations\n'); h_locs.dropna(axis=1, how='all').to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tsites\n'); h_sites.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tages\n'); ages.to_csv(f, sep='\t', index=False)
print(f'-I- wrote {harlan_upload}: {len(h_sites)} Harlan (1993) site rows, no pole')

print(f'Sites: {len(sites)} rows; pole: {loc["pole_lat"]}/{loc["pole_lon"]} A95 '
      f'{loc["pole_alpha95"]} K {loc["pole_k"]} N {loc["pole_n_sites"]}; dir '
      f'{loc["dir_dec"]}/{loc["dir_inc"]} a95 {loc["dir_alpha95"]} k {loc["dir_k"]}')
print(f'Composite GD12_GD13_OD: {comp["dir_dec"]}/{comp["dir_inc"]} k {comp["dir_k"]} '
      f'a95 {comp["dir_alpha95"]}')
print('Sum of dir_n_samples over the pole units:', int(pole_sites['dir_n_samples'].sum()))


# ---- sensitivity checks (printed only) ---------------------------------------
def pole_of(df, recompute=False):
    if recompute:
        blk = [pmag.dia_vgp(r.dir_dec, r.dir_inc, 0, r.lat, r.lon)[:2] for r in df.itertuples()]
    else:
        blk = df[['vgp_lon', 'vgp_lat']].values.tolist()
    m = ipmag.fisher_mean(di_block=blk)
    return f"{m['inc']:.1f}/{m['dec']:.1f} A95 {m['alpha95']:.1f} K {m['k']:.1f} N {m['n']}"


print('Sensitivity:')
print('  VGPs recomputed from unit directions  :', pole_of(pole_sites, True))
for drop in (['DF'], ['GD18-20'], ['DF', 'GD18-20']):
    print(f'  without {"+".join(drop):12s}             :',
          pole_of(pole_sites[~pole_sites['site'].isin(drop)]))

print('-I- the pole matches the compilation')
from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True)
validate_upload_file(harlan_upload, tables=['locations', 'sites', 'ages'], server=True)
