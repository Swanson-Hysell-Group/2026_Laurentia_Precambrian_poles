"""Build the MagIC contribution for the ca. 1092 Ma Portage Lake Volcanics pole.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Hnat, J. S., van der Pluijm, B. A., & Van der Voo, R. (2006). Primary curvature in the
Mid-Continent Rift: Paleomagnetism of the Portage Lake Volcanics (northern Michigan, USA).
Tectonophysics 425, 71-82. doi:10.1016/j.tecto.2006.07.006 (the reference of the
contribution: the most recent published paleomagnetic study of the Portage Lake Volcanics,
whose site data are all included).

Other site data: Books, K. G. (1972). Paleomagnetism of some Lake Superior Keweenawan rocks.
U.S. Geological Survey Professional Paper 760. doi:10.3133/pp760. Foucher, M. S.
(2018). Probing the Precambrian geodynamo. PhD dissertation, Michigan Technological
University, chapter 3. doi:10.37099/mtu.dc.etdr/657.

Pole construction and dates: Swanson-Hysell, N. L., Ramezani, J., Fairchild, L. M., & Rose,
I. R. (2019). Failed rifting and fast drifting: Midcontinent Rift development, Laurentia's
rapid motion and the driver of Grenvillian orogenesis. GSA Bulletin 131, 913-940.
doi:10.1130/B31944.1 (Table 1, CA-ID-TIMS dates). Davis, D. W., & Paces, J. B. (1990). EPSL
97, 54-64. doi:10.1016/0012-821X(90)90098-I (earlier U-Pb dates).

Sources and checks
------------------
- Books (1972) Tables 2 (52 sites near Kearsarge) and 3 (17 sites northeast of Kearsarge),
  transcribed from page images: N, dip-corrected D and I, Public Land Survey System
  locations and flow attitudes. Table 1 gives pilot alternating-field data; at the 100 Oe
  cleaning level, the PL4, PL335 and PL345 values equal their Table 2 directions, so their
  k and alpha95 are entered; Books tabulates no other within-site statistics (PL8's Table 2
  direction matches none of its Table 1 steps). Coordinates are derived from the PLSS
  descriptions with BLM CadNSDI section polygons (geocode_books_plss.py). PL327 is printed
  'R. 35 W.'; R. 32 W. (Fig. 2 and neighbouring sites) is used. PL344 is printed 'T. 57 N.',
  which places it ca. 8 km NNE of its Fig. 2 neighbours; kept as printed (the effect on its
  VGP is well below 1 deg). The Table 15 unit means 'between Nos. 14-15' and 'NE of
  Kearsarge' are reproduced exactly (printed below); 'above No. 15' is reproduced without
  PL8 (291.0/35.0, K 105.5).
- Hnat et al. (2006) Table 1: site coordinates, flow attitudes (right-hand rule) and A
  (magnetite) and B (hematite) component site means in both coordinate systems. Applying
  the attitude to each in-situ A direction reproduces the tilt-corrected one, and the
  tilt-corrected A mean of the 28 sites is reproduced exactly (291.2/31.3, alpha95 5.6,
  k 24.51). The B component fails the authors' conglomerate test and is interpreted by them
  as secondary. Within-site k and alpha95 are not tabulated; for the 28 A-component sites
  they are those compiled by Veikkolainen & Pesonen (2014; doi:10.1093/gji/ggu348), which
  are identical in the previous version of this MagIC contribution (11874, 2017: 30
  tilt-corrected site means, all reproduced here), and for the B-only sites PL10 and PL28
  they are those of 11874. PL09 (inconsistent directions)
  and PL18/PL27 (conglomerate-test sites) have no site means. Site names carry the prefix
  'H_' (the paper's name is in site_alternatives).
- Foucher (2018) Tables 3.1-3.2 (Greenstone Flow): 'tilt azimuth' is the dip direction
  minus 180 (re-applying the tilt reproduces each tilt-corrected direction), and the
  author's VGPs follow from the directions to 0.2 deg and are stored. GS11 is excluded by
  the author as discordant ('b'). The tabulated alpha95 corresponds to n + 1 for the
  tabulated k at every site; values are stored as published.

Structure and interpretation
----------------------------
- One location: a row listing every site (no result), then the pole row, whose sites are
  the pole units. Following Swanson-Hysell et al. (2019), each cooling unit
  contributes one VGP: individual flows of Books (1972) and Hnat et al. (2006), and one
  combined mean each for four thick flows sampled at several localities, Kearsarge (PL54,
  PL335), Scales Creek (PL59, PL341), Ashbed (PL329, PL43, PL340, PL338, PL339, PL342) and
  Greenstone (Books PL32-PL34, PL345-PL349; Hnat PL14, PL16, PL20). A combined-flow VGP is
  the Fisher mean of its constituent site VGPs, its direction the Fisher mean of the site
  directions, its position the mean site coordinate and its sample count the sum over its
  sites. The pole is the Fisher mean of the tilt-corrected flow VGPs (single normal
  polarity).
- Swanson-Hysell et al. (2019) report 27.5/182.5 (A95 2.3, N 78). Their assembly omitted
  two Books flows (PL157, PL154) and two Greenstone Flow sites (PL32, PL345) through two
  missing commas in a site list; with these omissions the published pole is reproduced
  exactly (27.51/182.49, K 48.7). They are included here.
- Not in the pole: Books PL42 and Hnat PL33, which are not assigned to a stratigraphic
  interval of the Portage Lake Volcanics in the construction of Swanson-Hysell et al.
  (2019) ('b' rows with the reason); the Foucher (2018) Greenstone Flow sites; the
  B-component site means; and the in-situ rows.
- Hnat PL10 and PL28 yielded only the B component. As in Swanson-Hysell et al. (2019), their
  B directions enter the pole as flow VGPs (USE_HNAT_B_ONLY_SITES).
- The alternatives below are computed and printed on every run:
  USE_HNAT_B_ONLY_SITES = False   leave out the B-only Hnat PL10 and PL28;
  FOUCHER_IN_GREENSTONE = True    add Foucher's accepted sites to the Greenstone Flow mean;
  HNAT_GREENSTONE_EXTRA           Hnat sites that Foucher (2018, Table 3.3) assigns to the
                                  Greenstone Flow, e.g. ['H_PL02', 'H_PL06', 'H_PL21'].
- Methods: Books, pilot stepwise AF then a single 100 Oe (10 mT) AF cleaning step for all
  samples, sun-compass-corrected orientations: LP-DIR-AF:DE-BLANKET:DE-FM:SO-SUN. Hnat,
  stepwise thermal demagnetization, principal component analysis, magnetic compass with
  sun-compass checks: LP-DIR-T:DE-BFL:DE-FM:SO-SM. Foucher, low-temperature treatment then
  stepwise thermal or AF demagnetization, principal component analysis:
  LP-LT:LP-DIR-T:LP-DIR-AF:DE-BFL:DE-FM:SO-SM.
- Field tests: the A component passes the intraformational conglomerate test of Hnat et
  al. (2006) on rhyolite cobbles (conglomerate_test 'G+', ST-G). Books (1972) and Hnat et
  al. (2006) found no relation between declination and strike along the peninsula (no
  vertical-axis rotation); this is described, not coded as a field test.
- dir_nrm_origin: 'p' on the characteristic (Books, Hnat A, Foucher) rows, the combined
  flow rows and the B-component rows of PL10 and PL28, whose B directions enter the pole as
  in Swanson-Hysell et al. (2019); 's' on the other Hnat B-component rows, which the authors
  interpret as secondary; empty for Foucher GS11, excluded by the author as discordant.
- Ages: site rows and the all-sites row carry the bracket 1091.59-1093.37 Ma, from the
  CA-ID-TIMS dates on the Copper City and Greenstone flows (Swanson-Hysell et al., 2019),
  without a nominal age; the pole row adds the nominal 1092 Ma of the compilation. Some
  sampled flows lie below the Copper City Flow or above the Greenstone Flow. The ages table
  holds the measured U-Pb dates. Uncertainties are 2 sigma; age_sigma is 1 sigma.
"""
import os, sys
from datetime import date
import numpy as np
import pandas as pd
import pmagpy.pmag as pmag, pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(OUT))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

# ---- configuration (see docstring) ------------------------------------------------
USE_HNAT_B_ONLY_SITES = True
FOUCHER_IN_GREENSTONE = False
HNAT_GREENSTONE_EXTRA = []          # e.g. ['H_PL02', 'H_PL06', 'H_PL21']

CIT_B, CIT_H, CIT_F = '10.3133/pp760', '10.1016/j.tecto.2006.07.006', '10.37099/mtu.dc.etdr/657'
CIT_SH19, CIT_DP90 = '10.1130/B31944.1', '10.1016/0012-821X(90)90098-I'
CIT_VP14 = '10.1093/gji/ggu348'
LOC = 'Portage Lake Volcanics'
AGE, AGE_LO, AGE_HI = 1092, 1091.59, 1093.37
MC_B = 'LP-DIR-AF:DE-BLANKET:DE-FM:SO-SUN'
MC_H = 'LP-DIR-T:DE-BFL:DE-FM:SO-SM'
MC_F = 'LP-LT:LP-DIR-T:LP-DIR-AF:DE-BFL:DE-FM:SO-SM'
CHRM = 'characteristic'
HEM = 'B hematite'

# ---- Books (1972) Tables 2 and 3 --------------------------------------------------
# site, N samples, D, I (dip-corrected), flow name (as printed), interval code
INTERVAL = {
    'b14': 'below conglomerate No. 14 near Kearsarge (Table 2)',
    '1415': 'between conglomerate Nos. 14 and 15 near Kearsarge (Table 2)',
    'a15': 'above conglomerate No. 15 near Kearsarge (Table 2)',
    'ne': 'northeast of Kearsarge (Table 3)',
    'ne1415': ('northeast of Kearsarge (Table 3); footnoted by Books as in the anomalous '
               'interval between conglomerate Nos. 14 and 15'),
}
BOOKS = [
    ('PL150', 4, 284.4, 33.0, None, 'b14'),
    ('PL50', 5, 284.2, 19.9, 'Iroquois Flow', 'b14'),
    ('PL331', 5, 283.3, 35.3, None, 'b14'),
    ('PL344', 3, 294.7, 38.2, None, 'b14'),
    ('PL51', 3, 290.9, 24.8, 'Osceola Flow', 'b14'),
    ('PL330', 5, 286.8, 21.0, None, 'b14'),
    ('PL52', 5, 287.4, 32.9, None, 'b14'),
    ('PL323', 4, 289.6, 30.6, None, 'b14'),
    ('PL53', 5, 300.8, 24.6, None, 'b14'),
    ('PL324', 5, 293.0, 35.0, None, 'b14'),
    ('PL335', 4, 296.1, 33.7, 'Kearsarge Flow', 'b14'),
    ('PL54', 5, 285.6, 32.0, 'Kearsarge Flow', 'b14'),
    ('PL55', 5, 291.1, 48.8, None, 'b14'),
    ('PL56', 5, 285.6, 51.5, None, 'b14'),
    ('PL326', 5, 279.8, 50.0, None, 'b14'),
    ('PL327', 4, 283.8, 41.5, None, 'b14'),
    ('PL57', 4, 283.6, 39.6, None, 'b14'),
    ('PL58', 4, 290.9, 30.2, None, 'b14'),
    ('PL59', 4, 290.3, 32.5, 'Scales Creek Flow', 'b14'),
    ('PL60', 4, 288.5, 40.0, None, 'b14'),
    ('PL325', 5, 293.2, 33.6, None, 'b14'),
    ('PL61', 4, 294.2, 31.7, None, 'b14'),
    ('PL343', 5, 285.7, 37.1, 'Copper City Flow', 'b14'),
    ('PL35', 5, 264.9, 45.6, None, '1415'),
    ('PL7', 4, 294.6, 45.2, None, '1415'),
    ('PL6', 4, 274.7, 45.2, None, '1415'),
    ('PL5', 5, 280.8, 49.7, None, '1415'),
    ('PL4', 6, 261.0, 43.2, None, '1415'),
    ('PL3', 5, 279.5, 36.6, None, '1415'),
    ('PL1', 5, 265.6, 51.6, None, '1415'),
    ('PL44', 3, 287.9, 29.6, None, 'a15'),
    ('PL333', 5, 281.8, 28.8, None, 'a15'),
    ('PL49', 5, 290.1, 27.5, None, 'a15'),
    ('PL329', 3, 286.1, 24.4, 'Ashbed Flow', 'a15'),
    ('PL43', 4, 293.7, 38.1, 'Ashbed Flow', 'a15'),
    ('PL27', 4, 282.8, 41.5, None, 'a15'),
    ('PL26', 5, 285.9, 33.6, None, 'a15'),
    ('PL25', 5, 279.3, 49.7, None, 'a15'),
    ('PL24', 4, 280.2, 35.7, None, 'a15'),
    ('PL22', 6, 291.4, 43.6, None, 'a15'),
    ('PL20', 5, 295.3, 40.2, None, 'a15'),
    ('PL19', 3, 299.0, 31.7, None, 'a15'),
    ('PL14', 5, 294.7, 32.0, None, 'a15'),
    ('PL13', 5, 296.9, 28.2, None, 'a15'),
    ('PL12', 5, 297.8, 33.6, None, 'a15'),
    ('PL11', 5, 293.6, 30.3, None, 'a15'),
    ('PL10', 5, 293.6, 33.7, None, 'a15'),
    ('PL9', 4, 297.6, 40.8, None, 'a15'),
    ('PL8', 5, 297.1, 45.5, None, 'a15'),
    ('PL32', 5, 296.4, 32.0, 'Greenstone Flow', 'a15'),
    ('PL33', 5, 291.0, 37.2, 'Greenstone Flow', 'a15'),   # Fig. 2 places PL33/PL34 in the
    ('PL34', 4, 293.7, 39.1, 'Greenstone Flow', 'a15'),   # Greenstone Flow (not printed in Table 2)
    ('PL340', 5, 284.8, 27.9, 'Ashbed Flow', 'ne'),
    ('PL338', 4, 286.9, 19.7, 'Ashbed Flow', 'ne'),
    ('PL339', 4, 294.6, 29.8, 'Ashbed Flow', 'ne'),
    ('PL342', 5, 284.5, 36.8, 'Ashbed Flow', 'ne'),
    ('PL349', 4, 274.6, 49.1, 'Greenstone Flow', 'ne'),
    ('PL348', 4, 315.6, 33.6, 'Greenstone Flow', 'ne'),
    ('PL347', 4, 301.0, 33.4, 'Greenstone Flow', 'ne'),
    ('PL346', 4, 288.7, 30.9, 'Greenstone Flow', 'ne'),
    ('PL345', 5, 281.2, 38.3, 'Greenstone Flow', 'ne'),
    ('PL158', 5, 283.0, 38.9, None, 'ne1415'),
    ('PL160', 4, 283.0, 44.3, None, 'ne1415'),
    ('PL159', 4, 284.3, 48.8, None, 'ne1415'),
    ('PL157', 5, 254.7, 40.4, None, 'ne1415'),
    ('PL341', 5, 287.9, 34.9, 'Scales Creek Flow', 'ne'),
    ('PL154', 5, 274.2, 33.1, None, 'ne'),
    ('PL153', 6, 286.2, 41.0, None, 'ne'),
    ('PL42', 4, 326.7, 19.5, None, 'ne'),
]
# Table 1, H = 100 Oe (the cleaning level used for Tables 2-3): K, alpha95
BOOKS_T1 = {'PL4': (204.6, 4.7), 'PL335': (762.4, 3.3), 'PL345': (104.7, 7.5)}

# PLSS location (Michigan Meridian): site, ft, N/S, ft, E/W, from corner, sec, T (N),
# R (W), strike N..E, dip, dip quadrant, lat, lon (from geocode_books_plss.py)
BOOKS_LOC = [
    ('PL150', 700, 'N', 1100, 'W', 'SE', 31, 57, 32, 37, 38.5, 'NW', 47.28801, -88.40955),
    ('PL50', 2050, 'S', 2700, 'W', 'SE', 6, 56, 32, 35, 40, 'NW', 47.26584, -88.41571),
    ('PL331', 1950, 'S', 2350, 'W', 'NE', 6, 56, 32, 38, 40, 'NW', 47.28071, -88.41459),
    ('PL344', 350, 'S', 950, 'E', 'NW', 7, 57, 32, 38, 40, 'NW', 47.35742, -88.42185),
    ('PL51', 850, 'S', 100, 'W', 'NE', 6, 56, 32, 40, 41, 'NW', 47.28374, -88.40551),
    ('PL330', 725, 'N', 2500, 'W', 'SE', 6, 56, 32, 33, 40, 'NW', 47.27349, -88.41491),
    ('PL52', 1300, 'S', 1700, 'E', 'NW', 7, 56, 32, 32, 40, 'NW', 47.26787, -88.41887),
    ('PL323', 2150, 'S', 1850, 'E', 'NW', 7, 56, 32, 34, 40, 'NW', 47.26553, -88.41826),
    ('PL53', 1500, 'S', 2100, 'E', 'NW', 7, 56, 32, 32, 40, 'NW', 47.26732, -88.41725),
    ('PL324', 1900, 'S', 2150, 'W', 'NE', 7, 56, 32, 31, 40, 'NW', 47.26626, -88.41349),
    ('PL335', 2250, 'N', 1900, 'E', 'SW', 27, 57, 32, 43, 38, 'NW', 47.30672, -88.35527),
    ('PL54', 1350, 'S', 1500, 'W', 'NE', 7, 56, 32, 31, 41, 'NW', 47.26777, -88.41087),
    ('PL55', 1850, 'S', 1300, 'W', 'NE', 7, 56, 32, 31, 41.5, 'NW', 47.26640, -88.41006),
    ('PL56', 1800, 'S', 1350, 'W', 'NE', 7, 56, 32, 31, 41.5, 'NW', 47.26653, -88.41026),
    ('PL326', 2500, 'N', 200, 'E', 'SW', 8, 56, 32, 27.5, 40, 'NW', 47.26400, -88.40423),
    ('PL327', 2350, 'N', 600, 'E', 'SW', 8, 56, 32, 27.5, 40, 'NW', 47.26359, -88.40261),
    ('PL57', 2750, 'S', 800, 'E', 'NW', 8, 56, 32, 26, 45, 'NW', 47.26391, -88.40159),
    ('PL58', 2760, 'S', 800, 'E', 'NW', 8, 56, 32, 26, 45, 'NW', 47.26389, -88.40159),
    ('PL59', 2600, 'S', 1200, 'E', 'NW', 8, 56, 32, 27, 46, 'NW', 47.26433, -88.39998),
    ('PL60', 2750, 'S', 1300, 'E', 'NW', 8, 56, 32, 27, 46, 'NW', 47.26391, -88.39957),
    ('PL325', 1300, 'S', 100, 'W', 'NE', 7, 56, 32, 25, 44, 'NW', 47.26791, -88.40522),
    ('PL61', 3450, 'S', 2350, 'E', 'NW', 8, 56, 32, 22, 49, 'NW', 47.26198, -88.39534),
    ('PL343', 250, 'S', 2350, 'E', 'NW', 17, 56, 32, 17.5, 52, 'NW', 47.25642, -88.39555),
    ('PL35', 2150, 'N', 1175, 'W', 'SE', 31, 57, 32, 38, 38, 'NW', 47.29201, -88.40985),
    ('PL7', 1350, 'N', 1850, 'W', 'SE', 31, 57, 32, 37.5, 38, 'NW', 47.28980, -88.41258),
    ('PL6', 2000, 'N', 1150, 'W', 'SE', 31, 57, 32, 38, 37.5, 'NW', 47.29159, -88.40975),
    ('PL5', 2100, 'N', 1200, 'W', 'SE', 31, 57, 32, 38, 37.5, 'NW', 47.29187, -88.40995),
    ('PL4', 750, 'N', 2350, 'W', 'SE', 31, 57, 32, 37, 38, 'NW', 47.28815, -88.41460),
    ('PL3', 700, 'N', 2200, 'W', 'SE', 31, 57, 32, 37, 38, 'NW', 47.28801, -88.41399),
    ('PL1', 0, 'N', 2200, 'W', 'SE', 31, 57, 32, 37, 38.5, 'NW', 47.28608, -88.41399),
    ('PL44', 1250, 'S', 0, 'E', 'NW', 1, 56, 33, 37, 34.5, 'NW', 47.28247, -88.44697),
    ('PL333', 2450, 'N', 900, 'W', 'SE', 36, 57, 33, 34, 33.5, 'NW', 47.29275, -88.42946),
    ('PL49', 3350, 'N', 2200, 'W', 'SE', 36, 56, 33, 35, 35, 'NW', 47.20883, -88.43444),
    ('PL329', 1400, 'N', 2250, 'W', 'SE', 20, 57, 32, 39, 27.5, 'NW', 47.31862, -88.39289),
    ('PL43', 2050, 'N', 450, 'W', 'SE', 36, 57, 33, 38, 36, 'NW', 47.29165, -88.42764),
    ('PL27', 2750, 'N', 2950, 'W', 'SE', 31, 57, 32, 37, 35.5, 'NW', 47.29366, -88.41702),
    ('PL26', 2900, 'N', 3350, 'W', 'SE', 31, 57, 32, 37, 36, 'NW', 47.29408, -88.41863),
    ('PL25', 2650, 'N', 3300, 'W', 'SE', 31, 57, 32, 37, 36.5, 'NW', 47.29339, -88.41843),
    ('PL24', 2550, 'N', 3250, 'W', 'SE', 31, 57, 32, 37, 36.5, 'NW', 47.29311, -88.41823),
    ('PL22', 2200, 'N', 3200, 'W', 'SE', 31, 57, 32, 37.5, 37, 'NW', 47.29215, -88.41803),
    ('PL20', 2150, 'N', 3000, 'W', 'SE', 31, 57, 32, 37.5, 37, 'NW', 47.29201, -88.41722),
    ('PL19', 1950, 'N', 2975, 'W', 'SE', 31, 57, 32, 37.5, 37, 'NW', 47.29146, -88.41712),
    ('PL14', 1275, 'N', 2950, 'W', 'SE', 31, 57, 32, 37, 37.5, 'NW', 47.28960, -88.41702),
    ('PL13', 1250, 'N', 2900, 'W', 'SE', 31, 57, 32, 38, 37.5, 'NW', 47.28953, -88.41682),
    ('PL12', 1125, 'N', 2875, 'W', 'SE', 31, 57, 32, 37.5, 37.5, 'NW', 47.28918, -88.41672),
    ('PL11', 1110, 'N', 2850, 'W', 'SE', 31, 57, 32, 38, 38, 'NW', 47.28914, -88.41661),
    ('PL10', 1100, 'N', 2825, 'W', 'SE', 31, 57, 32, 38, 38, 'NW', 47.28911, -88.41651),
    ('PL9', 1200, 'N', 2800, 'W', 'SE', 31, 57, 32, 37.5, 38, 'NW', 47.28939, -88.41641),
    ('PL8', 1050, 'N', 2800, 'W', 'SE', 31, 57, 32, 38, 38, 'NW', 47.28898, -88.41641),
    ('PL32', 600, 'N', 3700, 'W', 'SE', 29, 57, 32, 46, 35.5, 'NW', 47.30222, -88.39873),
    ('PL33', 500, 'N', 3650, 'W', 'SE', 29, 57, 32, 46, 35.5, 'NW', 47.30195, -88.39852),
    ('PL34', 350, 'N', 3600, 'W', 'SE', 29, 57, 32, 46, 35.5, 'NW', 47.30153, -88.39832),
    ('PL340', 650, 'N', 2700, 'W', 'SE', 8, 58, 30, 76, 26, 'NW', 47.43260, -88.14172),
    ('PL338', 100, 'S', 2750, 'W', 'NE', 30, 58, 31, 61, 28, 'NW', 47.40143, -88.29032),
    ('PL339', 1700, 'S', 950, 'E', 'NW', 21, 58, 31, 70, 27.5, 'NW', 47.41159, -88.25419),
    ('PL342', 600, 'S', 250, 'E', 'NW', 12, 58, 29, 77.5, 22, 'NW', 47.44395, -87.94003),
    ('PL349', 1500, 'S', 100, 'W', 'NE', 30, 58, 31, 77, 24, 'NW', 47.39757, -88.27960),
    ('PL348', 600, 'S', 4150, 'W', 'NE', 16, 58, 30, 77, 24, 'NW', 47.42938, -88.12637),
    ('PL347', 600, 'S', 2500, 'W', 'NE', 16, 58, 30, 77, 24, 'NW', 47.42938, -88.11970),
    ('PL346', 1000, 'S', 2000, 'W', 'NE', 16, 58, 30, 77, 24, 'NW', 47.42828, -88.11767),
    ('PL345', 2100, 'S', 160, 'W', 'NE', 16, 58, 30, 77, 24, 'NW', 47.42525, -88.11023),
    ('PL158', 2250, 'N', 550, 'W', 'SE', 16, 58, 30, 79, 24, 'NW', 47.42278, -88.11181),
    ('PL160', 2150, 'N', 650, 'W', 'SE', 16, 58, 30, 79, 25, 'NW', 47.42250, -88.11222),
    ('PL159', 2000, 'N', 500, 'W', 'SE', 16, 58, 30, 79, 25, 'NW', 47.42209, -88.11161),
    ('PL157', 1350, 'N', 300, 'E', 'SW', 15, 58, 30, 79, 25, 'NW', 47.42030, -88.10837),
    ('PL341', 1100, 'S', 400, 'W', 'NE', 25, 58, 30, 74.5, 42, 'NW', 47.39917, -88.04723),
    ('PL154', 2400, 'N', 2400, 'E', 'SW', 30, 58, 29, 70, 56, 'NW', 47.39427, -88.03605),
    ('PL153', 800, 'N', 1950, 'E', 'SW', 30, 58, 29, 71.5, 59, 'NW', 47.38986, -88.03787),
    ('PL42', 1000, 'S', 2050, 'E', 'NW', 32, 58, 29, 79, 63, 'N', 47.38485, -88.01715),
]

# ---- Hnat et al. (2006) Table 1 ---------------------------------------------------
# site, lat, lon, strike (right-hand rule), dip, component, n accepted, n studied,
# D in situ, D corr, I in situ, I corr
HNAT = [
    ('PL01', 47.28, -88.41, 232, 43, 'A', 8, 10, 249.2, 302.8, 74.9, 40.8),
    ('PL02', 47.30, -88.40, 224, 33, 'A', 8, 8, 272.3, 291.5, 60.9, 32.3),
    ('PL03', 47.31, -88.38, 226, 31, 'A', 8, 9, 235.5, 274.3, 61.9, 45.7),
    ('PL03', 47.31, -88.38, 226, 31, 'B', 8, 9, 217.8, 266.3, 61.8, 52.2),
    ('PL04', 47.31, -88.38, 218, 42, 'A', 7, 8, 240.4, 270.3, 53.8, 26.7),
    ('PL04', 47.31, -88.38, 218, 42, 'B', 8, 8, 226.5, 263.5, 53.3, 32.5),
    ('PL05', 47.32, -88.38, 228, 45, 'A', 6, 8, 260.7, 298.2, 70.1, 32.3),
    ('PL06', 47.32, -88.37, 223, 35, 'A', 7, 7, 295.5, 302.6, 56.3, 22.2),
    ('PL07', 47.43, -88.21, 252, 41, 'A', 6, 7, 288.5, 306.4, 45.7, 15.5),
    ('PL07', 47.43, -88.21, 252, 41, 'B', 6, 7, 290.8, 308.8, 47.5, 16.2),
    ('PL08', 47.19, -88.48, 220, 41, 'A', 7, 8, 225.4, 276.0, 65.0, 41.1),
    ('PL08', 47.19, -88.48, 220, 41, 'B', 7, 8, 212.2, 274.8, 66.5, 46.7),
    ('PL10', 47.39, -88.03, None, None, 'B', 5, 7, 225.9, 296.5, 44.5, 35.8),
    ('PL11', 47.34, -88.34, 235, 35, 'A', 5, 6, 253.1, 291.0, 63.6, 40.9),
    ('PL11', 47.34, -88.34, 235, 35, 'B', 5, 6, 241.9, 295.1, 71.6, 48.6),
    ('PL12', 47.14, -88.58, 215, 56, 'A', 5, 7, 100.9, 316.2, 72.2, 49.8),
    ('PL12', 47.14, -88.58, 215, 56, 'B', 5, 7, 94.8, 314.7, 76.4, 45.4),
    ('PL13', 47.39, -88.27, 245, 41, 'A', 7, 8, 231.1, 270.0, 44.0, 39.6),
    ('PL13', 47.39, -88.27, 245, 41, 'B', 8, 8, 236.8, 281.7, 52.2, 40.8),
    ('PL14', 47.43, -87.98, 269, 32, 'A', 9, 10, 268.8, 288.9, 34.5, 28.8),
    ('PL15', 47.42, -88.10, 259, 33, 'A', 8, 8, 245.6, 280.3, 46.5, 44.0),
    ('PL15', 47.42, -88.10, 259, 33, 'B', 8, 8, 244.0, 279.6, 46.8, 45.1),
    ('PL16', 47.40, -88.28, 233, 22, 'A', 8, 8, 268.8, 280.2, 41.8, 27.0),
    ('PL17', 47.37, -88.16, 242, 42, 'A', 7, 7, 238.3, 298.1, 66.4, 44.3),
    ('PL17', 47.37, -88.16, 242, 42, 'B', 5, 7, 217.4, 289.5, 62.8, 52.0),
    ('PL19', 47.08, -88.64, 225, 61, 'A', 8, 10, 237.5, 283.1, 59.1, 18.6),
    ('PL19', 47.08, -88.64, 225, 61, 'B', 9, 10, 222.0, 279.4, 58.4, 25.9),
    ('PL20', 47.43, -88.04, 255, 33, 'A', 7, 7, 268.8, 290.1, 41.5, 27.3),
    ('PL21', 47.41, -88.18, 250, 35, 'A', 7, 7, 253.9, 285.4, 48.7, 36.1),
    ('PL21', 47.41, -88.18, 250, 35, 'B', 7, 7, 244.8, 286.5, 54.7, 44.3),
    ('PL22', 47.41, -87.71, 281, 26, 'A', 5, 6, 277.6, 299.2, 41.1, 37.6),
    ('PL22', 47.41, -87.71, 281, 26, 'B', 4, 6, 278.8, 286.9, 37.7, 37.7),
    ('PL23', 47.45, -87.87, 272, 33, 'A', 9, 9, 271.0, 290.5, 32.6, 27.4),
    ('PL24', 47.11, -88.58, 222, 56, 'A', 10, 10, 271.2, 304.9, 80.3, 26.5),
    ('PL24', 47.11, -88.58, 222, 56, 'B', 9, 10, 236.9, 306.2, 84.9, 32.5),
    ('PL25', 47.06, -88.66, 229, 64, 'A', 7, 8, 155.7, 310.3, 68.7, 46.1),
    ('PL26', 46.93, -88.83, 215, 55, 'A', 7, 8, 248.9, 279.6, 60.1, 15.6),
    ('PL26', 46.93, -88.83, 215, 55, 'B', 8, 8, 232.6, 278.7, 65.0, 24.5),
    ('PL28', 46.81, -89.00, None, None, 'B', 9, 9, 243.4, 288.8, 66.4, 42.9),
    ('PL29', 46.78, -89.05, 230, 35, 'A', 4, 10, 286.8, 301.5, 58.8, 26.9),
    ('PL29', 46.78, -89.05, 230, 35, 'B', 10, None, 260.3, 288.0, 59.4, 33.9),
    ('PL30', 46.77, -89.10, 245, 32, 'A', 7, 8, 298.1, 301.0, 21.8, -4.5),
    ('PL30', 46.77, -89.10, 245, 32, 'B', 8, 8, 253.1, 289.5, 58.2, 43.0),
    ('PL31', 46.70, -89.23, 250, 42, 'A', 7, 8, 234.9, 268.0, 37.2, 36.0),
    ('PL31', 46.70, -89.23, 250, 42, 'B', 7, 8, 229.1, 268.3, 40.6, 41.7),
    ('PL32', 46.66, -89.39, 255, 51, 'A', 4, 8, 269.0, 301.9, 48.7, 20.4),
    ('PL32', 46.66, -89.39, 255, 51, 'B', 7, 8, 265.6, 295.7, 43.2, 19.1),
    ('PL33', 46.59, -89.59, 261, 42, 'A', 7, 10, 276.9, 291.7, 28.8, 11.4),
    ('PL33', 46.59, -89.59, 261, 42, 'B', 4, 10, 265.5, 307.3, 55.8, 35.8),
]
# Within-site k, alpha95 (not tabulated by Hnat et al.): for the A-component sites as
# compiled by Veikkolainen & Pesonen (2014) and identical in the previous version of this
# MagIC contribution (11874, 2017); for the B-only sites PL10 and PL28 from 11874 only
HNAT_STATS = {
    'PL01': (51.9, 7.8), 'PL02': (23.2, 11.8), 'PL03': (63.4, 7.0), 'PL04': (34.7, 10.4),
    'PL05': (19.3, 15.7), 'PL06': (20.1, 13.8), 'PL07': (71.1, 8.0), 'PL08': (71.4, 7.2),
    'PL11': (50.2, 10.9), 'PL12': (30.6, 14.0), 'PL13': (23.9, 12.6), 'PL14': (93.1, 5.4),
    'PL15': (128.1, 4.9), 'PL16': (159.5, 4.4), 'PL17': (73.4, 7.1), 'PL19': (23.3, 11.7),
    'PL20': (55.3, 8.2), 'PL21': (258.8, 3.8), 'PL22': (111.4, 7.3), 'PL23': (88.9, 5.5),
    'PL24': (77.6, 5.5), 'PL25': (25.1, 12.3), 'PL26': (37.2, 10.0), 'PL29': (20.7, 20.7),
    'PL30': (21.0, 13.5), 'PL31': (43.6, 9.2), 'PL32': (31.4, 16.7), 'PL33': (27.9, 11.6),
}
HNAT_STATS_B = {'PL10': (34.2, 13.3), 'PL28': (321.8, 2.9)}

# ---- Foucher (2018) Tables 3.1 and 3.2 ------------------------------------------
# site, lat, lon(W), unit, depth (m, normalized), area, tilt azimuth, tilt dip,
# n, N, Dg, Ig, Ds, Is, a95, k, Plat, Plong, dp, dm
FOUCHER = [
    ('GS03', 47.397, 88.285, 'UO', 93, 'Phoenix', 151, 25, 5, 8, 240.0, 69.9, 289.7, 58.6, 8.3, 69, 40.0, 199.7, 9, 12),
    ('GS04', 47.397, 88.284, 'UO', 98, 'Phoenix', 151, 25, 5, 8, 245.6, 64.8, 285.2, 53.7, 8.2, 71, 34.1, 197.2, 8, 11),
    ('GS02', 47.395, 88.277, 'UO', 100, 'Phoenix', 151, 25, 6, 10, 232.9, 55.7, 267.4, 51.5, 3.6, 285, 21.5, 206.4, 3, 5),
    ('GS05', 47.397, 88.284, 'UO', 107, 'Phoenix', 151, 25, 5, 10, 250.9, 51.6, 276.0, 41.7, 8.5, 66, 21.4, 194.5, 6, 10),
    ('GS06', 47.397, 88.284, 'UO', 111, 'Phoenix', 151, 25, 5, 9, 245.2, 67.9, 289.0, 55.9, 8.6, 64, 37.9, 197.1, 9, 12),
    ('GS19', 47.443, 87.868, 'PC', 175, 'Copper Harbor', 183, 30, 7, 8, 259.2, 45.6, 290.4, 44.6, 6.3, 80, 32.5, 186.8, 5, 8),
    ('GS18', 47.431, 87.982, 'PC', 276, 'Medora', 178, 25, 13, 20, 271.3, 36.9, 288.3, 31.7, 3.7, 117, 24.9, 180.6, 2, 4),
    ('GS01', 47.397, 88.284, 'LO', 315, 'Phoenix', 151, 25, 7, 10, 264.5, 45.8, 282.0, 32.2, 4.9, 133, 20.8, 185.2, 3, 6),
    ('GS13', 47.41, 88.2, 'LO', 319, 'Delaware', 177, 22, 5, 7, 284.9, 48.6, 303.7, 38.3, 7.3, 88, 38.3, 172.2, 5, 9),
    ('GS12', 47.41, 88.2, 'LO', 344, 'Delaware', 177, 22, 5, 7, 258.1, 30.6, 271.5, 31.5, 9.7, 51, 13.4, 192.5, 6, 11),
    ('GS11', 47.41, 88.2, 'LO', 345, 'Delaware', 177, 22, 5, 7, 315.7, 69.4, 335.7, 50.3, 11.8, 34, 65.2, 149.2, 11, 16),
    ('GS14', 47.425, 88.123, 'LO', 349, 'Delaware', 177, 22, 5, 7, 258.3, 50.9, 285.0, 49.1, 7.4, 87, 31.3, 193.5, 6, 10),
    ('GS07', 47.392, 88.278, 'LO', 366, 'Central', 164, 28, 5, 7, 257.1, 59.2, 293.9, 48.2, 4.8, 201, 36.8, 186.8, 4, 6),
    ('GS08', 47.392, 88.278, 'LO', 372, 'Central', 164, 28, 6, 7, 252.4, 54.1, 286.0, 46.3, 3.6, 297, 30.4, 190.8, 3, 5),
    ('GS09', 47.41, 88.2, 'LO', 379, 'Central', 164, 28, 6, 6, 249.6, 55.3, 285.5, 48.3, 4.2, 218, 31.2, 192.6, 4, 6),
    ('GS17', 47.425, 88.123, 'LO', 388, 'Phoenix', 151, 25, 5, 10, 224.4, 45.1, 250.8, 46.7, 12.9, 29, 8.5, 214.2, 11, 17),
    ('GS16', 47.426, 88.123, 'LO', 402, 'Phoenix', 151, 25, 5, 7, 228.4, 50.5, 258.9, 49.3, 7.7, 80, 14.9, 210.3, 7, 10),
]
F_UNIT = {'UO': 'upper ophite', 'PC': 'pegmatitic center', 'LO': 'lower ophite'}

# ---- pole-construction groups (Swanson-Hysell et al. 2019) ------------------------
CC_TO_GS = ['PL343', 'PL61', 'PL325', 'PL60', 'PL58', 'PL57', 'PL327', 'PL326', 'PL56', 'PL55',
            'PL324', 'PL53', 'PL323', 'PL52', 'PL330', 'PL51', 'PL344', 'PL331', 'PL50',
            'PL150', 'PL1', 'PL3', 'PL6', 'PL5', 'PL4', 'PL7', 'PL35', 'PL158', 'PL160',
            'PL159', 'PL157', 'PL154', 'PL153']
GS_TO_16 = ['PL8', 'PL9', 'PL10', 'PL11', 'PL12', 'PL13', 'PL14', 'PL19', 'PL20', 'PL22',
            'PL24', 'PL25', 'PL26', 'PL27']
ABOVE_16 = ['PL49', 'PL333', 'PL44']
H_BELOW_CC = ['H_PL10', 'H_PL17']
H_CC_TO_GS = ['H_PL15', 'H_PL21', 'H_PL13', 'H_PL11', 'H_PL06', 'H_PL04', 'H_PL03', 'H_PL02',
              'H_PL01', 'H_PL08', 'H_PL24', 'H_PL25', 'H_PL19', 'H_PL26', 'H_PL28', 'H_PL29',
              'H_PL30', 'H_PL31', 'H_PL32']
H_GS_TO_TOP = ['H_PL22', 'H_PL23', 'H_PL07', 'H_PL05', 'H_PL12']
FLOWS = {   # combined cooling units: Books sites, Hnat sites
    'Kearsarge Flow': (['PL54', 'PL335'], []),
    'Greenstone Flow': (['PL34', 'PL33', 'PL32', 'PL345', 'PL346', 'PL347', 'PL348', 'PL349'],
                        ['H_PL14', 'H_PL16', 'H_PL20']),
    'Scales Creek Flow': (['PL59', 'PL341'], []),
    'Ashbed Flow': (['PL329', 'PL43', 'PL340', 'PL338', 'PL339', 'PL342'], []),
}
EXCLUDED = {
    'PL42': ('Not in the pole: the site is not assigned to a stratigraphic interval of the '
             'Portage Lake Volcanics in the pole construction of Swanson-Hysell et al. '
             '(2019); it has the steepest flow dip (63 degrees) of the study and a '
             'declination ca. 38 degrees east of the mean direction.'),
    'H_PL33': ('Not in the pole: the site is treated in the pole construction of '
               'Swanson-Hysell et al. (2019) as lying outside the Portage Lake Volcanics; it '
               'is the southwesternmost site of the study.'),
    'GS11': ('Not in the pole: the direction is discordant from the other Greenstone Flow '
             'sites, and the author excludes it from the group means.'),
}
GEOG = dict(continent_ocean='North America', country='United States of America',
            terranes='Laurentia', state_province='Michigan')


def vgp(dec, inc, a95, lat, lon):
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95 if a95 is not None else 0., lat, lon)
    r = lambda x: round(float(x), 1)
    return r(plat), r(plon), (r(dp) if a95 else None), (r(dm) if a95 else None)


def ft(x):
    return f'{x:,}'


rows = []


def add(**kw):
    base = {'location': LOC, 'result_type': 'i', 'result_quality': 'g',
            'geologic_classes': 'Extrusive', 'geologic_types': 'Lava Flow',
            'lithologies': 'Basalt', 'age_low': AGE_LO, 'age_high': AGE_HI,
            'age_unit': 'Ma', 'dir_polarity': 'n', 'dir_nrm_origin': 'p'}
    base.update(kw)
    rows.append(base)


# ---- Books sites ---------------------------------------------------------------
loc_b = {r[0]: r for r in BOOKS_LOC}
flow_of = {s: f for f, (bs, hs) in FLOWS.items() for s in bs + hs}
flow_of.update({h: 'Greenstone Flow' for h in HNAT_GREENSTONE_EXTRA})
if FOUCHER_IN_GREENSTONE:
    flow_of.update({f[0]: 'Greenstone Flow' for f in FOUCHER if f[0] != 'GS11'})
for site, n, dec, inc, flow, ivl in BOOKS:
    (_, fns, ns, few, ew, corner, sec, t, rng, strike, dip, q, lat, lon) = loc_b[site]
    k, a95 = BOOKS_T1.get(site, (None, None))
    plat, plon, dp, dm = vgp(dec, inc, a95, lat, lon)
    dipdir = (strike - 90) % 360
    where = (f'{ft(fns)} ft {"north" if ns == "N" else "south"}, {ft(few)} ft '
             f'{"east" if ew == "E" else "west"} of {corner} corner sec. {sec}, T. {t} N., '
             f'R. {rng} W.')
    if site == 'PL44':
        where = 'Section line, 1,250 ft south of NW corner sec. 1, T. 56 N., R. 33 W.'
    d = (f'Lava flow of the Portage Lake Lava Series (Portage Lake Volcanics), '
         f'{INTERVAL[ivl]} of Books (1972)' + (f'; {flow}' if flow else '') + '. '
         f'Location {where}; coordinates derived from this Public Land Survey System '
         f'description. Direction corrected for the flow attitude (strike N. {strike} E., '
         f'dip {dip} {q}) after blanket alternating-field cleaning at 100 Oe (10 mT), the '
         f'level chosen from pilot stepwise demagnetization.')
    if site in BOOKS_T1:
        d += ' Within-site statistics from the 100 Oe pilot data (Table 1).'
    else:
        d += ' Within-site statistics not reported.'
    if site == 'PL327':
        d += ' The range is printed as R. 35 W. in the paper; R. 32 W. is used.'
    if site == 'PL344':
        d += (' The printed township (T. 57 N.) places the site ca. 8 km north-northeast of '
              'its stratigraphic neighbours in the Kearsarge section.')
    if site in ('PL33', 'PL34'):
        d += ' Placed in the Greenstone Flow in the stratigraphic column of Books (1972, fig. 2).'
    if site in flow_of:
        d += f' Combined with the other sites of the {flow_of[site]} into one flow mean (site {flow_of[site]}).'
    q_ = 'g'
    if site in EXCLUDED:
        q_, d = 'b', d + ' ' + EXCLUDED[site]
    add(site=site, citations=CIT_B, method_codes=MC_B, result_quality=q_,
        lat=lat, lon=round(lon % 360, 5), bed_dip=dip, bed_dip_direction=dipdir,
        dir_comp_name=CHRM, dir_tilt_correction=100, dir_dec=dec, dir_inc=inc,
        dir_k=k, dir_alpha95=a95, dir_n_samples=n,
        vgp_lat=plat, vgp_lon=plon, vgp_dp=dp, vgp_dm=dm, description=d)

# ---- Hnat sites -----------------------------------------------------------------
for (s, lat, lon, strike, dip, comp, n, n0, dg, dc, ig, ic) in HNAT:
    site = 'H_' + s
    lon_e = round(lon % 360, 2)
    if comp == 'A':
        k, a95 = HNAT_STATS[s]
        cname = CHRM
        d = (f'Lava flow of the Portage Lake Volcanics, site {s} of Hnat et al. (2006, '
             f'Table 1). A component (magnetite; laboratory unblocking temperatures up to '
             f'580 C) from principal-component analysis of stepwise thermal '
             f'demagnetization.')
        stat_note = (' Within-site k and alpha95 are not tabulated in the paper; values are '
                     'as compiled by Veikkolainen and Pesonen (2014) and in the previous '
                     'version of this MagIC contribution (11874).')
    else:
        k, a95 = HNAT_STATS_B.get(s, (None, None))
        cname = HEM
        d = (f'Lava flow of the Portage Lake Volcanics, site {s} of Hnat et al. (2006, '
             f'Table 1). B component (hematite; unblocking above 580 C), interpreted by '
             f'the authors as a secondary magnetization: it fails their intraformational '
             f'conglomerate test.')
        stat_note = (' Within-site k and alpha95 are not tabulated in the paper; values are '
                     'those of the previous version of this MagIC contribution (11874).'
                     if s in HNAT_STATS_B else ' Within-site statistics not reported.')
    if strike is not None:
        d += f' Flow attitude from flow tops: strike {strike}, dip {dip} (right-hand rule).'
    else:
        d += ' No flow attitude is tabulated; the tilt-corrected direction is as published.'
    if comp == 'B' and s == 'PL22':
        d += (' Applying the tabulated flow attitude to the in-situ B direction gives ca. '
              '297.9/34.3 rather than the tabulated tilt-corrected 286.9/37.7, whose '
              'inclination equals the in-situ value; one of the tabulated values may be in '
              'error. Values are stored as published.')
    b_in_pole = comp == 'B' and s in ('PL10', 'PL28')
    if b_in_pole:
        d += (' Only the B component was isolated at this site. ' +
              ('This direction is used as the flow VGP in the Portage Lake Volcanics pole, '
               'as in Swanson-Hysell et al. (2019), and is treated as primary here; Hnat et al. '
               '(2006) interpret the hematite-borne B component as secondary.' if USE_HNAT_B_ONLY_SITES else
               'It is not used in the pole, because the authors interpret the hematite-borne '
               'component as secondary.'))
    if site in flow_of and comp == 'A':
        d += f' Combined with the other sites of the {flow_of[site]} into one flow mean (site {flow_of[site]}).'
    q_ = 'g'
    if site in EXCLUDED:
        q_, d = 'b', d + ' ' + EXCLUDED[site]
    dipdir = (strike + 90) % 360 if strike is not None else None
    common = dict(site=site, site_alternatives=s, citations=CIT_H, method_codes=MC_H,
                  dir_nrm_origin='p' if (comp == 'A' or (b_in_pole and USE_HNAT_B_ONLY_SITES)) else 's',
                  result_quality=q_, lat=lat, lon=lon_e, bed_dip=dip,
                  bed_dip_direction=dipdir, dir_comp_name=cname, dir_k=k, dir_alpha95=a95,
                  dir_n_samples=n, dir_n_total_samples=n0)
    add(**common, dir_tilt_correction=0, dir_dec=dg, dir_inc=ig,
        description=d + ' In-situ (geographic) direction.' + stat_note)
    plat, plon, dp, dm = vgp(dc, ic, a95, lat, lon_e)
    add(**common, dir_tilt_correction=100, dir_dec=dc, dir_inc=ic, vgp_lat=plat,
        vgp_lon=plon, vgp_dp=dp, vgp_dm=dm,
        description=d + ' Tilt-corrected direction.' + stat_note)

# ---- Foucher sites --------------------------------------------------------------
for (s, lat, lonw, unit, depth, area, taz, tdip, n, n0, dg, ig, ds, is_, a95, k,
     plat, plon, dp, dm) in FOUCHER:
    d = (f'Greenstone Flow, {F_UNIT[unit]}, {area} sampling location; estimated depth '
         f'{depth} m below the flow top projected to the Central section (Foucher, 2018, '
         f'Tables 3.1-3.2). Characteristic remanence from principal-component analysis '
         f'after low-temperature demagnetization and stepwise thermal or alternating-field '
         f'demagnetization; n/N tabulated as selected/total samples.')
    if s == 'GS09':
        d += (' The tabulated coordinates equal those of the Delaware sites although the '
              'site is listed with the Central sampling location.')
    if s in flow_of:
        d += ' Combined with the other sites of the Greenstone Flow into one flow mean (site Greenstone Flow).'
    q_ = 'g'
    if s in EXCLUDED:
        q_, d = 'b', d + ' ' + EXCLUDED[s]
    common = dict(site=s, citations=CIT_F, method_codes=MC_F, result_quality=q_, lat=lat,
                  dir_nrm_origin='' if s in EXCLUDED else 'p',
                  lon=round(360 - lonw, 3), bed_dip=tdip, bed_dip_direction=(taz + 180) % 360,
                  dir_comp_name=CHRM, dir_k=k, dir_alpha95=a95, dir_n_samples=n,
                  dir_n_total_samples=n0)
    add(**common, dir_tilt_correction=0, dir_dec=dg, dir_inc=ig,
        description=d + ' In-situ (geographic) direction.')
    add(**common, dir_tilt_correction=100, dir_dec=ds, dir_inc=is_, vgp_lat=plat,
        vgp_lon=plon, vgp_dp=dp, vgp_dm=dm,
        description=d + ' Tilt-corrected direction; virtual geomagnetic pole as tabulated '
                        'by the author.')

sites = pd.DataFrame(rows)

# ---- checks against the papers ---------------------------------------------------
tc = sites[sites['dir_tilt_correction'] == 100].set_index('site', drop=False)
# Books Table 15 unit means (D, I, K, a95)
T15 = {'a15': (291.0, 34.9, 105.5, 3.1), '1415': (274.5, 45.8, 72.9, 7.1),
       'b14': (289.3, 35.1, 77.1, 3.5), 'ne': (288.4, 36.4, 27.2, 7.0)}
bdf = pd.DataFrame(BOOKS, columns=['site', 'n', 'dec', 'inc', 'flow', 'ivl'])
bdf['grp'] = bdf['ivl'].replace({'ne1415': 'ne'})
print('Books (1972) Table 15 unit means reproduced from the transcription:')
for g, (D, I, K, A) in T15.items():
    sub = bdf[bdf['grp'] == g]
    m = ipmag.fisher_mean(sub['dec'].tolist(), sub['inc'].tolist())
    print(f'  {g:5s} n={len(sub):2d}  {m["dec"]:.1f}/{m["inc"]:.1f} k {m["k"]:.1f} a95 '
          f'{m["alpha95"]:.1f}   paper {D}/{I} K {K} a95 {A}')
# Hnat A-component tilt-corrected mean (paper: 291.2/31.3, a95 5.6, k 24.51, 28 sites)
hA = sites[(sites['citations'] == CIT_H) & (sites['dir_comp_name'] == CHRM)]
for tcv, ref in [(0, '260.6/56.7 k 12.29'), (100, '291.2/31.3 k 24.51')]:
    sub = hA[hA['dir_tilt_correction'] == tcv]
    m = ipmag.fisher_mean(sub['dir_dec'].tolist(), sub['dir_inc'].tolist())
    print(f'Hnat A (tc {tcv}) n={len(sub)} {m["dec"]:.1f}/{m["inc"]:.1f} k {m["k"]:.2f} '
          f'a95 {m["alpha95"]:.1f}   paper {ref}')
# Hnat tilt correction reproduces the corrected directions
for (s, lat, lon, strike, dip, comp, n, n0, dg, dc, ig, ic) in HNAT:
    if strike is None:
        continue
    d2, i2 = pmag.dotilt(dg, ig, (strike + 90) % 360, dip)
    ang = pmag.angle([d2, i2], [dc, ic])[0]
    if ang > 0.25:
        print(f'  Hnat {s} {comp}: tilt-correcting the in-situ direction gives '
              f'{float(d2):.1f}/{float(i2):.1f}; Table 1 prints {dc}/{ic} ({ang:.1f} deg apart)')
    assert comp == 'B' or ang < 0.25, (s, comp, d2, i2)
# Foucher: tilt and VGPs reproduce
for (s, lat, lonw, unit, depth, area, taz, tdip, n, n0, dg, ig, ds, is_, a95, k,
     plat, plon, dp, dm) in FOUCHER:
    d2, i2 = pmag.dotilt(dg, ig, (taz + 180) % 360, tdip)
    assert abs(((d2 - ds + 180) % 360) - 180) < 0.25 and abs(i2 - is_) < 0.25, (s, d2, i2)
    p = pmag.dia_vgp(ds, is_, a95, lat, 360 - lonw)
    assert abs(p[1] - plat) < 0.25 and abs(((p[0] - plon + 180) % 360) - 180) < 0.25, (s, p)
# within-site alpha95 consistent with k and n (Hnat, Books Table 1)
# (Foucher 2018 alpha95 values correspond to n + 1 samples for the tabulated k at every
# site -- an internal inconsistency of Table 3.2; stored as published, not checked here)
for r in sites[sites['citations'] != CIT_F].dropna(subset=['dir_k']).itertuples():
    N = r.dir_n_samples
    R = N - (N - 1) / r.dir_k
    a95 = np.degrees(np.arccos(1 - (N - R) / R * (20 ** (1 / (N - 1)) - 1)))
    assert abs(a95 - r.dir_alpha95) < 0.35, (r.site, a95, r.dir_alpha95)


# ---- combined flows and the pole ------------------------------------------------
def flow_row(name, bsites, hsites, fsites):
    cons = tc.loc[bsites + hsites + fsites]
    cons = cons[cons['dir_comp_name'] == CHRM] if len(cons) else cons
    mv = ipmag.fisher_mean(dec=cons['vgp_lon'].tolist(), inc=cons['vgp_lat'].tolist())
    md = ipmag.fisher_mean(dec=cons['dir_dec'].tolist(), inc=cons['dir_inc'].tolist())
    cits = [c for c in (CIT_B, CIT_H, CIT_F) if c in set(cons['citations'])]
    mcs = []
    for c in cons['method_codes']:
        for x in c.split(':'):
            if x not in mcs:
                mcs.append(x)
    parts = [f'Books (1972) sites {", ".join(bsites)}']
    if hsites:
        parts.append(f'Hnat et al. (2006) sites {", ".join(h[2:] for h in hsites)}')
    if fsites:
        parts.append(f'Foucher (2018) sites {", ".join(fsites)}')
    desc = (f'Mean of the site means from the {name}, a single cooling unit sampled at '
            f'several localities ({"; ".join(parts)}), combined so that the flow '
            f'contributes one virtual geomagnetic pole, following Swanson-Hysell et al. '
            f'(2019). The virtual geomagnetic pole is the Fisher mean of the constituent '
            f'site VGPs, the direction the Fisher mean of the constituent site directions '
            f'(tilt-corrected), and the position the mean of the site coordinates.')
    return dict(location=LOC, site=name, result_type='a', result_quality='g',
                method_codes=':'.join(mcs), citations=':'.join(cits),
                geologic_classes='Extrusive', geologic_types='Lava Flow', lithologies='Basalt',
                lat=round(cons['lat'].mean(), 5), lon=round(cons['lon'].mean(), 5),
                age_low=AGE_LO, age_high=AGE_HI, age_unit='Ma',
                dir_comp_name=CHRM, dir_tilt_correction=100, dir_polarity='n',
                dir_nrm_origin='p',
                dir_dec=round(md['dec'], 1), dir_inc=round(md['inc'], 1),
                dir_k=round(md['k'], 1), dir_alpha95=round(md['alpha95'], 1),
                dir_n_samples=int(cons['dir_n_samples'].sum()),
                vgp_lat=round(mv['inc'], 1), vgp_lon=round(mv['dec'], 1), description=desc)


FOUCHER_GOOD = [f[0] for f in FOUCHER if f[0] not in EXCLUDED]


def pole_units(b_only=True, foucher=False, gs_extra=()):
    """Return (flow rows, unit list of (site name, is_flow)) for one configuration."""
    flows = []
    for name, (bs, hs) in FLOWS.items():
        hs2 = hs + list(gs_extra) if name == 'Greenstone Flow' else hs
        fs = FOUCHER_GOOD if (foucher and name == 'Greenstone Flow') else []
        flows.append(flow_row(name, bs, hs2, fs))
    hn = [h for h in H_BELOW_CC + H_CC_TO_GS + H_GS_TO_TOP if h not in gs_extra]
    if not b_only:
        hn = [h for h in hn if h not in ('H_PL10', 'H_PL28')]
    indiv = CC_TO_GS + GS_TO_16 + ABOVE_16 + hn
    return flows, indiv


def pole_of(flows, indiv):
    ind = tc.loc[indiv]
    ind = ind[(ind['dir_comp_name'] == CHRM) | ind.index.isin(['H_PL10', 'H_PL28'])]
    ind = ind.drop_duplicates('site')
    lons = ind['vgp_lon'].tolist() + [f['vgp_lon'] for f in flows]
    lats = ind['vgp_lat'].tolist() + [f['vgp_lat'] for f in flows]
    decs = ind['dir_dec'].tolist() + [f['dir_dec'] for f in flows]
    incs = ind['dir_inc'].tolist() + [f['dir_inc'] for f in flows]
    blk = pmag.flip(ipmag.make_di_block(lons, lats), combine=True)
    p = ipmag.fisher_mean(di_block=blk)
    d = ipmag.fisher_mean(dec=decs, inc=incs)
    return p, d, ind


flows, indiv = pole_units(USE_HNAT_B_ONLY_SITES, FOUCHER_IN_GREENSTONE, HNAT_GREENSTONE_EXTRA)
# the B-only rows used in the pole: keep only the tilt-corrected B row as a pole unit
pole, dmean, ind = pole_of(flows, indiv)
sites = pd.concat([sites, pd.DataFrame(flows)], ignore_index=True)
unit_names = ind['site'].tolist() + [f['site'] for f in flows]
assert len(unit_names) == int(pole['n'])

print('\nAlternative pole configurations (Fisher mean of VGPs; N, lat/lon, A95, K):')
for label, kw in [
        ('default (compilation pole)', dict(b_only=True, foucher=False, gs_extra=())),
        ('drop B-only H_PL10, H_PL28', dict(b_only=False, foucher=False, gs_extra=())),
        ('+ Foucher in Greenstone mean', dict(b_only=True, foucher=True, gs_extra=())),
        ('+ Hnat PL02/06/21 into Greenstone', dict(b_only=True, foucher=False,
                                                    gs_extra=('H_PL02', 'H_PL06', 'H_PL21'))),
        ('all three changes', dict(b_only=False, foucher=True,
                                   gs_extra=('H_PL02', 'H_PL06', 'H_PL21')))]:
    f_, i_ = pole_units(**kw)
    p_, d_, _ = pole_of(f_, i_)
    print(f'  {label:36s} N {p_["n"]:2d}  {p_["inc"]:.1f}/{p_["dec"]:.1f}  A95 '
          f'{p_["alpha95"]:.1f}  K {p_["k"]:.1f}   dir {d_["dec"]:.1f}/{d_["inc"]:.1f} '
          f'a95 {d_["alpha95"]:.1f} k {d_["k"]:.1f}')

loc_desc = (
    'Paleomagnetic pole for the Portage Lake Volcanics, the thick succession of subaerial '
    'tholeiitic flood-basalt flows with minor interflow conglomerate of the Keweenaw '
    'Peninsula, Michigan, erupted during the main stage of the Midcontinent Rift within '
    'the Portage Lake normal-polarity zone. The pole combines the flow site means of Books '
    '(1972; blanket alternating-field cleaning) and Hnat et al. (2006; thermal '
    'demagnetization, magnetite-borne A component) following the construction of '
    'Swanson-Hysell et al. (2019), in which each cooling unit contributes one virtual '
    'geomagnetic pole: the Kearsarge, Scales Creek, Ashbed and Greenstone flows, each '
    'sampled at several localities, are represented by combined flow means (site rows '
    'named after the flows). The pole is the Fisher mean of these tilt-corrected flow '
    'VGPs. Two of the Hnat et al. (2006) sites (PL10, PL28) yielded only a hematite-borne '
    'B component, which the authors interpret as secondary; these B directions are '
    'included as flow VGPs, as in Swanson-Hysell et al. (2019). Swanson-Hysell et al. '
    '(2019) reported the pole from 78 VGPs; two Books (1972) flows (PL154, PL157) and two '
    'Greenstone Flow sites (PL32, PL345) were omitted there in assembling the site list '
    'and are included here. The A component passes an '
    'intraformational conglomerate test on rhyolite cobbles (Hnat et al., 2006), and '
    'declinations show no correlation with the change in strike along the peninsula '
    '(Books, 1972; Hnat et al., 2006). Hnat et al. (2006) report prehnite-pumpellyite '
    'facies metamorphism with maximum temperatures near 300 C. The age bracket is the '
    'CA-ID-TIMS 206Pb/238U dates on pegmatoids of the Copper City Flow, near the base of '
    'the sampled succession, and the Greenstone Flow (Swanson-Hysell et al., 2019); '
    'some sampled flows lie below the Copper City Flow or above the Greenstone Flow.')
if FOUCHER_IN_GREENSTONE:
    loc_desc = loc_desc.replace(
        'and are included here. ',
        'and are included here. The Greenstone Flow mean also includes the accepted sites '
        'of Foucher (2018). ')
if not USE_HNAT_B_ONLY_SITES:
    loc_desc = loc_desc.replace(
        'these B directions are included as flow VGPs, as in Swanson-Hysell et al. (2019)',
        'these B directions are not used in the pole')
all_desc = (
    'All sites of the contribution: the flow site means of Books (1972), Hnat et al. (2006) '
    'and Foucher (2018) (tilt-corrected, and for the last two also in situ), the Hnat et al. '
    '(2006) B-component site means and the four combined flow means. Sites in no pole: the '
    'constituent sites of the Kearsarge, Scales Creek, Ashbed and Greenstone flows, which '
    'enter the pole through the combined flow means; the Greenstone Flow sites of Foucher '
    '(2018); Books (1972) PL42 and Hnat et al. (2006) PL33, which the pole construction of '
    'Swanson-Hysell et al. (2019) does not assign to the Portage Lake Volcanics succession; '
    'and the B-component site means other than those of PL10 and PL28. Age bracket: the '
    'CA-ID-TIMS dates on the Copper City and Greenstone flows (ages table); some sampled '
    'flows lie below the Copper City Flow or above the Greenstone Flow.')
if FOUCHER_IN_GREENSTONE:
    all_desc = all_desc.replace(' the Greenstone Flow sites of Foucher (2018);', '')
all_sites = {
    'location': LOC, 'location_type': 'Region', 'sites': ':'.join(sites['site'].drop_duplicates()),
    'method_codes': 'LP-LT:LP-DIR-AF:LP-DIR-T:DE-BLANKET:DE-BFL:DE-FM',
    'citations': ':'.join([CIT_B, CIT_H, CIT_F, CIT_SH19]),
    'geologic_classes': 'Extrusive', 'lithologies': 'Basalt',
    'lat_s': round(sites['lat'].min(), 3), 'lat_n': round(sites['lat'].max(), 3),
    'lon_w': round(sites['lon'].min(), 3), 'lon_e': round(sites['lon'].max(), 3),
    'age_low': AGE_LO, 'age_high': AGE_HI, 'age_unit': 'Ma', 'description': all_desc,
}
all_sites.update(GEOG)
unit_rows = sites[sites['site'].isin(unit_names)]
loc = {
    'location': LOC, 'location_type': 'Region',
    'result_name': 'Portage Lake Volcanics ca. 1092 Ma pole', 'result_type': 'a',
    'result_quality': 'g', 'sites': ':'.join(unit_names),
    'method_codes': 'LP-DIR-AF:LP-DIR-T:DE-BLANKET:DE-BFL:DE-FM:DE-VGP:ST-G',
    'citations': ':'.join([CIT_B, CIT_H] + ([CIT_F] if FOUCHER_IN_GREENSTONE else []) + [CIT_SH19]),
    'geologic_classes': 'Extrusive', 'lithologies': 'Basalt',
    'lat_s': round(unit_rows['lat'].min(), 3), 'lat_n': round(unit_rows['lat'].max(), 3),
    'lon_w': round(unit_rows['lon'].min(), 3), 'lon_e': round(unit_rows['lon'].max(), 3),
    'age': AGE, 'age_low': AGE_LO, 'age_high': AGE_HI, 'age_unit': 'Ma',
    'dir_tilt_correction': 100, 'dir_dec': round(dmean['dec'], 1),
    'dir_inc': round(dmean['inc'], 1), 'dir_alpha95': round(dmean['alpha95'], 1),
    'dir_k': round(dmean['k'], 1), 'dir_n_sites': int(dmean['n']),
    'conglomerate_test': 'G+', 'pole_comp_name': CHRM,
    'pole_lat': round(pole['inc'], 1), 'pole_lon': round(pole['dec'], 1),
    'pole_alpha95': round(pole['alpha95'], 1), 'pole_k': round(pole['k'], 1),
    'pole_n_sites': int(pole['n']), 'pole_reversed_perc': 0, 'description': loc_desc,
}
loc.update(GEOG)
locs = pd.DataFrame([all_sites, loc])
for c in ['age', 'dir_tilt_correction', 'dir_n_sites', 'pole_n_sites', 'pole_reversed_perc']:
    locs[c] = locs[c].astype('Int64')

# ---- ages table: measured dates only -----------------------------------------------
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic',
          timescale_period='Stenian', age_unit='Ma', location=LOC)
ages = pd.DataFrame([
    dict(age=1093.37, age_sigma=0.265, method_codes='GM-UPB', citations=CIT_SH19,
         description=('CA-ID-TIMS 206Pb/238U weighted-mean zircon date, sample PLV-CC1, '
                      'pegmatoid of the Copper City Flow (47.2758 N, 88.3803 W), '
                      '1093.37 +/- 0.53/0.69/1.4 Ma (2 sigma: analytical / with tracer '
                      'calibration / with decay-constant uncertainty), n = 3, MSWD 0.33 '
                      '(Swanson-Hysell et al., 2019, Table 1); age_sigma is half the 2 '
                      'sigma analytical uncertainty'), **TS),
    dict(age=1091.59, age_sigma=0.135, method_codes='GM-UPB', citations=CIT_SH19,
         description=('CA-ID-TIMS 206Pb/238U weighted-mean zircon date, sample PLV-GS1, '
                      'pegmatoid of the Greenstone Flow (47.3882 N, 88.3005 W), '
                      '1091.59 +/- 0.27/0.52/1.3 Ma (2 sigma: analytical / with tracer '
                      'calibration / with decay-constant uncertainty), n = 6, MSWD 1.4 '
                      '(Swanson-Hysell et al., 2019, Table 1); age_sigma is half the 2 '
                      'sigma analytical uncertainty'), **TS),
    dict(age=1096.2, age_sigma=0.9, method_codes='GM-UPB', citations=CIT_DP90,
         description=('U-Pb zircon age from four fractions, pegmatoid of the Copper City '
                      'Flow, 1096.2 +/- 1.8 Ma (95% confidence; Davis and Paces, 1990); '
                      'superseded by the CA-ID-TIMS date on the same flow'), **TS),
    dict(age=1094.0, age_sigma=0.75, method_codes='GM-UPB', citations=CIT_DP90,
         description=('U-Pb zircon age from five fractions, pegmatoid of the Greenstone '
                      'Flow, 1094.0 +/- 1.5 Ma (95% confidence; Davis and Paces, 1990); '
                      'superseded by the CA-ID-TIMS date on the same flow'), **TS),
])[['location', 'age', 'age_sigma', 'age_unit', 'method_codes', 'citations',
    'timescale_eon', 'timescale_era', 'timescale_period', 'description']]

# ---- write ---------------------------------------------------------------------
SITE_COLS = ['site', 'site_alternatives', 'location', 'result_type', 'result_quality',
             'method_codes', 'citations', 'geologic_classes', 'geologic_types',
             'lithologies', 'lat', 'lon', 'age_low', 'age_high', 'age_unit',
             'bed_dip', 'bed_dip_direction', 'dir_comp_name', 'dir_tilt_correction',
             'dir_polarity', 'dir_nrm_origin', 'dir_dec', 'dir_inc', 'dir_k', 'dir_alpha95', 'dir_n_samples',
             'dir_n_total_samples', 'vgp_lat', 'vgp_lon', 'vgp_dp', 'vgp_dm', 'description']
sites = sites[SITE_COLS]
for c in ['dir_n_samples', 'dir_n_total_samples', 'bed_dip_direction']:
    sites[c] = sites[c].astype('Int64') if c != 'bed_dip_direction' else sites[c]
assert not sites.duplicated(['site', 'dir_tilt_correction', 'dir_comp_name']).any()
for df in (sites, locs, ages):
    for c in df.columns:
        if df[c].dtype == object:
            assert not df[c].astype(str).str.contains('"').any(), c


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)


write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Hnat2006_Portage_Lake_Volcanics_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    for i, (df, kind) in enumerate([(locs, 'locations'), (sites, 'sites'), (ages, 'ages')]):
        if i:
            f.write('>>>>>>>>>>\n')
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)

print(f'\nLocation pole: {loc["pole_lat"]}/{loc["pole_lon"]} A95 {loc["pole_alpha95"]} '
      f'K {loc["pole_k"]} N {loc["pole_n_sites"]}; dir {loc["dir_dec"]}/{loc["dir_inc"]} '
      f'a95 {loc["dir_alpha95"]} k {loc["dir_k"]}')
print('Combined flows:')
for fr in flows:
    print(f'  {fr["site"]:18s} {fr["dir_dec"]}/{fr["dir_inc"]}  VGP {fr["vgp_lat"]}/{fr["vgp_lon"]}'
          f'  n_samples {fr["dir_n_samples"]}')
print(f'sites rows: {len(sites)}; wrote {combined}')

# pole of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B, N samples), for
# the default configuration
EXPECT = (27.1, 183.0, 2.4, 80, 511)
units = tc.loc[[u for u in unit_names if u in tc.index]]
units = units[(units['dir_comp_name'] == CHRM) | units.index.isin(['H_PL10', 'H_PL28'])]
n_samples = int(units.drop_duplicates('site')['dir_n_samples'].sum()
                + sum(f['dir_n_samples'] for f in flows))
got = (loc['pole_lat'], loc['pole_lon'], loc['pole_alpha95'], loc['pole_n_sites'], n_samples)
print(f'pole units: B {got[3]}, N {n_samples} samples')
if (USE_HNAT_B_ONLY_SITES, FOUCHER_IN_GREENSTONE, HNAT_GREENSTONE_EXTRA) == (True, False, []):
    assert got == EXPECT, got
    print('-I- the pole matches the compilation')

from validate_magic_contribution import validate_upload_file
if not validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True):
    raise SystemExit('MagIC validation failed')
