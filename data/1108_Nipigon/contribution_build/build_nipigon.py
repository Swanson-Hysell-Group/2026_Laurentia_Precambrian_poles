"""Build the MagIC contribution for the ca. 1108 Ma Nipigon (Logan) sills pole.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data. The
Nipigon sills pole is a multi-study compilation pole: it pools the published site-level
results of six studies, and replaces the Lulea Working Group
(2009) eight-unit grand mean of earlier compilations.

Sources
-------
  DuBois, P. M. (1962) Paleomagnetism and correlation of Keweenawan rocks. GSC Bulletin 71,
      doi:10.4095/100589. Table XIII (sample directions) and Table XV (Mount Mackay
      specimens); site means are Fisher means of the tabulated samples (B and P are
      separate samples, as in DuBois' Table XIV).
  Robertson, W. A. & Fahrig, W. F. (1971) Can. J. Earth Sci. 8, 1355-1372,
      doi:10.1139/e71-125. Table 4, sills after 400 Oe AF cleaning.
  Pesonen, L. J. (1979) Bull. Geol. Soc. Finland 51, 27-44, doi:10.17741/bgsf/51.1-2.004.
      The ten reversed-sill site means (R40-R49) are not tabulated in the paper, which
      refers to Pesonen (1978, Ph.D. thesis, University of Toronto). The values used are
      those of the site-level compilation assembled by E. J. Piispa for the 2026 Iloranta
      workshop (Iloranta2026_TB_sills_source.csv); their Fisher mean (112.7/-70.3, k 54.7,
      N 10) reproduces the published mean of 'Logan reversed sills and adjacent baked
      contact rocks (combined)' (112.6/-70.3, K 55, N 10).
  Middleton, R. S., Borradaile, G. J., Baker, D. & Lucas, K. (2004) J. Geophys. Res. 109,
      B02103, doi:10.1029/2003JB002581. Table 1; n = core specimens (dir_n_specimens).
  Borradaile, G. J. & Middleton, R. S. (2006) Precambrian Res. 144, 69-91,
      doi:10.1016/j.precamres.2005.10.007. Table 2; n = specimens. The authors' tabulated
      poles are stored as the site VGPs.
  Piispa, E. J., Smirnov, A. V., & Pesonen, L. J. (2027), Canadian Journal of Earth Sciences
      (in press; no DOI yet): Thunder Intrusion site mean, values from the same compilation.
  Ages: Bleeker et al. (2020) GSC Open File 8722, 7-35, doi:10.4095/326880 (U-Pb dates on the Mount
      McKay, Kama Hill and Inspiration sills, and the 1108.2 +/- 0.9 Ma recalculation of
      the Davis and Sutcliffe (1985) Nipigon sill date); the Seagull Pluton date as cited
      in Borradaile and Middleton (2006, Table 1).

Sources and checks
------------------
- All DuBois group means (recomputed from Table XIII/XV), all Robertson & Fahrig Table 4
  rows, all Middleton et al. Table 1 rows and all Borradaile & Middleton Table 2 rows were
  checked against the page images; they agree with the source compilation.
- DuBois Red Rock: N27-N28 are the baked sediment immediately below the sill and N29 is the
  lower part of the sill (Table XIII). Both are averaged into the Red Rock North unit.
- DuBois Mount Mackay: the source compilation carries two 'SN30-35m' rows, the mean of all
  ten Table XV specimens and the mean of the SN32/SN34 subset. The subset is contained in
  the full mean, so it is entered with result_quality 'b' and does not enter the pole.
- Middleton et al. (2004, p. 9): 'Unreliable or spurious paleopoles resulted from TD of the
  Terry Fox Monument site and using either thermal or LTD for the Hele 1 site.' Terry Fox TD
  (site 15) is excluded, as are both Hele 1 results (sites 4 and 5): the thermal result
  (k 3.8, alpha95 28.6) is poorly defined, and the low-temperature result is not selected in
  the site compilation of E. J. Piispa (below).
- Middleton et al. Hele 2 low-temperature result (site 14, k 1.4, alpha95 32.6) does not
  define a site direction and is excluded; the other Hele 2 treatments (sites 6 and 13) are
  normal-polarity alternatives at this mineralized locality and are also excluded.
- Middleton et al. tabulate VGPs computed at the study-mean location (49 N, 271 E) and give
  no site coordinates; VGPs are computed here from each direction at the compiled site
  coordinates. Their k values are approximations and are stored as published.
- Borradaile & Middleton (2006): the Inspiration Sills direction is corrected for regional
  dips of 4 degrees or less (Table 2 footnote a; dir_tilt_correction 100); the Seagull
  Pluton is not dip-corrected. Seagull k = 45 is from the text; no k is published for the
  other rows.
- Site coordinates are approximate: they come from the source compilation, which digitized
  them from the site descriptions and site maps of each study. Pesonen R47 and R49 carry
  the same compiled coordinates although Pesonen plots them as separate sites.
- DuBois SN16-SN25 (Pardee township; body type not determined) and SN26-SN29 (Horne Falls
  diabase) and the Robertson & Fahrig 'sediment baked by sill' mean are not in the source
  compilation and are not written.

Structure and interpretation
----------------------------
- sites: one row per published determination, citing its own study. Rows that enter the
  pole are 'g'; excluded rows are 'b' with the reason in the description. Excluded are the
  Pillar Lake Lava (lavas whose age relative to the sills is not constrained), the
  normal-polarity alternative treatments of reversed Middleton et al. localities, the
  Terry Fox thermal result, Robertson & Fahrig S4 (k 2.4) and S11 (one sample), and the
  Mount Mackay subset.
- Determinations of the same sill are averaged into independent cooling units (the
  cross-study sill correlations of the source compilation, from the Ontario geological map,
  site proximity and the site descriptions, plus the Red Rock and Mount Mackay merges). A
  unit sampled by more than one determination is a location 'Nipigon sills unit <name>'
  holding the Fisher mean of its member directions; its VGP is the Fisher mean of the
  member site VGPs. A unit with a single determination is the site itself, in location
  'Nipigon sills'.
- 'Nipigon sills' holds the compilation pole: the Fisher mean of the unit VGPs (computed
  from the VGPs as stored in the sites table). The sills are treated in geographic
  coordinates.
- Excluded results are 'b' sites. A location holding such sites starts with a row that
  lists all its sites (no result) and describes why they are in no pole; the result row
  follows.
- dir_nrm_origin: 'p' on the sill, dike and pluton determinations that enter the pole; 's' on
  the DuBois Red Rock sediment baked by the sill (a thermal remagnetization of the sediment by
  the sill); 'p' on the Mount Mackay subset; empty on excluded results the authors describe
  as unreliable or as alternative treatments, on Robertson and Fahrig S4, and on the Pillar
  Lake Lava, whose origin relative to the sills the authors leave open.
- Ages are rock ages. Sill, dike and intrusion rows carry the 1106-1110 Ma bracket of the
  sill dates (no nominal age); the Seagull Pluton site carries its own date; the Pillar Lake
  Lava, whose age relative to the sills is unconstrained, carries the 1083-1115 Ma span of
  Midcontinent Rift magmatism (not a measured age). Only the Nipigon sills pole row carries
  the nominal age of the compilation, 1108 Ma (1106-1110). The ages table holds the measured
  dates.
"""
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

DUB, RF, PES = '10.4095/100589', '10.1139/e71-125', '10.17741/bgsf/51.1-2.004'
MID, BOR = '10.1029/2003JB002581', '10.1016/j.precamres.2005.10.007'
PII = 'Piispa et al., 2027'
BLEEKER = '10.4095/326880'
AGE, AGE_LOW, AGE_HIGH = 1108, 1106, 1110
SEAGULL_AGE = dict(age=1112.0, age_low=1109.6, age_high=1114.4)
SILL_AGES = dict(age_low=AGE_LOW, age_high=AGE_HIGH)
PILLAR_AGES = dict(age_low=1083, age_high=1115)   # Midcontinent Rift magmatism span
MAIN = 'Nipigon sills'

# Middleton et al. (2004, p. 9) describe the Hele 1 paleopoles as unreliable or spurious.
# The compilation pole keeps them (averaged with Pesonen R44); True removes them.
HELE1_EXCLUDED = False
HELE1 = 'b' if HELE1_EXCLUDED else 'g'
HELE1_NOTE = 'the authors describe the Hele 1 results as unreliable or spurious'

# compilation pole written to locations.txt: (lat, lon, A95, K, N units)
EXPECT = {False: (47.8, 219.4, 6.1, 27.1, 22), True: None}

# ---------------------------------------------------------------------------------
# DuBois (1962) Table XIII / XV sample directions (D, I), from page images
# ---------------------------------------------------------------------------------
T13 = {
    'N1B': (157.0, -68.0), 'N1P': (116.5, -70.0),
    'N9B': (43.5, -34.5), 'N9P': (21.0, 48.5),
    'N10B': (115.5, -72.0), 'N10P': (134.0, -69.5), 'N11B': (146.5, -74.5), 'N11P': (158.5, -70.5),
    'N12B': (134.0, -70.0), 'N12P': (159.5, -67.0), 'N13B': (133.5, -66.0), 'N13P': (163.5, -80.5),
    'N14B': (124.0, -66.5), 'N14P': (109.5, -71.0), 'N15B': (130.5, -75.0), 'N15P': (125.0, -75.0),
    'N16B': (115.5, -76.5), 'N16P': (130.0, -63.0), 'N17B': (95.5, -70.0), 'N17P': (114.5, -61.0),
    'N18B': (211.5, -17.0), 'N18P': (213.5, -16.0),
    'N19B': (126.5, -56.5), 'N19P': (235.0, -87.5), 'N20B': (126.5, -73.0), 'N20P': (121.5, -78.0),
    'N21B': (101.5, -61.5), 'N21P': (103.0, -70.0), 'N22B': (105.0, -69.0), 'N22P': (88.0, -68.5),
    'N23B': (37.5, -81.5), 'N23P': (104.0, -63.5),
    'N24B': (142.0, -74.5), 'N24P': (125.5, -71.5), 'N25B': (101.5, -81.0), 'N25P': (107.5, -74.0),
    'N27B': (128.0, -72.0), 'N27P': (155.5, -76.5), 'N28B': (152.5, -69.0), 'N28P': (148.0, -76.0),
    'N29B': (116.5, -87.5), 'N29P': (111.5, -85.0),
    'N31PA': (145.5, -74.5), 'N31PB': (116.0, -56.5), 'N32B': (321.0, -83.0), 'N32P': (151.5, -71.0),
    'N33B': (83.0, -50.0), 'N33P': (149.0, -49.0), 'N34B': (310.0, 37.0),
    'P8B': (326.0, -63.0), 'P8P': (121.5, -68.5),
    'SN5': (22.5, -68.0), 'SN6': (67.0, -72.5), 'SN7': (64.5, -71.5), 'SN8': (103.5, -70.0),
    'SN9': (69.5, -58.5), 'SN10': (52.5, -71.5), 'SN11': (74.0, -71.5), 'SN12': (78.5, -68.5),
    'SN13': (58.0, -72.0), 'SN14': (114.0, -72.5), 'SN15': (68.0, -75.5),
    'SN16': (241.0, -23.5), 'SN17': (111.0, -75.0), 'SN18': (126.5, -52.0), 'SN19': (318.5, -41.5),
    'SN20': (129.5, -49.0), 'SN21': (129.0, -71.0), 'SN22': (129.5, -82.0), 'SN23': (156.5, -79.0),
    'SN24': (122.5, -69.5), 'SN25': (254.0, -71.5),
    'SN26': (74.0, -63.0), 'SN27': (105.5, -77.5), 'SN28': (70.5, -66.5), 'SN29': (81.0, -61.0),
    # Table XV (Mount Mackay lower sill; .1/.2 are two cubes of one sample)
    'SN30.1': (151.5, -3.0), 'SN30.2': (140.0, -31.0), 'SN31': (152.5, -2.0),
    'SN32.1': (110.0, -51.5), 'SN32.2': (128.5, -50.0), 'SN33.1': (301.5, -16.5),
    'SN33.2': (297.0, 24.5), 'SN34': (107.0, -42.0), 'SN35.1': (199.5, -34.0),
    'SN35.2': (197.5, -34.0),
}
MT_MACKAY = ['SN30.1', 'SN30.2', 'SN31', 'SN32.1', 'SN32.2', 'SN33.1', 'SN33.2', 'SN34',
             'SN35.1', 'SN35.2']

# (site, samples used, compiled code, lat, lon, geologic type, lithology, quality,
#  description)
DUBOIS = [
    ('N1', ['N1B', 'N1P'], 'N1m', 48.9219, 271.6106, 'Sill', 'Diabase', 'g',
     'Diabase about 30 ft below the dam on Black Sturgeon River (Table XIII).'),
    ('N10-N11', ['N10B', 'N10P', 'N11B', 'N11P'], 'N9-11', 49.0005, 271.7714, 'Sill', 'Diabase', 'g',
     'Lower contact of the sill whose top was sampled at N9, just south of Ozone Station east '
     'of Nipigon (Table XIII). The two N9 samples from the top of the sill (43.5/-34.5 and '
     '21.0/+48.5) are discordant and are not included.'),
    ('N12-N15', ['N12B', 'N12P', 'N13B', 'N13P', 'N14B', 'N14P', 'N15B', 'N15P'], 'N12-15',
     48.9744, 271.7103, 'Sill', 'Diabase', 'g',
     'Sill exposed in a scarp just southwest and south of Nipigon (Table XIII).'),
    ('N16-N17', ['N16B', 'N16P', 'N17B', 'N17P'], 'N16-18', 48.9039, 271.6220, 'Sill', 'Diabase', 'g',
     'Sill exposed near the Highway 17 bridge 2 miles southwest of Ozone Station (Table XIII). '
     'The two N18 samples (211.5/-17.0, 213.5/-16.0) are discordant and are not included.'),
    ('N19-N21', ['N19B', 'N19P', 'N20B', 'N20P', 'N21B', 'N21P'], 'N19-21', 49.3340, 271.8680,
     'Sill', 'Diabase', 'g',
     'Scarp along Highway 11 just south of Orient Bay (N19-N20) and the same sill 1 mile to the '
     'south (N21) (Table XIII). In the table the description of N21 also spans N22.'),
    ('N22-N23', ['N22B', 'N22P', 'N23B', 'N23P'], 'N22-23', 49.2440, 271.6370, 'Sill', 'Diabase', 'g',
     'Sill in a road cut on the Pine Portage road just north of Lake Maria (N23; Table XIII). In '
     'the table the Lake Maria description begins at N23; N22 falls under the preceding entry '
     '(same sill as N19-N21, 1 mile south of N20), so its assignment here is uncertain.'),
    ('N24', ['N24B', 'N24P'], 'N24m', 49.0986, 271.6393, 'Sill', 'Diabase', 'g',
     'Diabase in a road cut on the Pine Portage road about 3 miles south of Cameron Falls '
     '(Table XIII).'),
    ('N25', ['N25B', 'N25P'], 'N25m', 49.0455, 271.6815, 'Sill', 'Diabase', 'g',
     'Diabase sill about 2 miles northwest of Nipigon (Table XIII).'),
    ('N29', ['N29B', 'N29P'], 'N27-29', 48.9596, 271.7375, 'Sill', 'Diabase', 'g',
     'Lower part of the diabase sill in the cliff above the CPR and CNR tracks at Red Rock '
     '(Table XIII).'),
    ('N27-N28', ['N27B', 'N27P', 'N28B', 'N28P'], 'N29 BCT', 48.9596, 271.7375, 'Baked Contact',
     'Sandstone', 'g',
     'Sediment immediately below the Red Rock sill (site N29), altered by the heat of the sill '
     'from red sandstone to a bluish-purple, well-indurated rock (Table XIII). Its direction '
     'agrees with the sill, and it is averaged with the sill into the Red Rock North unit as a '
     'record of the same cooling event.'),
    ('N31P', ['N31PA', 'N31PB'], 'N31m', 48.3270, 271.0797, 'Volcanic Dike', 'Diabase', 'g',
     'Dyke cutting Animikie and Sibley sediments and the Sleeping Giant sill on the eastern '
     'scarp of the Sleeping Giant (Table XIII).'),
    ('N32-N33', ['N32B', 'N32P', 'N33B', 'N33P'], 'N32-34', 48.3260, 271.0870, 'Sill', 'Diabase', 'g',
     'Sleeping Giant sill, eastern scarp (Table XIII). The normal-polarity sample N34B '
     '(310.0/+37.0) is not included.'),
    ('P8', ['P8B', 'P8P'], 'P8m', 48.1177, 270.6508, 'Sill', 'Diabase', 'g',
     'What appears to be diabase sill at Jarvis Bay, possibly cut by the dyke of samples P9 '
     '(Table XIII); the two samples are discordant.'),
    ('SN5-SN15', ['SN%d' % i for i in range(5, 16)], 'SN5-15', 48.4834, 270.8145, 'Sill', 'Diabase', 'g',
     'Diabase sill along Highway 17 on the hill just northeast of the Current River bridge; the '
     'Current reservoir dam is built on this sill (Table XIII).'),
    ('SN30-SN35', MT_MACKAY, 'SN30-35m', 48.3455, 270.7172, 'Sill', 'Diabase', 'g',
     'Lower diabase sill of Mount Mackay near Fort William, exposed in the parking lot (Tables '
     'XIII, XV); mean of all ten specimens from six samples. DuBois attributes the scatter to a '
     'superimposed random component, possibly from lightning, and estimates the original '
     'direction from great-circle intersections (Figure 23), which are not tabulated.'),
    ('SN32-SN34', ['SN32.1', 'SN32.2', 'SN34'], 'SN30-35m', 48.3455, 270.7172, 'Sill', 'Diabase', 'b',
     'Subset of the Mount Mackay specimens (Table XV). [excluded: subset of the SN30-SN35 '
     'determination, which already contains these specimens]'),
]
# DuBois SN16-SN25 (Pardee township; body type unknown, scattered: 166.1/-79.5, a95 21.4,
# n 10) and SN26-SN29 (Horne Falls, Pigeon River: 79.6/-67.4, a95 10.1, k 83, n 4) are not
# in the source compilation and have no coordinates; they are not written (sites need
# lat/lon).
MC_DUB = 'LT-NO:LT-AF-Z:DE-NRM:DE-BLANKET:DE-FM'

# ---------------------------------------------------------------------------------
# Robertson & Fahrig (1971) Table 4, sills after 400 Oe AF cleaning
# (site, N, D, I, k, alpha95, lat, lon, quality)
# ---------------------------------------------------------------------------------
RF_T4 = [
    ('S1', 5, 111, -71, 71, 9, 49.2629, 271.8779, 'g'),
    ('S8', 4, 108, -75, 77, 11, 49.3645, 271.8765, 'g'),
    ('S2', 5, 116, -64, 90, 8, 48.7589, 271.4208, 'g'),
    ('S5', 7, 53, -69, 70, 7, 49.0385, 270.7271, 'g'),
    ('S6', 5, 53, -75, 65, 10, 49.0102, 270.7144, 'g'),
    ('S9', 2, 183, -76, 107, 24, 49.0181, 271.5649, 'g'),
    ('S13', 5, 148, -88, 10, 26, 48.9863, 271.6706, 'g'),
    ('S14', 4, 84, -62, 47, 14, 48.9868, 271.9857, 'g'),
    ('S3', 6, 97, -68, 71, 8, 48.4929, 270.8383, 'g'),
    ('S7', 4, 131, -55, 92, 10, 48.3449, 270.7129, 'g'),
    ('S10', 2, 105, -62, 558, 11, 48.3129, 270.3371, 'g'),
    ('S12', 2, 134, -66, 17, 66, 48.3535, 270.2154, 'g'),
    ('S4', 5, 111, -48, 2.4, 63, 48.3449, 270.7129, 'b'),
]
MC_RF = 'SO-SUN:SO-MAG:LT-AF-Z:DE-BLANKET:DE-FM'

# ---------------------------------------------------------------------------------
# Pesonen (1979) reversed sills R40-R49 (values from the source compilation;
# not tabulated in the publication; see module docstring)
# (site, n, D, I, alpha95, k, lat, lon, note)
# ---------------------------------------------------------------------------------
PESONEN = [
    ('R40', 5, 122.0, -77.3, 5.7, 179, 48.8118, 272.5086, 'Island south of Rossport.'),
    ('R41', 4, 100.7, -64.7, 13.0, 50, 48.5593, 271.2583, 'Sibley Peninsula.'),
    ('R42', 7, 129.0, -64.2, 6.8, 78, 48.7470, 271.3748, 'North of the Sibley Peninsula, west of Black Bay.'),
    ('R43', 3, 130.5, -58.3, 14.4, 74, 48.6583, 271.2723, 'Just north of the Sibley Peninsula.'),
    ('R44', 7, 123.8, -67.1, 8.7, 48, 48.8978, 271.4485, 'North of Black Bay.'),
    ('R45', 3, 123.5, -69.3, 2.7, 2001, 48.5607, 271.1751, 'Near Pass Lake at the neck of the Sibley Peninsula.'),
    ('R46', 6, 131.8, -64.6, 12.4, 30, 48.9852, 271.6702, 'Northwest of Red Rock, Nipigon Bay.'),
    ('R47', 6, 96.9, -75.4, 3.0, 490, 48.9924, 271.9803, 'North shore of Nipigon Bay.'),
    ('R48', 5, 71.7, -67.6, 10.4, 55, 49.0821, 271.1177, 'North of the Sibley Peninsula, north of R44.'),
    ('R49', 3, 50.1, -77.3, 11.1, 123, 48.9924, 271.9803,
     'North shore of Nipigon Bay; the compiled coordinates duplicate those of R47, although '
     'Pesonen plots R49 as a separate site slightly north of R47.'),
]
MC_PES = 'SO-SUN:LP-DIR-AF:LP-DIR-T:DE-FM'

# ---------------------------------------------------------------------------------
# Middleton et al. (2004) Table 1: (site no., name, polarity, technique, n specimens, k,
#   D, I, alpha95, lat, lon, quality, exclusion)
# ---------------------------------------------------------------------------------
MIDDLETON = [
    (2, 'SW', 'T', 16, 4.1, 119.8, -66.0, 25.4, 48.0930, 270.3970, 'g', None),
    (4, 'Hele 1', 'T', 10, 3.8, 292.4, -84.9, 28.6, 48.9410, 271.5550, 'b',
     HELE1_NOTE),
    (6, 'Hele 2', 'T', 10, 3.5, 326.4, 53.6, 23.4, 48.9410, 271.5550, 'b',
     'normal-polarity alternative treatment of a reversed-polarity locality'),
    (7, 'Havoc', 'T', 9, 6.6, 135.1, -61.4, 35.4, 49.9260, 270.9210, 'g', None),
    (15, 'Terry Fox', 'T', 24, 1.9, 202.0, 71.1, 25.5, 48.4980, 270.8270, 'b',
     'the authors describe the Terry Fox thermal result as unreliable or spurious'),
    (1, 'Disraeli', 'L', 12, 50.3, 84.3, -75.6, 6.2, 49.1360, 270.9970, 'g', None),
    (3, 'SW', 'L', 6, 3.5, 119.1, -61.4, 21.0, 48.0930, 270.3970, 'g', None),
    (5, 'Hele 1', 'L', 9, 20.1, 202.5, -82.2, 11.8, 48.9410, 271.5550, HELE1,
     HELE1_NOTE),
    (8, 'Havoc', 'L', 24, 4.0, 98.1, -77.5, 17.0, 49.9260, 270.9210, 'g', None),
    (9, 'Terry Fox', 'L', 24, 32.3, 89.6, -80.2, 5.3, 48.4860, 270.8310, 'g', None),
    (10, 'Geikie', 'L', 7, 36.6, 129.5, -54.7, 10.1, 49.5060, 270.6810, 'g', None),
    (14, 'Hele 2', 'L', 11, 1.4, 126.5, -61.8, 32.6, 48.9410, 271.5550, 'b',
     'k 1.4 does not define a site direction (Hele 2 is a mineralized locality whose other '
     'treatments give normal-polarity alternatives)'),
    (11, 'Rift', 'L&T', 15, 10.2, 110.9, -77.2, 12.6, 49.0, 271.0, 'g', None),
    (12, 'Fox Mountain', 'L&T', 16, 7.5, 105.3, -76.0, 21.7, 48.3070, 270.6620, 'g', None),
    (13, 'Hele 2', 'L&T', 16, 87.5, 302.1, 44.1, 6.0, 48.9410, 271.5550, 'b',
     'normal-polarity alternative treatment of a reversed-polarity locality'),
]
MC_MID = {'T': 'LP-DIR-T:DE-BFL:DE-FM', 'L': 'LP-LT:LT-LT-Z:DE-BFL:DE-FM',
          'L&T': 'LP-LT:LT-LT-Z:LP-DIR-T:DE-BFL:DE-FM'}
TECH = {'T': 'thermal demagnetization', 'L': 'low-temperature demagnetization (liquid '
        'nitrogen cycling)', 'L&T': 'low-temperature demagnetization followed by thermal '
        'demagnetization'}

# ---------------------------------------------------------------------------------
# Borradaile & Middleton (2006) Table 2 (site, n specimens, D, I, alpha95, k (text),
#   pole lat, pole lon, dm, dp, tilt, lat, lon, quality, type, lithology, class, desc)
# ---------------------------------------------------------------------------------
BORRADAILE = [
    ('Inspiration Sills', 30, 102.1, -70.3, 4, None, 44.5, 218.0, 2.4, 2.1, 100, 50.2940, 270.9810,
     'g', 'Sill', 'Diabase', 'Intrusive',
     'Three Inspiration diabase sills near Armstrong, the local equivalent of the Logan sills '
     '(Borradaile and Middleton, 2006); LTD followed by AF or thermal demagnetization. Direction '
     'corrected for regional dips of 4 degrees or less.'),
    ('Seagull Intrusion', 32, 87.4, -75.7, 4, 45, 42.0, 233.4, 1.9, 1.7, 0, 49.0271, 271.0471,
     'g', 'Pluton', 'Intrusives', 'Intrusive',
     'Seagull Pluton, cutting Sibley Group strata; oriented blocks from ten exposures; LTD, '
     'thermal demagnetization to 300 C, then AF. The mean excludes directions outside the 95% '
     'confidence zone of the sample. Not dip-corrected.'),
    ('Pillar Lake Lava surface LTD+T', 39, 108.3, -70.1, 11, None, 47.6, 215.3, 6.6, 5.7, 100,
     50.2110, 270.8970, 'b', 'Lava Flow', 'Basalt', 'Extrusive',
     'Pillar Lake Lava, surface exposures, LTD followed by thermal demagnetization. [excluded: '
     'lava flows whose age relative to the sills is unconstrained]'),
    ('Pillar Lake Lava surface LTD+AF', 20, 114.3, -65.2, 12, None, 47.9, 203.7, 8.0, 5.9, 100,
     50.2110, 270.8970, 'b', 'Lava Flow', 'Basalt', 'Extrusive',
     'Pillar Lake Lava, surface exposures, LTD followed by AF demagnetization. [excluded: lava '
     'flows whose age relative to the sills is unconstrained]'),
    ('Pillar Lake Lava borehole LTD+T', 31, 112.7, -66.1, 4, None, 47.5, 206.0, 2.5, 1.9, 100,
     50.2040, 270.8470, 'b', 'Lava Flow', 'Basalt', 'Extrusive',
     'Pillar Lake Lava, drill core, LTD followed by thermal demagnetization; the authors note a '
     'possibility of drilling-induced remanence. [excluded: lava flows whose age relative to the '
     'sills is unconstrained]'),
    ('Pillar Lake Lava borehole LTD+AF', 10, 133.2, -69.5, 17, None, 56.2, 184.2, 12.8, 8.4, 100,
     50.2040, 270.8470, 'b', 'Lava Flow', 'Basalt', 'Extrusive',
     'Pillar Lake Lava, drill core, LTD followed by AF demagnetization; the authors note a '
     'possibility of drilling-induced remanence. [excluded: lava flows whose age relative to the '
     'sills is unconstrained]'),
]

# Piispa et al. (2027) -- values from the source compilation
PIISPA = ('Thunder Intrusion', 7, 116.4, -63.5, 10.0, 32, 48.5313, 270.7015)

# ---------------------------------------------------------------------------------
# Unit assignments: the sill correlations of the source compilation plus the Red Rock and
# Mount Mackay merges
# ---------------------------------------------------------------------------------
UNIT = {
    'N1': 'N1', 'N10-N11': 'Doghead Mountain', 'N12-N15': 'Red Rock North', 'N16-N17': 'N16-N17',
    'N19-N21': 'N19-N21', 'N22-N23': 'N22-N23', 'N24': 'N24', 'N25': 'N25',
    'N29': 'Red Rock North', 'N27-N28': 'Red Rock North', 'N31P': 'N31P', 'N32-N33': 'N32-N33',
    'P8': 'P8', 'SN5-SN15': 'Terry Fox', 'SN30-SN35': 'Mt Mackay', 'SN32-SN34': 'Mt Mackay',
    'S1': 'S1', 'S8': 'S8', 'S2': 'Quimet', 'S5': 'Colville Lake', 'S6': 'Colville Lake',
    'S9': 'S9', 'S13': 'Red Rock North', 'S14': 'Kama Hill', 'S3': 'Terry Fox', 'S7': 'Mt Mackay',
    'S10': 'S10', 'S12': 'S12', 'S4': None, 'S11': 'Red Rock North',
    'R40': 'Channel Island sill', 'R41': 'R41', 'R42': 'Quimet', 'R43': 'R43', 'R44': 'Steward Lake',
    'R45': 'Terry Fox', 'R46': 'Red Rock North', 'R47': 'Kama Hill', 'R48': 'R48', 'R49': 'R49',
    'M1': 'Disraeli', 'M2': 'Middleton SW', 'M3': 'Middleton SW', 'M4': 'Steward Lake',
    'M5': 'Steward Lake', 'M6': 'Hele 2', 'M7': 'Havoc', 'M8': 'Havoc', 'M9': 'Terry Fox',
    'M10': 'Geikie', 'M11': 'Rift', 'M12': 'Fox Mountain', 'M13': 'Hele 2', 'M14': 'Hele 2',
    'M15': 'Terry Fox', 'Inspiration Sills': 'Inspiration Sills',
    'Seagull Intrusion': 'Seagull Intrusion', 'Thunder Intrusion': 'Thunder Intrusion',
}


def vgp(dec, inc, a95, lat, lon):
    """North-hemisphere VGP and dp/dm from a site direction (pmag.dia_vgp)."""
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95 if a95 is not None else 0.0, lat, lon)
    if plat < 0:
        plat, plon = -plat, (plon + 180) % 360
    return plat, plon % 360, (dp if a95 else None), (dm if a95 else None)


def r1(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 1)


rows = []


def add(site, cit, mc, lat, lon, dec, inc, a95, k, n, ns, quality, desc, gtype='Sill',
        lith='Diabase', gclass='Intrusive', tilt=0, vlat=None, vlon=None, dp=None, dm=None,
        ages=None, origin=None):
    if dec is not None and lat is not None and vlat is None:
        vlat, vlon, dp, dm = vgp(dec, inc, a95, lat, lon)
    ages = ages or SILL_AGES
    if origin is None:
        origin = ('p' if quality == 'g' else '') if dec is not None else None
    if '[excluded: ' in desc:
        head, why = desc.split(' [excluded: ', 1)
        why = why.rstrip(']').rstrip('.')
        desc = f'{head} Not included in the pole: {why}.'
    rows.append({
        'site': site, 'location': None, 'result_type': 'i', 'result_quality': quality,
        'method_codes': mc, 'citations': cit, 'geologic_classes': gclass,
        'geologic_types': gtype, 'lithologies': lith, 'lat': lat, 'lon': lon,
        **ages, 'age_unit': 'Ma',
        'dir_tilt_correction': tilt if dec is not None else None,
        'dir_comp_name': 'characteristic' if dec is not None else None,
        'dir_nrm_origin': origin,
        'dir_dec': r1(dec), 'dir_inc': r1(inc),
        'dir_polarity': None if dec is None else ('r' if inc < 0 else 'n'),
        'dir_k': r1(k), 'dir_alpha95': r1(a95), 'dir_n_samples': n, 'dir_n_specimens': ns,
        'vgp_lat': r1(vlat), 'vgp_lon': r1(vlon), 'vgp_dp': r1(dp), 'vgp_dm': r1(dm),
        'description': desc, '_unit': UNIT.get(site)})


COORD_NOTE = (' Site coordinates are approximate (compiled from the site descriptions and '
              'maps; the publication tabulates none).')
ORIGIN = {'N27-N28': 's', 'SN32-SN34': 'p'}
for (site, samples, code, lat, lon, gtype, lith, q, desc) in DUBOIS:
    m = ipmag.fisher_mean(dec=[T13[s][0] for s in samples], inc=[T13[s][1] for s in samples])
    gclass = 'Sedimentary' if gtype == 'Baked Contact' else 'Intrusive'
    add(site, DUB, MC_DUB, lat, lon, m['dec'], m['inc'], m['alpha95'], m['k'],
        len(samples) if not site.startswith('SN30') else 6,
        len(samples) if site.startswith('SN3') else None, q,
        f'DuBois (1962) samples {", ".join(samples)}. ' + desc.split(' [excluded')[0] +
        ' Directions measured after AF cleaning in about 200 Oe or as NRM (not specified per '
        'sample).' + COORD_NOTE +
        ((' [excluded' + desc.split(' [excluded')[1]) if '[excluded' in desc else ''),
        gtype=gtype, lith=lith, gclass=gclass, origin=ORIGIN.get(site))
# samples: SN30-SN35 = six samples (ten specimens); SN32-SN34 = two samples, three specimens
for r in rows:
    if r['site'] == 'SN32-SN34':
        r['dir_n_samples'] = 2

for (site, n, dec, inc, k, a95, lat, lon, q) in RF_T4:
    desc = ('Robertson and Fahrig (1971) Logan sill site, Table 4, after AF cleaning in 400 Oe; '
            'sills sampled by portable drill or by hand, oriented by sun compass or, in fog, '
            'magnetic compass.' + COORD_NOTE.replace('maps', 'site map (Figure 1)'))
    if site == 'S4':
        desc += ' [excluded: the authors exclude this site (k = 2.4)]'
    add(site, RF, MC_RF, lat, lon, dec, inc, a95, k, n, None, q, desc)
add('S11', RF, MC_RF, 48.9620, 271.7260, None, None, None, None, 1, None, 'b',
    'Robertson and Fahrig (1971) Logan sill site, Table 4: only one sample, hence site '
    'statistics impossible; close to a mineral zone and magnetically anomalous. [excluded: one '
    'sample]' + COORD_NOTE.replace('maps', 'site map (Figure 1)'))

for (site, n, dec, inc, a95, k, lat, lon, note) in PESONEN:
    add(site, PES, MC_PES, lat, lon, dec, inc, a95, k, n, None, 'g',
        f'Pesonen (1979) reversed Logan sill site: {note} Site mean of the sill and adjacent '
        'baked contact rock combined; samples oriented by sun compass; stepwise AF demagnetization '
        'in 50-100 Oe steps to 1000 Oe without blanket cleaning, and thermal demagnetization of '
        'part of the collection; directions are stable end points. The site-level values are not '
        'tabulated in the 1979 paper, which refers to Pesonen (1978, Ph.D. thesis, University of '
        'Toronto); together they reproduce the published ten-site mean.'
        + COORD_NOTE.replace('maps', 'site map (Figure 1)'))

for (no, name, tech, ns, k, dec, inc, a95, lat, lon, q, excl) in MIDDLETON:
    site = f'M{no}'
    desc = (f'Middleton et al. (2004) Table 1 site {no} ({name}), {TECH[tech]}; A component by '
            'principal-component analysis of at least five contiguous steps. Site = one or more '
            'structurally coherent outcrops of a single sill; the same specimens may appear '
            'under more than one treatment.')
    if no == 11:
        desc += ' No site location is reported; the study-mean location is used.'
    else:
        desc += (' Site coordinates are approximate (compiled; the publication gives only the '
                 'study-mean location).')
    if no == 12:
        desc += ' Described in the text as the Fox Mountain diabase dike.'
    if no in (4, 5):
        desc += (' Middleton et al. (2004, p. 9) describe the Hele 1 paleopoles as unreliable '
                 'or spurious.')
    if q == 'b':
        desc += f' [excluded: {excl}]'
    add(site, MID, MC_MID[tech], lat, lon, dec, inc, a95, k, None, ns, q, desc,
        gtype='Volcanic Dike' if no == 12 else 'Sill')

# Middleton et al. (2004) Table 2: secondary (B component) remanences, normal polarity:
# (site no., name, technique, n specimens, k, D, I, alpha95). Coordinates are those of the
# same-named Table 1 site (Spruce River, not in Table 1: the study-mean location).
MID_B_COORD = {'Disraeli': (49.1360, 270.9970), 'South West': (48.0930, 270.3970),
               'Havoc': (49.9260, 270.9210), 'Terry Fox': (48.4860, 270.8310),
               'Geikie': (49.5060, 270.6810), 'Spruce River': (49.0, 271.0)}
MIDDLETON_B = [
    (1, 'Disraeli', 'T', 3, 224.0, 271.6, 68.2, 7.9),
    (2, 'Spruce River', 'T', 3, 278.0, 295.3, 75.7, 7.4),
    (3, 'South West', 'T', 3, 1.6, 115.7, 87.3, 90.0),
    (4, 'South West', 'L', 5, 91.0, 298.3, 47.4, 8.1),
    (5, 'Havoc', 'T', 12, 5.1, 264.8, 77.6, 21.4),
    (6, 'Havoc', 'L', 4, 1.8, 280.1, 51.3, 90.0),
    (7, 'Terry Fox', 'T', 8, 25.1, 239.5, 87.2, 11.3),
    (8, 'Geikie', 'T', 4, 8.1, 299.9, 48.5, 34.5),
    (9, 'Geikie', 'L', 3, 25.1, 175.2, 71.5, 25.2),
]
BLOC = 'Nipigon sills, B component (Middleton et al., 2004)'
B_SITES = []
for (no, name, tech, ns, k, dec, inc, a95) in MIDDLETON_B:
    lat, lon = MID_B_COORD[name]
    desc = (f'Middleton et al. (2004) Table 2 site {no} ({name}), {TECH[tech]}; secondary B '
            'component, normal (downward) polarity, unblocked by thermal demagnetization usually '
            'between 350 and 400 C or removed by one or two cycles of low-temperature '
            'demagnetization (Middleton et al., 2004). Not included in a pole of the '
            'compilation.'
            + (' Site not in Table 1; the study-mean location is used.' if name == 'Spruce River'
               else ' Coordinates are those of the Table 1 site of the same name (approximate).'))
    add(f'MB{no}', MID, MC_MID[tech], lat, lon, dec, inc, a95, k, None, ns, 'g', desc,
        origin='s')
    rows[-1]['dir_comp_name'] = 'B'
    B_SITES.append(f'MB{no}')

for (site, ns, dec, inc, a95, k, plat, plon, dm, dp, tilt, lat, lon, q, gtype, lith, gcl,
     desc) in BORRADAILE:
    mc = 'LP-LT:LT-LT-Z:' + ('LP-DIR-AF:LP-DIR-T' if site.startswith('Insp') or
                              site.startswith('Seagull') else
                              ('LP-DIR-T' if 'T' in site.split()[-1] and 'AF' not in site
                               else 'LP-DIR-AF')) + ':DE-BFL:DE-FM'
    add(site, BOR, mc, lat, lon, dec, inc, a95, k, None, ns, q,
        desc + ' The virtual geomagnetic pole is as tabulated by the authors.' + COORD_NOTE,
        gtype=gtype, lith=lith, gclass=gcl, tilt=tilt, vlat=plat, vlon=plon, dp=dp, dm=dm,
        ages=(SEAGULL_AGE if site.startswith('Seagull')
              else PILLAR_AGES if site.startswith('Pillar') else None))

s, n, dec, inc, a95, k, lat, lon = PIISPA
add(s, PII, 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM', lat, lon, dec, inc, a95, k, n, None, 'g',
    'Thunder Intrusion, a small mafic to ultramafic intrusion on the outskirts of Thunder Bay '
    '(Piispa et al., 2027).',
    gtype='Pluton', lith='Gabbro')

sites = pd.DataFrame(rows)
assert sites['site'].is_unique

# Selection of the site compilation by E. J. Piispa (Iloranta2026_TB_sills_source.csv,
# result_quality 'b'): results with two samples, low precision, and the Middleton et al.
# (2004) single-treatment and other results except Rift. Applied as in the source; the
# results this build already excludes (Hele 2 normal-polarity alternatives, Pillar Lake
# Lava, Robertson and Fahrig S4 and S11) stay excluded whatever the source flag.
PIISPA_EXCLUDED = ['N1', 'N24', 'N25', 'N29', 'P8', 'N31P', 'N32-N33', 'SN30-SN35', 'S9',
                   'S10', 'S12', 'S13', 'M1', 'M2', 'M3', 'M5', 'M7', 'M8', 'M9', 'M10', 'M12']
for s_ in PIISPA_EXCLUDED:
    i_ = sites.index[sites['site'] == s_]
    assert len(i_) == 1 and sites.at[i_[0], 'result_quality'] == 'g', s_
    r_ = sites.loc[i_[0]]
    why = []
    n_ = r_['dir_n_samples']
    if pd.notna(n_) and n_ < 3:
        why.append(f'{int(n_)} samples')
    if pd.notna(r_['dir_k']) and r_['dir_k'] < 10:
        why.append(f"k {r_['dir_k']:g}")
    extra = f" ({'; '.join(why)})" if why else ''
    sites.at[i_[0], 'result_quality'] = 'b'
    sites.at[i_[0], 'dir_nrm_origin'] = ''
    sites.at[i_[0], 'description'] = (r_['description'].rstrip() + ' Not included in the pole, '
                                      'following the selection of the site compilation '
                                      'assembled by E. J. Piispa for the 2026 Nordic '
                                      f'workshop at Iloranta{extra}.')

# ---------------------------------------------------------------------------------
# independent cooling units and the pole (from the VGPs as stored)
# ---------------------------------------------------------------------------------
good = sites[(sites['result_quality'] == 'g') & ~sites['site'].isin(B_SITES)].copy()
multi = good.groupby('_unit').filter(lambda g: len(g) > 1)['_unit'].unique()
unit_loc = {u: f'Nipigon sills unit {u}' for u in sorted(multi)}
sites['location'] = sites['_unit'].map(unit_loc).fillna(MAIN)
sites.loc[sites['site'].isin(B_SITES), 'location'] = BLOC
good['location'] = sites.loc[good.index, 'location']


def fmean(lon, lat):
    return ipmag.fisher_mean(dec=list(lon), inc=list(lat))


def unit_table(sel):
    """One row per cooling unit: Fisher mean of member VGPs and of member directions."""
    out = []
    for unit, g in sel.groupby('_unit'):
        pv = fmean(g['vgp_lon'], g['vgp_lat'])
        dv = ipmag.fisher_mean(dec=list(g['dir_dec']), inc=list(g['dir_inc']))
        out.append({'unit': unit, 'n': len(g), 'vlat': pv['inc'], 'vlon': pv['dec'],
                    'dec': dv['dec'], 'inc': dv['inc'],
                    'a95': g['dir_alpha95'].iat[0] if len(g) == 1 else dv.get('alpha95'),
                    'k': g['dir_k'].iat[0] if len(g) == 1 else dv.get('k'), 'members': g})
    return pd.DataFrame(out)


def pole_of(units):
    return fmean(units['vlon'], units['vlat'])


def fmt(p):
    return (f"{p['inc']:.1f} N {p['dec']:.1f} E A95 {p['alpha95']:.1f} K {p['k']:.1f} "
            f"N {p['n']}")


units = unit_table(good)
p_all = pole_of(units)
print('Nipigon sills pole:', fmt(p_all))
got = (round(p_all['inc'], 1), round(p_all['dec'], 1), round(p_all['alpha95'], 1),
       round(p_all['k'], 1), int(p_all['n']))
if EXPECT[HELE1_EXCLUDED] is not None:
    assert got == EXPECT[HELE1_EXCLUDED], got


def pole_with(drop=(), add_back=()):
    sel = sites[((sites['result_quality'] == 'g') & ~sites['site'].isin(drop) & ~sites['site'].isin(B_SITES))
                | sites['site'].isin(add_back)]
    return fmt(pole_of(unit_table(sel)))


hele1 = ['M4', 'M5']
print('   with Hele 1 (M4, M5):   ', pole_with(add_back=hele1))
print('   without Hele 1 (M4, M5):', pole_with(drop=hele1))
print('   without Hele 1 and the baked sediment N27-N28:', pole_with(drop=hele1 + ['N27-N28']))
print('   without the Thunder Intrusion:', pole_with(drop=['Thunder Intrusion']))

# ---------------------------------------------------------------------------------
# locations
# ---------------------------------------------------------------------------------
GEOG = dict(continent_ocean='North America', country='Canada', state_province='Ontario',
            terranes='Laurentia')


def mc_union(sub):
    codes = []
    for c in ':'.join(sub['method_codes']).split(':'):
        if c not in codes:
            codes.append(c)
    return ':'.join(codes)


def bounds(g):
    return dict(lat_s=g['lat'].min(), lat_n=g['lat'].max(), lon_w=g['lon'].min(),
                lon_e=g['lon'].max())


UNIT_DESC = {
    'Red Rock North': ' DuBois N27-N28 is the sediment baked by the N29 sill.',
    'Steward Lake': (' Middleton et al. (2004, p. 9) describe the Hele 1 paleopoles as '
                     'unreliable or spurious.'),
}
loc_rows = []
for u in units[units['n'] > 1].itertuples():
    g = u.members
    loc_rows.append({
        'location': unit_loc[u.unit], 'location_type': 'Outcrop',
        'result_name': f'Nipigon sills cooling unit {u.unit}', 'result_type': 'a',
        'result_quality': 'g', 'sites': ':'.join(g['site']),
        'method_codes': mc_union(g), 'citations': ':'.join(dict.fromkeys(g['citations'])),
        'geologic_classes': ':'.join(sorted(set(g['geologic_classes']))),
        'lithologies': ':'.join(sorted(set(g['lithologies']))), **bounds(g),
        'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
        'dir_tilt_correction': int(g['dir_tilt_correction'].max()),
        'dir_dec': r1(u.dec), 'dir_inc': r1(u.inc), 'dir_alpha95': r1(u.a95), 'dir_k': r1(u.k),
        'dir_n_sites': u.n,
        'description': (
            'Cooling unit of the Nipigon (Logan) sills sampled by more than one published '
            'determination, correlated as one sill from the Ontario geological map, site '
            'proximity and the site descriptions. The direction is the Fisher mean of the member '
            'site directions, so alpha95 describes the scatter between determinations; the unit '
            'virtual geomagnetic pole that enters the Nipigon sills pole is the Fisher mean of '
            'the member site virtual geomagnetic poles.'
            + (' Some determinations are repeat treatments of the same specimens (Middleton et '
               'al., 2004).' if (g['citations'] == MID).sum() > 1 else '')
            + UNIT_DESC.get(u.unit, '')),
        **GEOG})

d_all = ipmag.fisher_mean(dec=list(units['dec']), inc=list(units['inc']))
mem = pd.concat(list(units['members']))
loc_rows.insert(0, {
    'location': MAIN, 'location_type': 'Region', 'result_name': 'Nipigon (Logan) sills pole',
    'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(mem['site']),
    'method_codes': mc_union(mem) + ':DE-VGP',
    'citations': ':'.join(dict.fromkeys(mem['citations'])),
    'geologic_classes': ':'.join(sorted(set(mem['geologic_classes']))),
    'lithologies': ':'.join(sorted(set(mem['lithologies']))), **bounds(mem),
    'age': AGE, 'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
    'dir_tilt_correction': 0,
    'dir_dec': r1(d_all['dec']), 'dir_inc': r1(d_all['inc']), 'dir_alpha95': r1(d_all['alpha95']),
    'dir_k': r1(d_all['k']), 'dir_n_sites': int(d_all['n']), 'pole_comp_name': 'characteristic',
    'pole_lat': r1(p_all['inc']), 'pole_lon': r1(p_all['dec']),
    'pole_alpha95': r1(p_all['alpha95']), 'pole_k': r1(p_all['k']),
    'pole_n_sites': int(p_all['n']), 'pole_reversed_perc': 100,
    'description': (
        'Paleomagnetic pole for the reversely magnetized Nipigon (Logan) diabase sills and '
        'related intrusions of the Nipigon Embayment and Thunder Bay district, north shore of '
        'Lake Superior, emplaced during the early magmatic stage of the Midcontinent Rift. The '
        'pole is the Fisher mean of the virtual geomagnetic poles of independent cooling units. '
        'Each unit is either a single published site mean or the Fisher mean of the published '
        'determinations correlated with one sill (the locations Nipigon sills unit ...), '
        'compiled from DuBois (1962), Robertson and Fahrig (1971), Pesonen (1979), Middleton et '
        'al. (2004), Borradaile and Middleton (2006) and Piispa et al. (2027; Thunder '
        'Intrusion). The site selection follows the site compilation assembled by E. J. Piispa '
        'for the 2026 Nordic workshop at Iloranta, which '
        'leaves out results with two samples or low precision and most of the Middleton et al. '
        '(2004) results. The direction and dir_n_sites refer to the unit mean '
        'directions. Methods range from blanket AF cleaning (DuBois; Robertson and Fahrig) to '
        'stepwise AF, thermal and low-temperature demagnetization with principal-component '
        'analysis. The sills are subhorizontal and are treated in geographic coordinates; the '
        'Inspiration Sills direction is corrected for dips of 4 degrees or less. Excluded '
        'results are retained as sites with result_quality b. Because the sills are laterally '
        'extensive sheets that transgress bedding, exposures counted here as separate units may '
        'belong to one sill, so the unit count is an upper bound on the number of independent '
        'cooling units. Baked sediment beneath the sills carries the sill direction (Robertson '
        'and Fahrig, 1971; Pesonen, 1979); Pesonen reports baked-contact tests with unbaked '
        'Sibley and Rove host rock of different direction at the Thunder Bay dike sites, and '
        'his sill site means combine sill and baked contact rock. U-Pb dates on the sills '
        'cluster at ca. 1105-1109 Ma (ages table).'),
    **GEOG})


def all_sites_row(loc, why):
    g = sites[sites['location'] == loc]
    lo = min(g['age_low']); hi = max(g['age_high'])
    return {'location': loc, 'location_type': 'Region' if loc == MAIN else 'Outcrop',
            'sites': ':'.join(g['site']), 'method_codes': mc_union(g),
            'citations': ':'.join(dict.fromkeys(g['citations'])),
            'geologic_classes': ':'.join(sorted(set(g['geologic_classes']))),
            'lithologies': ':'.join(sorted(set(g['lithologies']))),
            **bounds(g[g['lat'].notna()]), 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
            'description': why, **GEOG}


with_rows = []
for r in loc_rows:
    loc = r['location']
    bad = sites[(sites['location'] == loc) & (sites['result_quality'] == 'b')]
    if len(bad):
        names = ', '.join(bad['site'])
        if loc == MAIN:
            why = ('All sites of the location Nipigon sills: the cooling units sampled by a single '
                   'published determination and the results that enter no pole. Not in the pole: '
                   f'{names}; each site description gives the reason. The age bracket spans '
                   'the sills and the Pillar Lake Lava, whose age relative to the sills is '
                   'unconstrained.')
        else:
            why = (f'All determinations correlated with this cooling unit. Not in the unit mean '
                   f'or the pole: {names}; each site description gives the reason.')
        with_rows.append(all_sites_row(loc, why))
    with_rows.append(r)
loc_rows = with_rows

# Middleton et al. (2004) Table 3: group means and paleopoles as published (component,
# label, sites, N, n, k, D, I, alpha95, pole lat, pole lon, dm, dp). A inclinations are
# entered as up (reversed); Table 3 prints magnitudes.
MID_T = ['M2', 'M4', 'M6', 'M7', 'M15']
MID_L = ['M1', 'M3', 'M5', 'M8', 'M9', 'M10', 'M14']
MID_LT = ['M11', 'M12', 'M13']
MID_TABLE3 = [
    ('A', 'thermal demagnetization mean', MID_T, 5, 66, 13.9, 123.5, -74.4, 21.2, 55.9, 225.3, 10.3, 10.6),
    ('A', 'low-temperature demagnetization mean', MID_L, 7, 93, 35.9, 119.0, -72.2, 10.5, 53.4, 219.8, 5.6, 5.2),
    ('A', 'low-temperature and thermal demagnetization mean', MID_LT, 3, 47, 18.2, 116.6, -66.1, 29.8, 54.3, 222.0, 4.7, 4.5),
    ('A', 'grand mean, all treatments', MID_T + MID_L + MID_LT, 15, 206, 23.6, 120.7, -73.1, 9.1, 48.7, 207.4, 18.5, 14.0),
    ('B', 'grand mean, all treatments', B_SITES, 9, 45, 16.1, 281.5, 72.1, 15.5, 44.1, 224.1, 8.4, 7.7),
]
for (comp, label, members, nsite, nspec, k, dec, inc, a95, plat, plon, dm, dp) in MID_TABLE3:
    g = sites[sites['site'].isin(members)]
    assert len(g) == nsite, (label, len(g))
    loc_rows.append({
        'location': MAIN if comp == 'A' else BLOC, 'location_type': 'Region',
        'result_name': f'Middleton et al. (2004) {comp} component {label}',
        'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(members),
        'method_codes': mc_union(g) + ':DE-VGP', 'citations': MID,
        'geologic_classes': 'Intrusive', 'lithologies': ':'.join(sorted(set(g['lithologies']))),
        **bounds(g), 'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
        'dir_tilt_correction': 0, 'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95,
        'dir_k': k, 'dir_n_sites': nsite, 'dir_n_specimens': nspec,
        'pole_comp_name': 'characteristic' if comp == 'A' else 'B',
        'pole_lat': plat, 'pole_lon': plon, 'pole_dm': dm, 'pole_dp': dp, 'pole_n_sites': nsite,
        'description': (f'Middleton et al. (2004) Table 3: {comp} component {label}, as published '
                        '(the paleopole at the study-mean location, 49 N, 271 E, with dm and dp '
                        'as tabulated). Not a pole of the compilation.'
                        + (' The B component is a secondary, normal-polarity remanence.' if comp == 'B' else '')),
        **GEOG})
locs = pd.DataFrame(loc_rows)
for col in ['dir_tilt_correction', 'dir_n_sites', 'dir_n_specimens', 'pole_n_sites', 'pole_reversed_perc']:
    locs[col] = locs[col].astype('Int64')

# ---------------------------------------------------------------------------------
# ages table: measured dates
# ---------------------------------------------------------------------------------
AGE_ROWS = [
    ('location', MAIN, 1108.2, 1107.3, 1109.1, 'GM-UPB:GM-UPB-CC-T0', BLEEKER,
     'U-Pb zircon upper-intercept age of the Nipigon sills, 1108.2 +/- 0.9 Ma: data of Davis '
     'and Sutcliffe (1985; two sill samples from different parts of Lake Nipigon, originally '
     'reported as 1108.8 +4/-2 Ma at 95% confidence) as recalculated by Davis and Green (1997), '
     'compiled in Bleeker et al. (2020); uncertainty level not restated'),
    ('location', MAIN, 1106.3, 1104.3, 1108.3, 'GM-UPB:GM-UPB-CC-T0', BLEEKER,
     'U-Pb zircon and baddeleyite upper-intercept age, coarse-grained diabase below the upper '
     'contact of the main (upper) Logan sill capping Mount McKay, Thunder Bay (sample '
     '18-DL-025B), 1106.3 +/- 2.0 Ma (Bleeker et al., 2020, preliminary). The paleomagnetic '
     'sites at Mount Mackay sampled the lower sill (DuBois, 1962)'),
    ('location', unit_loc['Kama Hill'], 1106.3, 1102.7, 1109.9, 'GM-UPB:GM-UPB-CC-T0', BLEEKER,
     'U-Pb zircon upper-intercept age, coarse-grained to pegmatoidal diabase below the upper '
     'contact of the main Kama Hill sill (sample BNB-19-024A), 1106.3 +/- 3.6 Ma (Bleeker et '
     'al., 2020, preliminary)'),
    ('site', 'Inspiration Sills', 1105.5, 1102.5, 1108.5, 'GM-UPB', BLEEKER,
     'U-Pb baddeleyite weighted-mean 207Pb/206Pb age of pegmatoidal segregations in the upper '
     'part of the Inspiration diabase sill near Armstrong (sample 17-DL-014B), 1105.5 +/- 3.0 Ma '
     '(Bleeker et al., 2020, preliminary); supersedes an upper intercept of 1159 +/- 33 Ma '
     '(Heaman et al., 2007)'),
    ('site', 'Seagull Intrusion', 1112.0, 1109.6, 1114.4, 'GM-UPB', BOR,
     'U-Pb age of the Seagull Pluton, 1112 +/- 2.4 Ma (Hart and Whaley, 2005, as cited in '
     'Borradaile and Middleton, 2006, Table 1; uncertainty level not stated)'),
]
ages = pd.DataFrame([{
    'site': name if kind == 'site' else None, 'location': name if kind == 'location' else None,
    'age': a, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma', 'method_codes': mc,
    'citations': cit, 'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
    'timescale_period': 'Stenian', 'description': d}
    for kind, name, a, lo, hi, mc, cit, d in AGE_ROWS])
assert set(ages['site'].dropna()) <= set(sites['site'])
assert set(ages['location'].dropna()) <= set(locs['location'])

# ---------------------------------------------------------------------------------
# write
# ---------------------------------------------------------------------------------
out_sites = sites.drop(columns=[c for c in sites.columns if c.startswith('_')])
for col in ['dir_tilt_correction', 'dir_n_samples', 'dir_n_specimens']:
    out_sites[col] = out_sites[col].astype('Int64')


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
    df.to_csv(path, sep='\t', index=False, mode='a', encoding='utf-8')


write_magic(out_sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
stamp = date.today().strftime('%d.%b.%Y')
upload = os.path.join(OUT, f'Nipigon_sills_compilation_{stamp}.txt')
with open(upload, 'w', encoding='utf-8') as f:
    f.write('tab delimited\tlocations\n'); locs.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tsites\n'); out_sites.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tages\n'); ages.to_csv(f, sep='\t', index=False)
print(f'-I- {len(locs)} locations, {len(out_sites)} sites '
      f'({(out_sites.result_quality == "g").sum()} g), {len(ages)} ages; wrote {upload}')

from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(upload, tables=['locations', 'sites', 'ages'], server=True)
