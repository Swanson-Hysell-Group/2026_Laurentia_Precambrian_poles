"""Build the ca. 1267 Ma Mackenzie igneous event MagIC contribution (data/1267_Mackenzie).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

The recompiled Mackenzie pole combines five studies; each row cites its own DOI and the
contribution reference is Irving, Park & McGlynn (1972a), the study with the positive
baked-contact test.
  FJ69  Fahrig & Jones (1969), Can. J. Earth Sci. 6, 679-688 (doi:10.1139/e69-065).
        Table I (site directions after AF cleaning) and Table III (site poles), read
        from the page images; the 14 accepted sites reproduce the Table IV mean
        (3.5 N, 166.9 W, K 82, A95 4). Areas: A Mackenzie dikes, B north-eastern
        Manitoba, C Melville Peninsula, D East Arm diabases of Great Slave Lake.
  R69   Robertson (1969), Geol. Surv. Can. Bull. 167 (doi:10.4095/102289): Tables V-VII,
        Figs 1-2.
  IPM72 Irving, Park & McGlynn (1972a), Can. J. Earth Sci. 9, 744-755
        (doi:10.1139/e72-061): Table 2.
  P74   Park (1974), Can. J. Earth Sci. 11, 1012-1017 (doi:10.1139/e74-098): Table 1 and
        Appendix.
  F86   Fahrig (1986), GSC Paper 86-1B, 65-71 (doi:10.4095/120630): Table 8.1, site FA6709.
Ages: LeCheminant & Heaman (1989), EPSL 96, 38-48 (doi:10.1016/0012-821X(89)90122-2):
  U-Pb baddeleyite upper intercept 1267 +/- 2 Ma on four Mackenzie dykes and 1270 +/- 4 Ma
  (baddeleyite and zircon) on the Muskox intrusion; errors at the two-sigma level.

Sources and checks
------------------
  Park (1974)
    - The '13A Mean' (sill + baked syenite, N 10) is the unit Park uses in his 12-unit
      mean.
    - 39D: Table 1 prints the pole as 05N 172W, but the direction 258/+21 at 66.4N 87.7W
      gives 5.2N 162.4W, Fig. 2 plots 39 at ca. 162W next to 24D, and only 162W reproduces
      Park's published mean longitude (2.5N 169.8W); 162W is used.
    - k and alpha95 are calculated from the tabulated R.
    - Park's Appendix states that dike 38 was sampled previously by Fahrig & Jones (1969),
      and dike 39 likewise ('see 38D'); site 39 (66.4N 87.7W) lies at Fahrig & Jones site 7
      (66.35N 87.65W), whereas site 38 (67.7N 91.1W) matches none of their sites.
  Irving et al. (1972a)
    - Table 2 site poles are stored where tabulated; the diabase-only rows of 63, 64 and 29
      (used in the recompiled pole) have no tabulated pole and their VGPs are calculated
      from the Table 2 coordinates. The authors' combined diabase + baked-rock site means
      (C63, C64, C29) are the sites of their own 10-site pole (1N 176W, K 68, A95 6).
  Robertson (1969)
    - Muskox zone rows hold the B-statistics (group) directions and the D-statistics group
      poles; lava and dyke rows hold the valid-site mean directions with VGPs calculated at
      representative coordinates read from Figs. 1 and 2 (Robertson tabulates poles only
      for the all-site means). dir_n_samples holds the number of units averaged.
  Fahrig (1986): only FA6709 (possible Mackenzie dyke) is included; the Korok sheets are
  not Mackenzie rocks.

Structure
---------
- One location, 'Mackenzie igneous event': a row listing every site (no result), then the
  recompiled pole (the compilation pole: rows with at least three samples or units, with Park
  dyke 39D left out as a resampling of FJ69-7) and the 10-site pole of Irving et al. (1972a).
- dir_nrm_origin: 'p' for diabase, lava and Muskox rows (primary per the authors, and the
  positive contact test of Irving et al., 1972a); 's' for baked and adjacent country rocks;
  empty for combined diabase + country-rock means and for rows the authors rejected.
- Ages are rock ages: Mackenzie diabase and lavas 1265-1269 Ma; Muskox Intrusion 1266-1274
  Ma; the compilation pole row 1267 (1265-1269); the possible Mackenzie dyke FA6709 the
  Mackenzie bracket, on its assignment to the event; host and country rocks 1265-2700 Ma (older
  than the diabase; not a measured age).
"""
import os, re, sys
from datetime import date
import numpy as np
import pandas as pd
import pmagpy.pmag as pmag, pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(OUT))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

C_FJ, C_R, C_I, C_P, C_F = ('10.1139/e69-065', '10.4095/102289', '10.1139/e72-061',
                            '10.1139/e74-098', '10.4095/120630')
C_LH = '10.1016/0012-821X(89)90122-2'
L_FJ = 'Mackenzie igneous events, Fahrig and Jones (1969) sites'
L_R = 'Muskox Intrusion, Coppermine lavas and Mackenzie dykes'
L_I = 'Mackenzie diabase, Great Slave Lake area'
L_P = 'Mackenzie diabases and contact rocks, Park (1974) sites'
L_F = 'Possible Mackenzie dyke, southeast Ungava Bay'
L_ALL = 'Mackenzie igneous event'
LOC = L_ALL
AGE = dict(age_low=1265, age_high=1269, age_unit='Ma')
AGE_MUSKOX = dict(age_low=1266, age_high=1274, age_unit='Ma')
HOST_AGE = dict(age_low=1265, age_high=2700, age_unit='Ma')   # host rocks: older than the diabase; not a measured age
HOST_NOTE = (' Host rock older than the intruding Mackenzie diabase; the age bracket (1265-2700 Ma) '
             'is not a measured age.')
CHRM = 'characteristic'

rows = []


def add(**kw):
    base = dict(result_type='i', result_quality='g', dir_tilt_correction=0,
                dir_comp_name=CHRM, dir_nrm_origin='p', **AGE)
    base.update(kw)
    base['unit'] = base['location']          # study grouping, used for selections
    base['location'] = LOC
    rows.append(base)


def vgp_calc(dec, inc, lat, lon):
    plon, plat, _, _ = pmag.dia_vgp(dec, inc, 0, lat, lon)
    return round(float(plat), 1), round(float(plon), 1)


def dpdm(dec, inc, a95, lat, lon):
    if a95 is None or not np.isfinite(a95):
        return None, None
    _, _, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    return round(float(dp), 1), round(float(dm), 1)


def k_a95(n, r):
    k = (n - 1) / (n - r)
    a95 = np.degrees(np.arccos(1 - (n - r) / r * (20 ** (1 / (n - 1)) - 1)))
    return round(k, 1), round(a95, 1)


def pcoord(s):
    """'03N, 170W' -> (3, 190); '0, 181W' -> (0, 179)."""
    la, lo = [x.strip() for x in s.split(',')]
    lat = 0.0 if la in ('0', '000') else float(la[:-1]) * (-1 if la[-1] == 'S' else 1)
    lon = float(lo[:-1]) * (-1 if lo[-1] == 'W' else 1) % 360
    return lat, lon


# ---- Fahrig & Jones (1969): carried over, unverified ------------------------------
# site, area, type, lat, lon, D, I, n, k, a95, VGP lat, VGP lon, quality
FJ = [
    ('FJ69-1', 'A', 'Volcanic Dike', 65.1, 242.4, 233.0, 25.0, 4, 169, 5.4, -2.0, 191.0, 'g'),
    ('FJ69-2', 'A', 'Volcanic Dike', 65.8, 248.9, 235.5, 22.5, 4, 280, 4.2, -3.0, 195.0, 'g'),
    ('FJ69-3', 'B', 'Volcanic Dike', 55.8, 264.15, 252.5, 52.5, 6, 49, 8.2, 18.0, 207.0, 'g'),
    ('FJ69-4', 'B', 'Volcanic Dike', 54.8, 265.75, 249.0, 28.0, 5, 33, 11.0, 1.0, 201.0, 'g'),
    ('FJ69-5', 'B', 'Volcanic Dike', 54.7, 264.15, 261.0, 25.0, 3, 27, 16.0, 5.0, 189.0, 'g'),
    ('FJ69-6', 'B', 'Volcanic Dike', 55.45, 261.6, 264.5, 28.0, 4, 165, 5.5, 9.0, 185.0, 'g'),
    ('FJ69-7', 'C', 'Volcanic Dike', 66.35, 272.35, 261.0, 17.5, 5, 1530, 1.6, 5.0, 194.0, 'g'),
    ('FJ69-8', 'C', 'Volcanic Dike', 67.05, 272.75, 267.5, 26.0, 5, 17, 15.0, 11.0, 190.0, 'g'),
    ('FJ69-9', 'C', 'Volcanic Dike', 68.45, 277.8, 267.5, 10.5, 5, 128, 5.5, 4.0, 192.0, 'g'),
    ('FJ69-10', 'D', 'Sill', 62.7, 249.65, 243.0, 18.0, 6, 570, 2.4, -3.0, 188.0, 'g'),
    ('FJ69-11', 'D', 'Sill', 62.7, 250.15, 201.0, 85.0, 4, 74, 8.1, 53.3, 244.2, 'b'),
    ('FJ69-12', 'D', 'Volcanic Dike', 62.55, 250.85, 237.5, 32.5, 4, 212, 4.8, 2.0, 197.0, 'g'),
    ('FJ69-13', 'D', 'Volcanic Dike', 62.45, 249.35, 239.0, 41.0, 4, 164, 5.5, 8.0, 197.0, 'g'),
    ('FJ69-14', 'D', 'Sill', 62.55, 248.5, 238.5, 19.5, 4, 1030, 2.2, -5.0, 191.0, 'g'),
    ('FJ69-15', 'D', 'Sill', 62.8, 249.25, 245.5, 21.0, 4, 626, 2.8, -1.0, 186.0, 'g'),
]
FJ_AREA = {'A': 'Mackenzie diabase dike (area A).',
           'B': 'Diabase dike of north-eastern Manitoba (area B), assigned to the Mackenzie event by its pole.',
           'C': 'Diabase dike of Melville Peninsula (area C), assigned to the Mackenzie event by its pole.',
           'D': 'East Arm diabase of Great Slave Lake (area D).'}
for (site, area, gtype, lat, lon, dec, inc, n, k, a95, vlat, vlon, q) in FJ:
    dp, dm = dpdm(dec, inc, a95, lat, lon)
    desc = (FJ_AREA[area] + ' Site direction (Table I) and VGP (Table III) of Fahrig and '
            'Jones (1969).')
    origin = 'p'
    if site == 'FJ69-11':
        desc = ('East Arm diabase site with an anomalous steep direction, which Fahrig and '
                'Jones (1969) exclude as a block that may have rotated; it is not included in '
                'a pole. VGP calculated from the direction (no Table III pole).')
        origin = None
    add(site=site, location=L_FJ, result_quality=q, dir_nrm_origin=origin, method_codes='LP-DIR-AF:DE-FM',
        citations=C_FJ, geologic_classes='Intrusive', geologic_types=gtype,
        lithologies='Diabase', lat=lat, lon=lon, dir_dec=dec, dir_inc=inc,
        dir_alpha95=a95, dir_k=k, dir_n_samples=n, vgp_lat=vlat, vgp_lon=vlon,
        vgp_dp=dp, vgp_dm=dm, description=desc)

# ---- Robertson (1969) ---------------------------------------------------------------
# Muskox zones: B-statistics (group directions, unit weight) AF 75 Oe, Table VII;
# D-statistics (group poles, unit weight) Table VII.
# site, lith, lat, lon, D, I, N groups, R, k, a95, n sites, D-pole lat, lon(W), Dk, Da
R_ZONES = [
    ('R69-upper-border-zone', 'Gabbro:Granophyre', 67.05, 244.7, 240, 37, 2, 1.988, 81, 28, 9,
     8.5, 170.0, 93, 26,
     'Upper border zone of the Muskox Intrusion (granophyre and granophyric gabbro groups)'),
    ('R69-central-layered-series', 'Gabbro:Websterite:Clinopyroxenite:Peridotite', 66.95, 244.8,
     239, 37, 9, 8.574, 19, 12, 40, 9.8, 168.8, 18, 13,
     'Central layered series of the Muskox Intrusion (gabbro, pyroxenite and peridotite groups)'),
    ('R69-marginal-zone', 'Peridotite:Picrite:Norite', 66.8, 244.8, 242, 30, 3, 2.876, 16, 32, 16,
     6.1, 172.9, 33, 22,
     'Marginal zone of the Muskox Intrusion (peridotite margin, picrite and norite groups)'),
]
for (site, lith, lat, lon, dec, inc, n, r, k, a95, nsites, plat, plonw, pk, pa95, what) in R_ZONES:
    dp, dm = dpdm(dec, inc, a95, lat, lon)
    q = 'g'
    add(site=site, location=L_R, method_codes='LP-DIR-AF:DE-BLANKET:DE-FM:DE-VGP', **AGE_MUSKOX,
        citations=C_R, geologic_classes='Intrusive', geologic_types='Pluton',
        lithologies=lith, lat=lat, lon=lon, dir_dec=dec, dir_inc=inc, dir_alpha95=a95,
        dir_k=k, dir_r=r, dir_n_samples=n, dir_comp_name=CHRM,
        vgp_lat=plat, vgp_lon=round(360 - plonw, 1), vgp_k=pk, vgp_alpha95=pa95,
        description=(
            f'{what}; unit mean, not a single site. Direction: mean of {n} petrological-group '
            f'means (unit weight; {nsites} valid sites) after AF cleaning at 75 Oe (Robertson, '
            '1969, Table VII B statistics). VGP: mean of the group poles (Table VII D '
            'statistics), whose precision is given as vgp_k and vgp_alpha95. Coordinates are '
            'representative of the zone, read from the geological map (Fig. 2).'))
# Lava flows and dykes: valid sites, sites unit weight, AF 75 Oe (Table VI = Table VII C).
R_ZONES2 = [
    ('R69-coppermine-lavas', 'Extrusive', 'Lava Flow', 'Basalt', 67.3, 244.1, 243, 22, 21,
     20.419, 34, 5,
     'Coppermine River Group tholeiitic basalt flows (21 valid sites of 24 flows sampled)'),
    ('R69-mackenzie-dykes', 'Intrusive', 'Volcanic Dike', 'Diabase', 66.9, 244.8, 230, 25, 21,
     17.573, 6, 14,
     'Mackenzie diabase dykes around the Muskox Intrusion (21 valid sites on 20 dykes)'),
]
for (site, gcls, gtype, lith, lat, lon, dec, inc, n, r, k, a95, what) in R_ZONES2:
    vlat, vlon = vgp_calc(dec, inc, lat, lon)
    dp, dm = dpdm(dec, inc, a95, lat, lon)
    add(site=site, location=L_R, method_codes='LP-DIR-AF:DE-BLANKET:DE-FM:DE-VGP',
        citations=C_R, geologic_classes=gcls, geologic_types=gtype, lithologies=lith,
        lat=lat, lon=lon, dir_dec=dec, dir_inc=inc, dir_alpha95=a95, dir_k=k, dir_r=r,
        dir_n_samples=n, dir_comp_name=CHRM, vgp_lat=vlat, vgp_lon=vlon,
        vgp_dp=dp, vgp_dm=dm,
        description=(
            f'{what}; unit mean, not a single site. Direction: mean of the valid site means '
            '(sites unit weight) after AF cleaning at 75 Oe (Robertson, 1969, Tables VI and '
            'VII). VGP computed from this direction at representative coordinates read from '
            'Figs. 1 and 2; Robertson tabulates poles only for the all-site means (Table V).'))

# ---- Irving, Park & McGlynn (1972a) Table 2 ------------------------------------
# site, kind, n, h (Oe), D, I, pole (or None), lat, lon(W), class, type, lith, used, note
IRV = [
    ('S62', 'diabase sill', 4, 300, 250, 17, '01S, 179W', 62.5, 110.9, 'Intrusive', 'Sill', 'Diabase', 'g', ''),
    ('S63', 'diabase sill', 5, 300, 241, 22, None, 62.5, 110.9, 'Intrusive', 'Sill', 'Diabase', 'g',
     ' Sill about 30 m thick.'),
    ('B63', 'fine-grained baked sandstone', 4, 2900, 227, 34, None, 62.5, 110.9, 'Sedimentary',
     'Baked Contact', 'Sandstone', 'g',
     ' Very fine-grained metamorphosed Et-Then Group sediment immediately above the site 63 '
     'sill; coercivity exceeds 1000 Oe. This baked host rock of the contact test is not '
     'included in a pole.'),
    ('C63', 'combined diabase and baked sandstone', 9, None, 235, 28, '02S, 164W', 62.5, 110.9,
     'Intrusive:Sedimentary', 'Sill', 'Diabase:Sandstone', 'g',
     ' Authors site mean combining the site 63 sill and its baked contact; a site of their '
     '10-site pole. The recompiled pole uses the diabase-only mean (S63).'),
    ('S64', 'diabase sill', 5, 300, 248, 9, None, 62.3, 110.8, 'Intrusive', 'Sill', 'Diabase', 'g', ''),
    ('B64', 'baked conglomerate', 3, 400, 252, 30, None, 62.3, 110.8, 'Sedimentary', 'Baked Contact',
     'Conglomerate', 'g',
     ' Silicified Murky Formation conglomerate (mostly gneiss pebbles) in an inclusion near the '
     'upper contact of the site 64 sill. This baked host rock of the contact test is not '
     'included in a pole.'),
    ('C64', 'combined diabase and baked conglomerate', 8, None, 250, 17, '02S, 179W', 62.3, 110.8,
     'Intrusive:Sedimentary', 'Sill', 'Diabase:Conglomerate', 'g',
     ' Authors site mean combining the site 64 sill and its baked contact; a site of their '
     '10-site pole. The recompiled pole uses the diabase-only mean (S64).'),
    ('L75', 'diabase lopolith', 4, 500, 237, 28, '01S, 165W', 62.4, 111.3, 'Intrusive', 'Sill',
     'Diabase', 'g', ''),
    ('S76', 'diabase sill', 5, 300, 253, 18, '0, 181W', 62.5, 111.1, 'Intrusive', 'Sill', 'Diabase', 'g', ''),
    ('S78', 'diabase sill', 5, 300, 247, 15, '04S, 177W', 62.2, 111.6, 'Intrusive', 'Sill', 'Diabase', 'g', ''),
    ('S86', 'diabase sill', 5, 200, 259, 28, '08N, 185W', 62.3, 111.6, 'Intrusive', 'Sill', 'Diabase', 'g', ''),
    ('D90', 'diabase dike 0.5 m wide', 4, 300, 237, 23, '04S, 167W', 62.3, 111.6, 'Intrusive',
     'Volcanic Dike', 'Diabase', 'g',
     ' Thin, very fine-grained dike, the most stable diabase studied.'),
    ('D29', 'diabase dike 60 m wide', 9, 300, 268, 22, None, 64.1, 97.1, 'Intrusive', 'Volcanic Dike',
     'Diabase', 'g', ' West of Blaker Lake.'),
    ('B29', 'baked gneiss', 8, 300, 268, 24, None, 64.1, 97.1, 'Metamorphic', 'Baked Contact', 'Gneiss', 'g',
     ' Red Hudsonian granite (baked gneiss in Table 2) sampled 0-3 m from the site 29 dike '
     'contact; its direction agrees with the dike. This baked host rock of the contact test is '
     'not included in a pole.'),
    ('C29', 'combined diabase dike and baked gneiss', 17, None, 268, 23, '10N, 180W', 64.1, 97.1,
     'Intrusive:Metamorphic', 'Volcanic Dike', 'Diabase:Gneiss', 'g',
     ' Authors site mean combining the site 29 dike and its baked contact; a site of their '
     '10-site pole. The recompiled pole uses the diabase-only mean (D29).'),
    ('D175', 'diabase dike', 3, 300, 253, 27, '07N, 188W', 66.9, 119.1, 'Intrusive', 'Volcanic Dike',
     'Diabase', 'g', ' Near Great Bear Lake; collected by J. A. Donaldson.'),
]
for (site, kind, n, h, dec, inc, pole, lat, lonw, gcls, gtype, lith, q, note) in IRV:
    lon = round(360 - lonw, 1)
    if pole:
        vlat, vlon = pcoord(pole)
        vtxt = 'VGP as tabulated (Table 2).'
    else:
        vlat, vlon = vgp_calc(dec, inc, lat, lon)
        vtxt = 'VGP computed from the direction; not tabulated for this row.'
    htxt = f'AF cleaning at {h} Oe' if h else 'combined mean of the cleaned directions'
    origin = 's' if site.startswith('B') else (None if site.startswith('C') else 'p')
    ages = HOST_AGE if site.startswith('B') else AGE
    add(site=site, location=L_I, result_quality=q, dir_nrm_origin=origin, **ages,
        method_codes='LP-DIR-AF:DE-BLANKET:DE-FM', citations=C_I, geologic_classes=gcls,
        geologic_types=gtype, lithologies=lith, lat=lat, lon=lon, dir_dec=dec, dir_inc=inc,
        dir_n_samples=n, dir_comp_name=CHRM, vgp_lat=vlat, vgp_lon=vlon,
        description='')
    tag, rest = '', note.strip()
    add_desc = (f'{tag}Irving et al. (1972a) Table 2 site {site[1:]}, {kind}; {htxt}; n is '
                f'cores or hand samples (two specimens each). {vtxt} {rest}').strip()
    rows[-1]['description'] = add_desc + (HOST_NOTE if site.startswith('B') else '')

# ---- Park (1974) Table 1, rows assigned to the Mackenzie igneous episode ---------
# site, N used, discarded, af, D, I, R, pole, lat, lon(W), role
P74 = [
    ('22D', 5, 0, 250, 269, 7, 4.95, '03N, 170W', 64.1, 82.4, 'part:22'),
    ('22C', 4, 1, 750, 258, 3, 3.99, '04S, 161W', 64.1, 82.4, 'part:22'),
    ('22Mean', 9, None, None, 264, 5, 8.90, '01S, 166W', 64.1, 82.4, 'unit'),
    ('24D', 5, 0, 300, 261, 13, 4.94, '02N, 162W', 64.1, 82.4, 'unit'),
    ('35D', 11, 0, 400, 267, 18, 10.86, '07N, 172W', 64.4, 89.3, 'unit'),
    ('35C1', 5, 0, 250, 264, 42, 4.70, '19N, 163W', 64.4, 89.3, 'reject'),
    ('35C2', 3, 2, 200, 268, 41, 2.64, '20N, 166W', 64.4, 89.3, 'reject'),
    ('38D', 10, 0, 250, 267, 16, 9.95, '06N, 175W', 67.7, 91.1, 'part:38'),
    ('38C', 5, 0, 500, 266, 26, 4.99, '11N, 172W', 67.7, 91.1, 'part:38'),
    ('38Mean', 15, None, None, 267, 19, 14.88, '08N, 174W', 67.7, 91.1, 'unit'),
    ('39D', 8, 0, 500, 258, 21, 7.85, '05N, 162W', 66.4, 87.7, 'unit'),   # printed 172W (misprint)
    ('39C', 4, 1, 150, 299, 74, 3.58, '63N, 160W', 66.4, 87.7, 'reject'),
    ('5AD', 5, 0, 300, 247, 27, 4.97, '02N, 173W', 62.2, 109.7, 'part:5A'),
    ('5AC', 3, 0, 400, 272, 46, 2.93, '25N, 187W', 62.2, 109.7, 'part:5A'),
    ('5AMean', 8, None, None, 255, 34, 7.68, '10N, 177W', 62.2, 109.7, 'unit'),
    ('10AD', 5, 0, 400, 218, 35, 4.99, '02S, 149W', 62.9, 113.3, 'unit'),
    ('13AS', 5, 2, 400, 236, 7, 4.96, '12S, 169W', 62.2, 111.4, 'part:13A'),
    ('13AC', 5, 0, 500, 248, 34, 4.82, '07N, 173W', 62.2, 111.4, 'part:13A'),
    ('13AMean', 10, None, None, 241, 20, 9.46, '03S, 171W', 62.2, 111.4, 'unit'),
    ('84D', 6, 1, 250, 272, 27, 5.90, '14N, 195W', 62.0, 109.6, 'part:84'),
    ('84C', 5, 0, 500, 243, 20, 4.96, '03S, 171W', 62.0, 109.6, 'part:84'),
    ('84Mean', 11, None, None, 258, 25, 10.56, '06N, 183W', 62.0, 109.6, 'unit'),
    ('86D', 5, 3, 300, 292, 55, 4.89, '41N, 199W', 62.0, 109.6, 'reject'),
    ('86C', 2, 1, 500, 248, 19, 1.96, '01S, 176W', 62.0, 109.6, 'unit'),
    ('103S', 5, 0, 300, 246, 31, 4.98, '05N, 172W', 62.7, 110.5, 'unit'),
    ('104S', 5, 0, 400, 242, 14, 4.99, '06S, 173W', 62.8, 110.4, 'unit'),
]
# country-rock lithology from the Appendix
P74_CROCK = {'22': ('Not Specified', 'Not Specified', 'map unit 5 of Heywood (1967)'),
             '35': ('Not Specified', 'Not Specified', 'map unit 9a of Heywood (1967)'),
             '38': ('Not Specified', 'Not Specified', 'map unit 9a of Heywood (1967)'),
             '39': ('Not Specified', 'Not Specified', 'map unit 10 of Heywood (1967)'),
             '5A': ('Intrusive', 'Granite', 'granite, east margin'),
             '13A': ('Intrusive', 'Syenite', 'baked syenite, lower margin out to 0.2 m'),
             '84': ('Metamorphic', 'Gneiss', 'granite gneiss, margin out to 0.3 m'),
             '86': ('Metamorphic', 'Gneiss', 'granite gneiss within 0.2 m of the margin')}
P74_BODY = {'22': 'dike 15 m wide', '24': 'dike 50 m wide', '35': 'dike 90 m wide',
            '38': 'dike 40 m wide, sampled previously by Fahrig and Jones (1969)',
            '39': 'dike 65 m wide', '5A': 'dike 30 m wide, south shore of Siltaza Lake',
            '10A': 'dike 60 m wide, west shore of Lee Lake',
            '13A': 'sill, Christie Bay of Great Slave Lake', '84': 'dike 15 m wide, Nonacho Lake',
            '86': 'dike near site 84', '103': 'sill, Pethei Peninsula',
            '104': 'sill, Kahochella Peninsula'}
for (site, n, disc, af, dec, inc, r, pole, lat, lonw, role) in P74:
    lon = round(360 - lonw, 1)
    num = re.match(r'^(\d+A?)', site).group(1)
    kind = ('mean' if site.endswith('Mean') else
            'country rock' if 'C' in site[len(num):] else
            'sill' if site.endswith('S') else 'dike')
    vlat, vlon = pcoord(pole)
    k, a95 = k_a95(n, r)
    dp, dm = dpdm(dec, inc, a95, lat, lon)
    crock = P74_CROCK.get(num)
    if kind == 'country rock':
        gcls, lith, gtype = crock[0], crock[1], 'Baked Contact'
        what = f'adjacent country rock ({crock[2]}) of the {P74_BODY[num]}'
    elif kind == 'mean':
        gcls = 'Intrusive' if crock[0] in ('Intrusive', 'Not Specified') else 'Intrusive:' + crock[0]
        if crock[0] == 'Not Specified':
            gcls = 'Intrusive:Not Specified'
        lith = 'Diabase:' + crock[1]
        gtype = 'Volcanic Dike' if num != '13A' else 'Sill'
        what = (f'mean of the {P74_BODY[num]} and its adjacent country rock ({crock[2]}), '
                'samples unit weight')
    else:
        gcls, lith = 'Intrusive', 'Diabase'
        gtype = 'Sill' if kind == 'sill' else 'Volcanic Dike'
        what = f'diabase {P74_BODY[num]}' if num in P74_BODY else 'diabase'
    tag = ''
    q = 'g'
    origin = 's' if kind == 'country rock' else (None if kind == 'mean' else 'p')
    ages = HOST_AGE if kind == 'country rock' else AGE
    if role.startswith('part:'):
        tag = (f'Part of the site {role[5:]} mean, which Park uses as the unit; not used '
               'separately in a pole. ')
    elif role == 'reject':
        q = 'b'
        origin = None
        tag = 'Rejected by Park for low coercivity; not used in a pole. '
    disc_txt = f' {disc} sample(s) discarded.' if disc else ''
    af_txt = f' AF cleaning at {af} Oe.' if af else ''
    misprint = (' Table 1 prints the pole as 05N 172W; the direction, Fig. 2 and the '
                'published mean require 162W, used here.' if site == '39D' else '')
    if site == '39D':
        tag = ('Same dyke as Fahrig and Jones (1969) site 7 (FJ69-7; Park, 1974, Appendix), '
               'whose direction is better defined (k 1530, alpha95 1.6, against k 47, '
               'alpha95 8.2 here); not used in the compilation pole, so that the dyke is '
               'counted once. ')
    add(site=f'P74-{site}', location=L_P, result_quality=q, dir_nrm_origin=origin, **ages,
        method_codes='LP-DIR-AF:DE-BLANKET:DE-FM', citations=C_P, geologic_classes=gcls,
        geologic_types=gtype, lithologies=lith, lat=lat, lon=lon, dir_dec=dec, dir_inc=inc,
        dir_r=r, dir_k=k, dir_alpha95=a95, dir_n_samples=n, vgp_lat=vlat, vgp_lon=vlon,
        vgp_dp=dp, vgp_dm=dm,
        description=(f'{tag}Park (1974) Table 1 site {site.replace("Mean", " Mean")}: {what}.'
                     f'{af_txt}{disc_txt} k and alpha95 computed from the tabulated R. VGP as '
                     f'tabulated.{misprint}' + (HOST_NOTE if kind == 'country rock' else '')))

# ---- Fahrig (1986) Table 8.1, possible Mackenzie dyke FA6709 ------------------------
add(site='FA6709', location=L_F, **AGE, method_codes='LP-DIR-AF:LP-DIR-T:DE-BLANKET:DE-FM:SO-SUN',
    citations=C_F, geologic_classes='Intrusive', geologic_types='Volcanic Dike',
    lithologies='Diabase', lat=58.4, lon=295.2, dir_dec=281.5, dir_inc=-7.0, dir_k=125,
    dir_alpha95=6.0, dir_n_samples=6, vgp_lat=2.8, vgp_lon=193.7, vgp_dp=3.0, vgp_dm=6.0,
    description=('Fahrig (1986) Table 8.1 site FA6709: 25 m thick, NNW-trending diabase dyke '
                 'southeast of Ungava Bay, interpreted as possibly a Mackenzie dyke from its '
                 'pole. Cleaned direction after AF treatment (field tabulated as 800 in the '
                 'AF (mT) column); thermal demagnetization of at least one specimen. Virtual '
                 'pole as published (166.3W, 2.8N; dp 3, dm 6). Coordinates read from the '
                 'sampling map (Fig. 8.1). Undated; given the Mackenzie age bracket on its '
                 'assignment to the event.'))

sites = pd.DataFrame(rows)
col_order = ['site', 'location', 'result_type', 'result_quality', 'method_codes', 'citations',
             'geologic_classes', 'geologic_types', 'lithologies', 'lat', 'lon',
             'age_low', 'age_high', 'age_unit', 'dir_tilt_correction', 'dir_dec', 'dir_inc',
             'dir_alpha95', 'dir_k', 'dir_r', 'dir_n_samples', 'dir_comp_name', 'dir_nrm_origin', 'vgp_lat',
             'vgp_lon', 'vgp_dp', 'vgp_dm', 'vgp_k', 'vgp_alpha95', 'description']
units = sites['unit']
sites = sites[col_order]
for c in ['dir_k', 'dir_alpha95', 'dir_r', 'vgp_dp', 'vgp_dm', 'vgp_k', 'vgp_alpha95']:
    sites[c] = pd.to_numeric(sites[c])

good = sites[sites['result_quality'] == 'g']
# recompiled (compilation) pole: igneous rows with at least three samples/units, excluding
# rows that are parts of a unit mean, baked host rocks and the authors combined means
part_rows = {f'P74-{s[0]}' for s in P74 if s[-1].startswith('part:')}
host_or_combined = {'B63', 'B64', 'B29', 'C63', 'C64', 'C29'}
resampled = {'P74-39D'}   # same dyke as FJ69-7, which has the better-defined direction
combined = good[(pd.to_numeric(good['dir_n_samples']) >= 3) & ~good['site'].isin(part_rows)
                & ~good['site'].isin(host_or_combined) & ~good['site'].isin(resampled)]
assert len(combined) == 39, len(combined)
irving = good[good['site'].isin(['S62', 'C63', 'C64', 'L75', 'S76', 'S78', 'S86', 'D90', 'C29', 'D175'])]
assert len(irving) == 10


def fisher(df, a, b):
    return ipmag.fisher_mean(dec=df[a].tolist(), inc=df[b].tolist())


GEOG = dict(continent_ocean='North America', country='Canada', terranes='Laurentia')


def uniq(series):
    out = []
    for v in ':'.join([s for s in series if isinstance(s, str)]).split(':'):
        if v and v not in out:
            out.append(v)
    return ':'.join(out)


DESC_ALL = (
    'All sites of the ca. 1267 Ma Mackenzie igneous event in this contribution: Mackenzie '
    'diabase dikes and sills, the Muskox Intrusion and the Coppermine River lavas across the '
    'Canadian Shield of the Northwest Territories, Nunavut, Manitoba and Quebec, from Fahrig and '
    'Jones (1969), Robertson (1969, zone means), Irving et al. (1972a), Park (1974) and Fahrig '
    '(1986). Rows in no pole: baked host rocks of the contact test of Irving et al. (1972a); '
    'country rocks adjacent to the Park (1974) dikes and the diabase and country-rock parts of '
    'his unit means; Park site 86C (two samples); Park dyke 39D, a resampling of Fahrig and Jones site 7; Fahrig and Jones site 11 and the low-coercivity '
    'rows Park rejected. Age bracket: U-Pb dates on the Mackenzie dykes and the Muskox Intrusion '
    '(LeCheminant and Heaman, 1989; ages table).')
DESC_ALLPOLE = (
    'Recompiled pole of the ca. 1267 Ma Mackenzie igneous event (giant radiating Mackenzie dyke '
    'swarm, sills, Muskox Intrusion and Coppermine River lavas) across the Canadian Shield: '
    'Fisher mean of site and unit VGPs from Fahrig and Jones (1969), Robertson (1969, zone '
    'means), Irving et al. (1972a, diabase-only site means), Park (1974, his twelve units except '
    'site 86C and dyke 39D, a resampling of the Fahrig and Jones site 7 dyke) and Fahrig (1986, '
    'one possible Mackenzie dyke), using rows with at least three '
    'samples or units. All VGPs share one polarity. Positive baked-contact test of Irving et al. '
    '(1972a): baked Et-Then sediments, Murky conglomerate and Hudsonian granite carry the diabase '
    'direction whereas unbaked Et-Then red beds carry a distinct magnetization. The mean '
    'direction is descriptive only because the sites span more than 2000 km. Age from U-Pb '
    'baddeleyite (LeCheminant and Heaman, 1989).')
DESC_IRV = (
    'Pole of Irving et al. (1972a) for Mackenzie diabase sills, lopolith and dikes of the East Arm '
    'of Great Slave Lake, with sites near Blaker Lake (29) and Great Bear Lake (175): Fisher mean '
    'of their ten site poles, which at sites 63, 64 and 29 combine the diabase and its baked '
    'contact rock; the authors give 1N, 176W (K 68, A95 6). Baked Et-Then sediments, Murky '
    'conglomerate and Hudsonian granite carry the diabase direction whereas unbaked Et-Then red '
    'beds carry a distinct WNW-up magnetization, a positive baked-contact test showing that the '
    'diabase magnetization is primary.')
allr = sites
loc_rows = [{
    'location': LOC, 'location_type': 'Region', 'sites': ':'.join(allr['site']),
    'method_codes': uniq(allr['method_codes']), 'citations': ':'.join([C_I, C_FJ, C_R, C_P, C_F, C_LH]),
    'geologic_classes': uniq(allr['geologic_classes']), 'lithologies': uniq(allr['lithologies']),
    'lat_s': allr['lat'].min(), 'lat_n': allr['lat'].max(),
    'lon_w': allr['lon'].min(), 'lon_e': allr['lon'].max(),
    'age_low': 1265, 'age_high': 1274, 'age_unit': 'Ma', **GEOG, 'description': DESC_ALL}]
for rname, sub, cits, desc, nominal in [
        ('Mackenzie igneous event ca. 1267 Ma recompiled pole', combined,
         ':'.join([C_I, C_FJ, C_R, C_P, C_F, C_LH]), DESC_ALLPOLE, True),
        ('Mackenzie diabase, Great Slave Lake area pole (Irving et al. 1972a)', irving,
         C_I, DESC_IRV, False)]:
    p, d = fisher(sub, 'vgp_lon', 'vgp_lat'), fisher(sub, 'dir_dec', 'dir_inc')
    r = {'location': LOC, 'location_type': 'Region', 'result_name': rname,
         'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(sub['site']),
         'method_codes': uniq(list(sub['method_codes']) + ['DE-VGP', 'ST-C']), 'citations': cits,
         'geologic_classes': uniq(sub['geologic_classes']), 'lithologies': uniq(sub['lithologies']),
         'lat_s': sub['lat'].min(), 'lat_n': sub['lat'].max(),
         'lon_w': sub['lon'].min(), 'lon_e': sub['lon'].max(),
         'age': '1267' if nominal else '', 'age_low': 1265, 'age_high': 1269, 'age_unit': 'Ma',
         'dir_tilt_correction': 0,
         'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
         'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
         'dir_n_sites': int(d['n']), 'pole_comp_name': CHRM,
         'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
         'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
         'pole_n_sites': int(p['n']), 'pole_reversed_perc': 0, 'contact_test': 'C+',
         **GEOG, 'description': desc}
    loc_rows.append(r)
locs = pd.DataFrame(loc_rows)
for c in ('dir_n_sites', 'pole_n_sites', 'pole_reversed_perc', 'age_low', 'age_high'):
    locs[c] = locs[c].map(lambda x: '' if pd.isna(x) else str(int(x)))
for c in ('dir_n_samples', 'age_low', 'age_high'):
    sites[c] = sites[c].map(lambda x: '' if x is None or pd.isna(x) else str(int(x)))

TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic', timescale_period='Ectasian')
ages = pd.DataFrame([
    dict(location=LOC, age=1267, age_sigma=1, age_unit='Ma',
         method_codes='GM-UPB-CC-T0', citations=C_LH, **TS,
         description=('U-Pb baddeleyite upper-intercept age of four Mackenzie diabase dykes '
                      '(Snow Bunting Lake, Overby Lake, Schultz Lake and Tremblay Lake), '
                      '1267 +/- 2 Ma (two sigma; LeCheminant and Heaman, 1989).')),
    dict(location=LOC, age=1270, age_sigma=2, age_unit='Ma',
         method_codes='GM-UPB-CC-T0', citations=C_LH, **TS,
         description=('U-Pb baddeleyite and zircon upper-intercept age of the Muskox intrusion, '
                      '1270 +/- 4 Ma (two sigma; LeCheminant and Heaman, 1989).')),
])


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)


write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
stamp = date.today().strftime('%d.%b.%Y')
combined_path = os.path.join(OUT, f'Irving1972_Mackenzie_dyke_swarm_{stamp}.txt')
with open(combined_path, 'w', encoding='utf-8') as f:
    for i, (kind, df) in enumerate([('locations', locs), ('sites', sites), ('ages', ages)]):
        if i:
            f.write('>>>>>>>>>>\n')
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)

print(f'-I- sites {len(sites)} rows ({len(good)} good), locations {len(locs)}, ages {len(ages)}')
for r in loc_rows[1:]:
    print(f"  {r['result_name'][:60]:60s} pole {r['pole_lat']}/{r['pole_lon']} "
          f"A95 {r.get('pole_alpha95', '')} K {r.get('pole_k', '')} N {r['pole_n_sites']}")
print('  combined N (sum of dir_n_samples):', int(pd.to_numeric(combined['dir_n_samples']).sum()))
EXPECT = (2.5, 189.3, 2.8, 39)
p = fisher(combined, 'vgp_lon', 'vgp_lat')
assert (round(p['inc'], 1), round(p['dec'], 1), round(p['alpha95'], 1), int(p['n'])) == EXPECT, p

from validate_magic_contribution import validate_upload_file
validate_upload_file(combined_path, tables=['locations', 'sites', 'ages'], server=True)
