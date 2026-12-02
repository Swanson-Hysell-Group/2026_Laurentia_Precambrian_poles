"""Build the MagIC contribution for the ca. 1430 Ma Rocky Mountain intrusions (1430_Rocky).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Harlan, S. S., Snee, L. W., Geissman, J. W., & Brearley, A. J. (1994). Paleomagnetism of
the Middle Proterozoic Laramie anorthosite complex and Sherman Granite, southern Laramie
Range, Wyoming and Colorado. J. Geophys. Res. 99(B9), 17,997-18,020. doi:10.1029/94JB00580
Harlan, S. S., & Geissman, J. W. (1998). Paleomagnetism of the Middle Proterozoic Electra
Lake Gabbro, Needle Mountains, southwestern Colorado. J. Geophys. Res. 103(B7),
15,497-15,507. doi:10.1029/98JB01350
Paleomagnetic measurements were made at the University of New Mexico, Albuquerque (Harlan et
al., 1994, Acknowledgments).

Sources and checks
------------------
- Both Table 2s (site means) were transcribed from the page images.
- Harlan et al. (1994) Table 2 prints La2 Slong 245.511 and La5 Slat 51.780; the sites are
  stored at 254.511 and 41.780, which place them with their neighbouring sites (La1/La3 and
  La6-La9).
- La40 is a syenitic xenolith within the Sherman Granite and is listed with the Sherman
  sites in Table 2; La15 is an anorthosite xenolith in monzosyenite.
- Electra Lake: the five Pdb sites are mafic (diabase) dikes that cut the Twilight Gneiss
  (Harlan & Geissman, 1998, p. 15,499); ELA6 is a site in gneiss ca. 0.75 km from the
  southern contact where only the dike samples gave results (Table 2 note), stored as
  diabase; ELA7 is a contact melt-zone site at the southern margin of the gabbro. Site
  coordinates are given to 4 decimals (deg W converted to deg E).
- dir_n_samples is n (1994) or N (1998), the samples used in the site mean (the 1998 N
  includes the great circles given in parentheses); dir_n_total_samples is N0.
- Site VGPs are calculated from the site directions at the site coordinates, in the
  polarity of the site direction. They agree with the VGPs printed in Table 2 (1994: in situ;
  1998: tilt-corrected) within 0.4 deg except at La27 (the printed VGP is that of L3), Sg3
  and ELB12 (ca. 1 deg); the printed values are given in those site descriptions. The unit
  poles calculated from these VGPs agree with Table 3 of each paper within 0.1 deg
  (asserted below).
- Unstable sites, for which the papers give no characteristic direction, are not entered.

Structure and interpretation
----------------------------
- Locations: Laramie anorthosite complex, Sherman Granite and Electra Lake Gabbro, each with
  its pole (the Sherman Granite also with the late Paleozoic overprint pole of Harlan et al.,
  1994, Table 3, and Electra Lake also with its tilt-corrected pole); and the combined 'Mean
  Rocky Mountain intrusions' pole, which is the pole of the Swanson-Hysell et al. (2026)
  compilation and whose sites are those of the three unit locations.
- Unit poles use the authors' site selections (Table 3): Laramie 29 sites (including the
  La15 xenolith), Sherman 12 sites (including La40), Electra Lake 21 sites. The combined pole
  is the union of the three (62 sites). The single-polarity subsets and the 8-site Sherman
  and combined Laramie-Sherman means of Table 3 are not entered as poles.
- All poles are Fisher means of the polarity-unified site VGPs, reported at the
  southern-hemisphere antipode as in the papers. Two Sherman sites (Sg3, Sg4) are of
  opposite polarity.
- In-situ directions are used for the unit poles and the combined pole: the Laramie fold
  test (igneous layering) is negative at the 99% level and the Sherman Granite has no
  paleohorizontal. Harlan & Geissman (1998) prefer the Electra Lake direction corrected for
  the ca. 5 deg tilt of the overlying Middle Cambrian Ignacio Formation; that tilt-corrected
  pole is entered as a second Electra Lake row. Tilt-corrected site rows
  (dir_tilt_correction = 100) are included where the papers tabulate them: Laramie
  directions corrected for the attitude of igneous layering (La1 and La30 have no
  correction) and the Electra Lake stratigraphic directions.
- dir_nrm_origin: 'p' on characteristic rows (the authors interpret them as magnetizations
  acquired during subsolidus cooling of the intrusions), 's' on the overprint rows.
- Overprint: Table 2 lists four Sherman sites with a late Paleozoic overprint (La41, La42,
  Sg1, Sg2); the text names Sg5 among the four. Table 2 is followed; its four site VGPs
  reproduce the published overprint pole (asserted below).
- No structured field-test column: the fold test is negative, the papers give no formal
  reversal test, and the baked-contact samples at Electra Lake did not give coherent results.
- Methods: 1994, AF and thermal demagnetization of two or more pilot samples per site and AF
  of the remainder, principal-component line fits (most AF fits anchored to the origin);
  1998, AF and/or thermal demagnetization, line fits and, at 12 sites, combined lines and
  great circles (McFadden & McElhinny, 1988).
- Site and unit-pole ages are U-Pb brackets on the crystallization of the sampled units
  (2 sigma), with no nominal age:
    Laramie      1433-1438  Poe Mountain anorthosite and troctolite, 1434.1 +/- 0.7 to
                            1434.5 +/- 0.6 Ma, and Chugwater anorthosite, 1435.4 +/- 0.5 Ma
                            (baddeleyite/zircon; Scoates & Chamberlain, 1995); Sybille
                            monzosyenite, 1435.6 +/- 1.9 and 1435.7 +/- 2.2 Ma (zircon;
                            Scoates & Chamberlain, 2003)
    Sherman      1427-1439  southern Sherman batholith: Sherman granite 1433 +/- 1.5 Ma,
                            Lincoln granite 1430 +/- 2.6 Ma, Pole Mountain gneiss (the oldest
                            unit) 1437.8 +/- 3.2 Ma (zircon; Frost et al., 1999)
    Electra Lake 1433-1437  U-Pb zircon 1435 +/- 2 Ma (Gonzales et al., 1994, as cited by
                            Harlan & Geissman, 1998)
  The overprint rows carry the Sherman Granite bracket.
- The combined pole carries the compilation age, 1430 Ma (1408-1437): from the oldest
  crystallization ages of the sampled units to the U-Pb apatite date of 1408.1 +/- 4.1 Ma
  (Pb closure ca. 450 C) on a Laramie anorthosite reported by Scoates & Chamberlain (2003),
  because the remanence was blocked during cooling of the intrusions at mid-crustal depth
  (ca. 20-25 C/Myr; Scoates & Chamberlain, 2003, Fig. 13; Harlan et al., 1994).
- The ages table holds the measured dates on the sampled units and the cooling dates.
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

CIT94, CIT98 = '10.1029/94JB00580', '10.1029/98JB01350'
SC95, SC03, FR99 = '10.2138/am-1995-11-1222', '10.1016/S0301-9268(03)00089-5', '10.1093/petroj/40.12.1771'
LAR, SHE, ELG = 'Laramie Anorthosite Complex', 'Sherman Granite', 'Electra Lake Gabbro'
MEAN, OVP = 'Mean Rocky Mountain intrusions', 'Sherman Granite late Paleozoic overprint'
# (nominal, low, high): crystallization brackets of the sampled units (no nominal age); the
# combined pole carries the compilation age (crystallization to apatite U-Pb cooling date)
AGES = {LAR: (None, 1433, 1438), SHE: (None, 1427, 1439), ELG: (None, 1433, 1437),
        MEAN: (1430, 1408, 1437)}

# ---- Harlan et al. (1994) Table 2 -------------------------------------------
# site, rock code, slat, slong(E), n, N0, D, I, strike, dip, SD, SI, k, a95
T94_LAR = [
    ('L1', 'An', 41.800, 254.670, 5, 10, 48.3, -55.8, 110, 50, 35.6, -8.8, 215, 5.2),
    ('L2', 'An', 41.782, 254.675, 10, 10, 40.4, -39.0, 0, 50, 345.0, -52.2, 46, 7.2),
    ('L3', 'Sy', 41.708, 254.483, 7, 8, 47.1, -53.6, 240, 23, 78.4, -52.4, 51, 7.4),
    ('La1', 'Sy', 41.701, 254.499, 7, 8, 46.1, -40.4, None, None, None, None, 93, 6.3),
    ('La2', 'Sy', 41.709, 254.511, 11, 11, 43.4, -48.9, 246, 30, 80.6, -51.2, 174, 3.5),
    ('La3', 'Sy', 41.709, 254.525, 7, 7, 44.1, -49.5, 246, 30, 81.8, -51.2, 229, 4.0),
    ('La4', 'Sy', 41.718, 254.538, 6, 6, 36.8, -47.5, 208, 50, 71.4, -23.2, 116, 6.3),
    ('La5', 'An', 41.780, 254.650, 5, 7, 24.5, -41.5, 280, 35, 51.2, -73.5, 26, 15.3),
    ('La6', 'An', 41.780, 254.652, 7, 8, 42.6, -39.2, 280, 35, 77.6, -63.1, 29, 11.5),
    ('La7', 'An', 41.778, 254.651, 7, 8, 53.1, -50.8, 280, 35, 108.7, -64.1, 88, 6.5),
    ('La8', 'Tr', 41.782, 254.652, 7, 9, 59.7, -50.0, 280, 35, 111.4, -39.8, 12, 18.1),
    ('La9', 'An', 41.777, 254.655, 9, 9, 47.2, -54.2, 278, 25, 87.6, -67.9, 40, 8.2),
    ('La11', 'Sy', 41.735, 254.563, 9, 9, 54.5, -43.2, 192, 50, 69.4, -3.6, 55, 7.0),
    ('La14', 'Sy', 41.709, 254.515, 9, 9, 30.6, -48.1, 203, 20, 50.0, -42.0, 202, 3.6),
    ('La15', 'An xen', 41.713, 254.525, 5, 7, 71.8, -58.3, 45, 21, 34.9, -61.5, 51, 9.5),
    ('La16', 'Sy', 41.716, 254.539, 10, 10, 37.1, -51.9, 28, 25, 6.2, -49.0, 120, 4.4),
    ('La17', 'Sy', 41.719, 254.542, 8, 8, 41.1, -48.4, 235, 35, 79.8, -44.8, 476, 2.5),
    ('La18', 'Sy', 41.732, 254.549, 8, 8, 29.8, -48.4, 206, 50, 68.2, -26.5, 46, 8.3),
    ('La19', 'An', 41.738, 254.571, 9, 9, 31.1, -51.3, 195, 50, 64.7, -21.6, 34, 14.0),
    ('La25', 'An', 41.770, 254.639, 9, 10, 70.4, -36.4, 275, 45, 109.0, -41.0, 147, 4.3),
    ('La26', 'An', 41.764, 254.626, 7, 8, 38.2, -48.9, 278, 45, 119.6, -69.2, 58, 8.0),
    ('La27', 'An', 41.758, 254.610, 7, 9, 48.3, -53.6, 235, 50, 99.1, -34.8, 37, 10.0),
    ('La28', 'An', 41.751, 254.598, 8, 8, 50.1, -43.8, 192, 55, 67.4, -1.8, 48, 8.0),
    ('La29', 'Sy', 41.645, 254.515, 9, 9, 37.0, -43.3, 250, 50, 93.9, -48.1, 194, 3.7),
    ('La30', 'An', 41.392, 254.559, 8, 8, 34.3, -52.0, None, None, None, None, 293, 3.2),
    ('La34', 'An', 41.775, 254.653, 3, 5, 40.6, -50.4, 280, 35, 98.7, -71.1, 68, 9.8),
    ('La35', 'An', 41.773, 254.654, 4, 6, 60.1, -50.9, 280, 35, 113.2, -41.2, 94, 7.2),
    ('La36', 'An', 41.778, 254.590, 9, 11, 43.7, -54.3, 278, 25, 83.8, -69.4, 34, 8.9),
    ('La37', 'An', 41.725, 254.541, 7, 7, 46.5, -44.3, 240, 25, 71.7, -44.7, 126, 5.4),
]
MIXED_POLARITY_94 = {'La5', 'La9', 'La36'}     # '*' in Table 2
# printed VGPs that differ from the VGP calculated from the site direction by > 0.5 deg
PRINTED_VGP = {
    ('La27', 0): ' Table 2 lists the VGP (in situ, normal polarity) as 2.7S/217.2E, the value '
                 'it also lists for site L3; the VGP here is calculated from the site direction.',
    ('Sg3', 0): ' Table 2 lists the VGP (in situ, inverted to normal polarity) as 16.5S/221.8E; '
                'the VGP here is calculated from the site direction.',
    ('ELB12', 100): ' Table 2 lists the VGP (tilt corrected, normal polarity) as 20.0S/228.2E; '
                    'the VGP here is calculated from the site direction.',
}
# site, rock code, slat, slong(E), n, N0, D, I, k, a95  (no tilt correction)
T94_SHE = [
    ('La24', 'ShGr', 41.849, 254.658, 9, 9, 84.6, -41.0, 30, 9.6),
    ('La31', 'ShGr', 41.255, 254.565, 9, 9, 41.8, -50.5, 77, 5.9),
    ('La33', 'ShGr', 41.254, 254.585, 9, 10, 43.5, -48.3, 25, 10.5),
    ('La40', 'Sy xen', 41.235, 254.563, 5, 8, 61.8, -47.5, 30, 14.2),
    ('La41', 'ShGr', 41.236, 254.563, 4, 9, 81.8, -45.7, 16, 23.8),
    ('La42', 'ShGr', 41.232, 254.563, 9, 10, 52.1, -46.9, 17, 14.0),
    ('La43', 'ShGr', 41.253, 254.585, 2, 9, 34.7, -57.0, None, None),
    ('La44', 'ShGr', 41.254, 254.565, 8, 11, 60.4, -42.6, 27, 10.9),
    ('Sg1', 'ShGr', 40.991, 254.590, 5, 13, 53.8, -47.0, 8, 24.0),
    ('Sg3', 'ShGr', 40.960, 254.640, 4, 8, 215.0, 44.2, 26, 18.5),
    ('Sg4', 'ShGr', 40.951, 254.655, 14, 14, 238.0, 47.3, 43, 6.2),
    ('Sg5', 'ShGr', 40.901, 254.723, 1, 23, 87.3, -51.3, None, None),
]
T94_OVP = [
    ('La41', 'ShGr', 41.236, 254.563, 2, 9, 147.3, -15.0, None, None),
    ('La42', 'ShGr', 41.232, 254.563, 1, 9, 156.0, -15.0, None, None),
    ('Sg1', 'ShGr', 40.991, 254.590, 3, 13, 166.9, -18.1, 20, 28.4),
    ('Sg2', 'ShGr', 40.992, 254.590, 14, 23, 149.7, -15.3, 45, 6.0),
]

# ---- Harlan & Geissman (1998) Table 2 ---------------------------------------
# site, rock code, slat, slong(W), N, great circles, N0, D, I (geographic),
# D, I (stratigraphic), k, a95
T98 = [
    ('EL1Blk', 'Pdb', 37.5456, 107.8064, 6, 0, 6, 25.3, -44.0, 28.4, -40.3, 69, 8.1),
    ('ELA1', 'Pdb', 37.5447, 107.8028, 4, 1, 8, 33.2, -48.0, 36.2, -43.9, 408, 4.8),
    ('ELA3', 'Pdb', 37.5444, 107.8022, 4, 0, 4, 35.3, -38.5, 37.3, -34.3, 146, 7.6),
    ('ELA4', 'Pdb', 37.5547, 107.8022, 10, 2, 10, 23.2, -52.3, 27.5, -48.7, 70, 5.9),
    ('ELA6', 'Pgn/Pdb', 37.5619, 107.7997, 4, 0, 8, 41.7, -42.8, 43.7, -38.4, 12, 27.5),
    ('ELA7', 'Pgn mz', 37.5650, 107.7992, 7, 2, 8, 34.7, -54.2, 38.3, -50.0, 15, 16.4),
    ('ELA9', 'Pgb', 37.5661, 107.7989, 6, 0, 10, 25.1, -40.4, 27.8, -36.8, 31, 12.2),
    ('ELA10', 'Pgb', 37.5672, 107.7978, 5, 0, 6, 33.3, -46.5, 36.1, -42.4, 212, 5.3),
    ('ELA11', 'Pgb', 37.5678, 107.7981, 12, 0, 12, 29.0, -40.8, 31.6, -37.0, 457, 2.0),
    ('ELA14', 'Pdb', 37.5475, 107.8019, 10, 0, 12, 31.1, -33.0, 33.0, -29.1, 62, 5.6),
    ('ELB1', 'Pgb', 37.5644, 107.8021, 6, 2, 10, 357.4, -47.3, 2.4, -45.6, 34, 12.2),
    ('ELB2', 'Pgb', 37.5661, 107.8100, 10, 2, 10, 31.9, -44.6, 34.7, -40.6, 17, 12.2),
    ('ELB3', 'Pgb', 37.5667, 107.8092, 10, 2, 12, 33.6, -48.3, 36.6, -44.2, 14, 13.5),
    ('ELB5', 'Pgb', 37.5714, 107.8110, 7, 1, 8, 35.1, -41.1, 37.4, -36.9, 75, 7.1),
    ('ELB6', 'Pgb', 37.5814, 107.8022, 12, 4, 12, 32.9, -42.3, 35.4, -38.2, 100, 4.4),
    ('ELB7', 'Pgb', 37.5744, 107.8019, 11, 6, 12, 28.5, -53.8, 32.6, -49.9, 32, 8.5),
    ('ELB8', 'Pgb', 37.5739, 107.8006, 7, 3, 10, 28.9, -54.6, 33.0, -50.7, 13, 17.8),
    ('ELB9', 'Pgb', 37.5847, 107.7997, 9, 0, 9, 23.1, -46.6, 26.6, -43.1, 93, 8.4),
    ('ELB10', 'Pgb', 37.5803, 107.8006, 9, 0, 9, 25.9, -38.4, 28.4, -34.7, 157, 4.1),
    ('ELB11', 'Pgb', 37.5733, 107.7997, 12, 1, 12, 35.6, -45.8, 38.2, -41.6, 76, 5.0),
    ('ELB12', 'Pgb', 37.5683, 107.8006, 12, 3, 13, 21.6, -50.4, 24.7, -46.9, 69, 5.3),
]

# rock code -> (geologic_classes, geologic_types, lithologies, description)
GEO = {
    'An': ('Intrusive', 'Pluton', 'Anorthosite', 'Anorthosite of the Laramie anorthosite complex.'),
    'Sy': ('Intrusive', 'Pluton', 'Syenite', 'Monzosyenite/syenite of the Laramie anorthosite complex.'),
    'Tr': ('Intrusive', 'Pluton', 'Troctolite', 'Troctolite of the Laramie anorthosite complex.'),
    'An xen': ('Intrusive', 'Pluton', 'Anorthosite',
               'Anorthosite xenolith in monzosyenite, Laramie anorthosite complex.'),
    'ShGr': ('Intrusive', 'Pluton', 'Granite',
             'Sherman Granite (including compositional variants and related rocks).'),
    'Sy xen': ('Intrusive', 'Pluton', 'Syenite', 'Syenitic xenolith within the Sherman Granite.'),
    'Pgb': ('Intrusive', 'Pluton', 'Gabbro', 'Electra Lake Gabbro.'),
    'Pdb': ('Intrusive', 'Volcanic Dike', 'Diabase',
            'Mesoproterozoic diabase dike cutting the Paleoproterozoic Twilight Gneiss.'),
    'Pgn/Pdb': ('Intrusive', 'Volcanic Dike', 'Diabase',
                'Site in Paleoproterozoic gneiss ca. 0.75 km from the southern contact of the '
                'gabbro, with gneiss and dike samples; only the dike samples gave interpretable '
                'results.'),
    'Pgn mz': ('Metamorphic', 'Baked Contact', 'Gneiss',
               'Contact melt-zone rocks at the southern margin of the Electra Lake Gabbro.'),
}
MC94 = 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFL-A:DE-FM'


def vgp(dec, inc, a95, lat, lon):
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95 if a95 is not None else np.nan, lat, lon)
    r = lambda x: None if x is None or np.isnan(x) else round(float(x), 1)
    return r(plat), r(plon), r(dp), r(dm)


rows = []


def add(site, location, code, lat, lon, n, n0, dec, inc, k, a95, tc, mc, cit, comp,
        extra='', quality='g'):
    gclass, gtype, lith, desc = GEO[code]
    age, lo, hi = AGES[location]   # ages of the rocks
    plat, plon, dp, dm = vgp(dec, inc, a95, lat, lon)
    rows.append({
        'site': site, 'location': location, 'result_type': 'i', 'result_quality': quality,
        'method_codes': mc, 'citations': cit,
        'geologic_classes': gclass, 'geologic_types': gtype, 'lithologies': lith,
        'lat': lat, 'lon': lon, 'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
        'dir_comp_name': comp, 'dir_nrm_origin': 'p' if comp == 'characteristic' else 's',
        'dir_tilt_correction': tc,
        'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95, 'dir_k': k,
        'dir_n_samples': n, 'dir_n_total_samples': n0,
        'vgp_lat': plat, 'vgp_lon': plon, 'vgp_dp': dp, 'vgp_dm': dm,
        'description': (desc + extra + PRINTED_VGP.get((site, tc), '')).strip(),
    })


CHRM = 'characteristic'
for (site, code, lat, lon, n, n0, dec, inc, strike, dip, sd, si, k, a95) in T94_LAR:
    extra = ' Site contains samples of both polarities.' if site in MIXED_POLARITY_94 else ''
    add(site, LAR, code, lat, lon, n, n0, dec, inc, k, a95, 0, MC94, CIT94, CHRM, extra)
    if sd is not None:
        add(site, LAR, code, lat, lon, n, n0, sd, si, k, a95, 100, MC94, CIT94, CHRM,
            f' Direction corrected for the attitude of igneous layering (strike {strike}, '
            f'dip {dip}).')
for (site, code, lat, lon, n, n0, dec, inc, k, a95) in T94_SHE:
    extra = ''
    if site in ('La43', 'Sg5'):
        extra = ' No site statistics (fewer than three samples).'
    if site == 'Sg5':
        extra += ' Site just below the Precambrian-Paleozoic nonconformity.'
    add(site, SHE, code, lat, lon, n, n0, dec, inc, k, a95, 0, MC94, CIT94, CHRM, extra)
for (site, code, lat, lon, n, n0, dec, inc, k, a95) in T94_OVP:
    add(site, SHE, code, lat, lon, n, n0, dec, inc, k, a95, 0, MC94, CIT94,
        'late Paleozoic overprint', ' Late Paleozoic overprint component (Table 2).')
for (site, code, lat, lonw, n, ngc, n0, dg, ig, ds, is_, k, a95) in T98:
    lon = round(360 - lonw, 4)
    mc = ('LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFP:DE-FM-LP' if ngc
          else 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM')
    gc = f' Site mean combines lines and {ngc} great circle(s).' if ngc else ''
    add(site, ELG, code, lat, lon, n, n0, dg, ig, k, a95, 0, mc, CIT98, CHRM, gc)
    add(site, ELG, code, lat, lon, n, n0, ds, is_, k, a95, 100, mc, CIT98, CHRM,
        gc + ' Stratigraphic (tilt-corrected) direction.')

sites = pd.DataFrame(rows)
for c in ['dir_k', 'dir_alpha95']:
    sites[c] = pd.to_numeric(sites[c])

insitu = sites[(sites['dir_tilt_correction'] == 0) & (sites['dir_comp_name'] == CHRM)]
tilted = sites[(sites['dir_tilt_correction'] == 100) & (sites['dir_comp_name'] == CHRM)]
assert (insitu['location'] == LAR).sum() == 29
assert (insitu['location'] == SHE).sum() == 12
assert (insitu['location'] == ELG).sum() == 21


def unified_pole(sub):
    """Fisher mean of the polarity-unified VGPs, reported at the antipode (as in the papers)."""
    blk = pmag.flip(ipmag.make_di_block(sub['vgp_lon'].tolist(), sub['vgp_lat'].tolist()),
                    combine=True)
    return ipmag.fisher_mean(di_block=ipmag.do_flip(di_block=blk))


def _minority_mask(sub):
    """True for sites whose direction points away from the polarity-unified mean
    (pmag.flip puts all directions in one mode, not necessarily the majority one)."""
    d = ipmag.fisher_mean(di_block=pmag.flip(
        ipmag.make_di_block(sub['dir_dec'].tolist(), sub['dir_inc'].tolist()), combine=True))
    ref = pmag.dir2cart([d['dec'], d['inc'], 1.])
    away = np.array([np.dot(pmag.dir2cart([r.dir_dec, r.dir_inc, 1.]), ref) < 0
                     for r in sub.itertuples()])
    return away if away.sum() <= len(away) / 2 else ~away


def unified_dir(sub):
    """Fisher mean of the site directions in the majority (observed) polarity."""
    minority = _minority_mask(sub)
    decs = np.where(minority, (sub['dir_dec'] + 180) % 360, sub['dir_dec'])
    incs = np.where(minority, -sub['dir_inc'], sub['dir_inc'])
    return ipmag.fisher_mean(di_block=ipmag.make_di_block(list(decs), list(incs)))


def reversed_perc(sub):
    """Percentage of sites of the minority (opposite) polarity."""
    return round(100 * _minority_mask(sub).sum() / len(sub), 1)


GEOG = dict(continent_ocean='North America', country='United States of America',
            terranes='Laurentia')

LOCS = [
    dict(location=LAR, rname='Laramie anorthosite complex ca. 1435 Ma pole', cit=f'{CIT94}:{SC95}:{SC03}',
         mc=MC94, liths='Anorthosite:Syenite:Troctolite', state='Wyoming',
         desc=(
             "Paleomagnetic pole for the Laramie anorthosite complex, southern Laramie Range, "
             "Wyoming (Harlan et al., 1994): anorthosite, troctolite and associated "
             "monzosyenite, and an anorthosite xenolith in monzosyenite (La15). The pole is "
             "the Fisher mean of the in-situ site virtual geomagnetic poles of the sites used "
             "by the authors (their Table 3), reported at the southern-hemisphere antipode as "
             "in the paper. A fold test using the igneous layering is negative at the 99% "
             "level, so directions are retained in geographic coordinates; layering-corrected "
             "site directions are included as separate rows. The authors note that tilt of the "
             "Laramie anorthosite complex and Sherman Granite represents the greatest "
             "uncertainty in the study. Three sites contain samples of both polarities. The "
             "characteristic remanence is carried by low-Ti titanomagnetite of single- or "
             "pseudo-single-domain size and was isolated by alternating-field and thermal "
             "demagnetization of pilot samples and alternating-field demagnetization of the "
             "remainder, with principal-component analysis. The age bracket is that of U-Pb "
             "crystallization dates (2 sigma) on the sampled units: Poe Mountain anorthosite "
             "and troctolite, 1434.1 +/- 0.7 to 1434.5 +/- 0.6 Ma, and Chugwater anorthosite, "
             "1435.4 +/- 0.5 Ma (Scoates & Chamberlain, 1995), and Sybille monzosyenite, "
             "1435.6 +/- 1.9 and 1435.7 +/- 2.2 Ma (Scoates & Chamberlain, 2003). The "
             "remanence was acquired during subsolidus cooling and may be younger than "
             "crystallization (see the Mean Rocky Mountain intrusions pole).")),
    dict(location=SHE, rname='Sherman Granite ca. 1433 Ma pole', cit=f'{CIT94}:{FR99}', mc=MC94,
         liths='Granite:Syenite', state=None,
         desc=(
             "Paleomagnetic pole for the Sherman Granite, southern Laramie Range, Wyoming and "
             "northern Colorado (Harlan et al., 1994). The pole is the Fisher mean of the "
             "in-situ site virtual geomagnetic poles of the sites used in the authors' 12-site "
             "result (their Table 3), including a syenitic xenolith within the granite (La40), "
             "reported at the southern-hemisphere antipode as in the paper. The authors also "
             "report an 8-site result that excludes sites with alpha95 > 20 degrees or fewer "
             "than two samples. Two sites (Sg3, Sg4) are of opposite polarity. No tilt correction can be applied; the authors note that tilt of the "
             "Laramie anorthosite complex and Sherman Granite represents the greatest "
             "uncertainty in the study. The characteristic remanence is carried by magnetite "
             "and was isolated by alternating-field and thermal demagnetization with "
             "principal-component analysis. The age bracket is that of U-Pb zircon "
             "crystallization dates (2 sigma) on the southern Sherman batholith (Frost et al., "
             "1999): Sherman granite 1433 +/- 1.5 Ma, Lincoln granite 1430 +/- 2.6 Ma and the "
             "oldest unit, the Pole Mountain gneiss, 1437.8 +/- 3.2 Ma. Hornblende from samples "
             "at the La42/La44 outcrops gives a 40Ar/39Ar plateau age of 1421 +/- 6 Ma (2 "
             "sigma), and the authors approximate the age of the magnetization as 1415 Ma. The "
             "sites span the Wyoming-Colorado border.")),
    dict(location=ELG, rname='Electra Lake Gabbro ca. 1435 Ma pole', cit=CIT98,
         mc='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFP:DE-FM-LP:DE-FM', liths='Gabbro:Diabase:Gneiss',
         state='Colorado',
         desc=(
             "Paleomagnetic pole for the Electra Lake Gabbro, a Mesoproterozoic gabbro pluton "
             "intruding Paleoproterozoic gneisses of the Needle Mountains, southwestern "
             "Colorado, together with diabase dikes cutting the Twilight Gneiss and contact "
             "melt-zone rocks (Harlan & Geissman, 1998). The pole is the Fisher mean of the "
             "in-situ site virtual geomagnetic poles of all accepted sites, which the authors "
             "treat as independent estimates, reported at the southern-hemisphere antipode as "
             "in the paper. The authors prefer a correction for ca. 5 degrees of tilt of the "
             "overlying Cambrian Ignacio Formation; stratigraphic (tilt-corrected) site "
             "directions are included as separate rows, and the tilt-corrected pole is a "
             "separate row of this location. The unit carries a single polarity. "
             "The characteristic remanence is carried by nearly pure single- to "
             "pseudo-single-domain magnetite and was isolated by alternating-field and/or "
             "thermal demagnetization with line fits and, at some sites, combined line and "
             "great-circle analysis. Baked-contact samples did not give coherent results. "
             "U-Pb zircon from a pegmatitic gabbro that cuts the gabbro gives 1435 +/- 2 Ma "
             "(Gonzales et al., 1994), which the authors take as the best estimate of the age "
             "of the pluton, and biotite gives a 40Ar/39Ar plateau age of 1431 +/- 3 Ma (2 "
             "sigma).")),
    dict(location=ELG, tc=100, rname='Electra Lake Gabbro ca. 1435 Ma pole (tilt corrected)',
         cit=CIT98, mc='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFP:DE-FM-LP:DE-FM',
         liths='Gabbro:Diabase:Gneiss', state='Colorado',
         desc=(
             "Tilt-corrected paleomagnetic pole for the Electra Lake Gabbro, with diabase dikes "
             "cutting the Twilight Gneiss and contact melt-zone rocks, Needle Mountains, "
             "southwestern Colorado (Harlan & Geissman, 1998). The site directions are "
             "corrected for the slight west-directed tilt (5 degrees) of the overlying Middle "
             "Cambrian Ignacio Formation, which gives the direction the authors consider the "
             "best estimate for the gabbro. The pole is the Fisher mean of the site virtual "
             "geomagnetic poles calculated from these stratigraphic directions for all 21 "
             "accepted sites, as in the authors' grand-mean pole, reported at the "
             "southern-hemisphere antipode. The in-situ pole is a separate row of this "
             "location. U-Pb zircon from a pegmatitic gabbro that cuts the gabbro gives "
             "1435 +/- 2 Ma (Gonzales et al., 1994), and biotite gives a 40Ar/39Ar plateau age "
             "of 1431 +/- 3 Ma (2 sigma).")),
    dict(location=MEAN, rname='Mean Rocky Mountain intrusions ca. 1430 Ma pole',
         cit=f'{CIT94}:{CIT98}:{SC95}:{SC03}:{FR99}', mc='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-BFL-A:DE-BFP:DE-FM-LP:DE-FM',
         liths='Anorthosite:Syenite:Troctolite:Granite:Gabbro:Diabase:Gneiss', state=None,
         desc=(
             "Combined paleomagnetic pole for the ca. 1.43 Ga Laramie anorthosite complex and "
             "Sherman Granite of southern Wyoming and northern Colorado (Harlan et al., 1994) "
             "and the Electra Lake Gabbro of southwestern Colorado (Harlan & Geissman, 1998). "
             "The pole is the Fisher mean of the in-situ site virtual geomagnetic poles of all "
             "sites of the three unit poles, after unifying polarity, reported at the "
             "southern-hemisphere antipode. The site directions of the three units do not share "
             "a common mean, and none of the three can be corrected for post-emplacement tilt "
             "(the Laramie layering fails a fold test, and the Electra Lake correction for the "
             "tilt of overlying Cambrian strata cannot address Proterozoic tilting); averaging "
             "the sites of the three intrusions may reduce the effect of an unrecognized tilt "
             "of any one of them. The sampled units crystallized at ca. 1430-1437 Ma (U-Pb; ages "
             "table). The remanence was blocked during cooling of the intrusions, emplaced at "
             "mid-crustal depth and cooled at ca. 20-25 C per million years (Scoates & "
             "Chamberlain, 2003), so the age bracket runs from the oldest crystallization dates "
             "of the sampled units to the U-Pb apatite date of 1408.1 +/- 4.1 Ma (Pb closure "
             "ca. 450 C) on a Laramie anorthosite reported by Scoates & Chamberlain (2003).")),
]

loc_rows = []
poles = {}
for L in LOCS:
    loc, tc = L['location'], L.get('tc', 0)
    pool = tilted if tc else insitu
    sub = pool if loc == MEAN else pool[pool['location'] == loc]
    p, d = unified_pole(sub), unified_dir(sub)
    age, lo, hi = AGES[loc]
    r = {'location': loc, 'location_type': 'Region', 'result_name': L['rname'],
         'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(sub['site'].tolist()),
         'method_codes': L['mc'] + ':DE-VGP', 'citations': L['cit'],
         'geologic_classes': 'Intrusive' if loc in (LAR, SHE) else 'Intrusive:Metamorphic',
         'lithologies': L['liths'],
         'lat_s': sub['lat'].min(), 'lat_n': sub['lat'].max(),
         'lon_w': sub['lon'].min(), 'lon_e': sub['lon'].max(),
         'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
         'dir_tilt_correction': tc,
         'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
         'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
         'dir_n_sites': int(d['n']),
         'pole_comp_name': CHRM,
         'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
         'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
         'pole_n_sites': int(p['n']), 'pole_reversed_perc': reversed_perc(sub),
         'state_province': L['state'], 'description': L['desc']}
    r.update(GEOG)
    loc_rows.append(r)
    poles[(loc, tc)] = (p, d, sub)

# Sherman late Paleozoic overprint (Harlan et al., 1994, Table 3): the Fisher means of the
# four site directions and site VGPs of Table 2 (one polarity; the pole is reported at
# the northern-hemisphere antipode, as published)
ovp = sites[sites['dir_comp_name'] == 'late Paleozoic overprint']
od = ipmag.fisher_mean(dec=ovp['dir_dec'].tolist(), inc=ovp['dir_inc'].tolist())
op = ipmag.fisher_mean(dec=((ovp['vgp_lon'] + 180) % 360).tolist(),
                       inc=(-ovp['vgp_lat']).tolist())   # antipode, as published
poles[(OVP, 0)] = (op, od, ovp)
age, lo, hi = AGES[SHE]
ovp_row = {
    'location': SHE, 'location_type': 'Region',
    'result_name': 'Sherman Granite late Paleozoic overprint pole', 'result_type': 'a',
    'result_quality': 'g', 'sites': ':'.join(ovp['site'].tolist()),
    'method_codes': MC94 + ':DE-VGP', 'citations': CIT94,
    'geologic_classes': 'Intrusive', 'lithologies': 'Granite',
    'lat_s': ovp['lat'].min(), 'lat_n': ovp['lat'].max(),
    'lon_w': ovp['lon'].min(), 'lon_e': ovp['lon'].max(),
    'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
    'dir_tilt_correction': 0, 'dir_dec': round(od['dec'], 1), 'dir_inc': round(od['inc'], 1),
    'dir_alpha95': round(od['alpha95'], 1), 'dir_k': round(od['k'], 1),
    'dir_n_sites': int(od['n']), 'pole_comp_name': 'late Paleozoic overprint',
    'pole_lat': round(op['inc'], 1), 'pole_lon': round(op['dec'], 1),
    'pole_alpha95': round(op['alpha95'], 1), 'pole_k': round(op['k'], 1),
    'pole_n_sites': int(op['n']), 'pole_reversed_perc': 0,
    'state_province': None,
    'description': (
        "Late Paleozoic overprint pole from secondary components in the Sherman Granite "
        "(Harlan et al., 1994, Table 3): southeast-directed, shallow negative-inclination "
        "magnetizations at four sites (Table 2), carried by both magnetite and hematite. "
        "The mean direction and pole are the Fisher means of the four site directions and "
        "site virtual geomagnetic poles. The text names site Sg5 among the four overprint "
        "sites, whereas Table 2 lists Sg2; Table 2 is followed here. The age columns give "
        "the age of the Sherman Granite; the authors interpret the overprint as acquired in "
        "late Paleozoic time, possibly as a consequence of fluid flow associated with uplift "
        "of the Ancestral Rocky Mountains."),
    **GEOG}
# the overprint pole is the second pole row of the Sherman Granite location
she_i = [i for i, r in enumerate(loc_rows) if r['location'] == SHE][-1]
loc_rows.insert(she_i + 1, ovp_row)
locs = pd.DataFrame(loc_rows)

# ---- ages table: measured dates only --------------------------------------------
AGE_ROWS = [   # location, age, age_sigma (1 sigma), age_low, age_high, method, citation, description
    (LAR, 1434.4, 0.3, None, None, 'GM-UPB', SC95,
     'U-Pb baddeleyite/zircon weighted-mean 207Pb/206Pb age, oikocrystic anorthosite PM468, '
     'Poe Mountain anorthosite, 1434.4 +/- 0.6 Ma (2 sigma; Scoates & Chamberlain, 1995)'),
    (LAR, 1434.5, 0.3, None, None, 'GM-UPB', SC95,
     'U-Pb baddeleyite/zircon weighted-mean 207Pb/206Pb age, laminated leucogabbro SR247, '
     'Poe Mountain anorthosite, 1434.5 +/- 0.6 Ma (2 sigma; Scoates & Chamberlain, 1995)'),
    (LAR, 1434.1, 0.35, None, None, 'GM-UPB', SC95,
     'U-Pb baddeleyite/zircon weighted-mean 207Pb/206Pb age, oxide-apatite-rich troctolite '
     'PM622 (Sybille Fe-Ti deposit), Poe Mountain anorthosite, 1434.1 +/- 0.7 Ma (2 sigma; '
     'Scoates & Chamberlain, 1995)'),
    (LAR, 1435.4, 0.25, None, None, 'GM-UPB', SC95,
     'U-Pb baddeleyite weighted-mean 207Pb/206Pb age, megacrystic anorthosite BM136, '
     'Chugwater anorthosite, 1435.4 +/- 0.5 Ma (2 sigma; Scoates & Chamberlain, 1995)'),
    (LAR, 1435.6, 0.95, None, None, 'GM-UPB', SC03,
     'U-Pb zircon upper-intercept age, coarse-grained monzosyenite SR337, eastern Sybille '
     'intrusion, 1435.6 +/- 1.9 Ma (2 sigma; Scoates & Chamberlain, 2003)'),
    (LAR, 1435.7, 1.1, None, None, 'GM-UPB', SC03,
     'U-Pb zircon upper-intercept age, coarse-grained quartz monzosyenite LAC9, western '
     'Sybille intrusion, 1435.7 +/- 2.2 Ma (2 sigma; Scoates & Chamberlain, 2003)'),
    (LAR, 1408.1, None, 1404.0, 1412.2, 'GM-UPB', SC03,
     'U-Pb apatite 207Pb/206Pb age, anorthosite IG42, 1408.1 +/- 4.1 Ma (unpublished data '
     'reported by Scoates & Chamberlain, 2003, who assume a Pb closure temperature of ca. '
     '450 C); a cooling date, younger than the blocking of the magnetite remanence'),
    (SHE, 1433, 0.75, None, None, 'GM-UPB', FR99,
     'U-Pb zircon upper-intercept age, Sherman granite 91PH1, southern Sherman batholith, '
     '1433 +/- 1.5 Ma (2 sigma; Frost et al., 1999)'),
    (SHE, 1430, 1.3, None, None, 'GM-UPB', FR99,
     'U-Pb zircon upper-intercept age, Lincoln granite 91PH6a, southern Sherman batholith, '
     '1430 +/- 2.6 Ma (2 sigma; Frost et al., 1999)'),
    (SHE, 1437.8, 1.6, None, None, 'GM-UPB', FR99,
     'U-Pb zircon upper-intercept age, Pole Mountain granite gneiss 94SMW2, the oldest unit '
     'of the southern Sherman batholith, 1437.8 +/- 3.2 Ma (2 sigma; Frost et al., 1999)'),
    (SHE, 1421, 3.0, None, None, 'GM-ARAR-AP', CIT94,
     '40Ar/39Ar hornblende plateau age (900-1000 C steps, 86% of 39Ar), Sherman Granite '
     'samples from the outcrops of sites La42 and La44, 1421 +/- 6 Ma (2 sigma; Harlan '
     'et al., 1994); a cooling date'),
    (ELG, 1435, None, 1433, 1437, 'GM-UPB', CIT98,
     'U-Pb zircon age of a pegmatitic gabbro that cuts the Electra Lake Gabbro, '
     '1435 +/- 2 Ma (Gonzales et al., 1994; cited in Harlan & Geissman, 1998; '
     'uncertainty level not stated)'),
    (ELG, 1431, 1.5, None, None, 'GM-ARAR-AP', CIT98,
     '40Ar/39Ar biotite plateau age (1025-1500 C steps), Electra Lake Gabbro, '
     '1431 +/- 3 Ma (2 sigma; Harlan & Geissman, 1998); a cooling date'),
]
ages = pd.DataFrame([{
    'location': loc, 'age': a, 'age_sigma': s, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
    'method_codes': mc, 'citations': cit,
    'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
    'timescale_period': 'Calymmian', 'description': desc}
    for loc, a, s, lo, hi, mc, cit, desc in AGE_ROWS])


# ---- checks ---------------------------------------------------------------------
# Published results (lat, lon, A95) of Table 3 of each paper, matched within 0.15 deg:
# Laramie and Sherman (12 sites) of Harlan et al. (1994), the tilt-corrected Electra Lake
# pole of Harlan & Geissman (1998) and the Sherman overprint.
PUBLISHED = {(LAR, 0): (-7.4, 216.8, 3.6), (SHE, 0): (-1.1, 207.2, 9.0),
             (ELG, 100): (-21.1, 221.1, 3.4), (OVP, 0): (50.1, 115.5, 9.9)}
for key, (plat, plon, a95) in PUBLISHED.items():
    p = poles[key][0]
    assert pmag.angle([p['dec'], p['inc']], [plon, plat])[0] < 0.15, (key, p)
    assert abs(p['alpha95'] - a95) < 0.15, (key, p['alpha95'])
# in-situ Electra Lake mean direction (Harlan & Geissman, 1998, p. 15,503): 29.1/-45.7, k 94
d = poles[(ELG, 0)][1]
assert (round(d['dec'], 1), round(d['inc'], 1), round(d['k'])) == (29.1, -45.7, 94), d
# pole of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B sites, N samples)
EXPECT = {MEAN: (-10.4, 217.6, 3.3, 62, 469)}
for loc, exp in EXPECT.items():
    p, d, sub = poles[(loc, 0)]
    got = (round(p['inc'], 1), round(p['dec'], 1), round(p['alpha95'], 1), int(p['n']),
           int(sub['dir_n_samples'].sum()))
    assert got == exp, (loc, got)
print('-I- unit poles match the published values; combined pole matches the compilation')


# ---- write ------------------------------------------------------------------------
def fmt(df):
    df = df.dropna(axis=1, how='all').copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return df.fillna('')


def table_text(df, kind):
    return f'tab delimited\t{kind}\n' + fmt(df).to_csv(sep='\t', index=False)


TABLES = (('locations', locs), ('sites', sites), ('ages', ages))
for kind, df in TABLES:
    with open(os.path.join(OUT, f'{kind}.txt'), 'w', encoding='utf-8') as f:
        f.write(table_text(df, kind))
stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Harlan1994_1998_Rocky_Mountain_intrusions_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    f.write('>>>>>>>>>>\n'.join(table_text(df, kind) for kind, df in TABLES))
print(f'-I- wrote {combined}')

for r in loc_rows:
    print(f"  {r['result_name']:56s}: pole {r['pole_lat']}/{r['pole_lon']} A95 "
          f"{r['pole_alpha95']} K {r['pole_k']} B {r['pole_n_sites']} rev% "
          f"{r['pole_reversed_perc']}; dir {r['dir_dec']}/{r['dir_inc']} a95 "
          f"{r['dir_alpha95']} k {r['dir_k']} (tc {r['dir_tilt_correction']})")

from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True)
