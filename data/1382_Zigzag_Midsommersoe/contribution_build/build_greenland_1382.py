"""Build the Zig-Zag Dal Basalt + Midsommerso Dolerites MagIC contribution (1382 Ma).

Source: Marcussen & Abrahamsen (1983), "Palaeomagnetism of the Proterozoic
Zig-Zag Dal Basalt and the Midsommerso Dolerites, eastern North Greenland,"
Geophys. J. R. astr. Soc. 73, 367-387 (doi:10.1111/j.1365-246X.1983.tb03321.x).
The site table is transcribed directly from the paper's Table 2 (p. 379, read
from page images) below; an earlier student transcription
(Marcussen1983_Greenland_magic_source.txt) is kept for reference only.

The script writes the sites, locations and ages tables and a single upload file
into this data directory. The sites of each unit sit in their own location,
'Zig-Zag Dal Basalt Formation' (19) and 'Midsommerso Dolerites' (10), each with
the unit pole of the authors' Table 3 (GPMDB results 98 and 99). A third
location, 'Zig-Zag Dal Basalts and Midsommerso Dolerites', holds the combined
pole from the site VGPs of both units (the compilation pole) and lists all 29
sites. The September 2026 build was uploaded as MagIC 20862 (a new version of
the 2006 MagIC-team pole-level contribution 12527 for the same paper), with the
two unit locations and no combined pole; this build is the next version of 20862.

Audit against the paper (2026-09-28):
  - Site VGPs are the authors' Table 2 values. The authors computed them from
    locality/section coordinates ('to avoid errors due to the geographical spread
    of the dolerite localities', p. 383), and the Table 3 poles are Fisher means of
    these VGPs: Midsommerso 6.9S/62.1E K 88 A95 5.2 (Table 3: 6.9S/62.0E, K 88,
    A95 5.1), Zig-Zag Dal 12.2S/62.9E K 75.5 A95 3.9 (Table 3: 12.2S/62.8E, 76,
    3.8). A July 2026 build recomputed the VGPs at one formation-mean coordinate,
    which shifted the Midsommerso VGP longitudes by up to 4 degrees; an earlier
    student transcription carried corrupt Midsommerso VGP latitudes (K = 197).
  - The paper does not report site coordinates. Midsommerso sites carry locality
    coordinates back-calculated from the published site VGPs (each locality fits
    the Table 2 VGPs to within 0.1 degree and agrees with the locality positions
    in Fig. 1): locality 1 (DL-01 to 06) 82.15N 36.15W, locality 3 (DL-08, 09)
    81.70N 28.2W, locality 4 (DL-10 to 12) 81.55N 30.9W. Zig-Zag Dal sites carry
    the formation-mean coordinate of the Table 2 footnote (81.2N 25.2W); their
    published VGPs were computed from section coordinates and differ from a
    recomputation at the formation mean by up to 0.55 degree of longitude.
  - BA-03 alpha95 = 2.5 (Table 2; the student source had 2.3).
  - DL-08 and DL-09 are dykes on the north side of Hagen Brae (locality 3; p. 370,
    'site DL-08, a feeder dyke', p. 382) -> Volcanic Dike; DL-01 to 06 are on the
    c. 100 m sill west of Ovre Midsommerso (locality 1) and DL-10 to 12 on the
    20-30 m sill in Heilprin Land (locality 4) -> Sill.
  - Directions are bedding-corrected (Table 2) -> dir_tilt_correction = 100.
  - Demagnetization was AF only (thermal work only for Curie points); site means
    at the optimum AF step, or for BEST sites from individually selected
    most-stable specimen directions -> LP-DIR-AF:DE-FM. No PCA.
  - Single polarity; no fold, contact, conglomerate or reversal test in the paper
    -> no field-test column, pole_reversed_perc 0 (no opposite-polarity sites).
  - Location mean directions are the observed Table 2 means (85.6/-14.5 and
    93.6/-22.0); poles are reported at the positive-latitude antipode of the VGP
    mean, in present-day Greenland coordinates.
  - The unstable sites excluded by the authors (BA-07, 08, 12, 13, 17; DL-05, 07)
    have only NRM directions (Table 1) and are not included.

Combined pole (2026-12-03): the authors found no significant difference between
the basalt and dolerite poles and interpreted the two units as contemporaneous
and very likely genetically related (p. 383); the basalt and dolerite site VGPs
also pass a Watson V test for a common mean (V = 4.7, critical 6.5; class B of
McFadden & McElhinny, 1990). The combined pole is the Fisher mean of all 29 site
VGPs and is the graded compilation pole, so it alone carries the nominal age;
the unit pole rows carry the age bracket only. The site directions get
dir_nrm_origin 'p': the authors interpret the single-polarity remanence as a
primary magnetization and compare the poles with the APW path at the rock age.
There is no field test.

Age: 1382 +/- 2 Ma U-Pb baddeleyite (ID-TIMS weighted-mean 207Pb/206Pb date of
three multigrain fractions, 1382.1 +/- 1.8 Ma, identical to the upper-intercept
date of 1382.1 +/- 2.6 Ma; uncertainty level not stated) on one Midsommerso
dolerite sill sample, GGU 273242 (Upton et al., 2005, Contrib. Mineral. Petrol. 149, 40-56;
doi:10.1007/s00410-004-0634-7). Upton et al. provisionally adopt it as the best
estimate of the age of the Zig-Zag Dal basalts (the lavas are undated) and note
that the sill complex may include intrusions of differing ages. The paper's own
age discussion cites Rb-Sr ca. 1250 Ma on the associated intrusives.
"""
import os
from datetime import date
import pandas as pd
import pmagpy.pmag as pmag, pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
LOCATION = 'Zig-Zag Dal Basalts and Midsommerso Dolerites'

CIT = '10.1111/j.1365-246X.1983.tb03321.x'
CIT_AGE = '10.1111/j.1365-246X.1983.tb03321.x:10.1007/s00410-004-0634-7'
AGE, AGE_LOW, AGE_HIGH = 1382, 1380, 1384

# Table 2 (p. 379): site, flag, N used, N total, D, I, k, a95,
# VGP lat (deg S), VGP lon (deg E), dm, dp
TABLE2 = [
    ('BA-01', 'ED', 9, 10, 91.2, -14.3, 801, 1.8, 7.3, 64.8, 1.8, 0.9),
    ('BA-02', 'ED', 9, 10, 92.4, -15.0, 461, 2.4, 7.9, 63.8, 2.5, 1.2),
    ('BA-03', '', 9, 9, 94.1, -23.8, 419, 2.5, 12.9, 62.8, 2.7, 1.4),
    ('BA-04', 'ED', 9, 10, 91.7, -24.0, 677, 2.0, 12.6, 65.2, 2.1, 1.1),
    ('BA-05', '', 10, 10, 93.9, -22.8, 496, 2.2, 12.3, 63.0, 2.3, 1.2),
    ('BA-06', 'BEST', 6, 10, 87.5, -19.7, 38, 11.1, 9.6, 69.0, 11.6, 6.1),
    ('BA-09', 'BEST', 9, 9, 97.0, -6.4, 298, 3.0, 4.2, 58.6, 3.0, 1.5),
    ('BA-10', 'BEST', 8, 9, 102.7, -9.7, 327, 3.1, 6.7, 53.2, 3.1, 1.6),
    ('BA-11', '', 9, 9, 97.7, -25.8, 4037, 0.8, 14.5, 59.5, 0.9, 0.5),
    ('BA-14', 'BEST', 6, 10, 90.4, -15.2, 12, 20.4, 7.7, 65.4, 20.9, 10.8),
    ('BA-15', '', 10, 10, 100.7, -32.1, 516, 2.1, 18.8, 56.4, 2.4, 1.3),
    ('BA-16', '', 10, 10, 101.8, -41.0, 218, 3.3, 25.0, 56.8, 4.0, 2.4),
    ('BA-18', '', 3, 3, 89.0, -36.2, 54, 16.9, 19.7, 68.7, 19.7, 11.4),
    ('BA-19', '', 4, 4, 84.9, -1.5, 39, 15.0, 0.0, 69.6, 15.0, 7.5),
    ('BA-20', 'ED', 2, 3, 90.1, -42.1, 288, 14.7, 24.0, 68.4, 18.1, 11.1),
    ('BA-21', 'ED', 2, 3, 103.4, -36.8, 268, 15.3, 22.3, 54.5, 17.9, 10.5),
    ('BA-22', '', 3, 3, 100.7, -25.8, 103, 12.2, 15.0, 56.1, 13.2, 7.1),
    ('BA-23', 'ED', 7, 10, 79.2, -5.8, 288, 3.6, 1.2, 75.6, 3.6, 1.8),
    ('BA-24', '', 10, 10, 94.2, -18.0, 232, 3.2, 9.7, 61.8, 3.3, 1.7),
    ('DL-01', '', 10, 10, 75.5, -14.4, 74, 5.6, 5.3, 69.2, 5.7, 2.9),
    ('DL-02', 'ED', 10, 13, 83.2, -10.4, 183, 3.6, 4.2, 61.3, 3.6, 1.8),
    ('DL-03', 'ED', 7, 9, 80.1, -9.1, 55, 8.2, 3.2, 64.3, 8.3, 4.2),
    ('DL-04', 'ED', 9, 10, 79.0, -8.6, 220, 3.5, 2.8, 65.3, 3.5, 1.6),
    ('DL-06', '', 9, 9, 82.9, -12.1, 240, 3.3, 5.1, 61.7, 3.4, 1.7),
    ('DL-08', '', 10, 10, 101.4, -35.5, 251, 3.0, 21.0, 53.5, 3.5, 2.0),
    ('DL-09', '', 10, 10, 101.8, -28.6, 662, 1.8, 16.8, 52.3, 2.0, 1.1),
    ('DL-10', '', 12, 12, 84.4, -12.5, 114, 4.1, 5.4, 65.6, 4.2, 2.1),
    ('DL-11', 'BEST', 12, 12, 90.9, -10.3, 81, 4.8, 5.2, 59.0, 4.9, 2.5),
    ('DL-12', '', 11, 11, 81.5, -2.6, 68, 5.6, 0.1, 67.7, 5.6, 2.8),
]

# Midsommerso localities: coordinates back-calculated from the Table 2 VGPs
DL_LOCALITY = {
    1: dict(lat=82.15, lon=323.85, gtype='Sill',
            text='the c. 100 m thick sill west of Ovre Midsommerso (locality 1)'),
    3: dict(lat=81.70, lon=331.80, gtype='Volcanic Dike',
            text='a dyke on the north side of Hagen Brae (locality 3)'),
    4: dict(lat=81.55, lon=329.10, gtype='Sill',
            text='the c. 20-30 m thick sill in Heilprin Land (locality 4)'),
}
DL_SITE_LOCALITY = {'DL-01': 1, 'DL-02': 1, 'DL-03': 1, 'DL-04': 1, 'DL-06': 1,
                    'DL-08': 3, 'DL-09': 3, 'DL-10': 4, 'DL-11': 4, 'DL-12': 4}
DL_SITE_EXTRA = {'DL-08': ' The authors describe DL-08 as a feeder dyke.',
                 'DL-09': ' The dyke dips 5-10 degrees SW.'}
ZZ_LAT, ZZ_LON = 81.2, 334.8          # formation mean, Table 2 footnote (81.2N 25.2W)

FLAG_TEXT = {
    'ED': ' Edited site mean: a few specimens omitted, mostly because of orientation '
          'errors or strong alteration/weathering.',
    'BEST': ' Site mean from the individually most stable specimen directions, '
            'selected with the Stupavsky-Symons PSI index.',
    '': '',
}


def site_rows():
    rows = []
    for site, flag, n, ntot, dec, inc, k, a95, plat_s, plon, dm, dp in TABLE2:
        if site.startswith('DL'):
            loc = DL_LOCALITY[DL_SITE_LOCALITY[site]]
            unit, gclass, gtype, lith = 'Midsommerso Dolerites', 'Intrusive', loc['gtype'], 'Diabase'
            lat, lon = loc['lat'], loc['lon']
            desc = (f"Midsommerso dolerite site on {loc['text']}."
                    f"{DL_SITE_EXTRA.get(site, '')}{FLAG_TEXT[flag]} Site coordinates are "
                    "approximate, back-calculated from the published site VGP (the paper "
                    "does not tabulate them). VGP as published by the authors.")
        else:
            unit, gclass, gtype, lith = 'Zig-Zag Dal Basalt Formation', 'Extrusive', 'Lava Flow', 'Basalt'
            lat, lon = ZZ_LAT, ZZ_LON
            desc = ("Zig-Zag Dal basalt flow site." + FLAG_TEXT[flag] + " Site coordinates "
                    "are the formation-mean coordinates of the paper (Table 2 footnote); the "
                    "VGP is as published by the authors, computed from section coordinates.")
        rows.append({
            'site': site, 'location': unit, 'unit': unit,
            'result_type': 'i', 'result_quality': 'g',
            'method_codes': 'LP-DIR-AF:DE-FM', 'citations': CIT_AGE,
            'geologic_classes': gclass, 'geologic_types': gtype, 'lithologies': lith,
            'lat': lat, 'lon': lon,
            'age': AGE, 'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
            'dir_tilt_correction': 100, 'dir_nrm_origin': 'p',
            'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95, 'dir_k': float(k),
            'dir_n_samples': n, 'dir_n_total_samples': ntot,
            'vgp_lat': -plat_s, 'vgp_lon': plon, 'vgp_dp': dp, 'vgp_dm': dm,
            'description': desc,
        })
    return pd.DataFrame(rows)


def north_pole(df):
    """Fisher mean of the site VGPs, reported at the positive-latitude antipode."""
    p = pmag.fisher_mean(ipmag.make_di_block(df['vgp_lon'].tolist(), df['vgp_lat'].tolist()))
    if p['inc'] < 0:
        p['dec'], p['inc'] = (p['dec'] + 180) % 360, -p['inc']
    return p


def observed_dir(df):
    """Fisher mean of the site directions in their observed polarity."""
    return pmag.fisher_mean(ipmag.make_di_block(df['dir_dec'].tolist(), df['dir_inc'].tolist()))


AGE_TEXT_MDL = (
    "The age is the U-Pb baddeleyite date on one Midsommerso dolerite sill sample "
    "(GGU 273242; Upton et al., 2005); Upton et al. note that the sill complex may "
    "include intrusions of differing ages. The paper's own age discussion cites Rb-Sr "
    "ages of ca. 1250 Ma on the associated intrusives.")
AGE_TEXT_ZZ = (
    "The lavas are undated. The age is assigned from the U-Pb baddeleyite date on one "
    "sill of the inferred cogenetic Midsommerso Dolerites (GGU 273242; Upton et al., "
    "2005), which Upton et al. provisionally adopt as the best estimate of the age of "
    "the Zig-Zag Dal basalts. The paper's own age discussion cites Rb-Sr ages of ca. "
    "1250 Ma on the associated intrusives.")

UNITS = {
    'Midsommerso Dolerites': dict(
        gpmdb=99, gclass='Intrusive', lith='Diabase',
        result_name='Midsommerso Dolerites ca. 1382 Ma pole',
        description=(
            "Paleomagnetic pole for the Midsommerso Dolerites alone (Table 3 of the paper; "
            "the contribution's combined pole adds the Zig-Zag Dal Basalt sites), "
            "quartz-tholeiitic dolerite "
            "sills, sheets and dykes intruding the Mesoproterozoic Independence Fjord "
            "Group sandstones of eastern North Greenland (Marcussen & Abrahamsen, 1983). "
            "The accepted sites come from three intrusions and two dykes: five sites on "
            "one c. 100 m sill (locality 1), three on a 20-30 m sill (locality 4) and two "
            "dykes at Hagen Brae (locality 3), whose steeper inclinations the authors "
            "attribute either to incomplete removal of an overprint at the sill "
            "localities or to a different intrusion time. The pole is the Fisher mean of "
            "the authors' bedding-corrected site virtual geomagnetic poles, which they "
            "computed from locality coordinates, reported at the positive-latitude "
            "antipode in present-day Greenland coordinates (not restored to North "
            "America). The single-polarity characteristic remanence, carried by nearly "
            "pure single- to pseudo-single-domain magnetite, was isolated by "
            "alternating-field demagnetization. " + AGE_TEXT_MDL)),
    'Zig-Zag Dal Basalt Formation': dict(
        gpmdb=98, gclass='Extrusive', lith='Basalt',
        result_name='Zig-Zag Dal Basalt Formation ca. 1382 Ma pole',
        description=(
            "Paleomagnetic pole for the Zig-Zag Dal Basalt Formation alone (Table 3 of the "
            "paper; the contribution's combined pole adds the Midsommerso Dolerite sites), "
            "a predominantly "
            "subaerial tholeiitic flood-basalt succession (up to ca. 1350 m, mostly "
            "aa-type flows, with pillow lavas in the Basal Unit) conformably overlying the "
            "Independence Fjord Group sandstones of eastern North Greenland (Marcussen & "
            "Abrahamsen, 1983). Several sites were collected from the same flows, so the "
            "sites are not all independent records of the field. The pole is the Fisher "
            "mean of the authors' bedding-corrected site virtual geomagnetic poles, "
            "reported at the positive-latitude antipode in present-day Greenland "
            "coordinates (not restored to North America). The single-polarity "
            "characteristic remanence, carried by titanomagnetite to near-pure "
            "magnetite, was isolated by alternating-field demagnetization. " + AGE_TEXT_ZZ)),
}


COMBINED_DESCRIPTION = (
    "Combined paleomagnetic pole for the Zig-Zag Dal Basalt Formation and the "
    "Midsommerso Dolerites of eastern North Greenland (Marcussen & Abrahamsen, 1983). "
    "The basalts are a predominantly subaerial tholeiitic flood-basalt succession "
    "conformably overlying the Independence Fjord Group sandstones, which the "
    "quartz-tholeiitic dolerite sills, sheets and dykes intrude. The authors found no "
    "significant difference between the basalt and dolerite poles and interpreted the "
    "two units as contemporaneous and very likely genetically related; the basalt and "
    "dolerite site VGPs also pass a Watson V test for a common mean (class B of "
    "McFadden & McElhinny, 1990). The pole is the Fisher mean of the authors' "
    "bedding-corrected site virtual geomagnetic poles of both units, reported at the "
    "positive-latitude antipode in present-day Greenland coordinates (not restored to "
    "North America). Several basalt sites were collected from the same flows, so the "
    "sites are not all independent records of the field. The single-polarity "
    "characteristic remanence, carried by titanomagnetite to near-pure magnetite, was "
    "isolated by alternating-field demagnetization and is interpreted by the authors "
    "as primary; there is no field test. The age is the U-Pb baddeleyite date on one "
    "Midsommerso dolerite sill (GGU 273242; Upton et al., 2005), which Upton et al. "
    "provisionally adopt as the best estimate of the age of the undated Zig-Zag Dal "
    "basalts. The sites are listed under the locations of the two units, each of which "
    "also carries its own pole.")

AGES = pd.DataFrame([{
    'location': 'Midsommerso Dolerites', 'age': 1382.1, 'age_low': 1380.3, 'age_high': 1383.9,
    'age_unit': 'Ma', 'method_codes': 'GM-UPB',
    'citations': '10.1007/s00410-004-0634-7',
    'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
    'timescale_period': 'Ectasian',
    'description': (
        "U-Pb ID-TIMS baddeleyite date on Midsommerso dolerite sill sample GGU 273242 "
        "(Upton et al., 2005): the weighted-mean 207Pb/206Pb date of three multigrain "
        "fractions, 1382.1 +/- 1.8 Ma (uncertainty level not stated), identical to the "
        "upper-intercept date of 1382.1 +/- 2.6 Ma. The Zig-Zag Dal basalts are undated; "
        "Upton et al. provisionally adopt this date as the best estimate of their age."),
}])


def write_magic(df, kind, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
    df.to_csv(path, sep='\t', index=False, mode='a', encoding='utf-8')


def validate(path):
    import sys
    root = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
    sys.path.insert(0, os.path.join(root, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    return validate_upload_file(path, tables=['locations', 'sites', 'ages'])


def pole_row(s, location, result_name, gclass, lith, description, nominal_age):
    """One locations row: the pole from the site VGPs of ``s``.

    Args:
        s (pd.DataFrame): The sites in the pole.
        location (str): The location name of the row.
        result_name (str): The pole's result_name.
        gclass (str): geologic_classes value.
        lith (str): lithologies value.
        description (str): The row description.
        nominal_age (bool): True for the graded compilation pole, which carries the
            nominal age with its bracket; other pole rows carry the bracket only.

    Returns:
        tuple: (row dict, pole Fisher mean dict).
    """
    p, d = north_pole(s), observed_dir(s)
    row = {
        'location': location, 'location_type': 'Region', 'result_name': result_name,
        'result_type': 'a', 'result_quality': 'g',
        'sites': ':'.join(s['site'].tolist()),
        'method_codes': 'LP-DIR-AF:DE-FM:DE-VGP', 'citations': CIT_AGE,
        'geologic_classes': gclass, 'lithologies': lith,
        'lat_s': s['lat'].min(), 'lat_n': s['lat'].max(),
        'lon_w': s['lon'].min(), 'lon_e': s['lon'].max(),
        'age': AGE if nominal_age else '', 'age_low': AGE_LOW, 'age_high': AGE_HIGH,
        'age_unit': 'Ma',
        'dir_tilt_correction': 100,
        'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
        'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
        'dir_n_sites': int(d['n']),
        'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
        'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
        'pole_n_sites': int(p['n']), 'pole_reversed_perc': 0,
        'continent_ocean': 'Greenland', 'country': 'Greenland',
        'description': description,
    }
    print(f'-I- {result_name}: sites {len(s)}, pole {p["inc"]:.1f}/{p["dec"]:.1f} '
          f'A95 {p["alpha95"]:.1f} K {p["k"]:.1f} N {int(p["n"])}; '
          f'dir {d["dec"]:.1f}/{d["inc"]:.1f} a95 {d["alpha95"]:.1f} k {d["k"]:.1f}')
    return row, p


sites = site_rows()
assert (sites['unit'] == 'Midsommerso Dolerites').sum() == 10
assert (sites['unit'] == 'Zig-Zag Dal Basalt Formation').sum() == 19

rows = []
for name in ['Zig-Zag Dal Basalt Formation', 'Midsommerso Dolerites']:
    u = UNITS[name]
    row, _ = pole_row(sites[sites['unit'] == name], name, u['result_name'], u['gclass'],
                      u['lith'], u['description'], nominal_age=False)
    row['external_database_ids'] = f"GPMDB[{u['gpmdb']}]"
    rows.append(row)
combined_row, combined_pole = pole_row(
    sites, LOCATION, f'{LOCATION} ca. 1382 Ma pole', 'Extrusive:Intrusive',
    'Basalt:Diabase', COMBINED_DESCRIPTION, nominal_age=True)
rows.append(combined_row)
# the compilation pole (notebook 1382_Zigzag_Midsommersoe): 10.4/242.6, A95 3.1, N 29
assert (round(combined_pole['inc'], 1), round(combined_pole['dec'], 1),
        round(combined_pole['alpha95'], 1), int(combined_pole['n'])) == (10.4, 242.6, 3.1, 29)
locations = pd.DataFrame(rows)
sites = sites.drop(columns='unit')

write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locations, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(AGES, 'ages', os.path.join(OUT, 'ages.txt'))

stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Marcussen1983_ZigZag_Dal_Midsommerso_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    for i, (kind, df) in enumerate([('locations', locations), ('sites', sites),
                                    ('ages', AGES)]):
        if i:
            f.write('>>>>>>>>>>\n')
        f.write(f'tab delimited\t{kind}\n')
        df.to_csv(f, sep='\t', index=False)
print(f'-I- wrote {combined}')
validate(combined)
