"""Build the MagIC contribution for the Nain anorthosite pole of Murthy (1978).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Murthy, G. S. (1978). Paleomagnetic results from the Nain anorthosite and their tectonic
implications. Canadian Journal of Earth Sciences 15, 516-525. doi:10.1139/e78-058
Measurements: Geomagnetic Research Laboratory, Department of Physics, Memorial University of
Newfoundland.

Sources and checks
------------------
- Site table transcribed from the page image of Table 1 (p. 522, 'after thermal
  demagnetization'): N (samples), optimum blanket temperature, D, I, alpha95, K, R. Site 9
  K = 95.9 and site 13 K = 176 (both consistent with N and R).
- The paper gives no site coordinates; they are read from the Fig. 2 index map and inset
  (approximate): Palungotok Island (sites 1-7) 56.44N 298.40E; region south of Nain
  (sites 8-18) 56.50N 298.00E; western Paul Island (sites 19-21) 56.49N 298.37E.
- Murthy's Table 2 pole latitudes are reproduced by the recalculated poles. Table 2 prints
  pole longitudes for the south-of-Nain, dark-facies and all-sites groups that differ by
  3-5 degrees from those calculated from its own mean directions (e.g. all sites
  277.8/17.4 gives 206.7E; Table 2 prints 150.0W = 210.0E); the pale-facies and Palungotok
  longitudes agree.

Methods and interpretation
--------------------------
- Stepwise and continuous thermal demagnetization of pilot specimens, then the remaining
  specimens of each site at the site's optimum temperature (LP-DIR-T:DE-BLANKET); AF
  demagnetization of pilot specimens did not isolate a stable component and is not used.
  Each sample direction is the average of at least two cylinders.
- Remanence: the optimum temperatures at the sites south of Nain and on Paul Island are
  600-650 C, above the magnetite Curie temperature; Murthy reports both magnetite and
  hematite and could not tie either polarity to one mineral.
- Polarity: sites 1, 2 and 16-18 carry the easterly, upward direction; sites 13 and 14
  include some samples of opposite polarity, and their site means were computed
  irrespective of sign. Murthy made no formal reversal test and no fold, contact or
  conglomerate test. A reversal test calculated here from the 21 site means (McFadden and
  McElhinny, 1990; 16 westerly and 5 easterly means, angle 3.5 deg, critical angle 5.5 deg)
  is positive with classification B, so the all-sites location carries reversal_test 'Rb'.
- One location with three pole rows (Fisher means of the polarity-unified site VGPs,
  reported in the northern hemisphere as in the paper): all 21 sites (GPMDB 2180, which
  carries the recalculated longitude), the 18 dark-facies sites (the pole used in the
  Swanson-Hysell et al. (2026) compilation, Murthy's main result) and the 3 pale-facies
  sites, which Murthy found to differ significantly (F-test) and suggested be discussed
  separately. On the map of Myers et al. (2008, Fig. 4), the approximate area of the
  pale-facies sites on western Paul Island includes Paleoproterozoic anorthosite of the host
  rocks of the Nain batholith (ca. 2150-2025 Ma), so the age of that rock and of its
  remanence is uncertain. The reversal test is positive for the dark-facies sites as well
  (13 westerly and 5 easterly means, angle 2.2 deg, critical angle 5.4 deg; classification
  B), so the dark-facies row also carries reversal_test 'Rb'.
- dir_nrm_origin 'p' on every site: Murthy (1978, p. 521) takes the reversal and the
  antiparallel easterly and westerly directions as evidence that the remanence is as old as
  the intrusion.
- Ages: only the dark-facies (compilation) pole row carries the nominal age; sites, the
  all-sites row and the pale-facies row carry the bracket only.

Age: 1315 Ma (1283-1328 Ma), the age assigned in the compilation. The sampled anorthosite is
not dated directly. Myers et al. (2008, Can. J. Earth Sci. 45, 909-934; doi:10.1139/e08-041)
assign the olivine-bearing anorthosites of the Nain batholith (Wheeler's dark facies) to an
intrusive episode at ca. 1319-1306 Ma. The nominal age lies between two preliminary U-Pb zircon
dates reported in an abstract (Hamilton et al., 1994, USGS Circular 1107, p. 124;
doi:10.3133/cir1107) for units with which the dark facies likely correlates: 1311 +/- 2 Ma on
the Tabor pluton of the Kikkertavak anorthosite complex, which cuts the Satosoak pluton, and
1319 +/- 1 Ma on massive anorthosite of the Paul Island intrusion. Because these U-Pb data
are not published in full, the bracket is kept wide: its lower bound is that of the Sm-Nd
mineral isochron age of 1305 +/- 22 Ma of the Kiglapait layered intrusion (DePaolo, 1985,
J. Petrol. 26, 925-951; doi:10.1093/petrology/26.4.925; plagioclase, apatite, augite and whole
rock of sample 3379 with equal weight; the weighted York fit gives 1289 +/- 26 Ma; confidence
level not stated), 60-80 km north of the sites, and its upper bound is the 1328 +/- 8 Ma
hornblende 40Ar/39Ar age from the contact aureole of the Bird Lake massif (Yu and Morse,
1993).
"""
import os
from datetime import date
import pandas as pd
import pmagpy.pmag as pmag, pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)

CIT = '10.1139/e78-058'
CIT_AGE = ('10.1139/e78-058:10.1093/petrology/26.4.925:10.1139/e93-099:10.3133/cir1107:'
           '10.1139/e08-041')
AGE, AGE_LOW, AGE_HIGH = 1315, 1283, 1328   # age assigned in the compilation

# recalculated poles: location -> (lat, lon, A95, K, N)
EXPECT = {'Nain anorthosite pole (all sites)': (11.8, 206.7, 2.5, 159.9, 21),
          'Nain anorthosite dark-facies pole': (11.3, 205.8, 2.4, 211.9, 18),
          'Nain anorthosite pale-facies pole': (14.9, 212.0, 14.0, 78.4, 3)}
LOCATION = 'Nain Anorthosite'

LOCALITY = {
    'P': dict(lat=56.44, lon=298.40, facies='Dark facies',
              text='dark-facies anorthosite, Palungotok Island'),
    'S': dict(lat=56.50, lon=298.00, facies='Dark facies',
              text='dark-facies anorthosite, region south of Nain'),
    'I': dict(lat=56.49, lon=298.37, facies='Pale facies',
              text='pale-facies anorthosite, western Paul Island'),
}
# Table 1, after thermal demagnetization: site, locality, N (samples),
# optimum temperature (C), D, I, alpha95, K, R
TABLE1 = [
    (1, 'P', 6, '530', 95.6, -17.1, 7.5, 79.8, 5.937),
    (2, 'P', 4, '530', 94.2, -14.8, 16.0, 33.7, 3.911),
    (3, 'P', 6, '540', 277.5, 13.7, 9.1, 55.1, 5.909),
    (4, 'P', 5, '540', 282.2, 17.6, 5.7, 179, 4.978),
    (5, 'P', 6, '510', 273.7, 21.3, 9.6, 49.3, 5.899),
    (6, 'P', 5, '500', 276.0, 18.6, 7.8, 96.8, 4.959),
    (7, 'P', 5, '510', 275.2, 18.6, 12.4, 39.2, 4.898),
    (8, 'S', 4, '620', 286.2, 19.6, 11.8, 61.3, 3.951),
    (9, 'S', 6, '610', 277.8, 18.6, 6.9, 95.9, 5.948),
    (10, 'S', 7, '630', 283.2, 16.2, 8.5, 51.0, 6.883),
    (11, 'S', 6, '640', 282.0, 10.4, 9.3, 52.8, 5.905),
    (12, 'S', 5, '640', 280.9, 10.6, 11.8, 42.7, 4.906),
    (13, 'S', 5, '640', 276.6, 17.4, 5.8, 176, 4.977),
    (14, 'S', 4, '620', 287.1, 13.3, 12.0, 59.8, 3.950),
    (15, 'S', 4, '530 and 600', 265.0, 13.2, 16.1, 33.5, 3.911),
    (16, 'S', 4, '610', 100.5, -9.1, 9.5, 95.0, 3.968),
    (17, 'S', 4, '600', 99.5, -19.8, 6.5, 199, 3.985),
    (18, 'S', 5, '600', 94.4, -14.1, 11.2, 47.7, 4.916),
    (19, 'I', 4, '650', 285.7, 28.4, 11.5, 64.8, 3.954),
    (20, 'I', 3, '640', 267.3, 26.4, 16.5, 56.6, 2.965),
    (21, 'I', 3, '640', 273.1, 26.1, 28.2, 20.2, 2.901),
]
assert sum(t[2] for t in TABLE1) == 101          # Table 2 / compilation: 101 samples

rows = []
for site, lk, n, temp, dec, inc, a95, k, r in TABLE1:
    L = LOCALITY[lk]
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, L['lat'], L['lon'])
    extra = (' Some samples are of opposite polarity; the site mean was computed '
             'irrespective of sign.' if site in (13, 14) else '')
    rows.append({
        'site': str(site), 'location': LOCATION, 'result_type': 'i', 'result_quality': 'g',
        'method_codes': 'LP-DIR-T:DE-BLANKET:DE-FM', 'citations': CIT,
        'geologic_classes': 'Intrusive', 'geologic_types': 'Pluton',
        'lithologies': 'Anorthosite', 'lat': L['lat'], 'lon': L['lon'],
        'age_low': AGE_LOW, 'age_high': AGE_HIGH, 'age_unit': 'Ma',
        'dir_tilt_correction': 0, 'dir_nrm_origin': 'p',
        'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95, 'dir_k': float(k), 'dir_r': r,
        'dir_n_samples': n, 'dir_polarity': 'r' if dec < 180 else 'n',
        'vgp_lat': round(plat, 1), 'vgp_lon': round(plon, 1),
        'vgp_dp': round(dp, 1), 'vgp_dm': round(dm, 1),
        'description': (f"{L['facies']}: {L['text']}. Blanket thermal demagnetization at "
                        f"{temp} C.{extra} Site coordinates are approximate, read from the "
                        "paper's Fig. 2."),
    })
sites = pd.DataFrame(rows)


def pole_of(df):
    """Fisher mean of the polarity-unified site VGPs (northern hemisphere)."""
    p = pmag.fisher_mean(pmag.flip(
        ipmag.make_di_block(df['vgp_lon'].tolist(), df['vgp_lat'].tolist()), combine=True))
    if p['inc'] < 0:
        p['dec'], p['inc'] = (p['dec'] + 180) % 360, -p['inc']
    return p


def dir_of(df):
    """Fisher mean direction with the easterly sites inverted (the majority, westerly polarity)."""
    decs = [(d + 180) % 360 if pol == 'r' else d for d, pol in zip(df['dir_dec'], df['dir_polarity'])]
    incs = [-i if pol == 'r' else i for i, pol in zip(df['dir_inc'], df['dir_polarity'])]
    return pmag.fisher_mean(ipmag.make_di_block(decs, incs))


GEO = dict(continent_ocean='North America', country='Canada',
           state_province='Newfoundland and Labrador', terranes='Laurentia')

LONGITUDE_NOTE = (
    "Murthy's (1978) Table 2 pole latitudes are reproduced; Table 2 prints pole longitudes "
    "for the south-of-Nain, dark-facies and all-sites groups that differ by 3-5 degrees from "
    "those calculated from its mean directions.")
AGE_NOTE = (
    "The dark-facies anorthosite is not dated directly. Myers et al. (2008) assign the "
    "olivine-bearing anorthosites of the Nain batholith (the dark facies of Wheeler) to an "
    "intrusive episode at ca. 1319-1306 Ma, and preliminary U-Pb zircon dates reported in an "
    "abstract for units with which the dark facies likely correlates are 1311 +/- 2 Ma on the "
    "Tabor pluton of the Kikkertavak anorthosite complex and 1319 +/- 1 Ma on massive "
    "anorthosite of the Paul Island intrusion (Hamilton et al., 1994); the nominal age of the "
    "dark-facies pole, 1315 Ma, lies between them. Because these U-Pb data are not published "
    "in full, the age bracket is kept wide: its lower bound is that of the Sm-Nd mineral "
    "isochron age of 1305 +/- 22 Ma of the Kiglapait layered intrusion (DePaolo, 1985), 60-80 "
    "km north of the sites, and its upper bound is the 1328 +/- 8 Ma hornblende 40Ar/39Ar age "
    "from the contact aureole of the Bird Lake massif (Yu and Morse, 1993). Murthy (1978) "
    "cites a Rb-Sr age of 1418 +/- 25 Ma on coarse plagioclase-clinopyroxene bodies within "
    "the complex (Barton, 1974) as a probable approximation of the anorthosite age.")
PALE_NOTE = (
    "On the map of Myers et al. (2008, Fig. 4), the area of these sites includes "
    "Paleoproterozoic anorthosite of the host rocks of the Nain batholith (ca. 2150-2025 Ma); "
    "as the site locations are approximate, the age of the rock and of its remanence is "
    "uncertain. The age bracket given is that of the dark facies, not a measured age.")


def loc_row(result_name, subset, description, nominal=False):
    p, d = pole_of(subset), dir_of(subset)
    r = {'location': LOCATION, 'location_type': 'Region', 'result_name': result_name,
         'result_type': 'a', 'result_quality': 'g',
         'sites': ':'.join(subset['site'].tolist()),
         'method_codes': 'LP-DIR-T:DE-BLANKET:DE-FM:DE-VGP', 'citations': CIT_AGE,
         'geologic_classes': 'Intrusive', 'lithologies': 'Anorthosite',
         'lat_s': subset['lat'].min(), 'lat_n': subset['lat'].max(),
         'lon_w': subset['lon'].min(), 'lon_e': subset['lon'].max(),
         'age': str(AGE) if nominal else '', 'age_low': AGE_LOW, 'age_high': AGE_HIGH,
         'age_unit': 'Ma', 'dir_tilt_correction': 0,
         'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
         'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
         'dir_n_sites': int(d['n']),
         'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
         'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
         'pole_n_sites': int(p['n']),
         'pole_reversed_perc': round(100.0 * (subset['dir_polarity'] == 'r').sum() / len(subset)),
         'description': description}
    r.update(GEO)
    return r


dark = sites[sites['description'].str.startswith('Dark')]
pale = sites[sites['description'].str.startswith('Pale')]
assert len(dark) == 18 and len(pale) == 3

locs = pd.DataFrame([
    loc_row('Nain anorthosite pole (all sites)', sites,
            "Paleomagnetic pole for the Nain anorthosite (Nain Plutonic Suite), coastal "
            "Labrador, north of the Grenville Front and unaffected by the Grenville orogeny "
            "(Murthy, 1978). The pole is the Fisher mean of the in-situ site virtual "
            "geomagnetic poles of all sites, combining the dark facies (olivine-bearing "
            "anorthosite as defined by Wheeler; Palungotok Island and the region south of "
            "Nain) and the pale facies (mapped as hypersthene-bearing pale facies by "
            "Wheeler; western Paul Island). Murthy found the pale-facies direction to be "
            "significantly different (F-test) and suggested that results be discussed by "
            "facies; the facies poles are separate pole rows of this location. The remanence was "
            "isolated by blanket thermal demagnetization at site-specific optimum "
            "temperatures (500-540 C on Palungotok Island, 600-650 C elsewhere); Murthy "
            "reports both magnetite and hematite and could not assign either polarity to "
            "one mineral. Easterly, upward (reversed) directions occur at five sites, and "
            "some samples of opposite polarity occur within sites 13 and 14. Murthy made no "
            "formal reversal test; a reversal test (McFadden and McElhinny, 1990) calculated "
            "from the site means is positive: the 16 westerly and 5 easterly site means share "
            "a common mean (angle between the means 3.5 deg, critical angle 5.5 deg; "
            "classification B). " + LONGITUDE_NOTE + " Site coordinates are "
            "approximate, read from the paper's Fig. 2. The pale-facies sites may be in older "
            "host rock (see the pale-facies pole row). " + AGE_NOTE),
    loc_row('Nain anorthosite dark-facies pole', dark,
            "Dark-facies (olivine-bearing) anorthosite of the Nain anorthosite, Palungotok "
            "Island and the region south of Nain (Murthy, 1978). The pole is the Fisher mean "
            "of the in-situ site virtual geomagnetic poles; both westerly-downward and "
            "easterly-upward polarities are present, and a reversal test (McFadden and "
            "McElhinny, 1990) calculated from the 13 westerly and 5 easterly site means is "
            "positive (angle between the means 2.2 deg, critical angle 5.4 deg; classification "
            "B). " + LONGITUDE_NOTE + " " + AGE_NOTE, nominal=True),
    loc_row('Nain anorthosite pale-facies pole', pale,
            "Anorthosite of western Paul Island mapped as pale (hypersthene-bearing) facies "
            "by Wheeler (Murthy, 1978). The pole is the Fisher mean of the in-situ site "
            "virtual geomagnetic poles. Murthy found this direction to differ significantly "
            "(F-test) from the dark facies and noted that it may include an unremoved "
            "component of opposite polarity. " + PALE_NOTE),
])
# reversal tests calculated from the site means (see the all-sites and dark-facies descriptions)
locs['reversal_test'] = ['Rb', 'Rb', None]
locs['external_database_ids'] = ['GPMDB[2180]', None, None]


ages = pd.DataFrame([{
    'location': LOCATION, 'age': 1305, 'age_low': 1283, 'age_high': 1327, 'age_unit': 'Ma',
    'method_codes': 'GM-SMND-I', 'citations': '10.1093/petrology/26.4.925',
    'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
    'timescale_period': 'Ectasian',
    'description': ('Sm-Nd mineral isochron (plagioclase, apatite, augite and whole rock of '
                    'sample 3379, equal weight) of the Kiglapait layered intrusion of the Nain '
                    'Plutonic Suite, 60-80 km north of the sites, 1305 +/- 22 Ma (DePaolo, 1985; '
                    'confidence level not stated); the weighted fit gives 1289 +/- 26 Ma. Not a '
                    'date on the sampled anorthosite.')}])


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
    df.to_csv(path, sep='\t', index=False, mode='a', encoding='utf-8')


def validate(path):
    import sys
    root = os.path.dirname(os.path.dirname(OUT))
    sys.path.insert(0, os.path.join(root, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    return validate_upload_file(path, tables=['locations', 'sites', 'ages'], server=True)


for r in locs.itertuples():
    got = (r.pole_lat, r.pole_lon, r.pole_alpha95, r.pole_k, r.pole_n_sites)
    assert got == EXPECT[r.result_name], (r.result_name, got)

write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
write_magic(ages, 'ages', os.path.join(OUT, 'ages.txt'))
stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'Murthy1978_Nain_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    f.write('tab delimited\tlocations\n'); locs.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tsites\n'); sites.to_csv(f, sep='\t', index=False)
    f.write('>>>>>>>>>>\n')
    f.write('tab delimited\tages\n'); ages.to_csv(f, sep='\t', index=False)
for r in locs.itertuples():
    print(f'  {r.result_name:36s} pole {r.pole_lat}/{r.pole_lon} A95 {r.pole_alpha95} K {r.pole_k} '
          f'N {r.pole_n_sites} rev% {r.pole_reversed_perc}; dir {r.dir_dec}/{r.dir_inc} '
          f'a95 {r.dir_alpha95} k {r.dir_k}')
validate(combined)
