"""Build the MagIC contribution for the Cleaver Dykes (Irving et al., 2004).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Irving, E., Baker, J., Hamilton, M., & Wynne, P. J. (2004). Early Proterozoic geomagnetic
field in western Laurentia: implications for paleolatitudes, local rotations and
stratigraphy. Precambrian Research 129, 251-270. doi:10.1016/j.precamres.2003.10.002

Dates: Harlan, S. S., Heaman, L., LeCheminant, A. N., & Premo, W. R. (2003). Gunbarrel
mafic magmatic event: A key 780 Ma time marker for Rodinia plate reconstructions. Geology
31, 1053-1056. doi:10.1130/G19944.1. Ootes, L., Davis, W. J., Jackson, V. A., & van
Breemen, O. (2015). Chronostratigraphy of the Hottah terrane and Great Bear magmatic zone of
Wopmay Orogen, Canada, and exploration of a terrane translation model. Canadian Journal of
Earth Sciences 52, 1062-1092. doi:10.1139/cjes-2015-0026. Uncertainties are 95%
confidence; age_sigma is 1 sigma.

Sources and checks
------------------
- ``Irving2004_Cleaver_Table1.csv``: Table 1 (p. 256; site coordinates, cores s =
  dir_n_samples, specimens n = dir_n_specimens, Dec, Inc, k, alpha95), checked against the
  page image. Table 1 prints latitude 65.07 N for the Labine Group contact-test sites 32,
  33, 35 and 36, whereas the dykes they contact (22 and 34) are at 65.70 N; the printed
  values are stored and the difference is noted in the location description.
- Irving et al. (2004) do not tabulate site VGPs; they are calculated from the site
  directions and coordinates with pmag.dia_vgp.
- Dyke 22 contact test: the text (p. 257) reports the baked tuff at the contact in
  agreement with the dyke and the tuff 25 m away in a different direction. In Table 1 the
  site 33 direction (labelled 25 m from the dyke) agrees with dyke 22 and the site 32
  direction (labelled at the contact) does not; the NRM intensities (site 33 ten times site
  32) also match the text if the two labels are exchanged. The sites are stored as labelled
  in Table 1 and the test is not relied on; the dyke-34 test is.
- The published pole (19.4 N, 83.3 W = 276.7 E, K 36, A95 6.1, B 17) and mean direction
  (136.5/57.4, k 64, alpha95 4.5; Table 2) are not reproduced exactly by the 17 Table 1
  site means, which give the pole asserted below (EXPECT; 1.9 deg from the published
  pole) and a mean direction of 137.8/58.4 (k 50); the paper does not give the
  calculation in more detail.

Structure and interpretation
----------------------------
- Three locations. Cleaver Dykes: a row listing every dyke site (no result), then the pole
  row: the Fisher mean of the VGPs of the 17 dykes of the published mean; the Echo Bay site
  172 (resampling of site 144 of Irving et al., 1972a), excluded from the published mean,
  is entered with result_quality 'b'. The pole row carries the positive baked-contact test
  (contact_test C+, ST-C, at dyke 34) and the positive inverse contact test (ST-C-I: the
  younger Western Channel Diabase and Hottah Gabbro that cut the dykes carry different
  directions).
- Labine Group (no result): host rocks of the contact tests and the volcanic breccia of the
  conglomerate test (ST-G, site 24). Ootes et al. (2015) place eruption of the LaBine Group
  at ca. 1878-1870 Ma; that range is the age of these sites. Their dated LaBine Group
  samples (a felsic ash-tuff at DeVries Lake and an andesite at Beaverlodge Lake) are not
  from the sampled outcrops and are given in the ages table at the location level. Table 1
  prints 65.07 N for sites 32, 33, 35 and 36, which were sampled against dykes 22 and 34
  (65.70 N, same longitudes); they are stored at 65.70 N (LAT_TRANSPOSED).
- Hottah Gabbro (no result): site 45, the Gunbarrel Gabbro sheet, a younger intrusion dated
  as the Gunbarrel gabbro of Harlan et al. (2003), 779.6 +/- 1.4 Ma.
- dir_nrm_origin: p on the dykes and the Hottah Gabbro; s on the Labine rows carrying the
  Cleaver direction (35, and 33, whose Table 1 label may be exchanged with 32); blank on
  Labine 32, 36 and the breccia boulders 24, whose own magnetization the authors do not
  interpret.
- Ages: site rows carry rock-age brackets only (Cleaver Dykes 1736-1745, Labine Group
  1870-1878, Hottah Gabbro 778.2-781.0 Ma); the Cleaver pole row adds the nominal 1740 Ma
  (U-Pb baddeleyite upper intercept 1740 +5/-4 Ma, 2 sigma, on a thick Cleaver dyke at
  Conjuror Bay). The ages table holds the measured dates.
"""

import os
import sys
from datetime import date

import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.dirname(HERE)

IRVING_DOI = '10.1016/j.precamres.2003.10.002'
OOTES_DOI = '10.1139/cjes-2015-0026'  # Ootes et al. (2015) CJES 52, 1062-1092
HARLAN_DOI = '10.1130/g19944.1'  # Harlan et al. (2003) Geology 31, 1053-1056
LABINE = (1870, 1878)  # LaBine Group eruption interval (Ootes et al., 2015)
HOTTAH = (778.2, 781.0)  # 779.6 +/- 1.4 Ma (95% conf.; Harlan et al., 2003)
# Table 1 prints 65.07 N for the contact-test sites, which lie at the contact of, or 25-50 m
# from, dykes 22 and 34 (65.70 N, same longitudes): a digit transposition, stored as 65.70
LAT_TRANSPOSED = {'32', '33', '35', '36'}
# dir_nrm_origin: p for the dykes and the Hottah Gabbro; s for the Labine rows that carry
# the Cleaver direction (35, baked andesite at dyke 34; 33, which carries the dyke-22
# direction although Table 1 labels it 25 m from the dyke); blank for the Labine rows with
# other directions (32, 36) and the breccia boulders (24), whose own magnetization the
# authors do not interpret
ORIGIN = {'33': 's', '35': 's', '32': '', '36': '', '24': ''}
LABEL_NOTE = {
    '32': ('Its direction differs from that of dyke 22, whereas the text reports the tuff at '
           'the contact in agreement with the dyke; the Table 1 labels of sites 32 and 33 '
           'may be exchanged'),
    '33': ('Its direction agrees with that of dyke 22, as the text reports for the tuff at '
           'the contact, and its NRM intensity is ten times that of site 32; the Table 1 '
           'labels of sites 32 and 33 may be exchanged'),
}
# expected Cleaver Dykes pole and mean direction from the 17 Table 1 site means
EXPECT = dict(pole_lat=20.4, pole_lon=274.9, pole_alpha95=7.0, pole_k=27.1, n=17,
              dir_dec=137.8, dir_inc=58.4, dir_alpha95=5.1, dir_k=50.4)

# demagnetization / analysis method codes common to every site (AF + thermal
# stepwise demagnetization, PCA best-fit lines, Fisher site means, geographic
# coordinates)
SITE_METHODS = 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:DA-DIR-GEO'

# per-role geologic classification (controlled-vocabulary terms)
GEOLOGY = {
    'pole':              ('Intrusive', 'Volcanic Dike', 'Diabase'),
    'excluded':          ('Intrusive', 'Volcanic Dike', 'Diabase'),
    'conglomerate':      ('Extrusive', 'Volcanic Other', 'Volcaniclastic Breccia'),
    'baked_contact':     None,   # set per lithology below
    'baked_distal':      None,
    'younger_intrusion': ('Intrusive', 'Sill', 'Gabbro'),
}


def geology_for(row):
    """Return (geologic_classes, geologic_types, lithologies) for a CSV row."""
    role = row['role']
    if role in ('baked_contact', 'baked_distal'):
        # Labine Group controls: tuff sites 32/33, andesite (lava flow) 35/36
        if 'tuff' in row['note'].lower():
            return ('Extrusive', 'Tuff', 'Tuff')
        return ('Extrusive', 'Lava Flow', 'Andesite')
    return GEOLOGY[role]


def age_fields_for(row):
    """Return the rock-age bracket (age_low, age_high) of a Table 1 row."""
    if row['location'] == 'Cleaver Dykes':
        return {'age_low': 1736, 'age_high': 1745, 'age_unit': 'Ma'}
    if row['location'] == 'Hottah Gabbro':
        # Gunbarrel gabbro (Gunbarrel Inlet, SE Great Bear Lake -- the 'Gunbarrel Gabbro'
        # of Park et al. 1995 = this Hottah sheet): U-Pb baddeleyite 779.6 +/- 1.4 Ma
        # (95% conf.; Harlan et al., 2003). NOT the Calder gabbro (779.5 +/- 1.8).
        return {'age_low': HOTTAH[0], 'age_high': HOTTAH[1], 'age_unit': 'Ma'}
    # Labine Group host rocks: the LaBine Group eruption interval, ca. 1878-1870 Ma
    # (Ootes et al., 2015); no date is from the sampled outcrops
    return {'age_low': LABINE[0], 'age_high': LABINE[1], 'age_unit': 'Ma'}


def citations_for(row):
    if row['location'] == 'Labine Group' and row['role'] != 'conglomerate':
        return f'{IRVING_DOI}:{OOTES_DOI}'
    if row['role'] == 'conglomerate':
        return f'{IRVING_DOI}:{OOTES_DOI}'
    if row['location'] == 'Hottah Gabbro':
        # Irving et al. (2004) direction + Harlan et al. (2003) U-Pb age
        return f'{IRVING_DOI}:{HARLAN_DOI}'
    return IRVING_DOI


def build_sites(df):
    rows = []
    for _, r in df.iterrows():
        gc, gt, lith = geology_for(r)
        elon = round(360.0 - float(r['lon_W']), 2)
        lat = 65.70 if str(r['site']) in LAT_TRANSPOSED else float(r['lat'])
        note = r['note']
        if str(r['site']) in LABEL_NOTE:
            note += '. ' + LABEL_NOTE[str(r['site'])]
        if str(r['site']) in LAT_TRANSPOSED:
            note += (f". Table 1 prints latitude {r['lat']} N; stored as 65.70 N, the latitude "
                     'of the dyke it is sampled against (a probable digit transposition)')
        dec, inc, a95 = float(r['dec']), float(r['inc']), float(r['a95'])
        plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, elon)
        ages = age_fields_for(r)
        rows.append({
            'age_high': ages['age_high'], 'age_low': ages['age_low'],
            'age_unit': ages['age_unit'],
            'citations': citations_for(r),
            'description': f"Site {r['site']} of Irving et al. (2004, Table 1): {note}.",
            'dir_alpha95': a95, 'dir_dec': dec, 'dir_inc': inc,
            'dir_k': float(r['k']),
            'dir_n_samples': int(r['n_cores']),
            'dir_n_specimens': int(r['n_spec']),
            'dir_polarity': 'n' if r['location'] == 'Cleaver Dykes' else '',
            'dir_nrm_origin': ORIGIN.get(str(r['site']), 'p'),
            'dir_tilt_correction': 0,
            'geologic_classes': gc, 'geologic_types': gt,
            'lat': lat, 'lithologies': lith,
            'location': r['location'], 'lon': elon,
            'method_codes': SITE_METHODS,
            'result_quality': r['quality'], 'result_type': 'i',
            'site': str(r['site']),
            'vgp_dm': round(dm, 1), 'vgp_dp': round(dp, 1),
            'vgp_lat': round(plat, 1), 'vgp_lon': round(plon, 1),
        })
    return pd.DataFrame(rows)


def compute_pole(df_pole):
    vgps = df_pole[['vgp_lon', 'vgp_lat']].values.tolist()
    return pmag.fisher_mean(vgps)


def build_locations(df, sites_df):
    pole_sites = df[(df['location'] == 'Cleaver Dykes') &
                    (df['quality'] == 'g')]
    pole_site_rows = sites_df[sites_df['site'].isin(pole_sites['site'].astype(str))]
    pole = compute_pole(pole_site_rows)
    meandir = ipmag.fisher_mean(dec=pole_site_rows['dir_dec'].astype(float).tolist(),
                                inc=pole_site_rows['dir_inc'].astype(float).tolist())
    n_samples = int(pole_site_rows['dir_n_samples'].sum())
    got = dict(pole_lat=round(pole['inc'], 1), pole_lon=round(pole['dec'], 1),
               pole_alpha95=round(pole['alpha95'], 1), pole_k=round(pole['k'], 1),
               n=int(pole['n']), dir_dec=round(meandir['dec'], 1),
               dir_inc=round(meandir['inc'], 1),
               dir_alpha95=round(meandir['alpha95'], 1), dir_k=round(meandir['k'], 1))
    assert got == EXPECT, got
    print('Recreated Cleaver Dykes pole (Fisher mean of %d site VGPs):' % pole['n'])
    print('  plon %.1f  plat %.1f  K %.1f  A95 %.1f  N_samples %d'
          % (pole['dec'], pole['inc'], pole['k'], pole['alpha95'], n_samples))
    print('  mean dir: dec %.1f inc %.1f a95 %.1f k %.1f'
          % (meandir['dec'], meandir['inc'], meandir['alpha95'], meandir['k']))
    print('  published Irving et al. (2004): plon 276.7  plat 19.4  A95 6.1  B 17')

    def bbox(sites):
        rows = sites_df[sites_df['site'].isin([str(s) for s in sites])]
        return (rows['lat'].max(), rows['lat'].min(),
                rows['lon'].max(), rows['lon'].min())

    cleaver_sites = list(pole_sites['site'].astype(str))
    lat_n, lat_s, lon_e, lon_w = bbox(cleaver_sites)

    cleaver = {
        'age': 1740, 'age_high': 1745, 'age_low': 1736,
        'age_unit': 'Ma', 'citations': IRVING_DOI,
        'geologic_classes': 'Intrusive', 'lat_n': lat_n, 'lat_s': lat_s,
        'lithologies': 'Diabase', 'location': 'Cleaver Dykes',
        'location_type': 'Region', 'lon_e': lon_e, 'lon_w': lon_w,
        'continent_ocean': 'North America', 'country': 'Canada',
        'description': (
            'Paleomagnetic pole for the ca. 1740 Ma Cleaver Dykes, a swarm of '
            'subvertical, post-orogenic diabase dykes of the Great Bear magmatic '
            'zone, Wopmay Orogen, northwest Canadian Shield (Irving et al., 2004). '
            'The age is the U-Pb baddeleyite upper intercept 1740 +5/-4 Ma (2 '
            'sigma) on a thick Cleaver dyke at Conjuror Bay. The pole is the Fisher '
            "mean of the VGPs of the 17 dyke site means of the 'Cleaver "
            "magnetization' (SE and down, 'normal' polarity, carried by fine-grained "
            'magnetite with unblocking temperatures of 500-600 C); site VGPs are '
            'calculated from the published site directions. The Echo Bay site 172 '
            '(resampling of site 144 of Irving et al., 1972a) is excluded, as in the '
            'published mean. Directions are in geographic coordinates; the '
            'subvertical dykes need no tilt correction. Baked Labine Group andesite '
            'at the contact of dyke 34 carries the Cleaver direction while andesite '
            '50 m away does not (positive baked-contact test), and the younger '
            'Western Channel Diabase and ca. 780 Ma Hottah Gabbro that cut the dykes '
            'carry different directions (positive inverse contact test).'),
        'dir_tilt_correction': 0,
        'method_codes': ('LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:DE-VGP:DA-DIR-GEO:'
                         'GM-UPB-CC:ST-C:ST-C-I'),
        # location-level mean direction (geographic; underlies the pole)
        'dir_dec': round(meandir['dec'], 1), 'dir_inc': round(meandir['inc'], 1),
        'dir_alpha95': round(meandir['alpha95'], 1), 'dir_k': round(meandir['k'], 1),
        # stored as str so the count columns (absent on the container rows) are
        # not upcast to float (99.0) when the location rows are combined
        'dir_n_sites': str(int(meandir['n'])),
        'pole_alpha95': round(pole['alpha95'], 1), 'pole_k': round(pole['k'], 1),
        'pole_lat': round(pole['inc'], 1), 'pole_lon': round(pole['dec'], 1),
        'pole_n_sites': int(pole['n']),
        # structured field-test result (controlled vocabulary): positive
        # baked-contact test (clean at dyke 34). method_codes also carries the
        # positive inverse contact test (ST-C-I).
        'contact_test': 'C+',
        'result_name': 'Cleaver Dykes ca. 1740 Ma pole',
        'result_quality': 'g', 'result_type': 'a',
        'sites': ':'.join(cleaver_sites),
    }

    labine_sites = ['24', '32', '33', '35', '36']
    lat_n2, lat_s2, lon_e2, lon_w2 = bbox(labine_sites)
    labine = {
        'age_high': LABINE[1], 'age_low': LABINE[0],
        'age_unit': 'Ma', 'citations': f'{IRVING_DOI}:{OOTES_DOI}',
        'geologic_classes': 'Extrusive', 'lat_n': lat_n2, 'lat_s': lat_s2,
        'lithologies': 'Tuff:Andesite:Volcaniclastic Breccia',
        'location': 'Labine Group', 'location_type': 'Region',
        'lon_e': lon_e2, 'lon_w': lon_w2,
        'continent_ocean': 'North America', 'country': 'Canada',
        'description': (
            'Labine Group host rocks of the Cleaver Dykes field tests (Irving et '
            'al., 2004); the age range is the LaBine Group eruption interval, ca. '
            '1878-1870 Ma (Ootes et al., 2015). Baked andesite at the contact of '
            'dyke 34 (site 35) carries the Cleaver magnetization while andesite 50 m '
            'away (site 36) retains a different direction (positive baked-contact '
            'test, ST-C). At dyke 22 the text reports baked tuff at the contact in '
            'agreement with the dyke and tuff 25 m away in a different direction; in '
            'Table 1 it is the site 33 direction (labelled 25 m from the dyke) that '
            'agrees with the dyke, and the site 33 NRM intensity is ten times that of '
            'site 32, so the Table 1 labels of sites 32 and 33 may be exchanged. The '
            'sites are stored as labelled in Table 1. Andesite boulders in a volcanic '
            'breccia (site 24) have dispersed directions (conglomerate test, ST-G), '
            'so the host rocks have not been regionally remagnetized. Table 1 '
            'prints latitude 65.07 N for sites 32, 33, 35 and 36, whereas dykes 22 '
            'and 34, against which they were sampled, are at 65.70 N with the same '
            'longitudes; they are stored at 65.70 N (a probable digit transposition).'),
        'dir_tilt_correction': 0,
        'method_codes': 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:ST-C:ST-G',
        'sites': ':'.join(labine_sites),
    }

    lat_n3, lat_s3, lon_e3, lon_w3 = bbox(['45'])
    hottah = {
        'age_low': HOTTAH[0], 'age_high': HOTTAH[1],
        'age_unit': 'Ma', 'citations': f'{IRVING_DOI}:{HARLAN_DOI}',
        'geologic_classes': 'Intrusive', 'lat_n': lat_n3, 'lat_s': lat_s3,
        'lithologies': 'Gabbro', 'location': 'Hottah Gabbro',
        'location_type': 'Region', 'lon_e': lon_e3, 'lon_w': lon_w3,
        'continent_ocean': 'North America', 'country': 'Canada',
        'description': (
            "Hottah Gabbro sheet (the 'Gunbarrel Gabbro' of Park et al., 1995), a "
            'ca. 780 Ma intrusion dated at Gunbarrel Inlet (SE Great Bear Lake) '
            'by U-Pb baddeleyite at 779.6 +/- 1.4 Ma (95% conf.; the Gunbarrel '
            'gabbro of Harlan et al., 2003) that post-dates and '
            'cuts the Cleaver Dykes. Its magnetization direction differs from the '
            'Cleaver magnetization, contributing to the positive inverse '
            'baked-contact test (the dykes were not overprinted by this younger '
            'event).'),
        'dir_tilt_correction': 0,
        'method_codes': 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM',
        'sites': '45',
    }
    all_cleaver = {k: cleaver[k] for k in (
        'location', 'location_type', 'continent_ocean', 'country', 'geologic_classes',
        'lithologies', 'age_unit')}
    all_rows = sites_df[sites_df['location'] == 'Cleaver Dykes']
    all_cleaver.update({
        'sites': ':'.join(all_rows['site']), 'citations': IRVING_DOI,
        'method_codes': 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:DA-DIR-GEO:GM-UPB-CC',
        'lat_n': all_rows['lat'].max(), 'lat_s': all_rows['lat'].min(),
        'lon_e': all_rows['lon'].max(), 'lon_w': all_rows['lon'].min(),
        'age_low': 1736, 'age_high': 1745,
        'description': (
            'All Cleaver Dyke sites of Irving et al. (2004, Table 1). Site in no pole: the '
            'Echo Bay site 172 (resampling of site 144 of Irving et al., 1972a), excluded '
            'from the published mean. Age bracket: the U-Pb baddeleyite upper intercept '
            '1740 +5/-4 Ma (2 sigma) on a thick Cleaver dyke at Conjuror Bay (ages '
            'table).'),
    })
    # the pole row carries dir_*/pole_*/contact_test columns the other rows lack;
    # union the columns and leave them empty there
    locs = pd.DataFrame([all_cleaver, cleaver, labine, hottah])
    for c in ('age', 'pole_n_sites', 'dir_n_sites', 'dir_tilt_correction'):
        locs[c] = pd.to_numeric(locs[c]).astype('Int64')
    return locs


AGE_COLS = ['location', 'age', 'age_sigma', 'age_low', 'age_high', 'age_unit',
            'method_codes', 'citations', 'timescale_eon', 'timescale_era',
            'timescale_period', 'description']


def build_ages():
    """The measured radiometric ages that anchor the three locations.

    Only specific determinations go here (not inferred brackets): the Cleaver
    dyke U-Pb date, the two Labine Group host-rock dates, and the Gunbarrel
    (Hottah) gabbro date. Uncertainties from the sources are 95%-confidence
    weighted means; age_sigma is the 1sigma (half of that), while the published
    95%-conf value is stated in the description. The Cleaver date is an
    asymmetric upper-intercept (+5/-4), which age_sigma cannot express, so it is
    carried as age_low/age_high -- measurement uncertainty on a specific date,
    not an inferred range.
    """
    rows = [
        {'location': 'Cleaver Dykes', 'age': '1740', 'age_sigma': '',
         'age_low': '1736', 'age_high': '1745', 'age_unit': 'Ma',
         'method_codes': 'GM-UPB-CC-T0', 'citations': IRVING_DOI,
         'timescale_eon': 'Proterozoic', 'timescale_era': 'Paleoproterozoic',
         'timescale_period': 'Statherian',
         'description': ('U-Pb baddeleyite, modified York regression upper '
                         'intercept 1740 +5/-4 Ma (2 sigma), thick Cleaver dyke at '
                         'Conjuror Bay (Irving et al., 2004)')},
        {'location': 'Labine Group', 'age': '1876.4', 'age_sigma': '1.2',
         'age_low': '', 'age_high': '', 'age_unit': 'Ma',
         'method_codes': 'GM-UPB', 'citations': OOTES_DOI,
         'timescale_eon': 'Proterozoic', 'timescale_era': 'Paleoproterozoic',
         'timescale_period': 'Orosirian',
         'description': ('LaBine Group felsic ash-tuff at DeVries Lake, zircon '
                         'weighted-mean 207Pb/206Pb 1876.4 +/- 2.4 Ma (95% conf.; '
                         'Ootes et al., 2015); a dated LaBine Group unit, not one '
                         'of the sampled outcrops')},
        {'location': 'Labine Group', 'age': '1872.6', 'age_sigma': '0.45',
         'age_low': '', 'age_high': '', 'age_unit': 'Ma',
         'method_codes': 'GM-UPB', 'citations': OOTES_DOI,
         'timescale_eon': 'Proterozoic', 'timescale_era': 'Paleoproterozoic',
         'timescale_period': 'Orosirian',
         'description': ('LaBine Group fragmental andesite at Beaverlodge Lake, '
                         'zircon weighted-mean 207Pb/206Pb 1872.6 +/- 0.9 Ma (95% '
                         'conf.; Ootes et al., 2015); a dated LaBine Group unit, '
                         'not one of the sampled outcrops')},
        {'location': 'Hottah Gabbro', 'age': '779.6', 'age_sigma': '0.7',
         'age_low': '', 'age_high': '', 'age_unit': 'Ma',
         'method_codes': 'GM-UPB', 'citations': HARLAN_DOI,
         'timescale_eon': 'Proterozoic', 'timescale_era': 'Neoproterozoic',
         'timescale_period': 'Tonian',
         'description': ('Gunbarrel gabbro (Gunbarrel Inlet, SE Great Bear '
                         'Lake), U-Pb baddeleyite 779.6 +/- 1.4 Ma (95% conf.; '
                         'Harlan et al., 2003)')},
    ]
    return pd.DataFrame(rows, columns=AGE_COLS)


def write_table(df, path, table_name):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{table_name}\n')
        df.to_csv(f, sep='\t', index=False)
    print(f'-I- wrote {path} ({len(df)} rows)')


def main():
    csv_path = os.path.join(HERE, 'Irving2004_Cleaver_Table1.csv')
    df = pd.read_csv(csv_path, comment='#', dtype=str)
    df['note'] = df['note'].fillna('')

    sites_df = build_sites(df)
    write_table(sites_df, os.path.join(OUT_DIR, 'sites.txt'), 'sites')

    loc_df = build_locations(df, sites_df)
    write_table(loc_df, os.path.join(OUT_DIR, 'locations.txt'), 'locations')

    ages_df = build_ages()
    write_table(ages_df, os.path.join(OUT_DIR, 'ages.txt'), 'ages')

    out_upload = write_combined_upload(loc_df, sites_df, ages_df)

    # validate the combined upload file before submission: PmagPy data-model
    # checks + the age-completeness rule MagIC enforces server-side. locations,
    # sites, and ages are all authored here (built from the published tables).
    _validate(out_upload, tables=['locations', 'sites', 'ages'])


def _validate(upload_path, tables):
    repo_root = os.path.dirname(os.path.dirname(OUT_DIR))
    sys.path.insert(0, os.path.join(repo_root, 'scripts'))
    try:
        from validate_magic_contribution import validate_upload_file
    except Exception as exc:  # pragma: no cover
        print(f'-W- could not import validator ({exc}); skipping validation')
        return
    if not validate_upload_file(upload_path, tables=tables, server=True):
        raise SystemExit('MagIC validation failed')


def write_combined_upload(loc_df, sites_df, ages_df):
    """Write the combined MagIC upload file (locations + sites + ages) for the
    three Cleaver locations, using canonical ``tab delimited`` markers and the
    ``>>>>>>>>>>`` table separator. Named ``Irving2004_Cleaver_Dykes_<DD.Mon.YYYY>.txt``.
    """
    stamp = date.today().strftime('%d.%b.%Y')
    out = os.path.join(OUT_DIR, f'Irving2004_Cleaver_Dykes_{stamp}.txt')
    with open(out, 'w', encoding='utf-8') as f:
        for table, df in [('locations', loc_df), ('sites', sites_df),
                          ('ages', ages_df)]:
            if table != 'locations':
                f.write('>>>>>>>>>>\n')
            f.write(f'tab delimited\t{table}\n')
            df.to_csv(f, sep='\t', index=False)
    print(f'-I- wrote {out} (locations + sites + ages, canonical markers)')
    return out


if __name__ == '__main__':
    main()
