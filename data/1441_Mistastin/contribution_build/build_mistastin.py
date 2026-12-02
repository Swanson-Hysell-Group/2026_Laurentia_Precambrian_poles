"""Build the MagIC contribution for the Mistastin Pluton (1441_Mistastin).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Fahrig, W. F. & Jones, D. L. (1976). The paleomagnetism of the Helikian Mistastin pluton,
Labrador, Canada. Canadian Journal of Earth Sciences 13, 832-837. doi:10.1139/e76-086

Herve, G., Gilder, S. A., Marion, C. L., Osinski, G. R., Pohl, J., Petersen, N. & Sylvester,
P. J. (2015). Paleomagnetic and rock magnetic study of the Mistastin Lake impact structure
(Labrador, Canada): implications for geomagnetic perturbation and shock effects. Earth and
Planetary Science Letters 417, 151-163. doi:10.1016/j.epsl.2015.02.011

Dates: Marion, C. L. & Sylvester, P. J. (2010). Composition and heterogeneity of anorthositic
impact melt at Mistastin Lake crater, Labrador. Planetary and Space Science 58, 552-573.
doi:10.1016/j.pss.2009.09.018 (four LA-ICP-MS U-Pb zircon Concordia Ages on the target
basement; 2 sigma with decay-constant errors; age_sigma is 1 sigma).

Sources and checks
------------------
- Fahrig & Jones (1976) Table 1 (p. 835; site means after AF cleaning at 25 mT and site
  poles) was transcribed from the page image. Seven sites yield the primary remanence; the
  primary component was not recovered from sites 34, 35, 39 and 40 (entered with
  result_quality 'b'). The authors tabulate the site poles of the six reversed sites as
  their antipodes; each is stored here in the polarity of the site direction.
- The paper gives no coordinates; the sites are shown on a map with a 1 degree graticule
  (Fig. 1). Coordinates read from that map (about +/-0.03 deg) reproduce the tabulated site
  poles within 0.2 deg (asserted below). The stored VGPs are the authors' values; VGPs of the
  four rejected sites, which the authors do not tabulate, are calculated at the map
  coordinates.
- The seven tabulated VGPs reproduce the published mean (1.0 S, 158.5 W, K 63.6, A95 7.6)
  and the seven directions the published mean direction (D 93.5, I 7.0, k 48.5, alpha95
  8.8; site 41 reversed), both asserted below.
- Herve et al. (2015) Table 1 (p. 158) was transcribed from the page image for the four
  basement sites; coordinates are as tabulated and VGPs (not tabulated) are calculated from
  them. The impact-melt sites (a ca. 36 Ma result) are not included. The basement at
  Mistastin Lake is granodiorite, mangerite and anorthosite; site 13 samples the mangerite
  basement with inter-fingering impact melt (Fig. 1f); for sites 8, 15 and 16 the rock type
  is given only as basement (lithology 'Not Specified').

Structure and interpretation
----------------------------
- One location: a row listing all fifteen sites (no result), then the pole row. The pole is
  the Fisher mean of the VGPs of the seven primary Fahrig & Jones
  (1976) sites and the two Herve et al. (2015) basement sites (8 and 16) that lie more than a
  few metres below the impact-melt rocks and retain a pre-impact direction. Basement sites
  13 and 15, cored within a metre of the melt contact, carry the impact direction ('b').
- The two Herve et al. (2015) directions differ from the Fahrig & Jones (1976) mean in a
  bootstrap common-mean test and the nine directions do not pass a bootstrap reversal test;
  the impact relation of the basement sites is a qualitative argument rather than a formal
  baked-contact test. No field-test column is set.
- Ages are rock ages: sites and the all-sites row carry the 2 sigma envelope of the four
  Concordia Ages (1419-1463 Ma) as a bracket; the pole row adds the nominal 1441 Ma of the
  compilation (the envelope midpoint), superseding the Rb-Sr whole-rock age of 1346 +/- 30 Ma
  quoted by Fahrig & Jones (1976).
- dir_nrm_origin: 'p' for the primary Fahrig & Jones (1976) sites and the pre-impact basement
  sites 8 and 16; 's' for sites 34 and 39 (steep directions attributed by the authors to
  recent weathering) and basement sites 13 and 15 (impact remagnetization); empty for sites
  35 and 40, rejected on quality.
"""
import os
import sys
from datetime import date

import pandas as pd
import pmagpy.pmag as pmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(OUT))

FJ76, HERVE, MS10 = '10.1139/e76-086', '10.1016/j.epsl.2015.02.011', '10.1016/j.pss.2009.09.018'
LOCATION = 'Mistastin Pluton'
AGE = dict(age=1441, age_low=1419, age_high=1463, age_unit='Ma')  # pole row
BRACKET = dict(age_low=1419, age_high=1463, age_unit='Ma')  # sites and all-sites row

# Fahrig & Jones (1976) Table 1, 25 mT: site, n (samples used), D, I, R, k, alpha95,
# site pole lat (N), lon (E) as printed (reversed sites printed as antipodes), polarity
FJ_PRIMARY = [
    ('36', 6, 89.6, 9.8, 5.821, 28, 12.9, -4.3, 203.6, 'R'),
    ('37', 7, 95.2, 2.3, 6.545, 13, 17.3, 2.0, 201.0, 'R'),
    ('38', 6, 74.5, 15.7, 4.977, 4.9, 33.8, -15.3, 214.5, 'R'),
    ('41', 6, 276.5, 0.1, 5.781, 23, 14.3, 3.7, 201.2, 'N'),
    ('42', 2, 98.0, 3.6, 1.984, None, None, 3.0, 199.0, 'R'),
    ('43', 6, 93.5, 15.6, 5.913, 58, 8.9, -4.6, 199.2, 'R'),
    ('44', 2, 106.1, 1.9, 1.960, None, None, 8.2, 192.4, 'R'),
]
# sites from which the primary component was not recovered: site, n, D, I, R, k, alpha95, reason
FJ_REJECTED = [  # ... reason, dir_nrm_origin
    ('34', 7, 209.7, 83.6, 6.784, 28, 11.6,
     'responded hardly at all to AF cleaning; the steep downward direction is attributed by '
     'the authors to recent weathering', 's'),
    ('35', 6, 74.0, 17.0, 2.935, None, None,
     'sample directions random on Watson (1956) criterion after cleaning in 20 and 25 mT', ''),
    ('39', 8, 355.0, 77.8, 7.368, 11, 17.4,
     'responded hardly at all to AF cleaning; the steep downward direction, close to the '
     'present field, is attributed by the authors to recent weathering', 's'),
    ('40', 7, 276.2, 46.6, 6.428, 10, 19.5,
     'only one sample with a specimen pair angle below 50 deg; rejected by the authors', ''),
]
# approximate coordinates read from Fig. 1 (lat N, lon E)
FJ_COORD = {'36': (55.74, 296.06), '37': (55.95, 296.01), '38': (55.98, 296.11),
            '41': (55.47, 296.41), '42': (55.58, 296.43), '43': (55.65, 296.46),
            '44': (55.73, 296.19), '34': (55.58, 296.01), '35': (55.67, 296.03),
            '39': (55.39, 296.26), '40': (55.33, 296.31)}
FJ_MC = 'SO-SUN:LP-DIR-AF:DE-BLANKET:DE-FM'

# Herve et al. (2015) Table 1, basement sites: site, outcrop, rock type as printed, lat,
# lon (E, as printed), N used, D, I, k, alpha95, quality
HERVE_SITES = [
    ('8', 'Cote Creek', 'basement', 55.9218, -63.3967, 8, 257.2, 9.3, 33, 9.8, 'g'),
    ('13', 'South Shore', 'melt + basement', 55.8322, -63.3590, 10, 187.1, -67.1, 168, 3.7, 'b'),
    ('15', 'South Shore', 'basement', 55.8322, -63.3531, 5, 181.0, -60.7, 78, 8.7, 'b'),
    ('16', 'West Point', 'basement', 55.8915, -63.4047, 6, 262.4, 6.1, 34, 11.7, 'g'),
]
HERVE_MC = 'SO-SM:LP-DIR-T:LP-DIR-AF:DE-BFL:DE-FM'


def vgp(D, I, lat, lon, a95=None):
    plon, plat, dp, dm = pmag.dia_vgp(D, I, a95 or 0, lat, lon)
    return plat, plon % 360, (dp if a95 else None), (dm if a95 else None)


rows = []
for site, n, D, I, R, k, a95, plat, plon, pol in FJ_PRIMARY:
    lat, lon = FJ_COORD[site]
    if pol == 'R':
        plat, plon = -plat, (plon + 180) % 360
    clat, clon, dp, dm = vgp(D, I, lat, lon, a95)
    assert pmag.angle([plon, plat], [clon, clat])[0] < 0.2, site
    note = (' Table 1 prints the site pole as its antipode, ' f'{abs(-plat):.1f} '
            f"{'S' if -plat < 0 else 'N'}, {360 - (plon + 180) % 360:.1f} W.") if pol == 'R' else ''
    rows.append(dict(
        site=site, result_quality='g', dir_nrm_origin='p', method_codes=FJ_MC, citations=FJ76,
        geologic_classes='Intrusive', geologic_types='Pluton', lithologies='Quartz Monzonite',
        lat=lat, lon=lon, dir_dec=D, dir_inc=I, dir_alpha95=a95,
        dir_k=None if k is None else float(k), dir_r=R, dir_n_samples=n,
        vgp_lat=plat, vgp_lon=plon,
        vgp_dp=None if dp is None else round(dp, 1), vgp_dm=None if dm is None else round(dm, 1),
        description=('Quartz monzonite (adamellite), Mistastin pluton; site mean after AF '
                     'cleaning at 25 mT (Fahrig & Jones, 1976, Table 1); '
                     f"{'reversed' if pol == 'R' else 'normal'} polarity. Approximate "
                     'coordinates read from Fig. 1. VGP as tabulated by the authors, in the '
                     'polarity of the site direction.' + note)))
for site, n, D, I, R, k, a95, reason, origin in FJ_REJECTED:
    lat, lon = FJ_COORD[site]
    clat, clon, dp, dm = vgp(D, I, lat, lon, a95)
    rows.append(dict(
        site=site, result_quality='b', dir_nrm_origin=origin, method_codes=FJ_MC, citations=FJ76,
        geologic_classes='Intrusive', geologic_types='Pluton', lithologies='Quartz Monzonite',
        lat=lat, lon=lon, dir_dec=D, dir_inc=I, dir_alpha95=a95,
        dir_k=None if k is None else float(k), dir_r=R, dir_n_samples=n,
        vgp_lat=round(clat, 1), vgp_lon=round(clon, 1),
        vgp_dp=None if dp is None else round(dp, 1), vgp_dm=None if dm is None else round(dm, 1),
        description=('Quartz monzonite (adamellite), Mistastin pluton; site mean after AF '
                     'cleaning at 25 mT (Fahrig & Jones, 1976, Table 1). Primary component not '
                     f'recovered: {reason}. Approximate coordinates read from Fig. 1; VGP '
                     'calculated from the site direction.')))
for site, outcrop, rock, lat, lon, n, D, I, k, a95, q in HERVE_SITES:
    lon = lon % 360
    clat, clon, dp, dm = vgp(D, I, lat, lon, a95)
    if site == '13':
        lith, types = 'Mangerite', 'Pluton:Impact Melt'
        what = ('Mangerite basement with inter-fingering impact melt (Table 1: melt + '
                'basement; Fig. 1f)')
    else:
        lith, types = 'Not Specified', 'Pluton'
        what = ('Basement (target rock: granodiorite, mangerite and anorthosite; site '
                'lithology not given)')
    if q == 'g':
        status = ('Lies more than a few metres below the impact-melt rocks and retains a '
                  'pre-impact (Mesoproterozoic) direction.')
    else:
        status = ('Cored within a metre of the impact-melt contact and thermally '
                  'remagnetized in the ca. 36 Ma impact direction; not used in the pole.')
    rows.append(dict(
        site=site, result_quality=q, dir_nrm_origin='p' if q == 'g' else 's',
        method_codes=HERVE_MC, citations=HERVE,
        geologic_classes='Intrusive', geologic_types=types, lithologies=lith,
        lat=lat, lon=round(lon, 4), dir_dec=D, dir_inc=I, dir_alpha95=a95, dir_k=float(k),
        dir_n_samples=n, vgp_lat=round(clat, 1), vgp_lon=round(clon, 1),
        vgp_dp=round(dp, 1), vgp_dm=round(dm, 1),
        description=(f'{what}, {outcrop}, Mistastin Lake impact structure (Herve et al., '
                     f'2015, Table 1; principal-component fits of stepwise thermal and AF '
                     f'demagnetization). {status} VGP calculated from the site direction.')))

sites = pd.DataFrame(rows)
sites.insert(1, 'location', LOCATION)
sites.insert(2, 'result_type', 'i')
for c, v in BRACKET.items():
    sites[c] = v
sites['dir_tilt_correction'] = 0

good = sites[sites['result_quality'] == 'g']
fj = good[good['citations'] == FJ76]


def unify(df, lat_col, lon_col):
    """Put every VGP in the polarity of the first site (the normal, westerly pole)."""
    out = []
    ref = None
    for la, lo in zip(df[lat_col], df[lon_col]):
        if ref is None:
            ref = [lo, la]
        if pmag.angle(ref, [lo, la])[0] > 90:
            la, lo = -la, (lo + 180) % 360
        out.append([lo, la])
    return out


def pole_of(df):
    blk = unify(df.sort_values('dir_dec', ascending=False), 'vgp_lat', 'vgp_lon')
    return pmag.fisher_mean(blk)


def dir_of(df):
    """Mean direction in the majority (easterly, reversed) polarity."""
    blk = [[d, i] for d, i in zip(df['dir_dec'], df['dir_inc'])]
    ref = [93.5, 7.0]
    blk = [b if pmag.angle(ref, b)[0] < 90 else [(b[0] + 180) % 360, -b[1]] for b in blk]
    return pmag.fisher_mean(blk)


p, d = pole_of(good), dir_of(good)
pfj, dfj = pole_of(fj), dir_of(fj)
# published Fahrig & Jones (1976) means
assert (round(pfj['inc'], 1), round(pfj['dec'], 1), round(pfj['k'], 1),
        round(pfj['alpha95'], 1)) == (-1.0, 201.5, 63.6, 7.6), pfj
for key, val in (('dec', 93.5), ('inc', 7.0), ('k', 48.5), ('alpha95', 8.8)):
    assert abs(dfj[key] - val) < 0.06, (key, dfj)
assert abs(dfj['r'] - 6.876) < 0.002 and abs(pfj['r'] - 6.906) < 0.002

LOC_DESC = (
    "Paleomagnetic pole for the Mistastin Pluton, Labrador, a quartz-monzonite (adamellite) "
    "batholith of the anorthosite-adamellite suite in the Churchill Province about 120 km "
    "north of the Grenville Front. It combines the seven sites of Fahrig & Jones (1976) from "
    "which a primary remanence was isolated by AF cleaning at 25 mT with the two basement "
    "sites of Herve et al. (2015) at Mistastin Lake (sites 8 and 16) that lie more than a few "
    "metres below the impact-melt rocks of the ca. 36 Ma Mistastin Lake impact structure and "
    "retain a pre-impact direction (stepwise thermal and AF demagnetization with "
    "principal-component analysis). The remanence of all nine sites is interpreted as "
    "primary. The pole is the Fisher mean of the site VGPs in geographic coordinates, given "
    "in the "
    "polarity of the normal (westerly) sites; the mean direction is given in the polarity of "
    "the majority (easterly, reversed) sites. The Fahrig & Jones (1976) VGPs are the authors' "
    "tabulated values, and alone they give the published pole of 1.0 S, 201.5 E (A95 7.6). "
    "The two Herve et al. (2015) directions differ from the Fahrig & Jones (1976) mean in a "
    "bootstrap common-mean test and the nine directions do not pass a bootstrap reversal "
    "test; the impact relation of the basement sites is a qualitative argument rather than a "
    "formal baked-contact test, so no field test is recorded. The age is the midpoint of the "
    "2 sigma envelope of four LA-ICP-MS U-Pb zircon Concordia Ages on target-basement phases "
    "of the Mistastin batholith (Marion & Sylvester, 2010; ages table), superseding the "
    "Rb-Sr whole-rock age of 1346 +/- 30 Ma quoted by Fahrig & Jones (1976).")

ALL_DESC = (
    "All sites of the contribution: the eleven Fahrig & Jones (1976) sites on the "
    "quartz-monzonite (adamellite) Mistastin Pluton and four basement sites of Herve et al. "
    "(2015) at the Mistastin Lake impact structure. Six sites are in no pole: the primary "
    "component was not recovered from Fahrig & Jones (1976) sites 34, 35, 39 and 40, and "
    "basement sites 13 and 15, cored within a metre of the impact-melt contact, carry the "
    "ca. 36 Ma impact direction. Age bracket: the 2 sigma envelope of four LA-ICP-MS U-Pb "
    "zircon Concordia Ages on target-basement phases of the batholith (Marion & Sylvester, "
    "2010; ages table).")
all_sites = {
    'location': LOCATION, 'location_type': 'Region', 'sites': ':'.join(sites['site']),
    'method_codes': 'SO-SUN:SO-SM:LP-DIR-AF:LP-DIR-T:DE-BLANKET:DE-BFL:DE-FM',
    'citations': f'{FJ76}:{HERVE}:{MS10}',
    'geologic_classes': 'Intrusive', 'lithologies': 'Quartz Monzonite:Mangerite:Not Specified',
    'lat_s': sites['lat'].min(), 'lat_n': sites['lat'].max(),
    'lon_w': sites['lon'].min(), 'lon_e': sites['lon'].max(), **BRACKET,
    'continent_ocean': 'North America', 'country': 'Canada',
    'state_province': 'Newfoundland and Labrador', 'terranes': 'Laurentia',
    'description': ALL_DESC}

n_rev = int((good['dir_dec'] < 180).sum())
locs = pd.DataFrame([all_sites, {
    'location': LOCATION, 'location_type': 'Region',
    'result_name': 'Mistastin Pluton ca. 1441 Ma pole', 'result_type': 'a',
    'result_quality': 'g', 'sites': ':'.join(good['site']),
    'method_codes': 'SO-SUN:SO-SM:LP-DIR-AF:LP-DIR-T:DE-BLANKET:DE-BFL:DE-FM:DE-VGP',
    'citations': f'{FJ76}:{HERVE}:{MS10}',
    'geologic_classes': 'Intrusive', 'lithologies': 'Quartz Monzonite:Not Specified',
    'lat_s': good['lat'].min(), 'lat_n': good['lat'].max(),
    'lon_w': good['lon'].min(), 'lon_e': good['lon'].max(), **AGE,
    'dir_tilt_correction': 0,
    'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
    'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
    'dir_n_sites': int(d['n']),
    'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
    'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
    'pole_n_sites': int(p['n']), 'pole_reversed_perc': round(100 * n_rev / len(good)),
    'external_database_ids': 'GPMDB[2271]',
    'continent_ocean': 'North America', 'country': 'Canada',
    'state_province': 'Newfoundland and Labrador', 'terranes': 'Laurentia',
    'description': LOC_DESC}])


def age_row(nom, sig, sample, rock, extra=''):
    return {'location': LOCATION, 'age': nom, 'age_sigma': sig, 'age_unit': 'Ma',
            'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
            'timescale_period': 'Calymmian', 'method_codes': 'GM-UPB',
            'timescale_citations': 'Gradstein et al. 2004', 'citations': MS10,
            'description': (f'LA-ICP-MS U-Pb zircon Concordia Age of the {rock} (sample '
                            f'{sample}) of the Mistastin batholith target basement; {nom:g} '
                            f'+/- {2 * sig:g} Ma (2 sigma), Marion & Sylvester (2010).{extra}')}


ages = pd.DataFrame([
    age_row(1451, 6.0, 'W05-45', 'mangerite'),
    age_row(1440, 6.5, 'CM001', 'granodiorite gneiss'),
    age_row(1438.7, 4.45, 'CM032', 'anorthosite'),
    age_row(1429, 5.0, 'CM003', 'granodiorite',
            ' The four target-basement Concordia Ages (1429-1451 Ma) are within 2 sigma of '
            'each other; their 2 sigma envelope (1419-1463 Ma) brackets the adopted pole age '
            'and supersedes the Rb-Sr age quoted by Fahrig & Jones (1976).'),
])


def fmt(df):
    df = df.dropna(axis=1, how='all').copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
        elif df[c].dtype == object:
            df[c] = df[c].map(lambda x: '' if x is None or (isinstance(x, float) and pd.isna(x))
                              else (f'{x:.10g}' if isinstance(x, float) else x))
    return df.fillna('')


def table_text(df, kind):
    return f'tab delimited\t{kind}\n' + fmt(df).to_csv(sep='\t', index=False)


TABLES = (('locations', locs), ('sites', sites), ('ages', ages))
for kind, df in TABLES:
    with open(os.path.join(OUT, f'{kind}.txt'), 'w', encoding='utf-8') as f:
        f.write(table_text(df, kind))
stamp = date.today().strftime('%d.%b.%Y')
upload = os.path.join(OUT, f'FahrigJones1976_Herve2015_Mistastin_{stamp}.txt')
with open(upload, 'w', encoding='utf-8') as f:
    f.write('>>>>>>>>>>\n'.join(table_text(df, kind) for kind, df in TABLES))
print(f'-I- wrote {upload}')
print(f'  pole {p["inc"]:.2f}/{p["dec"]:.2f} A95 {p["alpha95"]:.2f} K {p["k"]:.1f} '
      f'N {int(p["n"])} ({int(good["dir_n_samples"].sum())} samples); dir {d["dec"]:.1f}/'
      f'{d["inc"]:.1f} a95 {d["alpha95"]:.1f} k {d["k"]:.1f}; reversed {n_rev}/{len(good)}')
print(f'  Fahrig & Jones (1976) alone: {pfj["inc"]:.2f}/{pfj["dec"]:.2f} A95 '
      f'{pfj["alpha95"]:.2f}; separation {pmag.angle([p["dec"], p["inc"]], [pfj["dec"], pfj["inc"]])[0]:.1f} deg')

# pole of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B, N)
EXPECT = (-1.4, 205.0, 7.2, 9, 49)
got = (round(p['inc'], 1), round(p['dec'], 1), round(p['alpha95'], 1), int(p['n']),
       int(good['dir_n_samples'].sum()))
assert got == EXPECT, got
print('-I- pole matches the compilation')

sys.path.insert(0, os.path.join(REPO, 'scripts'))
from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(upload, tables=['locations', 'sites', 'ages'], server=True)
