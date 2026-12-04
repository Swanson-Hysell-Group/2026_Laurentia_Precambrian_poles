"""Build the MagIC contribution for the St. Francois Mountains pole of Meert & Stuckey (2002).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Meert, J. G., & Stuckey, W. (2002). Revisiting the paleomagnetism of the 1.476 Ga St. Francois
Mountains igneous province, Missouri. Tectonics 21(2), 1007. doi:10.1029/2000TC001265

Age: du Bray, E. A., et al. (2021). Petrology and geochronology of 1.48 to 1.45 Ga igneous
rocks in the St. Francois Mountains terrane, southeast Missouri. U.S. Geological Survey
Professional Paper 1866. doi:10.3133/pp1866

The pole notebook (``pole_notebooks/1466_Francois.ipynb``) reads the ``sites.txt`` written here.

Sources and checks
------------------
- The site table read here (``Meert2002_StFrancois_sites_source.txt``) carries the site
  directions and site coordinates. Every direction, k, alpha95 and n is checked against
  Table 1 of Meert & Stuckey (2002) (p. 1-5), transcribed from the page image into ``TABLE1``
  below (asserted); n (samples used) is taken from Table 1.
- Bedding: Table 1 gives strike/dip by the left-hand rule; the stored dip directions
  (strike + 90) reproduce every tabulated tilt-corrected direction (asserted). Sites 1-6 carry
  the regional correction (strike 150, dip 10) that the authors applied to the Butler Hill
  caldera; the dike, baked-contact and conglomerate rows are not tilt-corrected in Table 1 and
  carry no bedding.
- Site coordinates are not tabulated in the paper (mean site location 37.5 N, 90.5 W). They
  are read from the site maps of Figure 2 (FIG2A_PIX, FIG2B_PIX): Fig. 2a georeferenced to its
  printed graticule, Fig. 2b (printed ca. 1.3 times larger) fitted to its graticule cross and
  four towns; ten towns on Fig. 2a and four on Fig. 2b fall within 1.5 km (median 0.4 km) of
  their OpenStreetMap positions (asserted). The coordinates of the previous version (20715)
  agree within 1.5 km except 6-CT, stored 7.4 km east of its map position. Site VGPs are
  calculated from the tilt-corrected directions and these coordinates; they agree with the
  Table 1 VGPs within 0.5 deg in latitude and longitude (asserted), except 4-GM d (Table 1:
  61.0 N) and the hemisphere of 4-GM e (Table 1 prints the antipode, 26.4 S 165.4 E) and 15-TS
  (19.0 S).
- The Mean-VGP pole of Table 1 (12.1 S, 219.1 E, k 34, A95 6.0, 18 sites) and the in-situ
  mean (232.8/+48.5, k 7.8) are reproduced. The Mean-TC direction of Table 1 (233.4/+36.9, k 27.0,
  alpha95 6.8) is reproduced to within 0.3 deg (233.7/+37.1, k 27.7) from the tabulated site
  directions.

Structure and interpretation
----------------------------
- One location: a row listing every site (no result), then the pole from the 18 sites of the
  published mean, the Fisher mean of their tilt-corrected site VGPs (``EXPECT`` below). Excluded and stored with result_quality 'b',
  as in the paper: the reversed, poorly grouped site 15-TS; the clasts of the Cambrian
  boulder conglomerate (6-CT; conglomerate test); and the dike and baked-contact components
  of sites 3-SG (b) and 4-GM (d, e), which relate to the ca. 1.33 Ga mafic dikes.
- Geology follows the paper: the BH, KG, SG and SM units are granites; GM is the Grassy
  Mountain ignimbrite (rheoignimbritic flow); FR, RG, TS, BM and LM are rhyolites of the
  caldera sequence, entered as ash-flow tuffs (pyroclastic flows). The 'b' (site 3) and 'd'
  (site 4) components are mafic dikes; 6-CT is the boulder conglomerate.
- Field tests on the location: positive conglomerate test (G+), positive inverse
  baked-contact test (IC+; magnetization older than the ca. 1.33 Ga dikes) and positive fold
  test (F+; significant above 99%, McFadden 1990).
- Field-test caveat: the authors call the baked-contact results 'somewhat ambiguous' (at site
  4 the dike direction differs from its baked contact) and prefer the positive inverse
  interpretation; IC+ is kept with that caveat in the location description.
- Ages: rock-age brackets only on site rows: SFM rocks 1448-1484 Ma, the 1.48-1.45 Ga episode
  of du Bray et al. (2021), including the baked ignimbrite 4-GM e; the mafic dike rows 3-SG b
  and 4-GM d 1280-1330 Ma (the younger 1.33-1.28 Ga pulse); the Middle to Late Cambrian
  conglomerate 6-CT ca. 487-507 Ma. The pole row adds the nominal 1466 Ma; the all-sites row
  spans all of these.
- dir_nrm_origin: p on the SFM host-rock rows and on 3-SG b (dike-emplacement direction);
  s on the baked ignimbrite 4-GM e; blank on the 4-GM dike (direction unlike both host and
  baked zone), on 15-TS (excluded without interpretation) and on the 6-CT clasts.
"""
import os, io
import numpy as np
import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
SRC = os.path.join(HERE, 'Meert2002_StFrancois_sites_source.txt')

data = open(SRC, encoding='utf-8').read()
tables = {}
for b in data.split('>>>>>>>>>>'):
    b = b.strip()
    if not b:
        continue
    lines = b.splitlines()
    kind = lines[0].split('\t')[1].strip()
    tables[kind] = pd.read_csv(io.StringIO('\n'.join(lines[1:])), sep='\t')

sites = tables['sites'].copy()
locs = tables['locations'].copy()

# strip trailing whitespace
for c in ('site', 'dir_comp_name'):
    sites[c] = sites[c].astype(str).str.strip().replace({'nan': np.nan})

# --- site coordinates read from the site maps of Figure 2 (Meert & Stuckey, 2002) ---
# Pixel centres of the site squares and town dots on pages 3 (Fig. 2a) and 4 (Fig. 2b) of
# the article PDF rendered at 400 dpi (pdftoppm -r 400). Fig. 2a is georeferenced to its
# printed graticule: the 90 30' W and 90 15' W crosses on the 37 45' N line and the
# 37 35' N tick (the left map frame is 90 45' W at the same spacing). Fig. 2b carries a
# single graticule cross (90 45' W, 37 30' N) and is printed ca. 1.3 times larger than
# Fig. 2a, so it is fitted (latitude linear in y, longitude linear in x) to that cross and
# four towns. Town positions are from OpenStreetMap; they check both fits (asserted below).
FIG2A_PIX = {'1': (2231, 1116), '2': (2340, 1253), '3': (2538, 1752), '4': (2458, 2030),
             '5': (2380, 2012), '6': (2309, 2000), '7': (1601, 1790), '8': (1308, 1828),
             '9': (1272, 1859), '10': (1224, 1912), '11': (958, 1777), '21': (990, 1928)}
FIG2B_PIX = {'12': (2313, 900), '13': (2448, 1163), '14': (2082, 1310), '15': (1642, 1990),
             '16': (1410, 1779), '17': (1569, 2025), '18': (1039, 1633), '19': (1704, 622)}
FIG2A_TOWNS = {  # pixel (x, y), OpenStreetMap (lat, lon)
    'Farmington': ((2139, 567), (37.7803, -90.4226)), 'Bismarck': ((1018, 678), (37.7692, -90.6248)),
    'Doe Run': ((1702, 820), (37.7428, -90.4976)), 'Belleview': ((392, 1196), (37.6875, -90.7404)),
    'Knob Lick': ((2400, 1284), (37.6753, -90.3673)), 'Graniteville': ((794, 1504), (37.6503, -90.6798)),
    'Pilot Knob': ((908, 1662), (37.6212, -90.6404)), 'Ironton': ((988, 1842), (37.5978, -90.6282)),
    'Roselle': ((1560, 1802), (37.5995, -90.5260)), 'Fredericktown': ((2821, 2030), (37.5598, -90.2940))}
FIG2B_CONTROL = {
    'graticule 90 45 W, 37 30 N': ((2033.9, 1597.1), (37.5, -90.75)),
    'Hogan': ((2376, 1519), (37.5112, -90.6960)), 'Glover': ((2442, 1692), (37.4864, -90.6912)),
    'Chloride': ((2470, 1954), (37.4607, -90.6876)), 'Lesterville': ((1344, 2022), (37.4539, -90.8435))}


def fig2a_latlon(x, y):
    """Fig. 2a pixel -> (lat, lon) from the printed graticule."""
    return (37.75 - (y - 777.6) / 1159.4 * (10 / 60), -90.5 + (x - 1682.6) / 1346.8 * 0.25)


_ctl = np.array([v[0] for v in FIG2B_CONTROL.values()])
_geo = np.array([v[1] for v in FIG2B_CONTROL.values()])
_lat_fit = np.polyfit(_ctl[:, 1], _geo[:, 0], 1)
_lon_fit = np.polyfit(_ctl[:, 0], _geo[:, 1], 1)


def fig2b_latlon(x, y):
    """Fig. 2b pixel -> (lat, lon) from the graticule cross and four towns."""
    return float(np.polyval(_lat_fit, y)), float(np.polyval(_lon_fit, x))


def _km(lat1, lon1, lat2, lon2):
    return float(np.hypot((lat1 - lat2) * 111.2,
                          (lon1 - lon2) * 111.2 * np.cos(np.radians((lat1 + lat2) / 2))))


_res_a = [_km(*fig2a_latlon(*px), *ll) for px, ll in FIG2A_TOWNS.values()]
_res_b = [_km(*fig2b_latlon(*px), *ll) for px, ll in FIG2B_CONTROL.values()]
assert max(_res_a) < 1.5 and np.median(_res_a) < 0.5, _res_a
assert max(_res_b) < 0.5, _res_b
print(f'-I- Fig. 2 georeferencing: towns within {max(_res_a):.2f} km (2a, median '
      f'{np.median(_res_a):.2f}) and {max(_res_b):.2f} km (2b)')

PREVIOUS_COORDS = {}
for i, row in sites.iterrows():
    num = str(row['site']).strip().split('-')[0]
    lat, lon = fig2a_latlon(*FIG2A_PIX[num]) if num in FIG2A_PIX else fig2b_latlon(*FIG2B_PIX[num])
    PREVIOUS_COORDS[num] = (row['lat'], row['lon'])
    sites.loc[i, 'lat'] = round(lat, 4)
    sites.loc[i, 'lon'] = round(lon % 360, 4)
for num, (plat, plon) in PREVIOUS_COORDS.items():
    r = sites[sites['site'].str.split('-').str[0] == num].iloc[0]
    d = _km(r['lat'], r['lon'], plat, plon)
    # the coordinates of the previous version (20715) agree with Fig. 2 within 1.5 km,
    # except 6-CT, stored 7.4 km east of its Fig. 2a position
    assert d < 1.5 or num == '6', (num, d)

# recompute signed VGPs from each tilt-corrected site direction
def signed_vgp(row):
    if row['dir_tilt_correction'] != 100 or pd.isna(row['dir_dec']):
        return pd.Series({'vgp_lat': np.nan, 'vgp_lon': np.nan})
    a95 = row['dir_alpha95'] if not pd.isna(row['dir_alpha95']) else 5.0
    plon, plat, dp, dm = pmag.dia_vgp(row['dir_dec'], row['dir_inc'], a95, row['lat'], row['lon'])
    return pd.Series({'vgp_lat': round(plat, 1), 'vgp_lon': round(plon, 1)})

vgp = sites.apply(signed_vgp, axis=1)
sites['vgp_lat'] = vgp['vgp_lat']
sites['vgp_lon'] = vgp['vgp_lon']

# --- Meert & Stuckey (2002) Table 1, transcribed from the page image ---
# (site, component): (n, N, D in situ, I in situ, D tc, I tc, k, alpha95, VGP lat, VGP lon)
# VGP latitude negative = S; None where Table 1 prints no VGP.
TABLE1 = {
    ('1-BH', None): (7, 8, 229.0, 23.0, 229.6, 13.2, 11, 19, -26.0, 212.1),
    ('2-KG', None): (4, 4, 239.6, 31.0, 239.6, 21.0, 44, 14, -16.2, 207.6),
    ('3-SG', 'b'): (9, 9, 44.0, 50.0, 44.0, 50.0, 28, 9.8, 53.0, 357.0),
    ('3-SG', 'c'): (6, 6, 234.0, 39.0, 234.7, 29.0, 39, 11.0, -16.2, 214.5),
    ('4-GM', 'c'): (7, 7, 263.0, 53.0, 259.0, 43.7, 41, 9.5, 7.2, 206.3),
    ('4-GM', 'd'): (12, 12, 325.0, 59.0, 325.0, 59.0, 19, 10, 61.0, 195.8),
    ('4-GM', 'e'): (8, 8, 76.0, 45.0, 76.0, 45.0, 66, 6.8, -26.4, 165.4),
    ('5-GM', None): (5, 5, 246.8, 63.0, 245.1, 53.1, 26, 15.4, 3.3, 220.4),
    ('6-CT', None): (13, 13, 150.0, 49.0, 150.0, 49.0, 1, 60.0, None, None),
    ('7-SM', None): (4, 6, 231.7, 54.0, 233.2, 44.1, 48, 13.4, -9.5, 222.7),
    ('8-FR', None): (2, 7, 216.0, 68.0, 220.5, 53.2, 999, 4, -9.3, 236.2),
    ('9-GM', None): (7, 7, 151.2, 22.7, 213.7, 36.6, 13, 17.5, -23.9, 234.7),
    ('10-GM', None): (6, 6, 294.0, 78.0, 245.0, 43.7, 116, 7.1, -2.2, 214.5),
    ('11-SM', None): (7, 8, 251.9, 64.0, 223.4, 39.4, 22, 13.1, -17.5, 227.6),
    ('12-RG', None): (6, 6, 236.0, 46.0, 229.7, 26.7, 163, 5.3, -20.4, 217.3),
    ('13-RG', None): (3, 6, 252.1, 48.1, 244.7, 35.5, 111, 11.8, -6.6, 210.3),
    ('14-TS', None): (6, 6, 255.0, 56.0, 252.6, 51.3, 111, 6.4, 7.0, 214.6),
    ('15-TS', None): (4, 6, 44.0, 6.1, 46.5, -32.8, 19.7, 21.2, -19.0, 43.0),
    ('16-TS', None): (6, 6, 240.1, 15.9, 238.0, 40.6, 78.7, 7.6, -8.4, 217.2),
    ('17-BM', None): (7, 7, 184.0, 56.0, 213.8, 41.3, 208, 4.2, -21.1, 236.1),
    ('18-BM', None): (6, 6, 230.0, 11.9, 228.4, 32.5, 151, 5.5, -18.5, 220.4),
    ('19-LM', None): (6, 8, 228.0, 3.8, 226.4, 12.3, 173, 5.1, -28.0, 214.5),
    ('21-SM', None): (8, 8, 270.3, 71.3, 237.2, 39.7, 161, 4.4, -9.4, 217.5),
}
NOT_TILT_CORRECTED = {('3-SG', 'b'), ('4-GM', 'd'), ('4-GM', 'e'), ('6-CT', None)}
VGP_DIFFERS = {('4-GM', 'd'), ('4-GM', 'e'), ('15-TS', None)}   # see module docstring


def _key(row):
    comp = row['dir_comp_name']
    return (str(row['site']).strip(), None if pd.isna(comp) else str(comp).strip())


assert set(sites.apply(_key, axis=1)) == set(TABLE1), 'site rows differ from Table 1'
for i, row in sites.iterrows():
    k = _key(row)
    n, N, dis, iis, dtc, itc, kap, a95, vlat, vlon = TABLE1[k]
    if row['dir_tilt_correction'] == 0:
        assert (row['dir_dec'], row['dir_inc']) == (dis, iis), (k, 'in situ')
    else:
        assert (row['dir_dec'], row['dir_inc']) == (dtc, itc), (k, 'tilt corrected')
        if k in VGP_DIFFERS:
            pass
        else:
            assert abs(row['vgp_lat'] - vlat) <= 0.5 and abs(row['vgp_lon'] - vlon) <= 0.5, (k, 'VGP')
    assert (row['dir_k'], row['dir_alpha95']) == (kap, a95), (k, 'k/a95')
    # n = samples used (Table 1 n of n/N)
    sites.loc[i, 'dir_n_samples'] = n
    # bedding: none on rows that Table 1 does not tilt-correct; elsewhere the stored
    # dip direction must reproduce the tabulated tilt-corrected direction
    if k in NOT_TILT_CORRECTED:
        sites.loc[i, 'bed_dip'] = np.nan
        sites.loc[i, 'bed_dip_direction'] = np.nan
    elif row['dir_tilt_correction'] == 0:
        d, inc = pmag.dotilt(dis, iis, row['bed_dip_direction'], row['bed_dip'])
        assert pmag.angle([d, inc], [dtc, itc])[0] < 0.2, (k, 'bedding')
sites['dir_n_samples'] = sites['dir_n_samples'].astype(int)
for c in ('bed_dip', 'bed_dip_direction'):
    assert (sites[c].dropna() % 1 == 0).all()
    sites[c] = sites[c].astype('Int64')

MEERT = '10.1029/2000TC001265'
DUBRAY = '10.3133/pp1866'  # du Bray et al. (2021) USGS PP 1866 (verified DOI)


def _is_dike(site, comp):
    """ca. 1.33-1.28 Ga dike / baked-contact component rows (excluded from the pole)."""
    site, comp = str(site).strip(), str(comp)
    return (site == '3-SG' and comp == 'b') or (site == '4-GM' and comp in ('d', 'e'))


# --- geology (Meert & Stuckey, 2002, Table 1 footnote and text) ---
# The SFM volcanic units are ash-flow tuffs / ignimbrites, NOT lava flows: the
# Grassy Mountain unit is an ignimbrite emplaced by rheoignimbritic flow (Sides,
# 1976), and the Lake Killarney (site 8) and Taum Sauk / Bell's Mountain units at
# sites 16 and 18 are explicitly called "ash flow tuffs" (Meert & Stuckey, 2002,
# section 4). The 'b' (site 3) and 'd' (site 4) component rows are the ca. 1330 Ma
# mafic dikes, not their granite/ignimbrite host. 6-CT is the Cambrian boulder
# conglomerate (clasts of "both granitic and volcanic material").
GRANITE_UNITS = {'BH', 'KG', 'SG', 'SM'}         # plutonic granites
IGNIMBRITE_UNITS = {'GM'}                          # Grassy Mountain ignimbrite
RHYOLITE_UNITS = {'FR', 'RG', 'TS', 'BM', 'LM'}    # ash-flow tuff rhyolites


def geology_for(site, comp):
    """Return (geologic_classes, geologic_types, lithologies) following the paper."""
    site, comp = str(site).strip(), str(comp).strip()
    unit = site.split('-')[-1]
    if (site == '3-SG' and comp == 'b') or (site == '4-GM' and comp == 'd'):
        return ('Intrusive', 'Volcanic Dike', 'Diabase')   # ca. 1330 Ma mafic dike
    if site == '6-CT':
        return ('Sedimentary', 'Conglomerate', 'Conglomerate')
    if unit in GRANITE_UNITS:
        return ('Intrusive', 'Pluton', 'Granite')
    if unit in IGNIMBRITE_UNITS:                            # incl. 4-GM 'c'/'e' (baked)
        return ('Extrusive', 'Pyroclastic Flow', 'Ignimbrite')
    if unit in RHYOLITE_UNITS:
        return ('Extrusive', 'Pyroclastic Flow', 'Rhyolite')
    raise ValueError(f'unmapped unit for site {site!r}')


_geo = sites.apply(lambda r: pd.Series(
    geology_for(r['site'], r['dir_comp_name']),
    index=['geologic_classes', 'geologic_types', 'lithologies']), axis=1)
sites[['geologic_classes', 'geologic_types', 'lithologies']] = _geo


# --- site descriptions (Meert & Stuckey, 2002, Table 1 footnotes and section 3) ---
m6 = sites['site'].astype(str).str.strip() == '6-CT'
SITE_DESCRIPTIONS = {
    ('3-SG', 'b'): ('Mafic dikes of a small swarm intruding the Slabtown Granite, with their '
                    'baked contacts (component b). Related to the ca. 1.33 Ga mafic dikes; '
                    'with 4-GM e it forms the dike/baked-contact mean of the inverse '
                    'baked-contact test. Not tilt-corrected.'),
    ('3-SG', 'c'): 'Slabtown Granite country rock at the dike site (component c).',
    ('4-GM', 'c'): ('Grassy Mountain ignimbrite country rock away from the 1.2 m wide mafic '
                    'dike at this site (component c).'),
    ('4-GM', 'd'): ('The 1.2 m wide mafic dike (component d). Its NW-and-down direction '
                    'differs from both the host rock and the baked contact; heavily '
                    'fractured and mineralized. Not tilt-corrected.'),
    ('4-GM', 'e'): ('Grassy Mountain ignimbrite baked by the 1.2 m wide mafic dike, sampled '
                    'within one-half dike width of the contact (component e); carries the '
                    'NE-and-down dike-age direction. Not tilt-corrected.'),
    ('6-CT', None): ('Clasts of granitic and volcanic material from the Middle to Late '
                     'Cambrian boulder conglomerate that overlies the province (13 boulders). '
                     'The high-temperature clast directions are randomly distributed, a '
                     'positive conglomerate test. Not tilt-corrected.'),
    ('15-TS', None): ('Approximately reversed direction with a large alpha95; the only reversed '
                      'site, excluded from the mean by Meert & Stuckey (2002).'),
}
UNIT_NAMES = {'BH': 'Butler Hill Granite', 'KG': 'Knoblick Granite', 'SG': 'Slabtown Granite',
              'GM': 'Grassy Mountain ignimbrite', 'CT': 'basal boulder conglomerate',
              'SM': 'Silvermine Granite', 'FR': 'Lake Killarney Rhyolite',
              'RG': 'Royal Gorge rhyolite', 'TS': 'Taum Sauk rhyolite',
              'BM': "Bell's Mountain rhyolite", 'LM': 'Lindsey Mountain rhyolite'}


def _description(row):
    site = str(row['site']).strip()
    num, unit = site.split('-')
    fig = '2a' if num in FIG2A_PIX else '2b'
    text = (f'Site {num} of Meert & Stuckey (2002, Table 1), {UNIT_NAMES[unit]}. Location read '
            f'from the site map of their Figure {fig}.')
    extra = SITE_DESCRIPTIONS.get(_key(row))
    if extra:
        text += ' ' + extra
    if _key(row) == ('4-GM', 'e'):
        text += ' The age given is that of the ignimbrite.'
    if site == '6-CT':
        text += ' The clast remanence predates deposition; the age given is that of the conglomerate.'
    return text


sites['description'] = [_description(r) for _, r in sites.iterrows()]

# --- ages: rock-age brackets only on site rows (the nominal 1466 Ma is on the pole row) ---
# SFM rocks, including the baked ignimbrite 4-GM e: 1448-1484 Ma, the 1.48-1.45 Ga
# episode of du Bray et al. (2021). Mafic dikes (3-SG b, 4-GM d): 1280-1330 Ma, the younger
# 1.33-1.28 Ga pulse. 6-CT: the boulder conglomerate, Middle to Late Cambrian (Meert &
# Stuckey, 2002, section 3.1), entered as ca. 487-507 Ma.
DIKE_ROWS = {('3-SG', 'b'), ('4-GM', 'd')}


def _set_age(row):
    site = str(row['site']).strip()
    if site == '6-CT':
        return pd.Series({'age_low': 487.0, 'age_high': 507.0})
    if _key(row) in DIKE_ROWS:
        return pd.Series({'age_low': 1280.0, 'age_high': 1330.0})
    return pd.Series({'age_low': 1448.0, 'age_high': 1484.0})


sites[['age_low', 'age_high']] = sites.apply(_set_age, axis=1)
sites = sites.drop(columns=['age', 'age_sigma'])

# --- origin of the remanence (dir_nrm_origin) ---
# p: the SFM characteristic remanence of the host rocks (pole rows, 3-SG c, 4-GM c) and the
#    NE-down direction of the site 3 dikes and baked contacts, which the authors attribute
#    to dike emplacement; s: the baked Grassy Mountain ignimbrite 4-GM e, remagnetized by the
#    dike; blank: the 4-GM dike itself (a direction unlike both its host and its baked
#    zone), the approximately reversed site 15-TS, which the authors exclude without an
#    interpretation, and the conglomerate clasts 6-CT, whose remanence predates deposition.
ORIGIN_BLANK = {('4-GM', 'd'), ('15-TS', None), ('6-CT', None)}


def _origin(row):
    k = _key(row)
    if k in ORIGIN_BLANK:
        return np.nan
    if k == ('4-GM', 'e'):
        return 's'
    return 'p'


sites.insert(sites.columns.get_loc('dir_comp_name') + 1, 'dir_nrm_origin',
             sites.apply(_origin, axis=1))

# du Bray DOI on every row whose age derives from it (SFM host + dike/baked-contact
# rows); the Cambrian conglomerate 6-CT (500 +/- 50 Ma) keeps Meert only
def _cite(row):
    if str(row['site']).strip() == '6-CT':
        return MEERT
    return f'{MEERT}:{DUBRAY}'

sites['citations'] = sites.apply(_cite, axis=1)

# flag rows excluded from the pole as result_quality='b' so that
# pole_tools.load_magic_sites drops them and the pole notebook can select the 18
# pole sites with no component-name filtering: the ca. 1330 Ma dike / baked-contact
# components (3-SG b, 4-GM d/e), the Cambrian conglomerate-test clasts (6-CT), and
# the reversed, poorly grouped site 15-TS. The 'c' component of the multi-component
# sites (3-SG, 4-GM) and the single-component sites remain result_quality='g'. The
# excluded rows are retained in the contribution (they support the conglomerate and
# baked-contact field tests).
def _pole_quality(row):
    site = str(row['site']).strip()
    if site in ('6-CT', '15-TS') or _is_dike(site, row['dir_comp_name']):
        return 'b'
    return 'g'

sites['result_quality'] = sites.apply(_pole_quality, axis=1)

# --- location: bounding box, age, citations ---
locs['lat_s'] = round(float(sites['lat'].min()), 3)
locs['lat_n'] = round(float(sites['lat'].max()), 3)
locs['lon_w'] = round(float(sites['lon'].min()), 3)
locs['lon_e'] = round(float(sites['lon'].max()), 3)
pos = locs.columns.get_loc('age_sigma') + 1
locs.insert(pos, 'age_low', 1448.0)
locs.insert(pos + 1, 'age_high', 1484.0)
locs['age'] = 1466.0          # nominal (matches notebook + Nordic export)
locs['age_sigma'] = np.nan
locs['result_name'] = 'St. Francois Mountains Igneous Province ca. 1466 Ma pole'
locs['citations'] = f'{MEERT}:{DUBRAY}'
# geologic classes / lithologies represented by the pole sites (the 18 good sites:
# granite + Grassy Mountain ignimbrite + ash-flow-tuff rhyolites)
_gd = sites[sites['result_quality'] == 'g']
locs['geologic_classes'] = ':'.join(sorted(_gd['geologic_classes'].dropna().unique()))
locs['lithologies'] = ':'.join(sorted(_gd['lithologies'].dropna().unique()))

# --- location pole = Fisher mean of the tilt-corrected VGPs of the 18 pole sites ---
# (the pole notebook reads sites.txt and computes the same value). The `sites` list is
# exactly the 18 contributing sites.
pole_rows = sites[(sites['dir_tilt_correction'] == 100) & (sites['result_quality'] == 'g')]
pm = ipmag.fisher_mean(dec=pole_rows['vgp_lon'].tolist(), inc=pole_rows['vgp_lat'].tolist())
locs = locs.drop(columns=[c for c in ('pole_dp', 'pole_dm') if c in locs.columns])
ppos = locs.columns.get_loc('pole_lon') + 1
locs.insert(ppos, 'pole_alpha95', round(pm['alpha95'], 1))
locs.insert(ppos + 1, 'pole_k', round(pm['k'], 1))
locs['pole_lat'] = round(pm['inc'], 1)
locs['pole_lon'] = round(pm['dec'], 1)
locs['pole_n_sites'] = int(pm['n'])
locs['sites'] = ':'.join(pole_rows['site'].tolist())

locs['description'] = (
    'Pole for the ca. 1.47 Ga St. Francois Mountains igneous province (granites, the Grassy '
    'Mountain ignimbrite and rhyolite ash-flow tuffs of the caldera sequence) from the site '
    'means of Meert & Stuckey (2002). The pole is the Fisher mean of the tilt-corrected VGPs of '
    'the 18 sites of the published mean; Meert & Stuckey (2002) also give a pole from the mean '
    'tilt-corrected direction (13.2 S, 219.0 E, dp 4.7, dm 8.0). Sites 1-6 carry the regional '
    'tilt correction (strike 150, dip 10) that the authors applied to the Butler Hill caldera. '
    'Excluded from the mean, as by the authors, and stored with result_quality b: the reversed, '
    'poorly grouped site 15-TS; the Cambrian boulder-conglomerate clasts (6-CT); and the dike and '
    'baked-contact components of sites 3-SG and 4-GM, which relate to ca. 1.33 Ga mafic dikes. '
    'Site coordinates are not tabulated in the paper; they are read from the site maps of its '
    'Figure 2, georeferenced to the printed graticule and checked against town positions '
    '(within 1.5 km). Site VGPs are calculated from the tilt-corrected directions and these '
    'coordinates and agree with the Table 1 VGPs within 0.6 deg, except 4-GM d (61.0 N in Table '
    '1); for 4-GM e Table 1 prints the antipode (26.4 S, 165.4 E) and for 15-TS a southern '
    'latitude (19.0 S). Positive conglomerate, inverse baked-contact and fold tests (Meert & '
    'Stuckey, 2002); the authors describe the baked-contact results as somewhat ambiguous, '
    'because at site 4 the dike direction differs from that of its baked contact, and prefer '
    'the interpretation that the NE-down dike and baked-contact directions of sites 3 and 4 '
    'date from dike emplacement, a positive inverse baked-contact test for the host rocks. The age '
    'is the 1.48-1.45 Ga magmatic episode dated by du Bray et al. (2021); the province was '
    'earlier dated at 1476 +/- 16 Ma (Van Schmus et al., 1993).'
)

# --- field tests (Meert & Stuckey, 2002): positive conglomerate test (G+, older than Late
#     Cambrian), positive inverse baked-contact test (IC+, older than the ca. 1.33 Ga dikes)
#     and positive fold test (F+; McFadden 1990, above 99%; McElhinny 1964 k2/k1 = 3.46 vs
#     critical 1.78) ---
locs['conglomerate_test'] = 'G+'
locs['contact_test'] = 'IC+'
locs['fold_test'] = 'F+'
locs['fold_test_significance'] = 99
# single-polarity pole (the one reversed site, 15-TS, is excluded from the mean)
locs['pole_reversed_perc'] = 0

# --- geographic / tectonic metadata ---
locs['continent_ocean'] = 'North America'
locs['country'] = 'United States of America'
locs['state_province'] = 'Missouri'
locs['terranes'] = 'Laurentia'
locs['geological_province_sections'] = 'St. Francois Mountains Igneous Province'

# --- location mean direction (tilt-corrected) underlying the pole ---
dm = ipmag.fisher_mean(dec=pole_rows['dir_dec'].tolist(), inc=pole_rows['dir_inc'].tolist())
locs['dir_dec'] = round(dm['dec'], 1)
locs['dir_inc'] = round(dm['inc'], 1)
locs['dir_alpha95'] = round(dm['alpha95'], 1)
locs['dir_k'] = round(dm['k'], 1)
locs['dir_n_sites'] = int(dm['n'])
locs['dir_tilt_correction'] = 100

# --- all-sites row (no result) before the pole row ---
all_row = {c: np.nan for c in locs.columns}
for c in ('location', 'location_type', 'method_codes', 'age_unit', 'continent_ocean', 'country',
          'state_province', 'terranes', 'geological_province_sections'):
    all_row[c] = locs.loc[0, c]
all_row.update({
    'sites': ':'.join(sites['site'].drop_duplicates()),
    'citations': f'{MEERT}:{DUBRAY}',
    'geologic_classes': ':'.join(sorted(sites['geologic_classes'].dropna().unique())),
    'lithologies': ':'.join(sorted(sites['lithologies'].dropna().unique())),
    'lat_s': round(float(sites['lat'].min()), 3), 'lat_n': round(float(sites['lat'].max()), 3),
    'lon_w': round(float(sites['lon'].min()), 3), 'lon_e': round(float(sites['lon'].max()), 3),
    'age_low': float(sites['age_low'].min()), 'age_high': float(sites['age_high'].max()),
    'description': (
        'All sites of the contribution: the site means of Meert & Stuckey (2002, Table 1) in '
        'situ and tilt-corrected. Sites in no pole: the reversed, poorly grouped site 15-TS; '
        'the Cambrian boulder-conglomerate clasts (6-CT); and the dike and baked-contact '
        'components of sites 3-SG and 4-GM. The age bracket spans the St. Francois Mountains '
        'rocks (1448-1484 Ma; du Bray et al., 2021), the ca. 1.33-1.28 Ga mafic dikes and the '
        'Middle to Late Cambrian conglomerate.'),
})
locs = pd.concat([pd.DataFrame([all_row]), locs], ignore_index=True)
for c in ('pole_n_sites', 'dir_n_sites', 'pole_reversed_perc', 'fold_test_significance',
          'dir_tilt_correction'):
    locs[c] = locs[c].astype('Int64')

# --- checks against the compilation and Table 1 ---
# compilation pole: (pole_lat, pole_lon, A95, K, N) and mean direction (dec, inc, a95, k)
EXPECT = {'pole': (-12.1, 219.1, 6.0, 33.7, 18), 'dir': (233.7, 37.1, 6.7, 27.7)}
got = tuple(locs.loc[1, ['pole_lat', 'pole_lon', 'pole_alpha95', 'pole_k', 'pole_n_sites']])
assert got == EXPECT['pole'], got
got = tuple(locs.loc[1, ['dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k']])
assert got == EXPECT['dir'], got
# Table 1 Mean-IS 232.8/+48.5 (k 7.8, alpha95 13.2) from the in-situ site directions
_is = sites[(sites['dir_tilt_correction'] == 0) & (sites['result_quality'] == 'g')]
mi = ipmag.fisher_mean(dec=_is['dir_dec'].tolist(), inc=_is['dir_inc'].tolist())
assert (round(mi['dec'], 1), round(mi['inc'], 1), round(mi['k'], 1), round(mi['alpha95'], 1)) == \
    (232.8, 48.5, 7.8, 13.2)
# Table 1 dike/baked-contact mean 60.8/48.6 (k 27.2; 3-SG b and 4-GM e, 17 samples)
_db = sites[sites.apply(_key, axis=1).isin([('3-SG', 'b'), ('4-GM', 'e')])
            & (sites['dir_tilt_correction'] == 100)]
md = ipmag.fisher_mean(dec=_db['dir_dec'].tolist(), inc=_db['dir_inc'].tolist())
assert (round(md['dec'], 1), round(md['inc'], 1), round(md['k'], 1)) == (60.8, 48.6, 27.2)
assert _db['dir_n_samples'].sum() == 17
# total samples in the 18 pole sites (Table 1)
assert pole_rows['dir_n_samples'].sum() == 103

# No separate ages table: the location and site rows carry the age bracket
# (age_low/age_high) of du Bray et al. (2021).


def write_magic(df, kind, path):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f'tab delimited\t{kind}\n')
    df.to_csv(path, sep='\t', index=False, mode='a', encoding='utf-8')


def write_combined(path):
    with open(path, 'w', encoding='utf-8') as f:
        for kind, df in [('locations', locs), ('sites', sites)]:
            if kind != 'locations':
                f.write('>>>>>>>>>>\n')
            f.write(f'tab delimited\t{kind}\n')
            df.to_csv(f, sep='\t', index=False)


def validate(path):
    import sys
    root = os.path.dirname(os.path.dirname(OUT))
    sys.path.insert(0, os.path.join(root, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    return validate_upload_file(path, tables=['locations', 'sites'], server=True)


from datetime import date
write_magic(sites, 'sites', os.path.join(OUT, 'sites.txt'))
write_magic(locs, 'locations', os.path.join(OUT, 'locations.txt'))
stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(OUT, f'MeertStuckey2002_St_Francois_Mountains_{stamp}.txt')
write_combined(combined)
print(f'-I- wrote sites.txt ({len(sites)} rows), locations.txt ({len(locs)} rows), '
      f'and combined {os.path.basename(combined)}')
if not validate(combined):
    raise SystemExit('MagIC validation failed')
