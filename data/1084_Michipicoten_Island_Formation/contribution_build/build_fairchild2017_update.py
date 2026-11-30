"""Build the MagIC contribution of Fairchild et al. (2017): Michipicoten Island Formation and
Schroeder-Lutsen basalts.

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Fairchild, L. M., Swanson-Hysell, N. L., Ramezani, J., Sprain, C. J., & Bowring, S. A. (2017).
The end of Midcontinent Rift magmatism and the paleogeography of Laurentia. Lithosphere 9,
117-133. doi:10.1130/L580.1

Site means of other studies used by the poles: Palmer, H. C., & Davis, D. W. (1987).
Precambrian Research 37, 157-171. doi:10.1016/0301-9268(87)90077-5 (Michipicoten Island
Formation); Tauxe, L., & Kodama, K. P. (2009). Physics of the Earth and Planetary Interiors
177, 31-45. doi:10.1016/j.pepi.2009.07.006 (Schroeder-Lutsen basalts).

The contribution is a new version of MagIC contribution 19680 (Fairchild et al., 2017) and
carries both poles of the study: the Michipicoten Island Formation ca. 1084 Ma pole (pole
folder 1084_Michipicoten_Island_Formation) and the Schroeder-Lutsen basalts ca. 1090 Ma pole
(pole folder 1090_Schroeder_Lutsen_Basalts).

Sources and checks
------------------
- previous_MagIC/magic_contribution_19680.txt: contribution 19680 as published (version 3,
  2023-02-24). Its samples and measurements tables are copied through byte-identically
  (asserted below); its specimens table is copied with the fits excluded from the published
  site means flagged (see below); its sites, locations and ages tables are rebuilt here.
  The contribution table is omitted (MagIC assigns id and version on upload).
- Fairchild et al. (2017) Table 2 (Schroeder-Lutsen site means, magnetite and hematite fits)
  and Table 3 (Michipicoten Island site means), transcribed from the PDF text layer and
  checked against page images:
  ../../1090_Schroeder_Lutsen_Basalts/contribution_build/Fairchild2017_Table2_transcribed.csv
  and Fairchild2017_Table3_transcribed.csv. Every tabulated VGP follows from the
  tilt-corrected direction and site coordinates to 0.1 deg, and alpha95 is consistent with k
  and n. Two tabulated dp/dm pairs differ by 0.2-0.3 deg from a recalculation (SLB07 mag
  6.8/9.4 vs 7.0/9.7; SS12 6.2/12.3 vs 6.3/12.5); the published values are kept. The Fisher
  Q-Q means of the Data Repository (40 Two Island River VGPs; 21 South Shore Member
  directions) are reproduced exactly from the tables, so the tables hold the values from
  which the published poles were computed. Table 1 gives the U-Pb dates.
- Palmer & Davis (1987) Table I (scanned; read from a page image):
  Palmer1987_TableI_transcribed.csv. k and alpha95 follow from N and R, and the tabulated
  strike/dip rotates every in-situ direction onto the tilt-corrected one within 1.1 deg.
  N is the number of specimens. Site coordinates are the estimates of MagIC contribution
  13470 (Palmer & Davis, 1987), which Fairchild et al. (2017) used; the paper shows the sites
  on a map only.
- Tauxe & Kodama (2009) Tables 3 (magnetite) and 4 (hematite), sites NS006-NS015:
  ../../1090_Schroeder_Lutsen_Basalts/contribution_build/TauxeKodama2009_Tables3-4_SLB_sites_transcribed.csv
  (born-digital, checked against page images); every tabulated VGP follows from the
  tilt-corrected direction and site coordinates. The tables give one k per site and count
  specimen lines (L) and great circles (GC; none at these sites).

Structure and interpretation
----------------------------
- Two locations, 'Michipicoten Island' (name as in 19680) and 'Schroeder-Lutsen basalts',
  each with a row listing all of its sites (with the sites and components not in the pole
  named in its description) followed by its pole row. The pole rows carry the GPMDB result
  numbers (9916 and 9915). The latter is named 'Two Island River' in 19680; it is renamed
  because its pole also uses the Tauxe & Kodama (2009) flows, which lie up to 30 km along the
  shore from the Two Island River section (SLB_LOCATION_NAME sets the name).
- Characteristic-component site rows of this study (19680 component names 'HT' at
  Michipicoten Island, 'mag' and 'hem' at Two Island River) carry the published Table 2/3
  values: direction, k, alpha95 and n, and the tabulated tilt-corrected VGP, dp and dm. At
  nine sites the 19680 site mean included one specimen that the published mean excludes
  (SS15-2a, SLB08.5a, SLB10.9a, SLB15.7a, SLB23.2a, SLB27.1a, SLB28.7a, SLB31.1a (magnetite
  fit only), SLB32.5a); removing it from the archived specimen fits reproduces the
  published mean (within 0.05 deg, same n and k), and it is removed from that site's sample
  and specimen lists. In the specimens table these fits (characteristic components only:
  HT for SS15-2a, magnetite and hematite for the Two Island River specimens, magnetite only
  for SLB31.1a) are flagged 'b' with a description. At CM1, SS5, SS10, SS12, SLB07 (mag), SLB27 (hem) and SLB37
  the archived specimen fits give a mean slightly different from the published one with
  the same specimens; those rows say so in their description.
- Tables 2-3 give k and alpha95 once (tilt-corrected). In-situ rows carry the tabulated
  in-situ direction, k and alpha95 of the archived in-situ specimen fits of the published
  specimen set (bedding varies between samples at some sites, e.g. SLB10), and a VGP
  calculated from the direction.
- Michipicoten Island Formation pole: the 21 South Shore Member basalt flows of this study
  and two cooling-unit means of Palmer & Davis (1987) site means, the Quebec Harbour Member
  andesite (sites 2 and 4) and the Davieaux Island Member rhyolite (sites 15 and 17), as in
  Fairchild et al. (2017, Data Repository section 4). The cooling-unit means are 'a' rows
  citing Palmer & Davis (1987), with the specimen count in dir_n_specimens. The Davieaux
  Island mean is calculated from Table I (sites 15 and 17: 287.4/19.5, k 14.7, 7 specimens);
  the Data Repository lists 287.1/19.1, k 133, n 9 for this combination. The pole is the same
  at 0.1 deg with either value. The Cuesta Member andesite sites (CM1, CM2), below the dated
  West Sand Bay Member tuff, are kept in the location but are not in the pole.
- Schroeder-Lutsen basalts pole: the 40 Two Island River flows (magnetite fits) and the ten
  Tauxe & Kodama (2009) flows. Site ns006 has a magnetite and a hematite site mean (Tables 3
  and 4); both are entered, and the pole uses the magnetite mean, with which the Data
  Repository statistics (k 55.6 for the ten flows; k 46.5 for the pole) are reproduced. The
  other nine Tauxe & Kodama sites have hematite means only.
- The low- and intermediate-temperature (LT, MT) overprint fits of 19680 are kept as site
  rows, with descriptions; single-specimen fits have no confidence limits, so their
  vgp_dp/vgp_dm are blank. Both poles are single (normal) polarity; dir_polarity is 'n' on
  the characteristic-component rows and blank on the overprint rows.
- Origin (dir_nrm_origin): 'p' for the characteristic components (South Shore Member,
  interpreted by Fairchild et al. (2017) as a primary remanence; the Cuesta Member sites,
  tabulated with them; the Schroeder-Lutsen magnetite and hematite/maghemite components, a
  chemically modified thermal remanence with indistinguishable directions; the Palmer and
  Davis and Tauxe and Kodama site means used in the poles); 's' for the LT present local
  field viscous overprint; empty for the single-specimen MT fit at SS19. Specimens were oriented with a sun compass where possible
  and otherwise with a magnetic compass (Fairchild et al., 2017), so SO-SUN and SO-MAG are
  added to the 19680 site method codes.
- Ages are rock ages given as brackets without a nominal age, except for dated units:
  Michipicoten Island Formation pole sites and pole 1083.52-1084.35 (Davieaux Island Member
  rhyolite and West Sand Bay Member tuff dates), with the Davieaux Island Member rhyolite row
  at its own date (1083.52 +/- 0.23 Ma, 2 sigma); Schroeder-Lutsen basalts 1083.52-1091.61
  (the maximum is the Beaver Bay Complex aplite date and the minimum the youngest dated
  Midcontinent Rift volcanism); Cuesta Member rows keep the 19680 bracket 1084.35-1086.5;
  the LT overprint rows 0-0.773 Ma (Brunhes Chron), with the rock age in their description.
  The compilation's nominal ages (1084 and 1090 Ma) are in the pole notebooks. The ages table holds the measured U-Pb dates
  (Fairchild et al., 2017, Table 1, and the Palmer & Davis, 1987, porphyry date) and replaces
  the per-site interpreted age brackets of 19680. Uncertainties are 2 sigma; age_sigma is
  1 sigma.

Method codes: Fairchild et al. (2017) rows keep the 19680 codes plus SO-SUN:SO-MAG. Palmer &
Davis (1987): AF and thermal demagnetization, principal component analysis ->
LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM. Tauxe & Kodama (2009): AF and thermal demagnetization,
principal component analysis, magnetic compass with sun compass where available ->
SO-MAG:SO-SUN:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM.

Outputs: ../Fairchild2017_Michipicoten_Schroeder-Lutsen_<DD.Mon.YYYY>.txt (the combined upload:
locations, sites, samples, specimens, measurements, ages); ../sites.txt, ../locations.txt,
../ages.txt (rows of the Michipicoten Island Formation pole, identical to those of the
combined file); and ../../1090_Schroeder_Lutsen_Basalts/{sites,locations,ages}.txt (the same
for the Schroeder-Lutsen basalts pole). The per-pole sites tables hold only the rows that
enter each pole, in both coordinate systems.
"""
import io
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
MIF_DIR = os.path.dirname(HERE)
DATA = os.path.dirname(MIF_DIR)
SLB_DIR = os.path.join(DATA, '1090_Schroeder_Lutsen_Basalts')
SLB_BUILD = os.path.join(SLB_DIR, 'contribution_build')
ROOT = os.path.dirname(DATA)
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

SEP = '>>>>>>>>>>\n'
CIT_F = '10.1130/L580.1'
CIT_P = '10.1016/0301-9268(87)90077-5'
CIT_TK = '10.1016/j.pepi.2009.07.006'

MIF_LOC = 'Michipicoten Island'            # 19680 name, kept
SLB_LOC_19680 = 'Two Island River'         # 19680 name
SLB_LOCATION_NAME = 'Schroeder-Lutsen basalts'

# age brackets (Ma); no nominal age is entered for a bracket (the compilation's nominal ages,
# 1084 and 1090 Ma, are in the pole notebooks)
MIF_AGE = (1083.52, 1084.35)    # Davieaux Island rhyolite and West Sand Bay tuff dates
SLB_AGE = (1083.52, 1091.61)    # youngest Midcontinent Rift volcanism; Beaver Bay aplite
CUESTA_AGE = (1084.35, 1086.5)  # below the West Sand Bay tuff, above the 1086.5 Ma porphyry
DAVIEAUX_DATE = (1083.52, 0.23)  # Davieaux Island rhyolite, 2 sigma (Fairchild et al., 2017)
BRUNHES = ('0', '0.773')        # present-field overprint: base of the Brunhes Chron (C1n)
GPMDB = {'MIF': 'GPMDB[9916]', 'SLB': 'GPMDB[9915]'}

# specimens the authors rejected but which 19680 keeps in the site mean
OUTLIERS = {'SS15': 'SS15-2a', 'SLB08': 'SLB08.5a', 'SLB10': 'SLB10.9a',
            'SLB15': 'SLB15.7a', 'SLB23': 'SLB23.2a', 'SLB27': 'SLB27.1a',
            'SLB28': 'SLB28.7a', 'SLB31': 'SLB31.1a', 'SLB32': 'SLB32.5a'}

MC_F_EXTRA = 'SO-SUN:SO-MAG'
MC_P = 'LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM'
MC_TK = 'SO-MAG:SO-SUN:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM'


# ---------------------------------------------------------------- helpers ---
def split_blocks(path):
    """Return {table_name: raw_text_block} of a combined MagIC file."""
    raw = open(path, encoding='utf-8').read()
    blocks = {}
    for chunk in raw.split(SEP):
        name = chunk.split('\n', 1)[0].split('\t')[1].strip()
        blocks[name] = chunk
    return blocks


def read_block(block):
    return pd.read_csv(io.StringIO(block), sep='\t', header=1, dtype=str).fillna('')


def fmt(x, nd=1):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return ''
    return f'{round(float(x), nd):.{nd}f}'


def fmt_k(k):
    k = float(k)
    return f'{k:.0f}' if k >= 100 or k == int(k) else f'{k:.1f}'


def alpha95_from_k(k, n):
    """Fisher alpha95 from precision k and number of directions n."""
    R = n - (n - 1) / k
    return float(np.degrees(np.arccos(1 - (n - R) / R * (20 ** (1 / (n - 1)) - 1))))


def vgp(dec, inc, a95, lat, lon):
    plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
    return plat, plon % 360, dp, dm


def drop_from_list(value, specimen):
    sample = specimen[:-1]
    return ':'.join(p for p in value.split(':') if p not in (sample, specimen))


# ------------------------------------------------------------- read inputs --
blocks = split_blocks(os.path.join(HERE, 'previous_MagIC', 'magic_contribution_19680.txt'))
s19 = read_block(blocks['sites'])
l19 = read_block(blocks['locations'])
assert len(s19) == 240 and len(l19) == 2

t3 = pd.read_csv(os.path.join(HERE, 'Fairchild2017_Table3_transcribed.csv')).set_index('site')
t2 = pd.read_csv(os.path.join(SLB_BUILD, 'Fairchild2017_Table2_transcribed.csv'))
t2['comp'] = t2['fit'].str.lower()
t2 = t2.set_index(['site', 'comp'])
pal = pd.read_csv(os.path.join(HERE, 'Palmer1987_TableI_transcribed.csv'), dtype={'site': str}).set_index('site')
tk = pd.read_csv(os.path.join(SLB_BUILD, 'TauxeKodama2009_Tables3-4_SLB_sites_transcribed.csv'))

# ------------------------------------------------ Fairchild site rows (19680)
sites = s19.copy()
sites['citations'] = CIT_F
sites.loc[sites['location'] == SLB_LOC_19680, 'location'] = SLB_LOCATION_NAME
for c in ['age', 'dir_n_specimens']:
    if c not in sites.columns:
        sites[c] = ''

# specimen fits used by the published means (for the 'differs slightly' flag)
sp19 = read_block(blocks['specimens'])
sp19['site'] = sp19['specimen'].str.extract(r'^([A-Z]+\d+)')[0]

desc_ss = ('Tholeiitic basalt lava flow of the South Shore Member, Michipicoten Island '
           'Formation, stratigraphically between the U-Pb dated West Sand Bay Member tuff '
           'and Davieaux Island Member rhyolite. Site mean of the characteristic component '
           'interpreted as held by (titano)magnetite (Fairchild et al., 2017, Table 3), '
           'isolated by liquid-nitrogen low-temperature demagnetization followed by '
           'stepwise thermal demagnetization and principal component analysis.')
desc_cm = ('Glassy glomerophyric andesite flow of the Cuesta Member, Michipicoten Island '
           'Formation, stratigraphically below the U-Pb dated West Sand Bay Member tuff. '
           'Site mean of the characteristic component interpreted as held by '
           '(titano)magnetite (Fairchild et al., 2017, Table 3), isolated by liquid-nitrogen '
           'low-temperature demagnetization followed by stepwise thermal demagnetization '
           'and principal component analysis.')
desc_slb = {
    'mag': ('Subophitic to ophitic olivine-tholeiite basalt lava flow of the Schroeder-Lutsen '
            'basalts, Two Island River section near Schroeder, Minnesota. Site mean of the '
            'component unblocking up to ca. 580 C, interpreted as held by (titano)magnetite '
            '(Fairchild et al., 2017, Table 2), isolated by liquid-nitrogen low-temperature '
            'demagnetization followed by stepwise thermal demagnetization and principal '
            'component analysis.'),
    'hem': ('Subophitic to ophitic olivine-tholeiite basalt lava flow of the Schroeder-Lutsen '
            'basalts, Two Island River section near Schroeder, Minnesota. Site mean of the '
            'component unblocking above ca. 580 C, interpreted as held by hematite or '
            'maghemite (Fairchild et al., 2017, Table 2); directions are indistinguishable '
            'from the magnetite component.'),
}
desc_lt = ('Low-temperature component removed by liquid-nitrogen cycling and thermal '
           'demagnetization up to ca. 200 C, interpreted by the authors as a present local '
           'field viscous overprint; not tabulated in the publication.')
desc_mt = ('Intermediate-temperature component fit to a single specimen; not tabulated in '
           'the publication.')

n_set = 0
flagged = set()          # (specimen, component) fits excluded from the published site means
for c in ('dir_nrm_origin', 'age_sigma'):
    sites[c] = ''
for i, r in sites.iterrows():
    site, comp, tilt = r['site'], r['dir_comp_name'], int(r['dir_tilt_correction'])
    if comp in ('LT', 'MT'):
        sites.at[i, 'description'] = desc_lt if comp == 'LT' else desc_mt
        if r['dir_alpha95'] == '':
            # single-specimen fits have no confidence limits, so no dp/dm
            sites.at[i, 'vgp_dp'] = ''
            sites.at[i, 'vgp_dm'] = ''
        continue
    if comp == 'HT':
        tab = t3.loc[site]
        desc = desc_ss if site.startswith('SS') else desc_cm
    else:
        tab = t2.loc[(site, comp)]
        desc = desc_slb[comp]
    dec = tab['dec_tc'] if tilt == 100 else tab['dec_is']
    inc = tab['inc_tc'] if tilt == 100 else tab['inc_is']
    n, k, a95 = int(tab['n']), float(tab['k']), float(tab['a95'])
    lat, lon = float(r['lat']), float(r['lon'])
    # coordinates of 19680 agree with the table (4 dp) to < 0.00015 deg
    assert abs(lat - tab['lat']) < 2e-4 and abs(lon - (360 - tab['lon_W'])) < 2e-4, site
    if site in OUTLIERS:
        out = OUTLIERS[site]
        for col in ('samples', 'specimens'):
            if out in r['specimens'].split(':'):
                sites.at[i, col] = drop_from_list(r[col], out)
        desc += (f' Specimen {out}, which the authors excluded from the published site '
                 'mean, is omitted.')
    used = sites.at[i, 'specimens'].split(':')
    q = sp19[(sp19['specimen'].isin(used)) & (sp19['dir_comp'] == comp)
             & (sp19['dir_tilt_correction'] == str(tilt))]
    assert len(q) == n, (site, comp, tilt, len(q), n)
    m = pmag.fisher_mean(q[['dir_dec', 'dir_inc']].astype(float).values.tolist())
    ang = pmag.angle([m['dec'], m['inc']], [dec, inc])[0]
    if tilt == 0:
        # Tables 2-3 give k and alpha95 once (tilt-corrected columns); bedding varies
        # between samples at some sites (e.g. SLB10), so the in-situ k/alpha95 are
        # taken from the archived in-situ specimen fits of the published specimen set.
        k, a95 = float(m['k']), float(m['alpha95'])
        desc += (' In-situ direction as tabulated; k and alpha95 are from the archived '
                 'in-situ specimen fits (not tabulated).')
    if ang > 0.15 or (tilt == 100 and abs(m['k'] - k) > max(1.0, 0.02 * k)):
        desc += (' The archived specimen interpretations give a site mean differing slightly '
                 f'from the published one ({m["dec"]:.1f}/{m["inc"]:.1f}, k {m["k"]:.0f}).')
    if tilt == 100:
        plat, plon, dp, dm = tab['vgp_lat'], tab['vgp_lon'], tab['dp'], tab['dm']
    else:
        plat, plon, dp, dm = vgp(dec, inc, a95, lat, lon)
    upd = {'dir_dec': fmt(dec), 'dir_inc': fmt(inc), 'dir_k': fmt_k(k), 'dir_alpha95': fmt(a95),
           'dir_r': fmt(n - (n - 1) / k, 4), 'dir_n_samples': str(n), 'dir_n_specimens': str(n),
           'dir_n_specimens_lines': str(n), 'dir_n_specimens_planes': '0',
           'dir_polarity': 'n',
           'vgp_lat': fmt(plat), 'vgp_lon': fmt(plon), 'vgp_dp': fmt(dp), 'vgp_dm': fmt(dm),
           'method_codes': r['method_codes'] + ':' + MC_F_EXTRA,
           'description': desc}
    upd['dir_nrm_origin'] = 'p'
    if site.startswith('SS'):
        upd.update(age='', age_low=fmt(MIF_AGE[0], 2), age_high=fmt(MIF_AGE[1], 2))
    elif site.startswith('SLB'):
        upd.update(age='', age_low=fmt(SLB_AGE[0], 2), age_high=fmt(SLB_AGE[1], 2))
    if site in OUTLIERS and OUTLIERS[site] in r['specimens'].split(':'):
        flagged.add((OUTLIERS[site], comp))
    for c, v in upd.items():
        sites.at[i, c] = v
    n_set += 1
assert n_set == 23 * 2 + 40 * 4
# LT/MT rows keep the 19680 method codes. LT: present-field overprint ('s'), dated to the
# Brunhes Chron, with the rock age in the description; MT (one specimen, not interpreted):
# rock age, no origin. Polarity is left blank on both.
ROCK_AGE_TEXT = {
    'SS': (f'{MIF_AGE[0]:.2f}-{MIF_AGE[1]:.2f} Ma (between the U-Pb dated Davieaux Island Member '
           'rhyolite and West Sand Bay Member tuff; Fairchild et al., 2017)'),
    'CM': (f'{CUESTA_AGE[0]:.2f}-{CUESTA_AGE[1]:.1f} Ma (below the U-Pb dated West Sand Bay Member '
           'tuff; Fairchild et al., 2017; Palmer and Davis, 1987)'),
    'SLB': (f'{SLB_AGE[0]:.2f}-{SLB_AGE[1]:.2f} Ma (younger than the Beaver Bay Complex aplite '
            'date, older than the youngest dated Midcontinent Rift volcanism; Fairchild et al., 2017)'),
}
for i, r in sites.iterrows():
    unit = 'SLB' if r['site'].startswith('SLB') else r['site'][:2]
    if r['dir_comp_name'] == 'LT':
        sites.at[i, 'dir_nrm_origin'] = 's'
        sites.at[i, 'dir_polarity'] = ''
        sites.at[i, 'age'], sites.at[i, 'age_low'], sites.at[i, 'age_high'] = '', *BRUNHES
        sites.at[i, 'description'] += (' The age is that of the Brunhes Chron (base 0.773 Ma, '
                                       'International Chronostratigraphic Chart). Rock age: '
                                       f'{ROCK_AGE_TEXT[unit]}.')
    elif r['dir_comp_name'] == 'MT':
        sites.at[i, 'dir_nrm_origin'] = ''
        sites.at[i, 'dir_polarity'] = ''
        lo, hi = (MIF_AGE if unit == 'SS' else CUESTA_AGE)
        sites.at[i, 'age'], sites.at[i, 'age_low'], sites.at[i, 'age_high'] = '', fmt(lo, 2), fmt(hi, 2)
    elif unit == 'CM':
        sites.at[i, 'age'] = ''

# ------------------------------------ Palmer & Davis (1987) cooling units ---
PALMER_UNITS = [
    # name, Palmer sites, coordinates (assigned to the first site), lithology, text
    ('P_QuebecHarbour', ['2', '4'], (47.71, 274.06), 'Andesite',
     'Quebec Harbour Member andesite, Michipicoten Island Formation, stratigraphically between '
     'the U-Pb dated West Sand Bay Member tuff and Davieaux Island Member rhyolite. '
     'Cooling-unit mean of the tilt-corrected site means of Palmer and Davis (1987, Table I) '
     'sites 2 and 4, which Fairchild et al. (2017), following the mapping of Annells (1974), '
     'treat as one cooling unit; the statistics are those of the two site means, and the '
     'specimen count is the sum for the two sites.'),
    ('P_Davieaux', ['15', '17'], (47.70, 274.21), 'Rhyolite',
     'Davieaux Island Member rhyolite, the uppermost flow of the Michipicoten Island '
     'Formation, a single thick flow that is U-Pb dated by Fairchild et al. (2017). '
     'Cooling-unit mean of the tilt-corrected site means of Palmer and Davis (1987, Table I) '
     'sites 15 and 17; the statistics are those of the two site means, and the specimen count '
     'is the sum for the two sites. The two site means differ by ca. 29 degrees; site 15 has '
     'low precision and a structural attitude estimated from regional attitudes (quality C), '
     'and Palmer and Davis (1987) note that the remanence of the rhyolite is less stable than '
     'that of the other extrusive units, with some characteristic directions accepted at MAD '
     'up to 10 degrees.'),
]
p_rows = []
for name, psites, (lat, lon), lith, text in PALMER_UNITS:
    dirs = [[float(pal.loc[s, 'dec_tc']), float(pal.loc[s, 'inc_tc'])] for s in psites]
    m = pmag.fisher_mean(dirs)
    nspec = int(sum(pal.loc[s, 'N_specimens'] for s in psites))
    plat, plon, dp, dm = vgp(m['dec'], m['inc'], m['alpha95'], lat, lon)
    consts = '; '.join(
        f"site {s}: {pal.loc[s, 'dec_tc']:.0f}/{pal.loc[s, 'inc_tc']:.0f}, N {pal.loc[s, 'N_specimens']} "
        f"specimens, k {pal.loc[s, 'k']:.0f}, alpha95 {pal.loc[s, 'a95']}" for s in psites)
    p_rows.append({
        'site': name, 'location': MIF_LOC, 'result_type': 'a', 'result_quality': 'g',
        'method_codes': MC_P, 'citations': CIT_P,
        'geologic_classes': 'Extrusive', 'geologic_types': 'Lava Flow', 'lithologies': lith,
        'lat': fmt(lat, 2), 'lon': fmt(lon, 2),
        **({'age': f'{DAVIEAUX_DATE[0]:.2f}', 'age_sigma': f'{DAVIEAUX_DATE[1] / 2:g}'}
           if name == 'P_Davieaux' else
           {'age_low': fmt(MIF_AGE[0], 2), 'age_high': fmt(MIF_AGE[1], 2)}),
        'age_unit': 'Ma', 'dir_tilt_correction': '100', 'dir_nrm_origin': 'p',
        'dir_dec': fmt(m['dec']), 'dir_inc': fmt(m['inc']), 'dir_alpha95': fmt(m['alpha95']),
        'dir_r': fmt(m['r'], 4), 'dir_k': fmt_k(m['k']), 'dir_n_specimens': str(nspec),
        'dir_comp_name': 'characteristic', 'dir_polarity': 'n',
        'vgp_lat': fmt(plat), 'vgp_lon': fmt(plon), 'vgp_dp': fmt(dp), 'vgp_dm': fmt(dm),
        'description': (text + f' Constituent site means ({consts}). Alternating-field and '
                        'thermal demagnetization with principal component analysis (Palmer and '
                        'Davis, 1987). Palmer and Davis (1987) show site locations only on a map; '
                        f'the coordinates are those estimated for site {psites[0]} and are '
                        'approximate.'),
    })

# ------------------------------------------- Tauxe & Kodama (2009) sites ---
tk_rows = []
TK_POLE_ROW = {'NS006': '3-magnetite'}          # all others are hematite-only
for _, r in tk.iterrows():
    comp = 'mag' if r['table'].startswith('3') else 'hem'
    n = int(r['n_lines'] + r['n_gc'])
    k = float(r['k'])
    a95 = alpha95_from_k(k, n)
    lat, lon = float(r['lat']), float(r['lon']) + 360
    site = r['site'].lower()
    note = ''
    if r['site'] == 'NS006':
        note = (' This site has both a magnetite and a hematite site mean (Tauxe and Kodama, '
                '2009, Tables 3 and 4), which differ by 0.5 degrees.')
    if r['site'] == 'NS008':
        note = (' Fairchild et al. (2017) treat the ten Schroeder-Lutsen sites of Tauxe and '
                'Kodama (2009) as individual lava flows; the MagIC contribution of Tauxe and '
                'Kodama assigns this site to the Leveaux porphyritic diorite map unit.')
    table_txt = 'Table 3, magnetite remanence' if comp == 'mag' else 'Table 4, hematite remanence'
    for tilt in (0, 100):
        dec = r['dec_tc'] if tilt == 100 else r['dec_is']
        inc = r['inc_tc'] if tilt == 100 else r['inc_is']
        plat, plon, dp, dm = vgp(dec, inc, a95, lat, lon)
        if tilt == 100:
            assert abs(plat - r['vgp_lat']) < 0.06 and abs(plon - r['vgp_lon']) < 0.06, site
            plat, plon = r['vgp_lat'], r['vgp_lon']
        tk_rows.append({
            'site': site, 'location': SLB_LOCATION_NAME, 'result_type': 'i', 'result_quality': 'g',
            'method_codes': MC_TK, 'citations': CIT_TK,
            'geologic_classes': 'Extrusive', 'geologic_types': 'Lava Flow', 'lithologies': 'Basalt',
            'lat': f'{lat:.5f}', 'lon': f'{lon:.5f}',
            'age_low': fmt(SLB_AGE[0], 2), 'age_high': fmt(SLB_AGE[1], 2),
            'age_unit': 'Ma', 'dir_tilt_correction': str(tilt), 'dir_nrm_origin': 'p',
            'dir_dec': fmt(dec), 'dir_inc': fmt(inc), 'dir_alpha95': fmt(a95),
            'dir_r': fmt(n - (n - 1) / k, 4), 'dir_k': fmt(k),
            'dir_n_samples': str(n), 'dir_n_specimens': str(n),
            'dir_n_specimens_lines': str(int(r['n_lines'])),
            'dir_n_specimens_planes': str(int(r['n_gc'])),
            'dir_comp_name': comp, 'dir_polarity': 'n',
            'vgp_lat': fmt(plat), 'vgp_lon': fmt(plon), 'vgp_dp': fmt(dp), 'vgp_dm': fmt(dm),
            'description': (
                'Basalt lava flow of the Schroeder-Lutsen sequence, north shore of Lake Superior, '
                f'Minnesota (Tauxe and Kodama, 2009, {table_txt}). Alternating-field and thermal '
                'demagnetization with principal component analysis. The tabulated k (a single '
                'value per site) is used for both coordinate systems and alpha95 is computed from '
                'it and the number of specimen directions.' + note),
        })

sites = pd.concat([sites, pd.DataFrame(p_rows), pd.DataFrame(tk_rows)],
                  ignore_index=True).fillna('')
# column order: 19680 columns, then added ones
extra = [c for c in sites.columns if c not in s19.columns]
sites = sites[list(s19.columns) + extra]

# --------------------------------------------------------------- poles -----
def tc(sub):
    return sub[sub['dir_tilt_correction'] == '100']


mif_pole_rows = tc(sites[(sites['location'] == MIF_LOC)
                         & ((sites['site'].str.startswith('SS') & (sites['dir_comp_name'] == 'HT'))
                            | sites['site'].str.startswith('P_'))])
slb_pole_rows = tc(sites[(sites['location'] == SLB_LOCATION_NAME)
                         & (((sites['site'].str.startswith('SLB')) & (sites['dir_comp_name'] == 'mag'))
                            | ((sites['citations'] == CIT_TK)
                               & ~((sites['site'] == 'ns006') & (sites['dir_comp_name'] == 'hem'))))])
assert len(mif_pole_rows) == 23 and len(slb_pole_rows) == 50


def fisher(sub, cols):
    return ipmag.fisher_mean(sub[cols[0]].astype(float).tolist(), sub[cols[1]].astype(float).tolist())


def majority_dir(sub):
    """Fisher mean of site directions in the observed (majority) polarity."""
    d = sub[['dir_dec', 'dir_inc']].astype(float).values
    ref = pmag.fisher_mean(pmag.flip(d.tolist(), combine=True))
    refv = pmag.dir2cart([ref['dec'], ref['inc'], 1.])
    away = np.array([np.dot(pmag.dir2cart([a, b, 1.]), refv) < 0 for a, b in d])
    if away.sum() > len(away) / 2:
        away = ~away
    d2 = [[(a + 180) % 360, -b] if f else [a, b] for (a, b), f in zip(d, away)]
    return pmag.fisher_mean(d2), 100 * away.sum() / len(away)


mif_pole = fisher(mif_pole_rows, ('vgp_lon', 'vgp_lat'))
slb_pole = fisher(slb_pole_rows, ('vgp_lon', 'vgp_lat'))
mif_dir, mif_rev = majority_dir(mif_pole_rows)
slb_dir, slb_rev = majority_dir(slb_pole_rows)

# published (Fairchild et al., 2017, text/Table 4; k from the Data Repository).
# MIF k: 48.32 here vs 48.4 in the Data Repository, which used the Davieaux Island
# combined direction listed there (287.1/19.1); with it, k = 48.36.
assert round(mif_pole['inc'], 1) == 17.0 and round(mif_pole['dec'], 1) == 174.7
assert round(mif_pole['alpha95'], 1) == 4.4 and abs(mif_pole['k'] - 48.4) < 0.1
assert round(slb_pole['inc'], 1) == 27.1 and round(slb_pole['dec'], 1) == 187.8
assert round(slb_pole['alpha95'], 1) == 3.0 and round(slb_pole['k'], 1) == 46.5

# ------------------------------------------------------------- locations ---
def bounds(sub):
    la, lo = sub['lat'].astype(float), sub['lon'].astype(float)
    return fmt(la.min(), 4), fmt(la.max(), 4), fmt(lo.min(), 4), fmt(lo.max(), 4)


loc_rows = []
for key in ('MIF', 'SLB'):
    if key == 'MIF':
        name, prow, pole, d, rev, age = MIF_LOC, mif_pole_rows, mif_pole, mif_dir, mif_rev, MIF_AGE
        base = l19[l19['location'] == MIF_LOC].iloc[0]
        extra = dict(
            location_type='Region', result_name='Michipicoten Island Formation ca. 1084 Ma pole',
            method_codes='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:DE-VGP', citations=f'{CIT_F}:{CIT_P}',
            geologic_classes='Extrusive', lithologies='Andesite:Basalt:Rhyolite',
            formations='Michipicoten Island Formation',
            members='Cuesta Member:Quebec Harbour Member:South Shore Member:Davieaux Island Member',
            continent_ocean='North America', country='Canada', state_province='Ontario',
            terranes='Laurentia', external_database_ids=GPMDB['MIF'],
            description=(
                'Paleomagnetic pole for the Michipicoten Island Formation, Michipicoten Island, '
                'Lake Superior, Ontario (Fairchild et al., 2017), which the authors describe as '
                'the youngest documented pole from Midcontinent Rift volcanic rocks on the '
                'Keweenawan Track. The pole is the '
                'Fisher mean of the tilt-corrected virtual geomagnetic poles of the South Shore '
                'Member tholeiitic basalt flows of this study (characteristic component '
                'interpreted as held by (titano)magnetite and as a primary remanence) and of '
                'two cooling-unit means '
                'recalculated from Palmer and Davis (1987): the Quebec Harbour Member andesite '
                '(their sites 2 and 4) and the Davieaux Island Member rhyolite (their sites 15 '
                'and 17). Only members bracketed by the U-Pb dated West Sand Bay Member tuff '
                '(below) and the Davieaux Island Member rhyolite (the uppermost flow) are used, '
                'so the pole is directly bracketed in age; the Cuesta Member andesite sites of '
                'this study (CM1, CM2) and the lower members sampled by Palmer and Davis (1987) '
                'are excluded, and the three South Shore Member sites of Palmer and Davis (1987) '
                'are not used. Several Palmer and Davis (1987) sites sample the same cooling '
                'unit, so their site means are combined by cooling unit. The authors report '
                'that the virtual geomagnetic poles are consistent with a Fisher distribution '
                '(Fisher Q-Q test). All sites are of normal polarity; '
                'bedding is similar throughout the South Shore Member, so a fold test is '
                'inconclusive, and no field test constrains the age of magnetization. Age '
                'bracket: the U-Pb dates of the Davieaux Island Member rhyolite and the West '
                'Sand Bay Member tuff.'))
    else:
        name, prow, pole, d, rev, age = SLB_LOCATION_NAME, slb_pole_rows, slb_pole, slb_dir, slb_rev, SLB_AGE
        base = l19[l19['location'] == SLB_LOC_19680].iloc[0]
        extra = dict(
            location_type='Region', result_name='Schroeder-Lutsen basalts ca. 1090 Ma pole',
            method_codes='LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM:DE-VGP', citations=f'{CIT_F}:{CIT_TK}',
            geologic_classes='Extrusive', lithologies='Basalt',
            continent_ocean='North America', country='United States of America',
            state_province='Minnesota', terranes='Laurentia', external_database_ids=GPMDB['SLB'],
            description=(
                'Paleomagnetic pole for the Schroeder-Lutsen basalts, the uppermost olivine '
                'tholeiite lava flows of the north shore of Lake Superior, Minnesota (Fairchild '
                'et al., 2017). The pole is the Fisher mean of the tilt-corrected virtual '
                'geomagnetic poles of the lava flows sampled along the Two Island River near '
                'Schroeder by this study (magnetite component; the remanence, partly held by '
                'maghemite, is interpreted as a chemically modified thermal remanence acquired '
                'during or shortly after eruption) and of the Schroeder-Lutsen '
                'flows of Tauxe and Kodama (2009) (hematite remanence, except site ns006, for '
                'which the magnetite site mean is used). The older single-step '
                'alternating-field data of Books (1972) are not included. The virtual '
                'geomagnetic poles form two irregular clusters (one more northerly, one more '
                'southerly) that recur at repeated stratigraphic levels and span the full range '
                'of rock magnetic behavior, so the population is not Fisherian (Fisher Q-Q '
                'test); the authors attribute the clustering to secular variation of the '
                'late-stage rift field, as also seen in the Lake Shore Traps, rather than to '
                'excursions or structural disturbance, and consider that the mean pole still '
                'approximates the time-averaged field. All sites are of normal polarity and no '
                'field test constrains the age of magnetization. The basalts are in angular '
                'unconformity above the North Shore Volcanic Group and are not intruded by the '
                'Beaver Bay Complex; they are not directly dated, and the U-Pb date on an aplite '
                'of the Silver Bay intrusions of the Beaver Bay Complex is their best maximum '
                'age. The younger bound of the age range is the youngest dated Midcontinent '
                'Rift volcanism (Michipicoten Island Formation), not a direct stratigraphic '
                'constraint.'))
    allsub = sites[sites['location'] == name]
    a_s, a_n, a_w, a_e = bounds(allsub)
    lat_s, lat_n, lon_w, lon_e = bounds(prow)
    if key == 'MIF':
        all_age, all_desc = (MIF_AGE[0], CUESTA_AGE[1]), (
            'Michipicoten Island Formation, Michipicoten Island, Lake Superior, Ontario: all sites '
            'of Fairchild et al. (2017) and the cooling-unit means of Palmer and Davis (1987) used '
            'in the pole. Not in the pole: the Cuesta Member andesite sites CM1 and CM2, below '
            'the U-Pb dated West Sand Bay Member tuff; the low-temperature present-field overprint '
            'components; and the intermediate-temperature fit of one specimen of site SS19. Age '
            'bracket: from the Davieaux Island Member rhyolite date to the 1086.5 Ma porphyry that '
            'the formation overlies unconformably (Palmer and Davis, 1987).')
        all_lith, all_members = 'Andesite:Basalt:Rhyolite', extra['members']
        extra['members'] = 'Quebec Harbour Member:South Shore Member:Davieaux Island Member'
    else:
        all_age, all_desc = SLB_AGE, (
            'Schroeder-Lutsen basalts, north shore of Lake Superior, Minnesota: the lava flows of '
            'the Two Island River section near Schroeder (Fairchild et al., 2017) and the '
            'Schroeder-Lutsen flows of Tauxe and Kodama (2009), along ca. 30 km of shore. Not in '
            'the pole: the hematite site means of the Two Island River flows (the pole uses their '
            'magnetite means) and the hematite mean of site ns006 (the pole uses its magnetite '
            'mean). Age bracket: younger than the Beaver Bay Complex aplite date and older than the '
            'youngest dated Midcontinent Rift volcanism (Fairchild et al., 2017).')
        all_lith, all_members = 'Basalt', ''
    sorted_sites = list(dict.fromkeys(allsub['site']))
    loc_rows.append({
        'location': name, 'location_type': 'Region', 'sites': ':'.join(sorted_sites),
        'citations': extra['citations'], 'geologic_classes': 'Extrusive', 'lithologies': all_lith,
        'formations': extra.get('formations', ''), 'members': all_members,
        'terranes': 'Laurentia', 'continent_ocean': 'North America', 'country': extra['country'],
        'state_province': extra['state_province'],
        'lat_s': a_s, 'lat_n': a_n, 'lon_w': a_w, 'lon_e': a_e,
        'age_low': fmt(all_age[0], 2), 'age_high': fmt(all_age[1], 2), 'age_unit': 'Ma',
        'description': all_desc})
    row = {'location': name, 'sites': ':'.join(prow['site'].tolist()),
           'result_type': 'a', 'result_quality': 'g',
           'lat_s': lat_s, 'lat_n': lat_n, 'lon_w': lon_w, 'lon_e': lon_e,
           'age_low': fmt(age[0], 2), 'age_high': fmt(age[1], 2), 'age_unit': 'Ma',
           'dir_tilt_correction': '100',
           'dir_dec': fmt(d['dec']), 'dir_inc': fmt(d['inc']), 'dir_alpha95': fmt(d['alpha95']),
           'dir_k': fmt(d['k']), 'dir_n_sites': str(d['n']), 'dir_polarity': 'n',
           'pole_lat': fmt(pole['inc']), 'pole_lon': fmt(pole['dec']),
           'pole_alpha95': fmt(pole['alpha95']), 'pole_k': fmt(pole['k']),
           'pole_n_sites': str(pole['n']), 'pole_reversed_perc': fmt(rev, 0)}
    row.update(extra)
    loc_rows.append(row)
LOC_COLS = ['location', 'location_type', 'result_name', 'result_type', 'result_quality', 'sites',
            'method_codes', 'citations', 'geologic_classes', 'lithologies', 'formations', 'members',
            'terranes', 'continent_ocean', 'country', 'state_province',
            'lat_s', 'lat_n', 'lon_w', 'lon_e', 'age', 'age_low', 'age_high', 'age_unit',
            'dir_tilt_correction', 'dir_dec', 'dir_inc', 'dir_alpha95', 'dir_k', 'dir_n_sites',
            'dir_polarity', 'pole_lat', 'pole_lon', 'pole_alpha95', 'pole_k', 'pole_n_sites',
            'pole_reversed_perc', 'external_database_ids', 'description']
locs = pd.DataFrame(loc_rows).reindex(columns=LOC_COLS).fillna('')

# ----------------------------------------------------------------- ages ----
TS = dict(timescale_eon='Proterozoic', timescale_era='Mesoproterozoic', timescale_period='Stenian')
AGE_ROWS = [
    (MIF_LOC, '1084.35', '0.10', '', '', CIT_F,
     'U-Pb zircon CA-ID-TIMS weighted mean 206Pb/238U date, sample MI-WSB1, lithic tuff of the '
     'West Sand Bay Member (below the Quebec Harbour Member), 47.7117 N, 85.8871 W: '
     '1084.35 +/- 0.20/0.34/1.2 Ma (2 sigma; analytical / with tracer calibration / with decay '
     'constant uncertainty), MSWD 0.88, 6 of 10 zircons. age_sigma is half the 2-sigma '
     'analytical uncertainty. Lower bracket of the Michipicoten Island Formation pole.'),
    (MIF_LOC, '1083.52', '0.115', '', '', CIT_F,
     'U-Pb zircon CA-ID-TIMS weighted mean 206Pb/238U date, sample MI-DI1, Davieaux Island '
     'Member rhyolite (uppermost flow of the formation), 47.6947 N, 85.8056 W: '
     '1083.52 +/- 0.23/0.35/1.2 Ma (2 sigma; analytical / with tracer calibration / with decay '
     'constant uncertainty), MSWD 0.86, 5 zircons. age_sigma is half the 2-sigma analytical '
     'uncertainty. Upper bracket of the Michipicoten Island Formation pole.'),
    (MIF_LOC, '1086.5', '', '1083.5', '1087.8', CIT_P,
     'U-Pb zircon ID-TIMS concordia intercept date of multigrain fractions, quartz-feldspar '
     'porphyry of the intrusive suite that intrudes the Quebec Mine (Mamainse Point Formation) '
     'basalts and is unconformably overlain by the Michipicoten Island Formation: '
     '1086.5 +1.3/-3.0 Ma (95% confidence; age_low/age_high are these bounds). Maximum age '
     'for the Michipicoten Island Formation.'),
    (SLB_LOCATION_NAME, '1091.61', '0.07', '', '', CIT_F,
     'U-Pb zircon CA-ID-TIMS weighted mean 206Pb/238U date, sample BBC-SBA1, aplite dike in the '
     'granophyre zone of a Silver Bay intrusion of the Beaver Bay Complex just west of Palisade '
     'Head, 47.3143 N, 91.2281 W: 1091.61 +/- 0.14/0.30/1.2 Ma (2 sigma; analytical / with '
     'tracer calibration / with decay constant uncertainty), MSWD 1.0, 6 zircons. age_sigma is '
     'half the 2-sigma analytical uncertainty. The Schroeder-Lutsen basalts are not intruded by '
     'the Beaver Bay Complex, so this date is a maximum age for the basalts, not a date on '
     'them.'),
]
ages = pd.DataFrame([{'location': loc, 'age': a, 'age_sigma': s, 'age_low': lo, 'age_high': hi,
                      'age_unit': 'Ma', 'method_codes': 'GM-UPB', 'citations': cit, **TS,
                      'description': desc}
                     for loc, a, s, lo, hi, cit, desc in AGE_ROWS])


# ----------------------------------------------------------------- write ---
def table_text(df, kind):
    buf = io.StringIO()
    buf.write(f'tab delimited\t{kind}\n')
    df.to_csv(buf, sep='\t', index=False, lineterminator='\n')
    return buf.getvalue()


def write(path, text):
    with open(path, 'w', encoding='utf-8', newline='') as f:
        f.write(text)


# --------------------------------------------- specimens: excluded fits ---
# The fits that the published site means exclude are flagged 'b' (component-specific: the
# SLB31.1a hematite fit and the SS15-2a low-temperature fit are not affected).
assert len(flagged) == 16, sorted(flagged)   # SS15-2a HT, SLB31.1a mag, 7 x (mag, hem)
specimens = sp19.drop(columns='site').copy()
specimens['description'] = ''
for spec, comp in sorted(flagged):
    m = (specimens['specimen'] == spec) & (specimens['dir_comp'] == comp)
    assert m.sum() == 3, (spec, comp)           # specimen, geographic and tilt-corrected
    specimens.loc[m, 'result_quality'] = 'b'
    table = 'Table 3' if spec.startswith('SS') else 'Table 2'
    specimens.loc[m, 'description'] = (f'Excluded by Fairchild et al. (2017, {table}) from the '
                                       'published site mean.')

# polarity of the characteristic components: all normal (westerly, down or shallow)
for i, r in sites[sites['dir_polarity'] == 'n'].iterrows():
    assert pmag.angle([float(r['dir_dec']), float(r['dir_inc'])], [290., 30.])[0] < 90 or \
        r['dir_tilt_correction'] == '0', r['site']

stamp = date.today().strftime('%d.%b.%Y')
combined = os.path.join(MIF_DIR, f'Fairchild2017_Michipicoten_Schroeder-Lutsen_{stamp}.txt')
parts = [table_text(locs, 'locations'), table_text(sites, 'sites'),
         blocks['samples'], table_text(specimens, 'specimens'), blocks['measurements'],
         table_text(ages, 'ages')]
parts = [p if p.endswith('\n') else p + '\n' for p in parts]
write(combined, SEP.join(parts))

# byte-identical pass-through check
check = split_blocks(combined)
for t in ('samples', 'measurements'):
    assert check[t].rstrip('\n') == blocks[t].rstrip('\n'), t
# specimens: only the flagged rows differ from 19680 (plus the added description column)
old_sp = read_block(blocks['specimens'])
new_sp = read_block(check['specimens'])
assert len(old_sp) == len(new_sp)
changed = (old_sp.values != new_sp[old_sp.columns].values).any(axis=1)
assert changed.sum() == 3 * len(flagged), changed.sum()

# per-pole subsets (rows identical to the combined file)
mif_keep = sites['site'].isin(mif_pole_rows['site']) & (sites['location'] == MIF_LOC) & \
    sites['dir_comp_name'].isin(['HT', 'characteristic'])
slb_keep = sites.index.isin(slb_pole_rows.index) | sites.index.isin(
    sites[(sites['location'] == SLB_LOCATION_NAME) & (sites['dir_tilt_correction'] == '0')
          & sites['site'].isin(slb_pole_rows['site'])
          & (((sites['citations'] == CIT_F) & (sites['dir_comp_name'] == 'mag'))
             | ((sites['citations'] == CIT_TK)
                & ~((sites['site'] == 'ns006') & (sites['dir_comp_name'] == 'hem'))))].index)
for folder, keep, lname in ((MIF_DIR, mif_keep, MIF_LOC), (SLB_DIR, slb_keep, SLB_LOCATION_NAME)):
    write(os.path.join(folder, 'sites.txt'), table_text(sites[keep], 'sites'))
    write(os.path.join(folder, 'locations.txt'), table_text(locs[locs['location'] == lname], 'locations'))
    write(os.path.join(folder, 'ages.txt'), table_text(ages[ages['location'] == lname], 'ages'))
    sub = sites[keep]
    assert len(tc(sub)) == (23 if folder == MIF_DIR else 50)

# ----------------------------------------------------------------- report --
for lr in (r for r in loc_rows if 'pole_lat' in r):
    print(f"{lr['location']:28s} pole {lr['pole_lat']}/{lr['pole_lon']} A95 {lr['pole_alpha95']} "
          f"k {lr['pole_k']} N {lr['pole_n_sites']} | dir {lr['dir_dec']}/{lr['dir_inc']} "
          f"a95 {lr['dir_alpha95']} k {lr['dir_k']} | rev% {lr['pole_reversed_perc']}")
print(f'unrounded: MIF {mif_pole["inc"]:.3f}/{mif_pole["dec"]:.3f} k {mif_pole["k"]:.2f}; '
      f'SLB {slb_pole["inc"]:.3f}/{slb_pole["dec"]:.3f} k {slb_pole["k"]:.2f}')
for lab, sub in (('MIF', mif_pole_rows), ('SLB', slb_pole_rows)):
    ns = pd.to_numeric(sub['dir_n_samples'], errors='coerce')
    print(f'{lab}: sum dir_n_samples of pole sites = {int(ns.sum())} '
          f'({ns.isna().sum()} sites without dir_n_samples)')
print(f'sites rows: {len(sites)} (19680: {len(s19)}; + {len(p_rows)} Palmer, + {len(tk_rows)} T&K); '
      f'ages rows: {len(ages)}')
print('wrote', combined)

# poles of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B, N samples)
EXPECT = {'MIF': (17.0, 174.7, 4.4, 23, 175), 'SLB': (27.1, 187.8, 3.0, 50, 378)}
for lab, pole, sub in (('MIF', mif_pole, mif_pole_rows), ('SLB', slb_pole, slb_pole_rows)):
    got = (round(pole['inc'], 1), round(pole['dec'], 1), round(pole['alpha95'], 1),
           int(pole['n']), int(pd.to_numeric(sub['dir_n_samples'], errors='coerce').sum()))
    assert got == EXPECT[lab], (lab, got)
print('-I- both poles match the compilation')

from validate_magic_contribution import validate_upload_file
ok = validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True)
if not ok:
    raise SystemExit('validation failed')
