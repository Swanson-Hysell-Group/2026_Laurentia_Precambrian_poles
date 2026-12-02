"""Build the MagIC contribution for the Belt-Purcell Supergroup paleomagnetic data of Elston et al. (2002).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Elston, D. P., Enkin, R. J., Baker, J., & Kisilevsky, D. K. (2002). Tightening the Belt:
Paleomagnetic-stratigraphic constraints on deposition, correlation, and deformation of the
Middle Proterozoic (ca. 1.4 Ga) Belt-Purcell Supergroup, United States and Canada. GSA
Bulletin 114(5), 619-638. doi:10.1130/0016-7606(2002)114<0619:TTBPSC>2.0.CO;2

Literature results compiled in Elston et al. (2002) Table 1, entered with their own DOI:
Collinson & Runcorn (1960) doi:10.1130/0016-7606(1960)71[915:PWACDE]2.0.CO;2; Norris & Black
(1961) doi:10.1038/192933a0; Black (1963, GSC Bulletin 83) doi:10.4095/100602; Runcorn (1964)
doi:10.1130/0016-7606(1964)75[687:PRFPSR]2.0.CO;2; Evans, Bingham & McMurry (1975)
doi:10.1139/e75-006; Vitorello & Van der Voo (1977) doi:10.1139/e77-007.
Dates: Evans, K. V., Aleinikoff, J. N., Obradovich, J. D., & Fanning, C. M. (2000), CJES 37,
1287-1300, doi:10.1139/e00-036 (SHRIMP U-Pb zircon; uncertainties at 95% confidence);
Sears, J. W., Chamberlain, K. R., & Buckley, S. N. (1998), CJES 35, 467-475,
doi:10.1139/e97-121 (ID-TIMS U-Pb zircon; 2 sigma). age_sigma is 1 sigma.

One contribution holds the ten formation results of the paper; five of them are poles of
the compilation, each documented in its own pole folder and notebook:

    unit 9   Pilcher Quartzite, Garnet Range and Libby formations -> data/1385_Garnet_Range
    unit 8   McNamara Formation                                   -> data/1392_McNamara
    unit 2P  Purcell Lava                                          -> data/1427_Purcell_Lava
    unit 2   Snowslip Formation (with the Helena Fm. locality Htg) -> data/1449_Snowslip
    unit 1   Spokane Formation                                     -> data/1458_Spokane

The other five (Bonner Quartzite; Mount Shields Formation upper, middle and lower members;
Shepard Formation) are in the upload file only. Each pole folder's sites.txt, locations.txt
and ages.txt are the upload rows of its location (asserted below).

Sources and checks
------------------
- Table 1 (pp. 622-623; locality means) was transcribed from the born-digital PDF text layer
  with word bounding boxes: the minus sign is a tall glyph that the text layer reports as
  '2' and was identified by its height; '+' in the N/R column is reported as '1'. Every row
  of the five compilation units was read against page images; every row with bedding was
  checked by rotating (Dg, Ig) with the printed bedding into (Ds, Is), and every row for
  k-n-alpha95 consistency. The transcription is Elston2002_Table1_transcribed.csv.
- Table 1 n is the number of specimens (table note) and is stored as dir_n_specimens. The
  Vitorello & Van der Voo (1977) Glacier National Park entry (Sgnp77) is a mean of 14 sites
  (51 samples); the Evans et al. (1975) entries (PLnkp75, MSUmg75, SHmg75) are means of the
  number of sites given as n.
- The Collinson & Runcorn (1960) entries agree with that paper's table (to Elston's
  rounding). The other literature entries carry the values compiled in Elston et al. (2002)
  Table 1.
- Every Table 3 formation mean (p. 628; stratigraphic coordinates) is reproduced from the
  Table 1 localities (asserted below), including the authors' primary, overprint and
  combined groupings for the Purcell Lava, Snowslip and Spokane formations. The Purcell
  overprint group reproduces Table 3 in geographic coordinates but is 1.5 deg off in
  stratigraphic coordinates (see the 'steep' sub-sites below).
- Spokane overprint group: Table 1 marks six unrotated localities 'X, O'; Table 3 uses five.
  The five that reproduce Table 3 are Swc2, Sbc, Slb, Scr and Sgnp77; Stryker (Ss) and
  Little Prickly Pear (Slpp) are the two the text (p. 629) describes, with Avalanche Creek,
  as having discordant, rotated declinations.
- Bedding that does not reproduce the printed tilt-corrected direction (values stored as
  printed, bedding omitted): PLcr, printed strike 18.1/dip 29.4 (strike 118.1 reproduces
  Ds/Is to 0.2 deg); Sk, printed dip 119.9 (a dip of ca. 20 deg on the printed strike
  reproduces Ds/Is); PLsgc-steep and PLslc-steep, 6-7 deg from the locality bedding
  (separate sites of those localities). Ssb (scattered, alpha95 25.5) misfits by 5.5 deg
  and keeps its bedding.
- The unit-6 heading of Table 1 is set above the Canadian Bonner localities Bnkp, Bsgc, Be
  and Bcr61; their codes and the Table 3 locality counts (Bonner 12, Mount Shields upper 11)
  place them in the Bonner Quartzite.
- Basin Draw (Lbd) is printed at 47.77 N, 114.10 W, on Flathead Lake; kept as printed.

Structure and interpretation
----------------------------
- Sites are Elston's localities (each typically several sites or a magnetostratigraphic
  section within a few kilometres), named by their codes, which are unique across the
  paper; locality names, which recur across formations, are in site_alternatives. Table 1
  localities with two direction groups are two sites: MCtc-N/-R, PLbc-N/-R, PLr-N/-R and
  PLtpc-N/-R by polarity, and PLsgc-shallow/-steep and PLslc-shallow/-steep (at Sage Creek
  one site by the creek carries the shallow direction and three sites 40 m above it the
  steep one). Each site has a geographic (0) and a stratigraphic (100) row where the paper
  gives both.
- The paper tabulates no VGPs: site VGPs are computed from the tabulated locality direction
  and position (pmag.dia_vgp) and stored to 0.01 deg (0.1-deg rounding moves the Snowslip
  mean pole latitude from -25.2 to -25.3). Poles are Fisher means of the polarity-unified,
  tilt-corrected site VGPs.
- One location per formation result. Where some of its localities are in no pole, the location
  starts with a row listing all of them (no result). Its pole row uses the compilation's site selection:
  for Garnet Range, McNamara, Snowslip and the five non-compilation formations this is the
  authors' selection; for the Purcell Lava and Spokane Formation it also includes the
  steeper direction groups that the authors interpret as overprints (all localities except
  rotated, scattered and 1960s results). The authors' primary poles for these two units
  (their Table 3 and APWP poles 2P and 1) are second rows of those locations. Their
  overprint and combined means are given in the location descriptions rather than as pole
  rows; the authors use only the primary magnetizations for their apparent polar wander path.
- result_quality 'g' = used in the location's main pole; 'b' = not used, with the authors'
  reason (or 'pre-1970 literature result') as a sentence in the description.
- pole_reversed_perc follows the authors' N/R assignments (Table 1); localities with both
  polarities count with the polarity of their tabulated mean.
- fold_test 'F+' only where the authors' optimal untilting interval includes 100% and
  excludes 0%: McNamara (97 +/- 7%), Snowslip (100 +/- 6%), Mount Shields middle (102 +/-
  11%) and lower (96 +/- 9%) members, Purcell primary (100 +/- 4%) and Spokane primary
  (105 +/- 7%). Not for Pilcher-Garnet Range-Libby (121 +/- 22%, the mean the authors regard
  as least reliable), Bonner (106 +/- 5%), Mount Shields upper member (104 +/- 2%), Shepard
  (112 +/- 9%), or the rows that mix the primary and overprint groups.
- Excluded from the contribution: the two Prichard Formation literature entries of Table 1
  (no pole) and the Grand Canyon Supergroup means of Table 4 (reported in Link et al., 1993).
- Lithology from the text: red beds ('Redbeds'), except the Purcell Lava (basalt flows), the
  Shepard Formation (buff to pale red dolomite and argillite: 'Redbeds:Dolomite Mudstone')
  and the Windsor Mountain sill of Black (1963) (MSMwm61; 'Sill').
- Methods (pp. 623-624): orientation by magnetic compass (SO-MAG). USGS Flagstaff localities:
  pilot samples stepwise demagnetized, the rest at the blanket step of Table 1
  (LP-DIR-T:DE-BLANKET; Stryker '10 mT' LP-DIR-AF:DE-BLANKET). GSC-Pacific localities ('PCA'):
  all specimens in 8-15 steps with principal component analysis (LP-DIR-T:DE-BFL).
  Literature entries: NRM -> LP-NO:DE-NRM; 16/31 mT -> LP-DIR-AF:DE-BLANKET; Evans et al.
  (1975) '600 C' -> LP-DIR-T:DE-BLANKET; Vitorello & Van der Voo (1977) 'vect. sub.' ->
  LP-DIR-AF:LP-DIR-T.

Citations: the GSA Bulletin DOIs (SICI form) contain ':', the MagIC list delimiter, so in
the citations column they are wrapped in double quotes, the syntax the MagIC data model gives
for this case (e.g. '"10.1023/A:1015035228810":This study'); the quoted form is kept intact
by the MagIC upload and search (e.g. contribution 19896). The tables are written directly,
not through pandas, so the quotes are not re-escaped. QUOTE_COLON_DOIS = False writes them
bare.

Ages: the formations are dated only by bracketing U-Pb dates, so site rows and the all-sites
location rows carry the age brackets without a nominal age; the pole rows of the five graded
compilation poles also carry the compilation's nominal age (Garnet Range 1385 [1378-1407 Ma];
McNamara 1392 [1378-1407]; Purcell Lava 1427 [1412-1442]; Snowslip 1449 [1435.6-1463], the lower
bound from the 1438.9 +/- 3.3 Ma baddeleyite date on the lower Purcell Lava of Constenius et al.;
Spokane 1458 [1445-1471]; their basis is documented in each pole notebook). The authors'
primary poles of the Purcell Lava and Spokane Formation carry the bracket only. The other
formations, which are not compilation poles, carry the bracket 1395-1450 Ma from the Evans et
al. (2000) dates above (1401 +/- 6 Ma) and below (1443 +/- 7 Ma) them, with no nominal age. No origin (primary or
secondary) is entered for the localities: the compilation does not follow the authors'
division of the Purcell Lava and Spokane localities into primary and overprint groups. The ages table holds the published dates of
Evans et al. (2000) and Sears et al. (1998) that bound the formations.
"""
import os, sys
from datetime import date
import numpy as np
import pandas as pd
import pmagpy.pmag as pmag
import pmagpy.ipmag as ipmag

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.dirname(os.path.dirname(HERE))
ROOT = os.path.dirname(DATA)
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

QUOTE_COLON_DOIS = True


def doi(d):
    """Return a DOI for a colon-delimited citations list (quoted if it contains ':')."""
    return f'"{d}"' if (QUOTE_COLON_DOIS and ':' in d) else d


D_ELSTON = '10.1130/0016-7606(2002)114<0619:TTBPSC>2.0.CO;2'
D_CR60 = '10.1130/0016-7606(1960)71[915:PWACDE]2.0.CO;2'     # Collinson & Runcorn 1960
D_BLACK63 = '10.4095/100602'                                  # Black 1963, GSC Bull. 83
D_NB61 = '10.1038/192933a0'                                   # Norris & Black 1961, Nature
D_RUN64 = '10.1130/0016-7606(1964)75[687:PRFPSR]2.0.CO;2'    # Runcorn 1964
D_EV75 = '10.1139/e75-006'                                    # Evans, Bingham & McMurry 1975
D_VV77 = '10.1139/e77-007'                                    # Vitorello & Van der Voo 1977
D_EV00 = '10.1139/e00-036'                                    # Evans et al. 2000 (SHRIMP)
D_SE98 = '10.1139/e97-121'                                    # Sears et al. 1998
LIT = {'(1)': (D_CR60, 'Collinson and Runcorn (1960)'), '(2)': (D_BLACK63, 'Black (1963)'),
       '(3)': (D_EV75, 'Evans et al. (1975)'), '(4)': (D_NB61, 'Norris and Black (1961)'),
       '(5)': (D_RUN64, 'Runcorn (1964)'), '(6)': (D_VV77, 'Vitorello and Van der Voo (1977)')}

# ---- locations ----------------------------------------------------------------
L9 = 'Pilcher Quartzite, Garnet Range and Libby formations'
L8, L7 = 'McNamara Formation', 'Bonner Quartzite'
L6, L5, L4 = ('Mount Shields Formation, upper member', 'Mount Shields Formation, middle member',
              'Mount Shields Formation, lower member')
L3, L2P, L2, L1 = 'Shepard Formation', 'Purcell Lava', 'Snowslip Formation', 'Spokane Formation'
UNIT_LOC = {'9': L9, '8': L8, '7': L7, '6': L6, '5': L5, '4': L4, '3': L3, '2P': L2P, '2': L2, '1': L1}
FOLDER = {L9: '1385_Garnet_Range', L8: '1392_McNamara', L2P: '1427_Purcell_Lava',
          L2: '1449_Snowslip', L1: '1458_Spokane'}
# (age, age_low, age_high): every formation is dated by bracketing U-Pb dates only, so the
# site rows, the all-sites location rows and the other pole rows carry the bracket and no
# nominal age; the pole rows of the five graded compilation poles also carry the
# compilation's nominal age (NOMINAL), which names them
NOMINAL = {L9: 1385, L8: 1392, L2P: 1427, L2: 1449, L1: 1458}
AGES = {L9: (None, 1378, 1407), L8: (None, 1378, 1407), L2P: (None, 1412, 1442),
        L2: (None, 1435.6, 1463), L1: (None, 1445, 1471)}
for L in (L7, L6, L5, L4, L3):
    AGES[L] = (None, 1395, 1450)

# ---- read the Table 1 transcription ---------------------------------------------
T1 = pd.read_csv(os.path.join(HERE, 'Elston2002_Table1_transcribed.csv'), dtype=str).fillna('')
T1 = T1[T1['unit'] != 'P']          # Prichard Fm.: only two 1960s literature entries, no pole


def num(x):
    x = str(x).strip()
    return float(x.rstrip('.')) if x not in ('', 'syncline') else None


# Elston-accepted localities (not 'X', not pre-1970 literature) reproduce the
# Table 3 N for every formation
def elston_accepted(r):
    lit60s = any(c in r['comments'] for c in ('(1)', '(2)', '(4)', '(5)'))
    return not r['comments'].startswith('X') and not lit60s


T1['elston_ok'] = T1.apply(elston_accepted, axis=1)

# main-pole site selections
MAIN = {
    L9: ['PQlp', 'GRdm', 'GRrb', 'Lbd'],
    L8: ['MCdm', 'MCfc', 'MCa', 'MCtc-N', 'MCwtc', 'MCutc', 'MCsb', 'MCcl', 'MCmh', 'MCwsc'],
    L2P: ['PLbc-N', 'PLbc-R', 'PLr-N', 'PLr-R', 'PLcr', 'PLsgc-shallow', 'PLsgc-steep',
          'PLslc-shallow', 'PLslc-steep', 'PLnkp', 'PLnkp75', 'PLel', 'PLtpc-N', 'PLtpc-R', 'PLmb'],
    L2: ['SNc', 'SNr', 'SNsf', 'SNoc', 'SNdc', 'SNcyn', 'SNwf', 'SNpc', 'SNfcm'],
    L1: ['Sdbc', 'Sdl1', 'Sdl2', 'Slbl', 'Smt', 'Snc', 'Ssgc', 'Sk',
         'Swc2', 'Sbc', 'Ss', 'Slb', 'Slpp', 'Scr', 'Sgnp77'],
}
for L in (L7, L6, L5, L4, L3):
    MAIN[L] = T1[(T1['unit'].map(UNIT_LOC) == L) & T1['elston_ok']]['site'].tolist()
PL_PRIMARY = ['PLbc-R', 'PLr-R', 'PLcr', 'PLsgc-shallow', 'PLslc-shallow', 'PLnkp', 'PLnkp75',
              'PLel', 'PLtpc-R', 'PLmb']
PL_OVERPRINT = ['PLbc-N', 'PLr-N', 'PLsgc-steep', 'PLslc-steep', 'PLtpc-N']
SN_OVERPRINT = ['SNfcl', 'SNtg', 'Htg']
SP_PRIMARY = ['Sdbc', 'Sdl1', 'Sdl2', 'Slbl', 'Smt', 'Snc', 'Ssgc', 'Sk']
SP_OVERPRINT = ['Swc2', 'Sbc', 'Slb', 'Scr', 'Sgnp77']
# Elston's own groupings reproduce Table 3 (checked below)
for L in (L9, L8, L2):
    assert sorted(MAIN[L]) == sorted(T1[(T1['unit'].map(UNIT_LOC) == L) & T1['elston_ok']
                                       & (T1['code'] != 'Htg')]['site']), L
assert sorted(PL_PRIMARY) == sorted(T1[(T1['unit'] == '2P') & T1['elston_ok']]['site'])
assert sorted(SP_PRIMARY) == sorted(T1[(T1['unit'] == '1') & T1['elston_ok']]['site'])

# ---- geology --------------------------------------------------------------------
FORMATION = {'9': None, '8': 'McNamara Formation', '7': 'Bonner Quartzite',
             '6': 'Mount Shields Formation', '5': 'Mount Shields Formation',
             '4': 'Mount Shields Formation', '3': 'Shepard Formation', '2P': 'Purcell Lava',
             '2': 'Snowslip Formation', '1': 'Spokane Formation'}
MEMBER = {'6': 'upper member', '5': 'middle member', '4': 'lower member'}
UNIT9_FM = {'PQ': 'Pilcher Quartzite', 'GR': 'Garnet Range Formation', 'Lb': 'Libby Formation'}
LITH = {'2P': 'Basalt', '3': 'Redbeds:Dolomite Mudstone'}
UNIT_TEXT = {
    '9': 'red beds of the uppermost Belt-Purcell Supergroup',
    '8': 'red beds of the McNamara Formation (Missoula Group)',
    '7': 'purplish red micaceous sandstone of the Bonner Quartzite (Missoula Group)',
    '6': 'red beds of the upper member of the Mount Shields Formation (Missoula Group)',
    '5': 'red beds of the middle member of the Mount Shields Formation (Missoula Group)',
    '4': 'red beds of the lower member of the Mount Shields Formation (Missoula Group)',
    '3': 'buff to pale red dolomite and argillite of the Shepard Formation (Missoula Group)',
    '2P': 'basalt flows of the Purcell Lava (Nicol Creek Formation in Canada)',
    '2': 'red beds near the base of the Snowslip Formation (Missoula Group)',
    '1': 'red beds of the Spokane Formation (Ravalli Group; Grinnell Formation in Canada)',
}
# unit labels in the Table 1 comments column of literature results
LABELS = {'Bcr61': 'Kintla Formation member C', 'MSMwm61': 'a sill in Kintla Formation member B',
          'MSLwpv61': 'Kintla Formation member A', 'Mex64': 'Missoula Group',
          'SNpr61': 'Siyeh Formation', 'SNdvc60': 'Miller Peak Formation',
          'Sgnp60': 'Grinnell Formation', 'Spr61': 'Grinnell Formation'}
REJECT = {'rot.': 'vertical-axis rotation', 'contam.': 'contamination', 'O': 'overprinting',
          'scatt.': 'scatter (alpha95 > 15 degrees)'}

# The two 'steep' sub-sites and PLcr/Sk: printed bedding does not reproduce Ds/Is
NO_BEDDING = {'PLcr', 'Sk', 'PLsgc-steep', 'PLslc-steep'}
SUBSITE_TEXT = {
    'MCtc-N': 'normal-polarity specimens of the Trout Creek locality',
    'MCtc-R': 'reverse-polarity specimens of the Trout Creek locality',
    'PLbc-N': 'normal-polarity specimens of the Blacktail Creek locality',
    'PLbc-R': 'reverse-polarity specimens of the Blacktail Creek locality',
    'PLr-N': 'normal-polarity specimens of the Rexford locality',
    'PLr-R': 'reverse-polarity specimens of the Rexford locality',
    'PLtpc-N': 'normal-polarity specimens of the Teepee Creek locality',
    'PLtpc-R': 'reverse-polarity specimens of the Teepee Creek locality',
    'PLsgc-shallow': 'the site by Sage Creek carrying the shallow, hematite-held direction',
    'PLsgc-steep': ('three sites on the road 40 m above Sage Creek carrying a steeper direction '
                    'held by pyrrhotite and magnetite'),
    'PLslc-shallow': 'specimens of the South Lost Creek locality carrying the shallow direction',
    'PLslc-steep': 'specimens of the South Lost Creek locality carrying the steep direction',
}


# site_alternatives: locality names, with a polarity or group suffix for split localities
ALT = {'MCtc-N': 'Trout Creek N', 'MCtc-R': 'Trout Creek R',
       'PLbc-N': 'Blacktail Creek N', 'PLbc-R': 'Blacktail Creek R',
       'PLr-N': 'Rexford N', 'PLr-R': 'Rexford R', 'PLtpc-N': 'Teepee Creek N',
       'PLtpc-R': 'Teepee Creek R', 'PLsgc-shallow': 'Sage Creek A', 'PLsgc-steep': 'Sage Creek B',
       'PLslc-shallow': 'South Lost Creek A', 'PLslc-steep': 'South Lost Creek B',
       'Sgnp77': 'Glacier National Park (Sgnp77)', 'Sgnp60': 'Glacier National Park (Sgnp60)'}


def method_codes(step, lit):
    s = step.strip()
    if s == 'PCA':
        c = ['LP-DIR-T', 'DE-BFL']
    elif s == 'NRM':
        c = ['LP-NO', 'DE-NRM']
    elif s.endswith('mT'):
        c = ['LP-DIR-AF', 'DE-BLANKET']
    elif s.startswith('vect'):
        c = ['LP-DIR-AF', 'LP-DIR-T']
    else:
        c = ['LP-DIR-T', 'DE-BLANKET']
    if lit is None:
        c = ['SO-MAG'] + c
    return ':'.join(c + ['DE-FM'])


def r2(x):
    # VGPs to 0.01 deg: 0.1-deg rounding moves the Snowslip mean pole by 0.02 deg,
    # enough to flip the reported -25.2 to -25.3
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 2)


site_rows = []
for _, r in T1.iterrows():
    loc = UNIT_LOC[r['unit']]
    site = r['site']
    lit = next((LIT[k] for k in LIT if k in r['comments']), None)
    cit = doi(D_ELSTON) if lit is None else f'{doi(lit[0])}:{doi(D_ELSTON)}'
    in_main = site in MAIN[loc]
    lat, lon = num(r['lat']), round(360 - num(r['lonW']), 2)
    # description
    unitname = UNIT9_FM.get(r['code'][:2], '') if r['unit'] == '9' else ''
    what = f"{r['locality']} locality ({r['code']})" if site not in SUBSITE_TEXT else \
        f"{SUBSITE_TEXT[site]} ({r['code']})"
    what = what[0].upper() + what[1:]
    parts = [f"{what}, {UNIT_TEXT[r['unit']]}" + (f' ({unitname})' if unitname else '') + '.']
    label = LABELS.get(r['code'])
    if lit is not None:
        parts = [f"{what}, assigned by Elston et al. (2002) to the {loc}" +
                 (f"; unit given as {label}" if label else '') + '.']
    if r['code'] == 'Htg':
        parts = [f"{what}: pale-purple beds of the Helena Formation, underlying the Snowslip "
                 "Formation, grouped by the authors with the Snowslip overprint localities."]
    if r['code'] == 'SNtg':
        parts = [f"{what}: atypical purple beds in an attenuated Snowslip Formation."]
    if r['code'] == 'SNfcl':
        parts = [f"{what}: atypical purplish to pale-red beds in the basal Snowslip Formation "
                 "at the southern end of the Flint Creek section."]
    if lit is None and r['step'] != 'PCA':
        parts.append(f"Specimens demagnetized at a blanket step of {r['step'].replace(' °C', ' deg C')} "
                     "after stepwise pilot studies.")
    elif lit is None:
        parts.append('All specimens stepwise demagnetized (8-15 steps); principal component analysis.')
    else:
        parts.append(f"Result of {lit[1]} as compiled in Table 1 of Elston et al. (2002); "
                     f"treatment {r['step'].replace(' °C', ' deg C')}.")
    if r['code'] in ('PLnkp75', 'SHmg75', 'MSUmg75', 'Sgnp77'):
        parts.append(f"Locality mean of {r['n']} site means.")
    if r['polarity'] in ('N+R', 'R+N', 'N/R'):
        parts.append('Locality with both polarities; the tabulated mean combines them in one polarity.')
    if 'polarity changes' in r['comments']:
        parts.append(f"Magnetostratigraphic section with {r['comments']}.")
    if r['comments'] == 'Fm. bottom':
        parts.append('Base of the formation.')
    if r['code'] == 'PLcr':
        parts.append('The printed bedding (strike 18.1, dip 29.4) does not reproduce the '
                     'tilt-corrected direction from the geographic one; strike 118.1 does.')
    if r['code'] == 'Sk':
        parts.append('The printed dip (119.9) does not reproduce the tilt-corrected direction; '
                     'a dip of ca. 20 degrees on the printed strike does.')
    if r['code'] == 'Lbd':
        parts.append('The printed coordinates fall on Flathead Lake.')
    # rejection
    reasons = [REJECT[k] for k in REJECT if k in r['comments'].replace(',', ' ').split()]
    if not in_main:
        if lit is not None and lit[0] not in (D_EV75, D_VV77):
            why = 'pre-1970 literature result with insufficient demagnetization'
        elif reasons:
            why = 'rejected by the authors: ' + ', '.join(reasons)
        else:
            why = 'not used'
        if site in SN_OVERPRINT:
            why += '; one of the localities of the authors\' Snowslip and Helena overprint mean'
        parts.append(f'Not in the pole of this location: {why}.')
    elif reasons:
        parts.append('Rejected from the formation mean by the authors (' + ', '.join(reasons) +
                     '); used in the pole of this location.')
    desc = ' '.join(parts)
    age, lo, hi = AGES[loc]
    fm = FORMATION[r['unit']] or unitname
    if r['code'] == 'Htg':
        fm = 'Helena Formation'
    geo = ('Extrusive', 'Lava Flow') if r['unit'] == '2P' else ('Sedimentary', 'Sediment Layer')
    lith = LITH.get(r['unit'], 'Redbeds')
    if r['code'] == 'MSMwm61':          # 'sill in Kintla B' (Norris & Black / Black data)
        geo, lith = ('Intrusive', 'Sill'), 'Not Specified'
    strike, dip = num(r['strike']), num(r['dip'])
    bed = (strike is not None and dip is not None and site not in NO_BEDDING)
    for tc, dc, ic in ((0, 'Dg', 'Ig'), (100, 'Ds', 'Is')):
        if r[dc] == '':
            continue
        dec, inc, a95, k = num(r[dc]), num(r[ic]), num(r['a95']), num(r['k'])
        plon, plat, dp, dm = pmag.dia_vgp(dec, inc, a95, lat, lon)
        row = {
            'site': site, 'site_alternatives': ALT.get(site, r['locality']), 'location': loc,
            'formation': fm, 'member': MEMBER.get(r['unit']),
            'result_type': 'i', 'result_quality': 'g' if in_main else 'b',
            'method_codes': method_codes(r['step'], lit), 'citations': cit,
            'geologic_classes': geo[0], 'geologic_types': geo[1], 'lithologies': lith,
            'lat': lat, 'lon': lon,
            'bed_dip': dip if bed else None,
            'bed_dip_direction': round((strike + 90) % 360, 1) if bed else None,
            'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
            'dir_comp_name': 'characteristic', 'dir_tilt_correction': tc,
            'dir_dec': dec, 'dir_inc': inc, 'dir_alpha95': a95, 'dir_k': k,
            'dir_n_specimens': int(num(r['n'])) if r['code'] not in
            ('PLnkp75', 'SHmg75', 'MSUmg75', 'Sgnp77') else None,
            'dir_n_samples': 51 if r['code'] == 'Sgnp77' else None,
            'vgp_lat': r2(plat), 'vgp_lon': r2(plon), 'vgp_dp': r2(dp), 'vgp_dm': r2(dm),
            'description': desc,
        }
        site_rows.append(row)

sites = pd.DataFrame(site_rows)
tcs = sites[sites['dir_tilt_correction'] == 100]


def sub(names):
    s = tcs.set_index('site').loc[names].reset_index()
    assert len(s) == len(names)
    return s


def minority_mask(s):
    d = ipmag.fisher_mean(di_block=pmag.flip(
        ipmag.make_di_block(s['dir_dec'].tolist(), s['dir_inc'].tolist()), combine=True))
    ref = pmag.dir2cart([d['dec'], d['inc'], 1.])
    away = np.array([np.dot(pmag.dir2cart([a, b, 1.]), ref) < 0
                     for a, b in zip(s['dir_dec'], s['dir_inc'])])
    return away if away.sum() <= len(away) / 2 else ~away


def mean_dir(s):
    m = minority_mask(s)
    decs = np.where(m, (s['dir_dec'] + 180) % 360, s['dir_dec'])
    incs = np.where(m, -s['dir_inc'], s['dir_inc'])
    return ipmag.fisher_mean(di_block=ipmag.make_di_block(list(decs), list(incs)))


def mean_pole(s, south=True):
    blk = pmag.flip(ipmag.make_di_block(s['vgp_lon'].tolist(), s['vgp_lat'].tolist()), combine=True)
    p = ipmag.fisher_mean(di_block=blk)
    if (p['inc'] > 0) == south:
        p['dec'], p['inc'] = (p['dec'] + 180) % 360, -p['inc']
    return p


# Reverse polarity as assigned by the authors (Table 1 N/R). Localities with both polarities
# (N+R, R+N, N/R, M) count with the polarity of their tabulated mean, judged against the mean
# of the localities labelled R (north-northeast and up in the authors' convention).
_R = T1[T1['polarity'] == 'R']
R_REF = pmag.dir2cart([ipmag.fisher_mean(dec=[num(x) for x in _R['Ds']],
                                         inc=[num(x) for x in _R['Is']])[k] for k in ('dec', 'inc')] + [1.])
REVERSED = {}
for _, r in T1.iterrows():
    if r['polarity'] in ('R', 'N'):
        REVERSED[r['site']] = r['polarity'] == 'R'
    else:
        REVERSED[r['site']] = float(np.dot(pmag.dir2cart([num(r['Ds']), num(r['Is']), 1.]), R_REF)) > 0


def reversed_perc(names):
    return round(100 * sum(REVERSED[n] for n in names) / len(names), 1)


# ---- checks against Table 3 (stratigraphic coordinates: D, I, k, a95) ---------------
TABLE3 = {
    L9: (L9, MAIN[L9], 28.4, -32.5, 102.2, 9.1), L8: (L8, MAIN[L8], 37.2, -36.6, 42.8, 7.5),
    L7: (L7, MAIN[L7], 219.8, 38.6, 85.8, 4.7), L6: (L6, MAIN[L6], 41.8, -29.7, 74.1, 5.3),
    L5: (L5, MAIN[L5], 39.2, -27.1, 60.6, 7.2), L4: (L4, MAIN[L4], 26.3, -21.2, 116.9, 8.5),
    L3: (L3, MAIN[L3], 29.5, -24.8, 121.9, 7.0), 'PLp': (L2P, PL_PRIMARY, 26.6, -25.7, 64.0, 6.1),
    'PLo': (L2P, PL_OVERPRINT, 223.9, 55.8, 44.4, 11.6), L2: (L2, MAIN[L2], 30.9, -20.6, 128.8, 4.6),
    'SNo': (L2, SN_OVERPRINT, 256.7, 39.2, 117.1, 11.4), 'SPp': (L1, SP_PRIMARY, 206.3, 23.7, 86.4, 6.0),
    'SPo': (L1, SP_OVERPRINT, 207.3, 46.0, 154.0, 6.2),
    'SPpo': (L1, SP_PRIMARY + SP_OVERPRINT, 206.6, 32.3, 35.4, 7.1),
}
print('Table 3 check (recalculated from Table 1 | published):')
for key, (L, names, D, I, k, a) in TABLE3.items():
    d = mean_dir(sub(names))
    ang = pmag.angle([d['dec'], d['inc']], [D, I])[0]
    if ang > 90:
        ang = 180 - ang
    print(f'  {str(key)[:34]:34s} N {len(names):2d}  {d["dec"]:6.1f} {d["inc"]:6.1f} k {d["k"]:6.1f} '
          f'a95 {d["alpha95"]:4.1f} | {D} {I} k {k} a95 {a}  (angle {ang:.1f})')
    if key != 'PLo':      # Purcell overprint: off in stratigraphic coordinates (docstring)
        assert ang < 0.3 and abs(d['k'] - k) / k < 0.02, key

# ---- location rows ---------------------------------------------------------------
GEOG = dict(continent_ocean='North America', terranes='Laurentia',
            geological_province_sections='Belt-Purcell Basin')
ELSTON_POLE = {L9: '-19.2/215.3, A95 7.7', L8: '-13.5/208.3, A95 6.7', L7: '-11.3/206.7, A95 4.3',
               L6: '-15.6/202.3, A95 4.4', L5: '-18.2/203.9, A95 5.8', L4: '-26.1/215.0, A95 6.5',
               L3: '-23.2/212.5, A95 5.5', L2: '-24.9/210.2, A95 3.5'}
COMMON = ('Localities of Elston et al. (2002), each typically several sites or a '
          'magnetostratigraphic section within a few kilometres, are the sites of this '
          'contribution; their virtual geomagnetic poles are computed from the tabulated '
          'locality direction and position. Remanence resides mainly in detrital specularite and '
          'pigmentary hematite; USGS specimens were demagnetized at blanket steps chosen from '
          'stepwise pilot studies and GSC specimens stepwise with principal component '
          'analysis. No correction for inclination shallowing is applied. ')
DESC = {
    L9: ("Paleomagnetic pole for the Pilcher Quartzite, Garnet Range Formation and Libby "
         "Formation, the youngest Belt-Purcell strata sampled, western Montana (Elston et al., "
         "2002), grouped by the authors to have enough localities. Fisher mean of the "
         "tilt-corrected VGPs of the four accepted localities, all of reverse polarity in the "
         "authors' convention; Flint Creek (GRfc) is excluded as rotated counterclockwise. The "
         "authors regard this as the least reliable of their means because of the small number "
         "of localities and their proximity to major structures that could cause vertical-axis "
         "rotations; their pole, computed from the formation mean direction, is "
         f"{ELSTON_POLE[L9]}. "),
    L8: ("Paleomagnetic pole for the McNamara Formation, western Montana (Elston et al., 2002). "
         "Fisher mean of the polarity-unified tilt-corrected VGPs of the ten accepted localities. "
         "Locality declinations are smeared (relative vertical-axis rotations up to ca. 50 "
         "degrees) at constant inclination; the authors average all localities, assuming the "
         "rotations to be random to first order. The reverse-polarity group at Trout Creek was "
         "rejected by the authors as contaminated. Three localities (West Twin Creek, Warm "
         "Springs Canyon, and the top of Spotted Bear River) lie in a mixed-polarity interval. "
         "The fold test of the authors gives optimal concentration at 97 +/- 7 percent "
         f"untilting; their pole, computed from the formation mean direction, is {ELSTON_POLE[L8]}. "),
    L2P: ("Paleomagnetic pole for the Purcell Lava (Nicol Creek Formation), northwestern Montana, "
          "southeastern British Columbia and southwestern Alberta, from the localities of Elston "
          "et al. (2002), including the Evans et al. (1975) North Kootenay Pass locality mean. "
          "Fisher mean of the polarity-unified tilt-corrected VGPs of all fifteen direction "
          "groups except the vertical-axis rotated Bull River locality (PLbur) and the 1960s "
          "Whistler Mountain result. This includes the five steeper direction groups that the "
          "authors interpret as a secondary magnetization carried by magnetite and pyrrhotite "
          "(unblocking below 600 C) and acquired during later Belt-Purcell deposition, whereas "
          "the shallow groups are carried by hematite unblocking above 650 C. At five localities "
          "both groups occur in different specimens or sites; the normal-polarity groups at "
          "Blacktail Creek and Rexford are far from antipodal to the reverse groups. The authors' "
          "primary pole (ten shallow groups) is a separate row of this location; their overprint "
          "mean of the five steep groups is D = 223.9, I = 55.8 (alpha95 11.6), pole 3.4N 210.0E "
          "(A95 14.1), with optimal untilting at 82 +/- 10 percent. "),
    L2: ("Paleomagnetic pole for red beds near the base of the Snowslip Formation, western "
         "Montana (Elston et al., 2002). Fisher mean of the polarity-unified tilt-corrected VGPs "
         "of the nine accepted localities; normal polarity occurs only at Poorman Creek at the "
         "base of the formation. Purple beds at Flint Creek (lower) and Trail Gulch and in the "
         "underlying Helena Formation at Trail Gulch carry steeper, clockwise-rotated normal "
         "directions that the authors interpret as postdepositional overprints; they are "
         "excluded (the authors' overprint mean of these three localities is D = 256.7, "
         "I = 39.2, alpha95 11.4). The fold test of the authors gives optimal concentration at "
         "100 +/- 6 percent untilting; their pole, computed from the formation mean direction, "
         f"is {ELSTON_POLE[L2]}. "),
    L1: ("Paleomagnetic pole for the Spokane Formation (Grinnell Formation), Montana and "
         "southeastern British Columbia, from the localities of Elston et al. (2002) and the "
         "Glacier National Park locality mean of Vitorello and Van der Voo (1977). Locality "
         "directions are bimodal: a shallow group that the authors take as primary and a steeper "
         "group they interpret as a pretilting overprint carried by magnetite formed during deep "
         "burial. This pole is the Fisher mean of the tilt-corrected VGPs of both groups (fifteen "
         "localities), excluding the rotated localities Wolf Creek site 1 and Avalanche Creek, "
         "the scattered Syncline Bk locality and 1960s results. It includes Stryker (Ss) and "
         "Little Prickly Pear (Slpp), which the authors describe as having discordant, "
         "rotated declinations and omit from their overprint mean. All localities are of normal "
         "polarity in the authors' convention. The authors' primary pole (eight shallow "
         "localities) is a separate row of this location; their overprint mean of five steep "
         "localities is D = 207.3, I = 46.0 (alpha95 6.2; optimal untilting 117 +/- 16 percent) "
         "and their combined mean of thirteen localities D = 206.6, I = 32.3 (alpha95 7.1), "
         "whose optimal concentration at 117 +/- 7 percent untilting the authors take as "
         "evidence of two populations. "),
}
for L, txt in [(L7, 'the Bonner Quartzite, western Montana and southeastern British Columbia'),
               (L6, 'the upper member of the Mount Shields Formation, western Montana and southwestern Alberta'),
               (L5, 'the middle member of the Mount Shields Formation, western Montana and southeastern British Columbia'),
               (L4, 'the lower member of the Mount Shields Formation, western Montana'),
               (L3, 'the Shepard Formation, western Montana and southwestern Alberta')]:
    DESC[L] = (f"Paleomagnetic pole for {txt} (Elston et al., 2002). Fisher mean of the "
               f"polarity-unified tilt-corrected VGPs of the localities accepted by the authors "
               f"(their Table 3 selection); the authors' published pole, computed from the "
               f"formation mean direction, is {ELSTON_POLE[L]}. ")
STATE = {L9: 'Montana', L8: 'Montana', L4: None}
COUNTRY = {L9: 'United States of America', L8: 'United States of America'}
FOLD = {L8: 'F+', L2: 'F+', L5: 'F+', L4: 'F+'}


def location_row(L, names, rname, comp, desc, south=True, fold=None):
    s = sub(names)
    p, d = mean_pole(s, south), mean_dir(s)
    _, lo, hi = AGES[L]
    # only the graded compilation poles (the main row of their location) carry a nominal age
    age = NOMINAL.get(L) if comp == 'characteristic' else None
    allsites = sites[sites['location'] == L]
    cits = [doi(D_ELSTON)] + sorted({doi(c) for c in (D_EV75, D_VV77)
                                     if s['citations'].str.contains(c, regex=False).any()})
    mcs = sorted(set(':'.join(s['method_codes']).split(':')),
                 key=lambda c: ({'SO': 0, 'LP': 1, 'DE': 2}.get(c[:2], 3), c))
    mc = ':'.join(mcs + ['DE-VGP'] + (['ST-F'] if fold else []))
    return {
        'location': L, 'location_type': 'Region', 'result_name': rname, 'result_type': 'a',
        'result_quality': 'g', 'sites': ':'.join(names), 'method_codes': mc,
        'citations': ':'.join(cits),
        'geologic_classes': s['geologic_classes'].iloc[0],
        'lithologies': ':'.join(sorted(set(':'.join(s['lithologies']).split(':')))),
        'formations': ':'.join(sorted({f for f in s['formation'] if f})),
        'members': MEMBER_OF.get(L),
        'lat_s': s['lat'].min(), 'lat_n': s['lat'].max(),
        'lon_w': s['lon'].min(), 'lon_e': s['lon'].max(),
        'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
        'dir_tilt_correction': 100,
        'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
        'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1), 'dir_n_sites': int(d['n']),
        'fold_test': fold,
        'pole_comp_name': comp, 'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
        'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
        'pole_n_sites': int(p['n']),
        'pole_reversed_perc': reversed_perc(names),
        'state_province': STATE.get(L), 'country': COUNTRY.get(L),
        'description': (desc + COMMON).strip(), **GEOG}


MEMBER_OF = {L6: 'upper member', L5: 'middle member', L4: 'lower member'}
NAMES = {L9: 'Pilcher, Garnet Range and Libby formations', L8: 'McNamara Formation',
         L7: 'Bonner Quartzite', L6: 'Mount Shields Formation upper member',
         L5: 'Mount Shields Formation middle member', L4: 'Mount Shields Formation lower member',
         L3: 'Shepard Formation', L2P: 'Purcell Lava', L2: 'Snowslip Formation', L1: 'Spokane Formation'}
# Basis of the age bracket where it is not just the dates of the ages table
AGE_BASIS = {
    L9: ('Age bracket: from the U-Pb date of Evans et al. (2000) in the ages table and the '
         'U-Pb date on an intrusion lower in the section of Doughty and Chamberlain (1996).'),
    L8: ('Age bracket: from the U-Pb date of Evans et al. (2000) in the ages table and the '
         'U-Pb date on an intrusion lower in the section of Doughty and Chamberlain (1996).'),
    L2P: 'Age bracket: from U-Pb dates on the Purcell Lava.',
    L2: ('Age bracket: between the U-Pb date on the underlying Helena Formation tuff (ages '
         'table) and U-Pb dates on the overlying Purcell Lava.'),
}


def all_sites_row(L):
    """Location row without a result listing every site, when some sites are in no pole."""
    allsites = sites[sites['location'] == L]
    names = list(dict.fromkeys(allsites['site']))
    out = [n for n in names if n not in MAIN[L]]
    if not out:
        return None
    age, lo, hi = AGES[L]
    cits = [doi(D_ELSTON)] + sorted({doi(c) for c in (D_EV75, D_VV77)
                                     if allsites['citations'].str.contains(c, regex=False).any()})
    return {
        'location': L, 'location_type': 'Region', 'sites': ':'.join(names),
        'citations': ':'.join(cits),
        'geologic_classes': ':'.join(sorted(set(allsites['geologic_classes']))),
        'lithologies': ':'.join(sorted(set(':'.join(allsites['lithologies']).split(':')))),
        'formations': ':'.join(sorted({f for f in allsites['formation'] if f})),
        'members': MEMBER_OF.get(L),
        'lat_s': allsites['lat'].min(), 'lat_n': allsites['lat'].max(),
        'lon_w': allsites['lon'].min(), 'lon_e': allsites['lon'].max(),
        'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
        'state_province': STATE.get(L), 'country': COUNTRY.get(L),
        'description': (f'{NAMES[L]}: all localities of Elston et al. (2002, Table 1) assigned to '
                        f'this result. Not in the pole of this location: {", ".join(out)}, with '
                        'the reason in each site description. ' + AGE_BASIS.get(
                            L, 'Age bracket: the bounding U-Pb dates in the ages table.')),
        **GEOG}


loc_rows = []
for L in (L9, L8, L7, L6, L5, L4, L3, L2P, L2, L1):
    row = all_sites_row(L)
    if row is not None:
        loc_rows.append(row)
    nominal = f' ca. {NOMINAL[L]} Ma' if L in NOMINAL else ''
    loc_rows.append(location_row(L, MAIN[L], f'{NAMES[L]}{nominal} pole', 'characteristic',
                                 DESC[L], fold=FOLD.get(L)))
    if L == L2P:
        loc_rows.append(location_row(
            L, PL_PRIMARY, 'Purcell Lava primary (hematite) pole of Elston et al. (2002)',
            'primary', "Paleomagnetic pole for the Purcell Lava from the ten shallow, hematite-held "
            "direction groups that Elston et al. (2002) interpret as its primary magnetization "
            "(their Table 3 primary mean): Fisher mean of their tilt-corrected VGPs. The fold "
            "test of the authors gives optimal concentration at 100 +/- 4 percent untilting; "
            "their pole, computed from the mean direction, is -23.6/215.6, A95 4.8. ",
            fold='F+'))
    if L == L1:
        loc_rows.append(location_row(
            L, SP_PRIMARY, 'Spokane Formation primary pole of Elston et al. (2002)',
            'primary', "Paleomagnetic pole for the Spokane Formation from the eight "
            "shallow-inclination localities that Elston et al. (2002) take as its primary "
            "magnetization (their Table 3 primary mean): Fisher mean of their tilt-corrected "
            "VGPs. The fold test of the authors gives optimal concentration at 105 +/- 7 percent "
            "untilting; their pole, computed from the mean direction, is -24.8/215.5, A95 4.7. ",
            fold='F+'))
locs = pd.DataFrame(loc_rows)
for c in ('pole_n_sites', 'dir_n_sites'):
    locs[c] = locs[c].astype('Int64')

# The compilation poles of Swanson-Hysell et al. (2026): pole lat, lon, A95, N sites and the
# mean direction (dec, inc) of each main row, as exported by the pole notebooks
EXPECT = {L9: (-20.6, 217.6, 7.9, 4, 28.4, -32.5), L8: (-14.3, 210.2, 7.9, 10, 37.2, -36.6),
          L2P: (-13.6, 215.5, 8.2, 15, 30.4, -36.2), L2: (-25.2, 212.1, 3.3, 9, 30.9, -20.6),
          L1: (-16.4, 216.1, 7.3, 15, 210.6, 34.6)}
for L, exp in EXPECT.items():
    r = locs[(locs['location'] == L) & (locs['pole_comp_name'] == 'characteristic')].iloc[0]
    got = (r['pole_lat'], r['pole_lon'], r['pole_alpha95'], r['pole_n_sites'], r['dir_dec'],
           r['dir_inc'])
    assert got == exp, (L, got)

# ---- ages table: published dates that bound the formations --------------------------------
EV1401 = (1401, 3.0, 'GM-UPB:GM-SHRIMP', D_EV00,
          'U-Pb zircon SHRIMP age, weighted mean 207Pb/206Pb age of 16 grains, of a tuff (sample '
          '97KE036A) in the 1 m transition zone between the Bonner Quartzite and the Libby '
          'Formation west of Libby, Montana: 1401 +/- 6 Ma (95% confidence; Evans et al., 2000)')
EV1443 = (1443, 3.5, 'GM-UPB:GM-SHRIMP:GM-UPB-CC', D_EV00,
          'U-Pb zircon SHRIMP concordia age of a porphyritic rhyolite to quartz latite flow '
          '(sample ETR-Yaak-1) in the upper part of the Purcell Lava, Yaak River region, Montana: '
          '1443 +/- 7 Ma (95% confidence; Evans et al., 2000)')
EV1454 = (1454, 4.5, 'GM-UPB:GM-SHRIMP', D_EV00,
          'U-Pb zircon SHRIMP age, weighted mean 207Pb/206Pb age of 17 grains, of a metatuff '
          '(K-bentonite; sample 71-O-19) in the upper Helena Formation ca. 65 m below the base '
          'of the Snowslip Formation, Logan Pass, Glacier National Park: 1454 +/- 9 Ma (95% '
          'confidence; Evans et al., 2000)')
SE1469 = (1468.8, 1.25, 'GM-UPB:GM-UPB-CC-T0', D_SE98,
          'U-Pb zircon ID-TIMS upper-intercept age of the Plains sill, which intruded wet, '
          'unconsolidated Prichard Formation sediments below the Spokane Formation: 1468.8 +/- 2.5 '
          'Ma (2 sigma; Sears et al., 1998)')
AGE_ROWS = [(L9, EV1401), (L8, EV1401), (L2P, EV1443), (L2, EV1454), (L2, EV1443),
            (L1, SE1469), (L1, EV1454)]
for L in (L7, L6, L5, L4, L3):
    AGE_ROWS += [(L, EV1401), (L, EV1443)]
ages = pd.DataFrame([{
    'location': L, 'age': a, 'age_sigma': s, 'age_unit': 'Ma', 'method_codes': mc,
    'citations': c, 'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
    'timescale_period': 'Calymmian', 'description': d} for L, (a, s, mc, c, d) in AGE_ROWS])


# ---- write ------------------------------------------------------------------------
def to_text(df, kind):
    """Tab-delimited MagIC table; written directly so that quoted DOIs are not re-escaped."""
    cols = list(df.columns)
    out = [f'tab delimited\t{kind}', '\t'.join(cols)]
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if v is None or v is pd.NA or (isinstance(v, float) and np.isnan(v)):
                vals.append('')
            elif isinstance(v, float) and v == int(v) and c in (
                    'age', 'age_low', 'age_high', 'dir_tilt_correction', 'dir_n_specimens',
                    'dir_n_samples', 'dir_n_sites', 'pole_n_sites'):
                vals.append(str(int(v)))
            else:
                vals.append(str(v))
        assert not any('\t' in x or '\n' in x for x in vals)
        out.append('\t'.join(vals))
    return '\n'.join(out) + '\n'


for df in (sites, locs, ages):
    for c in df.columns:
        if df[c].dtype == object:
            assert not df[c].astype(str).str.contains("'\"'|\"\"", regex=True).any()
    if 'description' in df:
        assert not df['description'].str.contains('"').any()

stamp = date.today().strftime('%d.%b.%Y')
for L, folder in FOLDER.items():
    out = os.path.join(DATA, folder)
    for df, kind in ((sites, 'sites'), (locs, 'locations'), (ages, 'ages')):
        part = df[df['location'] == L]
        with open(os.path.join(out, f'{kind}.txt'), 'w', encoding='utf-8') as f:
            f.write(to_text(part, kind))
combined = os.path.join(DATA, '1458_Spokane', f'Elston2002_Belt-Purcell_Supergroup_{stamp}.txt')
with open(combined, 'w', encoding='utf-8') as f:
    f.write(to_text(locs, 'locations') + '>>>>>>>>>>\n' + to_text(sites, 'sites') +
            '>>>>>>>>>>\n' + to_text(ages, 'ages'))

print(f'\nsites {len(sites)} rows ({sites["site"].nunique()} sites), locations {len(locs)}, '
      f'ages {len(ages)}')
for r in (r for r in loc_rows if 'pole_lat' in r):
    print(f"  {r['result_name'][:66]:66s} {r['pole_lat']:6.1f} {r['pole_lon']:6.1f} "
          f"A95 {r['pole_alpha95']:4.1f} K {r['pole_k']:6.1f} N {r['pole_n_sites']:2d} "
          f"rev% {r['pole_reversed_perc']:4.1f} | dir {r['dir_dec']}/{r['dir_inc']} "
          f"a95 {r['dir_alpha95']} k {r['dir_k']}")

for L, folder in FOLDER.items():
    for df, kind in ((sites, 'sites'), (locs, 'locations'), (ages, 'ages')):
        with open(os.path.join(DATA, folder, f'{kind}.txt'), encoding='utf-8') as f:
            assert f.read() == to_text(df[df['location'] == L], kind)
print('per-folder tables identical to the combined-file rows of their location')

from validate_magic_contribution import validate_upload_file  # noqa: E402
print(validate_upload_file(combined, tables=['locations', 'sites', 'ages'], server=True))
