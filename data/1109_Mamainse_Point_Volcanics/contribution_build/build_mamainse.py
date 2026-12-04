"""Build the MagIC contribution for the Mamainse Point lava flows of Swanson-Hysell et al. (2014).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026), which recalculates each pole from site-level data.

Swanson-Hysell, N. L., Burgess, S. D., Maloof, A. C., & Bowring, S. A. (2014). Magmatic
activity and plate motion during the latent stage of Midcontinent Rift development.
Geology 42, 475-478. doi:10.1130/G35271.1 (GSA Data Repository item 2014164)

Swanson-Hysell, N. L., Maloof, A. C., Weiss, B. P., & Evans, D. A. D. (2009). No asymmetry in
geomagnetic reversals recorded by 1.1-billion-year-old Keweenawan basalts. Nature Geoscience
2, 713-717. doi:10.1038/ngeo622 (72 of the 99 flows were first reported here)

Ages: Swanson-Hysell, N. L., Ramezani, J., Fairchild, L. M., & Rose, I. R. (2019). Failed
rifting and fast drifting: Midcontinent Rift development, Laurentia's rapid motion and the
driver of Grenvillian orogenesis. GSA Bulletin 131, 913-940. doi:10.1130/B31944.1 (Table 1,
Flour Bay tuff; Table 3, the pole ages and brackets used here). Uncertainties are 2 sigma;
age_sigma is 1 sigma.

Sources and checks
------------------
- Table DR2 (Data Repository pp. 5-6; 99 flow means with section and composite meter level,
  n, geographic and tilt-corrected directions, alpha95, kappa, fit used, demagnetization
  method and first reference) is transcribed in SH2014a_TableDR2_verified.csv from the
  vector-text PDF, checked against the page image.
- Site coordinates (WGS84) are from Data/Mamainse_Point_data.csv of the authors' repository
  github.com/Swanson-Hysell/2014_Swanson-Hysell-et-al_Mamainse (copy:
  SH2014a_github_Mamainse_Point_data.csv); the paper does not tabulate them.
- Table DR3 (poles), Table DR1 (U-Pb data), the Data Repository text (reversal tests) and the
  2009 Supplementary Information (S1.3, conglomerate tests).
- The earlier MagIC version of this contribution (16333; copy magic_contribution_16333.txt)
  agrees with Table DR2 for every flow direction (asserted below). Its VGPs are replaced: in
  it the VGPs of eight flows of the Flour Bay zone belong to other flows (MP46(0.0 to 7.0) and
  MP214(130.5 to 151.5), MP46(7.0 to 8.0) and MP214(157.0 to 165.0), MP50(0.9 to 12.1) and
  MP49(0.0 to 1.7), MP50(12.1 to 15.1) and MP49(1.7 to 5.6) carry each other's VGP), and the
  VGPs of reversed flows are stored at the northern antipode. Here every VGP is calculated
  from the tilt-corrected direction at the site coordinates and is given in the hemisphere of
  the observed polarity; the other 91 agree with the earlier values to 0.01 deg up to the
  antipode (asserted below).
- Site names follow Table DR2, including 'MP121(23.3 to24.4)'.

Structure and interpretation
----------------------------
- Each flow is assigned to the stratigraphic-interval pole to which it contributes (Table DR3),
  by composite meter level h:
      Mamainse lower R1   h < 600 m                  24 flows, all reversed (older Alona Bay R)
      Mamainse lower R2   1070 < h < 1350 m          14 flows, all reversed (younger Alona Bay R)
      Mamainse Flour Bay  1350-1810 or 1860-2100 m   14 normal + 10 reversed (Flour Bay N and R)
      Mamainse upper N    h > 2400 m                 34 flows, all normal (Portage Lake N)
  No flows lie at 600-1070 m or 2100-2400 m. Polarity-zone names are those of Swanson-Hysell et
  al. (2019).
- The four poles record the progressive decrease in inclination through the succession, which
  the authors interpret as rapid equatorward motion of Laurentia; each is a pole of the
  compilation. The variant upper N pole excluding the MP306 section is given in the upper N
  description rather than as a separate pole.
- Each pole is the Fisher mean of the polarity-unified tilt-corrected flow VGPs, reported in
  the northern hemisphere as in Table DR3. Location mean directions are in the observed
  (majority) polarity.
- The three flows marked with a dagger in Table DR2 (1820, 1833 and 1858 m, at the top of the
  lower normal zone; an anomalous declination grouping that may be transitional or an
  excursion, excluded by the authors) are result_quality 'b' rows of 'Mamainse Flour Bay';
  that location therefore starts with a row listing all its flows (no pole), followed by its
  pole row.
- 'Mamainse Point' is an umbrella location for the whole succession (all 99 flows, no pole);
  its age bracket spans those of the four poles. It is the first location row.
- dir_nrm_origin is 'p' on every flow row: the authors interpret the magnetite and deuteric
  hematite remanences as primary, and the three excluded flows as records of the field during
  a transition or excursion.
- Geographic-coordinate directions from Table DR2 are included as rows with
  dir_tilt_correction = 0 (no VGP).
- Field tests (structured columns only for positive tests the authors report):
  conglomerate_test G+ on R1, R2 and Flour Bay, whose flows lie below the basalt clast
  conglomerate (MP45) and the great conglomerate (MP201) that carry the tested clasts; not on
  upper N, which overlies both. reversal_test Rb (McFadden and McElhinny, 1990, class B) on R2
  (5 flows below v 5 above the lowermost reversal), Flour Bay (14 lower N v 10 upper R flows)
  and upper N (10 upper R flows v the 27 flows of the first 1000 m above the great
  conglomerate).
- Ages are those of the compilation (Swanson-Hysell et al., 2019, Table 3): lower R1 1109
  (1106-1112), lower R2 1105 (1100.4-1109), Flour Bay 1100.36 (1100.11-1100.61), upper N 1094
  (1090-1100) Ma. The four pole rows carry the nominal age with its bracket; flow rows and the
  rows without a pole carry the bracket only. The ages table holds the measured dates: the Flour Bay tuff CA-ID-TIMS
  206Pb/238U date and the Davis et al. (1995) 207Pb/206Pb date on a felsic intrusion within the
  lower reversed zone (a minimum age).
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

INCLUDE_GEOGRAPHIC = True     # DR2 geographic-coordinate rows (dir_tilt_correction = 0)

DOI14, DOI09, DOI19 = '10.1130/G35271.1', '10.1038/ngeo622', '10.1130/B31944.1'

R1, R2, FB, UN, ALL = ('Mamainse lower R1', 'Mamainse lower R2', 'Mamainse Flour Bay',
                       'Mamainse upper N', 'Mamainse Point')
# nominal age, age_low, age_high (Swanson-Hysell et al., 2019, Table 3)
AGES = {R1: (1109, 1106, 1112), R2: (1105, 1100.4, 1109),
        FB: (1100.36, 1100.11, 1100.61), UN: (1094, 1090, 1100)}
# published poles (Table DR3): plon, plat, A95, N
TABLE_DR3 = {R1: (227.0, 49.5, 5.3, 24), R2: (205.2, 37.5, 4.5, 14),
             FB: (189.7, 36.1, 4.9, 24), UN: (183.2, 31.2, 2.5, 34)}
GPMDB = {R1: 9510, R2: 9511, FB: 9512, UN: 9513}


def zone(h):
    """Pole group for a composite stratigraphic level (m), following Table DR3."""
    if h < 600:
        return R1
    if 1070 < h < 1350:
        return R2
    if 1350 < h < 1810 or 1860 < h < 2100:
        return FB
    if h > 2400:
        return UN
    return None


src = pd.read_csv(os.path.join(HERE, 'SH2014a_TableDR2_verified.csv'))
assert len(src) == 99

FIT_TEXT = {
    ('mag', 'thermal'): 'Flow mean of magnetite-component fits (thermal steps, typically 500-575 C).',
    ('mag', 'AF'): 'Flow mean of magnetite-component fits (alternating-field steps below 170 mT).',
    ('hem', 'thermal'): ('Flow mean of hematite-component fits (highest thermal steps, typically '
                         '640-675 C); the authors interpret the hematite as deuteric, formed during '
                         'initial cooling, and recording the same field as the magnetite.'),
    ('mag/hem', 'thermal'): 'Flow mean combining magnetite- and hematite-component fits.',
    ('mag/hem', 'AF'): ('Flow mean combining magnetite- and hematite-component fits '
                        '(demagnetization method tabulated as alternating field).'),
}

rows = []
for r in src.itertuples():
    loc = zone(r.composite_meter_level)
    trans = bool(r.dagger_transitional)
    if trans:
        assert loc is None and 1810 < r.composite_meter_level < 1860
        loc = FB
    assert loc is not None, r.site
    age, age_lo, age_hi = AGES[loc]
    new_2014 = r.reference == 'this paper'
    cit = DOI14 if new_2014 else f'{DOI14}:{DOI09}'
    lp = 'LP-DIR-T' if r.demag_method == 'thermal' else 'LP-DIR-AF'
    mc = f'FS-C-DRILL:SO-SUN:SO-MAG:{lp}:DE-BFL:DE-FM'
    desc = [f'Lava flow, Mamainse Point Formation, stratigraphic section {r.strat_section}.',
            FIT_TEXT[(r.fit_used, r.demag_method)]]
    if r.reference == 'this paper':
        desc.append('Flow first reported by Swanson-Hysell et al. (2014).')
    elif r.reference.startswith('S.-H. et al., 2009 and'):
        desc.append('Flow first reported by Swanson-Hysell et al. (2009) from 2 samples; '
                    'the mean now includes additional samples (Swanson-Hysell et al., 2014).')
    else:
        desc.append('Flow first reported by Swanson-Hysell et al. (2009).')
    if r.strat_section == 'MP214' and not new_2014:
        desc.append('Tilt correction updated from Swanson-Hysell et al. (2009) using additional '
                    'bedding measurements.')
    if trans:
        desc.append('This flow is not included in a pole: it is one of three flows at the top of '
                    'the lower normal polarity zone with an anomalous declination grouping, which '
                    'the authors note may be transitional directions or associated with an '
                    'excursion and did not include in their statistical analysis.')
    base = {
        'site': r.site, 'location': loc, 'result_type': 'i',
        'result_quality': 'b' if trans else 'g', 'method_codes': mc, 'citations': cit,
        'geologic_classes': 'Extrusive', 'geologic_types': 'Lava Flow', 'lithologies': 'Basalt',
        'lat': r.site_lat, 'lon': r.site_lon_E, 'height': r.composite_meter_level,
        'age_low': age_lo, 'age_high': age_hi, 'age_unit': 'Ma',
        'dir_nrm_origin': 'p', 'dir_n_samples': r.n, 'dir_alpha95': r.alpha95, 'dir_k': r.kappa,
        'dir_polarity': '' if trans else ('r' if r.I_tc < 0 else 'n'),
        'description': ' '.join(desc),
    }
    plon, plat, dp, dm = pmag.dia_vgp(r.D_tc, r.I_tc, r.alpha95, r.site_lat, r.site_lon_E)
    tc = dict(base, dir_tilt_correction=100, dir_dec=r.D_tc, dir_inc=r.I_tc,
              vgp_lat=round(plat, 2), vgp_lon=round(plon, 2),
              vgp_dp=round(dp, 1), vgp_dm=round(dm, 1))
    rows.append(tc)
    if INCLUDE_GEOGRAPHIC:
        rows.append(dict(base, dir_tilt_correction=0, dir_dec=r.D_geo, dir_inc=r.I_geo))

COLS = ['site', 'location', 'result_type', 'result_quality', 'method_codes', 'citations',
        'geologic_classes', 'geologic_types', 'lithologies', 'lat', 'lon', 'height',
        'age_low', 'age_high', 'age_unit', 'dir_tilt_correction', 'dir_nrm_origin', 'dir_dec',
        'dir_inc', 'dir_alpha95', 'dir_k', 'dir_n_samples', 'dir_polarity', 'vgp_lat', 'vgp_lon',
        'vgp_dp', 'vgp_dm', 'description']
sites = pd.DataFrame(rows)[COLS]

# ---- check against the earlier MagIC version (16333): directions identical; VGPs
# identical up to the antipode except the eight flows whose VGPs were interchanged -------
import io
raw = open(os.path.join(HERE, 'magic_contribution_16333.txt'), encoding='utf-8-sig').read()
old = pd.read_csv(io.StringIO(raw.replace('\r\n', '\n').split('>>>>>>>>>>\n')[2]),
                  sep='\t', header=1).set_index('site')
tcs = sites[sites['dir_tilt_correction'] == 100].set_index('site')
assert (tcs.loc[old.index, 'dir_dec'] == old['dir_dec']).all()
assert (tcs.loc[old.index, 'dir_inc'] == old['dir_inc']).all()
flat = np.where(tcs.loc[old.index, 'dir_inc'] < 0, -tcs.loc[old.index, 'vgp_lat'],
                tcs.loc[old.index, 'vgp_lat'])
SWAPPED = {'MP46(0.0 to 7.0)', 'MP46(7.0 to 8.0)', 'MP214(130.5 to 151.5)',
           'MP214(157.0 to 165.0)', 'MP50(0.9 to 12.1)', 'MP50(12.1 to 15.1)',
           'MP49(0.0 to 1.7)', 'MP49(1.7 to 5.6)'}
bad = set(old.index[np.abs(flat - old['vgp_lat'].values) > 0.02])
assert bad == SWAPPED, bad

# ---- poles -------------------------------------------------------------------
good_tc = sites[(sites['dir_tilt_correction'] == 100) & (sites['result_quality'] == 'g')]


def unified_pole(sub):
    """Fisher mean of polarity-unified VGPs in the northern (Table DR3) hemisphere."""
    blk = pmag.flip(ipmag.make_di_block(sub['vgp_lon'].tolist(), sub['vgp_lat'].tolist()),
                    combine=True)
    p = ipmag.fisher_mean(di_block=blk)
    if p['inc'] < 0:
        p = ipmag.fisher_mean(di_block=ipmag.do_flip(di_block=blk))
    return p


def majority_dir(sub):
    """Fisher mean of site directions in the observed majority polarity."""
    rev = sub['dir_inc'] < 0
    flip_mask = rev if rev.sum() <= len(sub) / 2 else ~rev
    decs = np.where(flip_mask, (sub['dir_dec'] + 180) % 360, sub['dir_dec'])
    incs = np.where(flip_mask, -sub['dir_inc'], sub['dir_inc'])
    return ipmag.fisher_mean(di_block=ipmag.make_di_block(list(decs), list(incs)))


SITE_MC_ALL = 'FS-C-DRILL:SO-SUN:SO-MAG:LP-DIR-AF:LP-DIR-T:DE-BFL:DE-FM'
GEOG = dict(continent_ocean='North America', country='Canada', state_province='Ontario',
            terranes='Laurentia')
COMMON_METHODS = (
    'The characteristic remanence is carried by magnetite and, in some flows, by hematite '
    'interpreted as deuteric; flow means are Fisher means of principal-component fits through '
    'magnetite (thermal 500-575 C or alternating field below 170 mT) or hematite (thermal '
    '640-675 C) unblocking ranges, and directions are corrected for the tilt of the '
    'succession. ')
CONGLOMERATE = (
    'Conglomerate tests on basalt clasts from the basalt clast conglomerate (site MP45) and '
    'the great conglomerate (site MP201) are positive for both magnetite and hematite '
    'components (Swanson-Hysell et al., 2009), showing that the flow magnetizations were '
    'acquired before erosion of the flows. ')

LOCS = [
    dict(location=R1, rname='Mamainse Point lower R pole 1', mc=SITE_MC_ALL + ':DE-VGP:ST-G',
         cit=f'{DOI14}:{DOI09}:{DOI19}', congl='G+', rev=None,
         desc=(
             'Paleomagnetic pole from lava flows of the lowermost ca. 600 m of the Mamainse '
             'Point succession, eastern Lake Superior (older part of the Alona Bay '
             'reversed-polarity zone; lower R pole 1 of Swanson-Hysell et al., 2014, Table DR3). '
             'The pole is the Fisher mean of the tilt-corrected flow virtual geomagnetic poles, '
             'reported at the northern-hemisphere antipode as in the paper. ' + COMMON_METHODS
             + CONGLOMERATE +
             'The flows are not directly dated. Their VGPs pass tests for a common mean with '
             'those of the Siemens Creek Formation volcanics (Palmer and Halls, 1986), which '
             'are older than a U-Pb date of 1107.3 +/- 1.7 Ma on the overlying Kallander Creek '
             'Formation (Davis and Green, 1997), and the authors assign the pole an age older '
             'than 1107 +/- 2 Ma; the age bracket follows Swanson-Hysell et al. (2019). A felsic '
             'unit dated at 1096.2 +/- 1.9 Ma within the lower reversed zone is intrusive and '
             'gives only a minimum age.')),
    dict(location=R2, rname='Mamainse Point lower R pole 2', mc=SITE_MC_ALL + ':DE-VGP:ST-G:ST-R',
         cit=f'{DOI14}:{DOI09}:{DOI19}', congl='G+', rev='Rb',
         desc=(
             'Paleomagnetic pole from reversed-polarity lava flows between ca. 1080 and 1300 m '
             'in the Mamainse Point succession, below the basalt clast conglomerate (younger '
             'part of the Alona Bay reversed-polarity zone; lower R pole 2 of Swanson-Hysell et '
             'al., 2014, Table DR3). The pole is the Fisher mean of the tilt-corrected flow '
             'virtual geomagnetic poles, reported at the northern-hemisphere antipode as in the '
             'paper. ' + COMMON_METHODS + CONGLOMERATE +
             'A reversal test between the five flows below and the five flows above the '
             'lowermost reversal (across the basalt clast conglomerate) is positive with a B '
             'classification (critical angle 9.7 degrees); the authors note that including more '
             'flows from further above and below gives negative tests, as expected from the '
             'progressive decrease in inclination through the succession. The flows are not '
             'directly dated; the authors assign an age of ca. 1105 +/- 2 Ma by comparison with '
             'Osler Volcanic Group data, and the flows are older than the 1100.36 +/- 0.25 Ma '
             'Flour Bay tuff higher in the succession; the age bracket follows Swanson-Hysell '
             'et al. (2019).')),
    dict(location=FB, rname='Mamainse Point lower N and upper R pole',
         mc=SITE_MC_ALL + ':DE-VGP:ST-G:ST-R', cit=f'{DOI14}:{DOI09}:{DOI19}',
         congl='G+', rev='Rb',
         desc=(
             'Dual-polarity paleomagnetic pole from lava flows of the lower normal (Flour Bay '
             'normal) and upper reversed (Flour Bay reversed) polarity zones of the Mamainse '
             'Point succession, between the basalt clast conglomerate and the great '
             'conglomerate (lower N and upper R pole of Swanson-Hysell et al., 2014, Table DR3). '
             'The pole is the Fisher mean of the tilt-corrected flow virtual geomagnetic poles '
             'after unifying polarity, reported in the northern hemisphere. Three flows at the '
             'top of the lower normal zone with an anomalous declination grouping, which may be '
             'transitional or associated with an excursion, are included as rows flagged b and '
             'are excluded from the pole, as by the authors. ' + COMMON_METHODS + CONGLOMERATE +
             'A reversal test between all flows of the lower normal zone and all flows of the '
             'upper reversed zone is positive with a B classification. A crystal-rich tuff '
             'within the upper reversed zone (the Flour Bay tuff) gives the CA-ID-TIMS '
             '206Pb/238U zircon date (ages table) that the authors use as the age '
             'constraint on this pole; the age bracket is the 2-sigma analytical uncertainty '
             'of that date (Swanson-Hysell et al., 2019), although the pole averages flows '
             'from below and above the tuff.')),
    dict(location=UN, rname='Mamainse Point upper N (all) pole', mc=SITE_MC_ALL + ':DE-VGP:ST-R',
         cit=f'{DOI14}:{DOI09}:{DOI19}', congl=None, rev='Rb',
         desc=(
             'Paleomagnetic pole from normal-polarity lava flows above the ca. 300 m thick great '
             'conglomerate at Mamainse Point (Portage Lake normal-polarity zone; upper N (all) '
             'pole of Swanson-Hysell et al., 2014, Table DR3). The pole is the Fisher mean of '
             'the tilt-corrected flow virtual geomagnetic poles of all flows, including the '
             'uppermost MP306 section, whose three highest flows have notably shallower '
             'inclinations; '
             'the authors also report a pole excluding the MP306 section (33.7 N, 183.1 E, A95 '
             '2.0, N = 27). ' + COMMON_METHODS +
             'A reversal test between the flows of the upper reversed zone and the 27 flows of '
             'the first 1000 m above the great conglomerate is positive with a B '
             'classification. The conglomerate tests of Swanson-Hysell et al. (2009) are on '
             'conglomerates below these flows. The flows are not directly dated; their VGPs '
             'pass tests for a common mean with North Shore Volcanic Group flows between the '
             '40th Avenue icelandite and the Palisade rhyolite, and the authors assign an age '
             'of ca. 1100 to 1095 Ma; they are younger than the 1100.36 +/- 0.25 Ma Flour Bay '
             'tuff below the great conglomerate. The age bracket follows Swanson-Hysell et al. '
             '(2019).')),
]

loc_rows = []
for L in LOCS:
    loc = L['location']
    sub = good_tc[good_tc['location'] == loc]
    p, d = unified_pole(sub), majority_dir(sub)
    tgt = TABLE_DR3[loc]
    assert (round(p['dec'], 1), round(p['inc'], 1), round(p['alpha95'], 1), p['n']) == tgt, (loc, p)
    age, lo, hi = AGES[loc]
    nrev = int((sub['dir_inc'] < 0).sum())
    r = {'location': loc, 'location_type': 'Land Section', 'result_name': L['rname'],
         'result_type': 'a', 'result_quality': 'g', 'sites': ':'.join(sub['site']),
         'method_codes': L['mc'], 'citations': L['cit'],
         'geologic_classes': 'Extrusive', 'lithologies': 'Basalt',
         'lat_s': sub['lat'].min(), 'lat_n': sub['lat'].max(),
         'lon_w': sub['lon'].min(), 'lon_e': sub['lon'].max(),
         'age': age, 'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
         'dir_tilt_correction': 100, 'dir_dec': round(d['dec'], 1), 'dir_inc': round(d['inc'], 1),
         'dir_alpha95': round(d['alpha95'], 1), 'dir_k': round(d['k'], 1),
         'dir_n_sites': int(d['n']),
         'dir_polarity': 'r' if nrev == len(sub) else ('n' if nrev == 0 else ''),
         'pole_lat': round(p['inc'], 1), 'pole_lon': round(p['dec'], 1),
         'pole_alpha95': round(p['alpha95'], 1), 'pole_k': round(p['k'], 1),
         'pole_n_sites': int(p['n']), 'pole_reversed_perc': round(100 * nrev / len(sub), 1),
         'conglomerate_test': L['congl'], 'reversal_test': L['rev'],
         'external_database_ids': f'GPMDB[{GPMDB[loc]}]',
         'description': L['desc']}
    r.update(GEOG)
    if loc == FB:
        fb_all = sites[(sites['dir_tilt_correction'] == 100) & (sites['location'] == FB)]
        loc_rows.append({
            'location': FB, 'location_type': 'Land Section', 'sites': ':'.join(fb_all['site']),
            'method_codes': SITE_MC_ALL, 'citations': f'{DOI14}:{DOI09}:{DOI19}',
            'geologic_classes': 'Extrusive', 'lithologies': 'Basalt',
            'lat_s': fb_all['lat'].min(), 'lat_n': fb_all['lat'].max(),
            'lon_w': fb_all['lon'].min(), 'lon_e': fb_all['lon'].max(),
            'age_low': lo, 'age_high': hi, 'age_unit': 'Ma',
            'description': (
                'All lava flows of the lower normal (Flour Bay normal) and upper reversed '
                '(Flour Bay reversed) polarity zones of the Mamainse Point succession, between '
                'the basalt clast conglomerate and the great conglomerate. Three flows at the '
                'top of the lower normal zone (at 1820, 1833 and 1858 m), with an anomalous '
                'declination grouping that may record a transition or excursion, are in no '
                'pole. The age bracket is that of the Flour Bay tuff date (ages table).'),
            **GEOG})
    loc_rows.append(r)

all_sites = sites[sites['dir_tilt_correction'] == 100]
loc_rows.insert(0, {
    'location': ALL, 'location_type': 'Land Section',
    'result_name': 'Mamainse Point succession (all flows)', 'result_type': 'a',
    'result_quality': 'g', 'sites': ':'.join(all_sites['site']),
    'method_codes': SITE_MC_ALL, 'citations': f'{DOI14}:{DOI09}:{DOI19}',
    'geologic_classes': 'Extrusive', 'lithologies': 'Basalt',
    'lat_s': all_sites['lat'].min(), 'lat_n': all_sites['lat'].max(),
    'lon_w': all_sites['lon'].min(), 'lon_e': all_sites['lon'].max(),
    'age_low': 1090, 'age_high': 1112, 'age_unit': 'Ma', 'dir_tilt_correction': 100,
    'description': (
        'The Mamainse Point succession of picritic to basaltic-andesite lava flows and '
        'interbedded conglomerates, eastern Lake Superior, Ontario (Midcontinent Rift). '
        'Paleomagnetic data from 99 flows (Swanson-Hysell et al., 2009, 2014) record three '
        'geomagnetic reversals and a progressive upward decrease in inclination that the '
        'authors interpret as rapid equatorward motion of Laurentia rather than reversal '
        'asymmetry. No single pole is calculated for the whole succession; poles are '
        'calculated for four stratigraphic intervals (locations Mamainse lower R1, Mamainse '
        'lower R2, Mamainse Flour Bay and Mamainse upper N). The age bracket spans the age '
        'brackets of those poles.'),
    **GEOG})
locs = pd.DataFrame(loc_rows)

# ---- ages table: measured dates only -----------------------------------------
ages = pd.DataFrame([
    {'location': FB, 'age': 1100.36, 'age_sigma': 0.125, 'age_unit': 'Ma',
     'method_codes': 'GM-UPB', 'citations': f'{DOI14}:{DOI19}',
     'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
     'timescale_period': 'Stenian',
     'description': (
         'CA-ID-TIMS weighted mean Th-corrected 206Pb/238U zircon date of the Flour Bay tuff '
         '(sample MP111-182; 47.0691 N, 84.7427 W), a crystal-rich tuff within the upper '
         'reversed polarity zone below the great conglomerate, exposed at low lake levels in '
         'Flour Bay: 1100.36 +/- 0.25/0.42/1.2 Ma (2 sigma; analytical / including tracer '
         'calibration / including decay-constant uncertainty), n = 9 of 12 single grains, MSWD '
         '= 1.4; three grains with older 206Pb/238U dates are interpreted as xenocrysts. '
         'age_sigma is half the 2-sigma analytical uncertainty. Weighted mean 207Pb/235U and '
         '207Pb/206Pb dates are 1100.82 +/- 0.31/0.33 Ma and 1101.51 +/- 0.64/0.69 Ma '
         '(1102.4 +/- 0.69 Ma with the legacy 238U/235U of 137.88). EARTHTIME ET535 or ET2535 '
         'tracer.')},
    {'location': ALL, 'age': 1096.2, 'age_low': 1094.3, 'age_high': 1098.1, 'age_unit': 'Ma',
     'method_codes': 'GM-PBPB', 'citations': DOI14,
     'timescale_eon': 'Proterozoic', 'timescale_era': 'Mesoproterozoic',
     'timescale_period': 'Stenian',
     'description': (
         '207Pb/206Pb zircon date of 1096.2 +/- 1.9 Ma (uncertainty level not stated) on a '
         'felsic unit within the lower reversed polarity zone, reported in an abstract by '
         'Davis, Green and Manson (1995, Institute on Lake Superior Geology Proceedings 41, '
         'part 1, p. 9-10) and discussed by Swanson-Hysell et al. (2014), who document a '
         'crosscutting relationship showing the unit is a felsic intrusion emplaced along a '
         'flow boundary. The date is therefore a minimum age for the lower reversed zone '
         'flows, not the age of the lavas.')},
])


# ---- write ---------------------------------------------------------------------
def fmt(df):
    """Drop empty columns; write floats without trailing '.0' (MagIC integer columns)."""
    df = df.dropna(axis=1, how='all').copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f':
            df[c] = df[c].map(lambda x: '' if pd.isna(x) else f'{x:.10g}')
    return df.fillna('')


def table_text(df, kind):
    return f'tab delimited\t{kind}\n' + fmt(df).to_csv(sep='\t', index=False,
                                                       lineterminator='\n')


TABLES = (('locations', locs), ('sites', sites), ('ages', ages))
for kind, df in TABLES:
    with open(os.path.join(OUT, f'{kind}.txt'), 'w', encoding='utf-8') as f:
        f.write(table_text(df, kind))
stamp = date.today().strftime('%d.%b.%Y')
upload = os.path.join(OUT, f'Swanson-Hysell2014_Mamainse_Point_Volcanics_{stamp}.txt')
with open(upload, 'w', encoding='utf-8') as f:
    f.write('>>>>>>>>>>\n'.join(table_text(df, kind) for kind, df in TABLES))
print(f'-I- wrote {upload}')
print(f'sites: {len(sites)} rows ({len(src)} flows); locations: {len(locs)}; ages: {len(ages)}')

# poles of the Swanson-Hysell et al. (2026) compilation (lat, lon, A95, B, N samples)
EXPECT = {R1: (49.5, 227.0, 5.3, 24, 117), R2: (37.5, 205.2, 4.5, 14, 57),
          FB: (36.1, 189.7, 4.9, 24, 125), UN: (31.2, 183.2, 2.5, 34, 198)}
for r in [x for x in loc_rows if x.get('pole_lat') is not None]:
    nsamp = int(good_tc[good_tc['location'] == r['location']]['dir_n_samples'].sum())
    got = (r['pole_lat'], r['pole_lon'], r['pole_alpha95'], r['pole_n_sites'], nsamp)
    print(f"  {r['location']:20s} pole {got[0]}/{got[1]} A95 {got[2]} K {r['pole_k']} B {got[3]} "
          f"N {nsamp} rev% {r['pole_reversed_perc']} | dir {r['dir_dec']}/{r['dir_inc']} "
          f"a95 {r['dir_alpha95']} k {r['dir_k']}")
    assert got == EXPECT[r['location']], (r['location'], got)
print('-I- all four poles match the compilation')

from validate_magic_contribution import validate_upload_file  # noqa: E402
validate_upload_file(upload, tables=['locations', 'sites', 'ages'], server=True)
