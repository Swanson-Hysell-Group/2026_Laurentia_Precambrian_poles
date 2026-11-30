"""Build the revised MagIC contribution for the Nonesuch Formation data and poles of Slotznick et al. (2024).

Prepared for the compilation of Laurentia's Precambrian paleomagnetic poles of
Swanson-Hysell et al. (2026).

Slotznick, S. P., Swanson-Hysell, N. L., Zhang, Y., Clayton, K. E., Wellman, C. H., Tosca,
N. J., & Strother, P. K. (2024). Reconstructing the paleoenvironment of an oxygenated
Mesoproterozoic shoreline and its record of life. GSA Bulletin 136, 2842-2864.
doi:10.1130/B36634.1

Age: Fuentes, A. J., Fairchild, L. M., Hodgin, E. B., Alemu, T., & Swanson-Hysell, N. L.
(2025). Termination of Laurentia's rapid plate motion at the start of the Grenvillian
Orogeny. Journal of Geophysical Research: Solid Earth 130, e2025JB031794.
doi:10.1029/2025JB031794 (Table 1).

The published contribution earthref.org/MagIC/20614 holds the Potato River Falls (PRF18)
section data: sites (each a single specimen, one per sample at <0.5 m spacing), samples,
specimens and measurements, plus location-level component means. This build reads the archived
copy ``../magic_contribution_20614.txt``; the samples, specimens and measurements tables are
copied through unchanged. The study code is github.com/Swanson-Hysell-Group/Nonesuch_Formation
(Code/Nonesuch_pmag.ipynb).

Structure and interpretation
----------------------------
- Sites: placed at the PRF18 section coordinate of Slotznick et al. (2024; 46.46082 N,
  90.52914 W; the archived rows had 46.46, 269.47), with the site VGPs recalculated there, and
  given the depositional age of the Nonesuch Formation, 1077.3 Ma (95% credible bounds
  1066.3-1085.5 Ma) from the Bayesian thermal-subsidence age model of the Oronto Group
  (Fuentes et al., 2025, Table 1). Otherwise as archived.
- Location 'Potato River Falls': a row listing every site; the component means of the
  archived table (mt, hct, hdt, mht tilt-corrected; lt geographic), without poles; and
  three pole rows:
  (1) the pole used in the Swanson-Hysell et al. (2026) compilation: the Fisher mean of the
      site VGPs of the tilt-corrected detrital hematite (hdt) and detrital magnetite (mt)
      directions, which share a common mean (182 directions from 125 specimens), with no
      inclination-shallowing correction; it equals the uncorrected combined pole of
      Slotznick et al. (2024, Table S1 note);
  (2) the E/I inclination-shallowing-corrected Kent mean pole of the combined detrital
      remanence (Table S1; f = 0.43 for the combined directions, 0.46 for hdt and 0.38 for
      mt), stored with the Table S1 ellipse (the text prints the major-axis latitude as 27.6
      N; Table S1 and the study code give 47.6 N); pole_alpha95 is the radius of the circle
      with the ellipse's area;
  (3) the pigmentary hematite (hct) chemical remanence pole: the Fisher mean of the 14
      tilt-corrected hct site VGPs (Slotznick et al., 2024, Figure 7, not tabulated).
  The archived table carried the corrected combined pole on the tilt-corrected detrital
  hematite row; that row keeps its mean direction without a pole. The component means are
  given in tilt-corrected coordinates, except the present-field overprint (lt), acquired after
  tilting, in geographic coordinates; the archived geographic-coordinate means of the hct, hdt,
  mht and mt components (whose stored directions were the antipodes of their site means) are
  not carried over. The site rows keep both coordinate systems.
- Field tests: the detrital and pigmentary hematite remanences pass a fold test combining the
  PRF18 data with the differently oriented Nonesuch strata of Henry et al. (1977): fold_test
  F+ on the three poles.

Outputs: ``../Slotznick2024_Nonesuch_<DD.Mon.YYYY>.txt`` (combined upload file) and the
``locations`` and ``sites`` tables in ``..``.
Run from any directory: ``python build_nonesuch.py``.
"""
import io
import json
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
import pmagpy.ipmag as ipmag
import pmagpy.pmag as pmag

HERE = os.path.dirname(os.path.abspath(__file__))
POLE_DIR = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(POLE_DIR))
SOURCE = os.path.join(POLE_DIR, 'magic_contribution_20614.txt')
NORDIC = os.path.join(REPO, 'data', 'nordic_summaries', '1078_Nonesuch.csv')
DATA_MODEL = os.path.join(os.path.dirname(os.path.dirname(pmag.__file__)), 'pmagpy',
                          'data_model', 'data_model.json')
SEP = '>>>>>>>>>>'
PASSTHROUGH = ['samples', 'specimens', 'measurements']
CIT = 'This study'
FUENTES2025 = '10.1029/2025JB031794'

SITE_LAT, SITE_LON = 46.46082, 360 - 90.52914   # PRF18 (Slotznick et al., 2024)
AGE = dict(age='1077.3', age_low='1066.3', age_high='1085.5', age_unit='Ma')
GEOG = dict(continent_ocean='North America', country='United States of America',
            state_province='Wisconsin')

# Slotznick et al. (2024), Table S1: E/I-corrected Kent mean pole of the combined DRM
KENT = dict(lat=6.6, lon=182.9, zdec=280.2, zinc=47.6, zeta=2.8, edec=87.0, einc=41.6, eta=2.0)

# published values checked by the build: pole (lat, lon, A95, n) and direction (dec, inc, a95, k)
EXPECT_DRM_POLE = (3.9, 180.4, 1.7, 182)
EXPECT_DRM_DIR = (272.1, 6.7, 2.0, 28.9)
EXPECT_CRM_POLE = (-0.2, 171.1, 2.8, 14)
N_SPECIMENS = 125
AGE_NOTE = (' Age of Nonesuch deposition from the Bayesian thermal-subsidence age model of the '
            'Oronto Group (Fuentes et al., 2025, Table 1; 95% credible interval).')
FOLD_NOTE = (' The detrital and pigmentary hematite remanences pass a fold test combining these '
             'data with the differently oriented Nonesuch strata of Henry et al. (1977).')


def read_blocks(path):
    """Return {table: body} of a combined MagIC file; body is the raw text after the marker."""
    with open(path, encoding='utf-8-sig', newline='') as f:
        text = f.read()
    blocks = {}
    for chunk in text.split(SEP):
        chunk = chunk.strip('\r\n')
        if chunk:
            marker, _, body = chunk.partition('\n')
            blocks[marker.strip().split('\t')[-1]] = body
    return blocks


def to_df(body):
    return pd.read_csv(io.StringIO(body), sep='\t', dtype=str, keep_default_na=False)


def fmt(x, nd=1):
    return f'{x:.{nd}f}'


def revise_sites(sites):
    sites = sites.copy()
    sites['lat'], sites['lon'] = fmt(SITE_LAT, 5), fmt(SITE_LON, 5)
    for k, v in AGE.items():
        sites[k] = v
    has_vgp = sites['vgp_lat'] != ''
    for i in sites.index[has_vgp]:
        plon, plat = pmag.dia_vgp(float(sites.at[i, 'dir_dec']), float(sites.at[i, 'dir_inc']),
                                  0, SITE_LAT, SITE_LON)[:2]
        sites.loc[i, ['vgp_lat', 'vgp_lon']] = [fmt(plat), fmt(plon)]
    return sites


def component(sites, names):
    tc = pd.to_numeric(sites['dir_tilt_correction'], errors='coerce')
    return sites[sites['dir_comp_name'].isin(names) & (tc == 100)]


def means(rows):
    pole = ipmag.fisher_mean(rows['vgp_lon'].astype(float).tolist(),
                             rows['vgp_lat'].astype(float).tolist())
    direction = ipmag.fisher_mean(dec=rows['dir_dec'].astype(float).tolist(),
                                  inc=rows['dir_inc'].astype(float).tolist())
    return pole, direction


def check(name, pole, direction, expect_pole, expect_dir=None):
    got = (round(pole['inc'], 1), round(pole['dec'], 1), round(pole['alpha95'], 1),
           int(pole['n']))
    assert got == expect_pole, (name, got)
    if expect_dir:
        got_dir = tuple(round(direction[k], 1) for k in ('dec', 'inc', 'alpha95', 'k'))
        assert got_dir == expect_dir, (name, got_dir)
    print(f'-I- {name} pole reproduced: {got}')


def joined(values):
    """Colon list of unique names, ordered as in the sites table."""
    return ':'.join(dict.fromkeys(v for vals in values for v in vals.split(':') if v))


def dir_cols(d, n):
    return dict(dir_dec=fmt(d['dec']), dir_inc=fmt(d['inc']), dir_alpha95=fmt(d['alpha95']),
                dir_k=fmt(d['k']), dir_n_sites=str(n))


def pole_cols(p):
    n = str(int(p['n']))
    return dict(pole_lat=fmt(p['inc']), pole_lon=fmt(p['dec']), pole_alpha95=fmt(p['alpha95']),
                pole_k=fmt(p['k']), pole_n_sites=n)


def location_rows(locations, sites):
    lat = [float(x) for x in locations['lat_s']] + [SITE_LAT] + [float(x) for x in locations['lat_n']]
    lon = [float(x) for x in locations['lon_w']] + [SITE_LON] + [float(x) for x in locations['lon_e']]
    box = dict(lat_s=fmt(min(lat), 6), lat_n=fmt(max(lat), 6), lon_w=fmt(min(lon), 6),
               lon_e=fmt(max(lon), 6))
    base = dict(location='Potato River Falls', location_type='Stratigraphic Section',
                geologic_classes='Sedimentary', lithologies='Siltstone',
                citations=f'{CIT}:{FUENTES2025}', **box, **AGE, **GEOG)

    # component means in tilt-corrected coordinates; the present-field overprint, acquired
    # after tilting, in geographic coordinates
    keep = ((locations['dir_tilt_correction'] == '100')
            | (locations['result_name'] == 'Present day field overprint'))
    assert (~keep).sum() == 4
    comps = locations[keep].copy()
    old_pole = comps['pole_lat'] != ''
    assert old_pole.sum() == 1 and comps.loc[old_pole, 'result_name'].item() == 'Nonesuch hematite DRM'
    comps.loc[old_pole, ['pole_lat', 'pole_lon', 'pole_alpha95', 'pole_comp_name']] = ''
    for k, v in dict(**box, **AGE, citations=f'{CIT}:{FUENTES2025}', **GEOG).items():
        comps[k] = v

    drm = component(sites, ['hdt', 'mt'])
    crm = component(sites, ['hct'])
    assert drm['site'].nunique() == N_SPECIMENS
    drm_pole, drm_dir = means(drm)
    crm_pole, crm_dir = means(crm)
    check('combined DRM', drm_pole, drm_dir, EXPECT_DRM_POLE, EXPECT_DRM_DIR)
    check('hct CRM', crm_pole, crm_dir, EXPECT_CRM_POLE)
    nordic = pd.read_csv(NORDIC, encoding='utf-8-sig').iloc[0]
    assert (nordic['PLAT'], nordic['PLONG'], nordic['A95'], nordic['N']) == EXPECT_DRM_POLE, \
        nordic[['PLAT', 'PLONG', 'A95', 'N']]

    all_sites = dict(base, sites=joined(sites['site']), description=(
        'Potato River Falls (PRF18) section of the Nonesuch Formation, Wisconsin (Slotznick et '
        'al., 2024): each site is a single specimen from its own sample, at <0.5 m stratigraphic '
        'spacing, treated as an independent reading of the field. Sites whose directions are '
        'only of the present-field (lt) or maghemite (mht) components, or with no interpreted '
        'component, are in no pole.' + AGE_NOTE))
    drm_common = dict(base, sites=joined(drm['site']), samples=joined(drm['samples']),
                      specimens=joined(drm['specimens']), result_type='a', result_quality='g',
                      dir_tilt_correction='100', pole_comp_name='hdt:mt', pole_reversed_perc='0',
                      fold_test='F+')
    measured = dict(
        drm_common, **dir_cols(drm_dir, len(drm)), **pole_cols(drm_pole),
        result_name='Nonesuch Formation detrital remanence (hdt and mt) pole',
        method_codes='LP-DIR-T:DE-BFL:DE-FM:DE-VGP:ST-F',
        description=(
            'Paleomagnetic pole of the Nonesuch Formation detrital remanent magnetization used in '
            'the Swanson-Hysell et al. (2026) compilation: the Fisher mean of the site virtual '
            'geomagnetic poles of the tilt-corrected detrital hematite (hdt) and detrital '
            'magnetite (mt) directions, which share a common mean. The 182 directions come from '
            '125 specimens (some specimens carry both components). No inclination-shallowing '
            'correction is applied; this is the uncorrected combined pole of Slotznick et al. '
            '(2024, Table S1 note). The uncorrected detrital hematite and magnetite poles alone '
            'are 182.3 E, 2.9 N (A95 2.3) and 177.9 E, 5.2 N (A95 2.4) (Table S1 note). All '
            'directions are of one (normal) polarity.' + FOLD_NOTE + AGE_NOTE))
    corrected = dict(
        drm_common, result_name='Nonesuch Formation detrital remanence (hdt and mt) E/I-corrected pole',
        method_codes='LP-DIR-T:DE-BFL:DE-FM:DE-VGP:DA-DIR-FLAT-EI:ST-F',
        pole_lat=fmt(KENT['lat']), pole_lon=fmt(KENT['lon']),
        pole_alpha95=fmt((KENT['zeta'] * KENT['eta']) ** 0.5), pole_n_sites=str(len(drm)),
        pole_conf=':'.join(fmt(KENT[k]) for k in ('zdec', 'zinc', 'zeta', 'edec', 'einc', 'eta')),
        description=(
            'Inclination-shallowing-corrected Nonesuch Formation pole of Slotznick et al. (2024, '
            'Table S1): the combined detrital hematite and magnetite directions corrected with the '
            'elongation/inclination method (Tauxe and Kent, 2004; f = 0.43; 0.46 for the hematite '
            'and 0.38 for the magnetite directions alone), with the flattening uncertainty '
            'propagated to the pole following Pierce et al. (2022) and summarized as a Kent mean '
            'pole. pole_conf gives the Kent 95% ellipse of Table S1 (major axis declination, '
            'inclination and semi-angle, then minor axis); pole_alpha95 is the radius of the '
            'circle with the same area. The corrected poles of the hematite and magnetite '
            'directions alone are 184.8 E, 5.7 N and 180.3 E, 7.7 N (Table S1). The pole '
            'constrains the section to a paleolatitude of 7.1 +/- 2.8 N.' + FOLD_NOTE + AGE_NOTE))
    crm_row = dict(
        base, sites=joined(crm['site']), samples=joined(crm['samples']),
        specimens=joined(crm['specimens']), result_type='a', result_quality='g',
        dir_tilt_correction='100', pole_comp_name='hct', pole_reversed_perc='0', fold_test='F+',
        **dir_cols(crm_dir, len(crm)), **pole_cols(crm_pole),
        result_name='Nonesuch Formation pigmentary hematite (hct) CRM pole',
        method_codes='LP-DIR-T:DE-BFL:DE-FM:DE-VGP:ST-F',
        description=(
            'Pole of the pigmentary hematite (hct) chemical remanent magnetization of the PRF18 '
            'section: the Fisher mean of the 14 tilt-corrected site virtual geomagnetic poles '
            '(shown in Slotznick et al., 2024, Figure 7). Slotznick et al. (2024) interpret this '
            'remanence as acquired during burial, after deposition and before tilting. The age '
            'is that of the rock.' + FOLD_NOTE + AGE_NOTE))

    rows = [all_sites] + comps.to_dict('records') + [measured, corrected, crm_row]
    out = pd.DataFrame(rows).fillna('')
    front = ['location', 'location_type', 'result_name', 'sites']
    return out[front + [c for c in out.columns if c not in front]]


def table_text(table, df):
    return f'tab delimited\t{table}\n' + df.to_csv(sep='\t', index=False)


def main():
    blocks = read_blocks(SOURCE)
    sites = revise_sites(to_df(blocks['sites']))
    locations = location_rows(to_df(blocks['locations']), sites)

    with open(DATA_MODEL, encoding='utf-8') as f:
        model = json.load(f)['tables']
    for name, df in [('locations', locations), ('sites', sites)]:
        unknown = [c for c in df.columns if c not in model[name]['columns']]
        assert not unknown, (name, unknown)
        with open(os.path.join(POLE_DIR, f'{name}.txt'), 'w', encoding='utf-8', newline='') as f:
            f.write(table_text(name, df))

    stamp = date.today().strftime('%d.%b.%Y')
    upload = os.path.join(POLE_DIR, f'Slotznick2024_Nonesuch_{stamp}.txt')
    parts = [table_text('locations', locations), table_text('sites', sites)]
    for table in PASSTHROUGH:
        body = blocks[table]
        parts.append(f'tab delimited\t{table}\n' + body + ('' if body.endswith('\n') else '\n'))
    with open(upload, 'w', encoding='utf-8', newline='') as f:
        f.write((SEP + '\n').join(parts))
    print(f'-I- wrote {upload} ({len(locations)} locations rows, {len(sites)} site rows; '
          f'{", ".join(PASSTHROUGH)} copied from 20614)')

    sys.path.insert(0, os.path.join(REPO, 'scripts'))
    from validate_magic_contribution import validate_upload_file
    if not validate_upload_file(upload, server=True):
        sys.exit('-E- validation failed')


if __name__ == '__main__':
    main()
