"""Derive Books (1972) site coordinates from the Public Land Survey System descriptions.

Books (1972, USGS Professional Paper 760, Tables 2-3) locates each site as an offset
in feet from a section corner, e.g. '700 ft north, 1,100 ft west of SE. cor. sec. 31,
T. 57 N., R. 32 W.' (Michigan Meridian). This script queries the BLM National PLSS
CadNSDI service for each section polygon (first-division layer, id
MI19<TTT>0N<RRR>0W0SN<SS>0), takes the requested corner as the extreme polygon vertex
in that direction, applies the offsets on a local equirectangular grid, and prints
lat/lon to 5 decimals. The values are embedded (BOOKS_LOC) in build_plv.py so the
build does not need the network. All 69 sites agree to <= 8 m with the coordinates of an
earlier, independent transcription.

Usage: python geocode_books_plss.py   (needs network access; caches JSON in the system temp dir)
"""
import json, os, tempfile, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(tempfile.gettempdir(), 'plss_cache')   # outside the repository
URL = ('https://gis.blm.gov/arcgis/rest/services/Cadastral/BLM_Natl_PLSS_CadNSDI/'
       'MapServer/2/query?where=FRSTDIVID%3D%27{fid}%27&outFields=FRSTDIVID'
       '&returnGeometry=true&outSR=4326&f=json')


def section_polygon(sec, twp_n, rng_w):
    fid = f'MI19{twp_n:03d}0N{rng_w:03d}0W0SN{sec:02d}0'
    os.makedirs(CACHE, exist_ok=True)
    fn = os.path.join(CACHE, fid + '.json')
    if not os.path.exists(fn):
        with open(fn, 'wb') as f:
            f.write(urllib.request.urlopen(URL.format(fid=fid), timeout=60).read())
    feats = json.load(open(fn))['features']
    if len(feats) != 1:
        raise ValueError(f'{fid}: {len(feats)} features returned')
    return np.array(feats[0]['geometry']['rings'][0])


def locate(ft_ns, ns, ft_ew, ew, corner, sec, twp_n, rng_w):
    P = section_polygon(sec, twp_n, rng_w)
    lon0, lat0 = P[:, 0].mean(), P[:, 1].mean()
    kx, ky = 111320 * np.cos(np.radians(lat0)), 110574.
    x, y = (P[:, 0] - lon0) * kx, (P[:, 1] - lat0) * ky
    score = {'NE': x + y, 'NW': -x + y, 'SE': x - y, 'SW': -x - y}[corner]
    i = int(np.argmax(score))
    dx = ft_ew * 0.3048 * (1 if ew == 'E' else -1)
    dy = ft_ns * 0.3048 * (1 if ns == 'N' else -1)
    return lat0 + (y[i] + dy) / ky, lon0 + (x[i] + dx) / kx


if __name__ == '__main__':
    src = open(os.path.join(HERE, 'build_plv.py'), encoding='utf-8').read()
    block = src[src.index('BOOKS_LOC = ['):]
    block = block[:block.index('\n]\n') + 3]
    ns = {}
    exec(block, ns)
    for (site, fns, n_s, few, e_w, corner, sec, t, r, *_rest, lat_b, lon_b) in ns['BOOKS_LOC']:
        lat, lon = locate(fns, n_s, few, e_w, corner, sec, t, r)
        d = np.hypot((lat - lat_b) * 110574, (lon - lon_b) * 111320 * np.cos(np.radians(lat)))
        print(f'{site:6s} {lat:.5f} {lon:.5f}  (embedded {lat_b:.5f} {lon_b:.5f}; {d:.1f} m)')
