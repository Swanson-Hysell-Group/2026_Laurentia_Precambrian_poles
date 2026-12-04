"""Check Books (1972) Table 12 site coordinates against BLM PLSS section polygons.

Computes each NSVG site position from its printed Public Land Survey location (offsets in
feet from a section corner) using BLM CadNSDI section polygons (network query), and compares
with the Swanson-Hysell et al. (2019) compilation coordinates in
Books1972_NSVG_sites_source.txt. All sites agree within 31 m except NS265, printed as
T. 61 N., R. 1 E., sec. 27 (not a land section); with R. 1 W. the computed position
(47.73259 N, 269.56402 E) agrees with the compilation within 5 m. The coordinates in
build_nsvg.py are the PLSS-computed values (R. 1 W. for NS265). Run 2026-09-28.
"""
import json, math, urllib.request, urllib.parse
import pandas as pd
# site: (ft1, dir1, ft2, dir2, corner, sec, twp, rng, rdir)  -- transcribed from Table 12 page image
B = {
 'NS370': (2250,'S',1350,'W','NE',12,59,4,'W'),
 'NS372': (1850,'S',1600,'W','NE',12,59,4,'W'),
 'NS371': (2100,'S',1400,'W','NE',12,59,4,'W'),
 'NS377': (4850,'S',1050,'E','NW',32,61,1,'W'),
 'NS171': (450,'N',1950,'E','SW',32,61,1,'W'),
 'NS170': (450,'N',2000,'E','SW',32,61,1,'W'),
 'NS169': (500,'N',2000,'E','SW',32,61,1,'W'),
 'NS376': (4150,'S',3050,'E','NW',32,61,1,'W'),
 'NS374': (3300,'S',2500,'W','NE',33,61,1,'W'),
 'NS369': (3150,'S',1500,'W','NE',33,61,1,'W'),
 'NS368': (2000,'S',900,'E','NW',34,61,1,'W'),
 'NS265': (600,'N',2700,'E','SW',27,61,1,'E'),
 'NS367': (3800,'S',100,'E','NW',26,61,1,'W'),
 'NS365': (3000,'S',1200,'E','NW',16,61,1,'E'),
 'NS362': (2400,'S',2000,'E','NW',13,61,1,'E'),
 'NS226': (4250,'S',2850,'W','NE',9,61,2,'E'),
 'NS375': (4800,'S',1100,'W','NE',3,61,2,'E'),
 'NS229': (2300,'S',1900,'W','NE',1,61,2,'E'),
 'NS227': (1300,'S',250,'W','NE',6,61,3,'E'),
 'NS378': (4000,'S',2450,'W','NE',32,62,3,'E'),
 'NS269': (1950,'N',50,'W','SE',28,62,3,'E'),
}
URL = 'https://gis.blm.gov/arcgis/rest/services/Cadastral/BLM_Natl_PLSS_CadNSDI/MapServer/2/query'
def section(sec, twp, rng, rdir):
    fid = f'MN46{twp:03d}0N{rng:03d}0{rdir}0SN{sec:02d}0'
    q = urllib.parse.urlencode(dict(where=f"FRSTDIVID='{fid}'", outFields='FRSTDIVID',
                                    returnGeometry='true', outSR=4326, f='json'))
    with urllib.request.urlopen(URL + '?' + q, timeout=120) as r:
        d = json.load(r)
    feats = d['features']
    if len(feats) != 1:
        return None
    pts = [p for ring in feats[0]['geometry']['rings'] for p in ring]
    return pts
def corner(pts, c):
    lons = [p[0] for p in pts]; lats = [p[1] for p in pts]
    tx = max(lons) if 'E' in c else min(lons); ty = max(lats) if 'N' in c else min(lats)
    return min(pts, key=lambda p: (p[0]-tx)**2 + (p[1]-ty)**2)
out = []
src = pd.read_csv('/Users/unimos/0000_Github/2026_Laurentia_Precambrian_poles/data/1095_North_Shore_Volcanic_Group/contribution_build/Books1972_NSVG_sites_source.txt', sep='\t', header=1).set_index('site')
for s, (f1, d1, f2, d2, c, sec, twp, rng, rdir) in B.items():
    pts = section(sec, twp, rng, rdir); note = ''
    if pts is None:  # section absent from CadNSDI: use the section to the north, one mile south
        pts = section(sec - 5, twp, rng, rdir); note = f'sec {sec} absent; from sec {sec-5} corner - 1 mile'
        lon0, lat0 = corner(pts, c.replace('S', 'S')); lat0 -= 1609.34 / 111132.0
    else:
        lon0, lat0 = corner(pts, c)
    dy = f1 * 0.3048 * (1 if d1 == 'N' else -1)
    dx = f2 * 0.3048 * (1 if d2 == 'E' else -1)
    lat = lat0 + dy / 111132.0
    lon = lon0 + dx / (111320.0 * math.cos(math.radians(lat0)))
    sl, so = src.loc[s, 'lat'], src.loc[s, 'lon'] - 360
    dist = math.hypot((lat - sl) * 111132, (lon - so) * 111320 * math.cos(math.radians(lat)))
    out.append(dict(site=s, plss_lat=round(lat, 5), plss_lon=round(lon + 360, 5), src_lat=round(sl, 5), src_lon=round(so + 360, 5), offset_m=round(dist), note=note))
o = pd.DataFrame(out); print(o.to_string()); o.to_csv('books_plss_check.csv', index=False)
