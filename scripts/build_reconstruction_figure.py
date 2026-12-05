"""Paleomagnetic reconstructions of Laurentia through time on a paleolatitude ladder.

Each reconstruction is a *pure paleomagnetic* reconstruction driven by the
SphereUDE spline APWP (``data/nordic_summaries/apwp_sphereude_path_corrected.csv``, fit by
``scripts/sphereude/fit_apwp_spline.jl``): for a given reconstruction age the
spline pole (plat, plon) is sampled and Laurentia is rotated so that pole sits at
the spin axis. Paleolatitude and azimuthal orientation are therefore constrained
by the path; paleolongitude is not. A second version instead reconstructs each
panel from a single compiled pole at its nominal age (``POLE_PANELS``).

To keep distortion low even when the continent sits at high paleolatitude (e.g.
the ca. 1150 Ma slice), each reconstruction is drawn in its own Lambert azimuthal
equal-area projection centered on that continent (an equal-area, minimally
distorted "globe" view, like a Mollweide centered on the continent). The panels
are then stacked on a shared vertical paleolatitude axis -- each continent's
centroid sits at its true paleolatitude -- and spaced left-to-right from oldest to
youngest, with horizontal position proportional to age. Horizontal position
therefore carries time, not paleolongitude (which is unconstrained).

The reconstructed geometry is the Whitmeyer & Karlstrom (2007) basement-province
outline, drawn with the same age-category colors used on the compilation map.
Because Laurentia grows by accretion, each unit is only drawn at reconstruction
ages at or younger than its ``appearance_age`` (from
``build_province_aged_geojson.py``: the first-formation age for accreted crust,
or the inherited host age for intraplate/reworking units such as the Midcontinent
Rift), so older slices show a smaller proto-Laurentia that builds outward.
Greenland is first restored to North America by closing Baffin Bay and the
Labrador Sea (Roest & Srivastava, 1989), using the same Euler pole that brings
Greenland paleopoles into the Laurentia frame of the spline path.

Output (written to ``_static/``):

- ``Laurentia_reconstructions_ladder.pdf`` / ``.png`` -- regular 100-Myr spacing
- ``Laurentia_reconstructions_ladder_pole_ages.pdf`` / ``.png`` -- each panel
  reconstructed from a single compiled pole (``POLE_PANELS``) at its nominal
  age, labeled with that pole (panel b), beneath a row of orthographic globes
  that orient the reader (panel a): the crust in present-day position over
  modern coastlines with the Cleaver dykes and Melville Bugt dykes poles, and
  the crust reconstructed from each of those poles (``ORIENTATION_POLES``)

Run in an env with pmagpy/shapely (e.g. ``oman_dikes``)::

    python scripts/build_reconstruction_figure.py
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pmagpy.pmag as pmag  # noqa: E402
import cartopy.crs as ccrs  # noqa: E402
import cartopy.feature as cfeature  # noqa: E402
import shapely.geometry as sgeom  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.markers import MarkerStyle  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Patch, PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from matplotlib.transforms import Affine2D, Bbox  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

from build_apwp_figure import load_path  # noqa: E402
from build_pole_map import TERRANE_EULER_POLES  # noqa: E402
from build_province_geojson import CATEGORY_COLOR  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SPHEREUDE_PATH_CSV = os.path.join(ROOT, "data", "nordic_summaries",
                                  "apwp_sphereude_path_corrected.csv")
# Age-resolved provinces (one feature per unit with an ``appearance_age``), built
# by build_province_aged_geojson.py so the continent grows by accretion.
PROVINCES_GEOJSON = os.path.join(ROOT, "data", "geologic_provinces",
                                 "Whitmeyer2007_provinces_aged.geojson")
STATIC = os.path.join(ROOT, "_static")

# Greenland closure (Roest & Srivastava, 1989): the Euler pole that rotates
# Greenland poles into the Laurentia frame, applied here to Greenland crust.
GREENLAND_EULER = TERRANE_EULER_POLES["Laurentia-Greenland"]
# The province outlines carry no terrane tag, so Greenland polygons are picked
# out by a representative point east of this longitude (deg E). Greenland's
# westernmost pieces (Thule, Inglefield Land) belong to polygons whose bulk lies
# far to the east; every Labrador and Baffin Island polygon lies west of -60.
GREENLAND_MIN_LON = -58.0

# Reconstruction ages (Ma), oldest first so the ladder reads oldest -> youngest
# left to right. All lie within the 719-1779 Ma span of the spline path.
RECON_AGES = list(range(1750, 749, -100))

# Alternative ladder with each panel reconstructed from a single compiled pole
# (rather than the spline) and placed at that pole's nominal age, so every
# reconstruction is a direct paleomagnetic constraint. Keys are ROCKNAME values
# in nordic_summaries_combined.csv; values are the panel labels. Where several
# poles share an age, one is chosen (Cleaver over Wharton, St. Francois
# Mountains over Michikamau, NW Ontario lamprophyre over Abitibi, Michipicoten
# over Lake Shore Traps). The ca. 1385 Ma panel uses
# the Belt-Purcell pole rather than the ca. 1382 Ma Greenland poles, which are
# also excluded from the spline fit because they conflict with the path.
# Poles are taken as loaded by build_apwp_figure.load_path: Greenland poles
# rotated into the Laurentia frame, sedimentary poles inclination-corrected.
POLE_PANELS = {
    "Cleaver Dykes": "Cleaver dykes",
    "Melville Bugt diabase dykes": "Melville Bugt\ndykes",
    "Western Channel diabase": "Western Channel\ndiabase",
    "St. Francois Mountains Acidic Rocks": "St. Francois\nMountains",
    "Pilcher, Garnet Range, Libby": "Pilcher, Garnet\nRange, Libby\nformations",
    "Mackenzie dykes recompiled": "Mackenzie\ndykes",
    "NW Ontario Lamprophyre Dykes": "NW Ontario\nlamprophyre dykes",
    "Osler Volcanic Group reverse upper": "Osler Volcanic\nGroup (upper R)",
    "Michipicoten Island Formation": "Michipicoten\nIsland Fm.",
    "Jacobsville Formation": "Jacobsville\nFm.",
    "Adirondack metamorphic anorthosite": "Adirondack\nanorthosite",
    "Gunbarrel LIP": "Gunbarrel\nLIP",
    "Franklin event grand mean": "Franklin\nLIP",
}
# Panels whose labels go beneath the reconstruction instead of above it, where
# a label above would crowd a neighboring panel or label. Values are the extra
# drop (points) below the panel bottom.
POLE_LABELS_BELOW = {
    "Western Channel diabase": 6.0,
    "Pilcher, Garnet Range, Libby": 6.0,
    "Michipicoten Island Formation": 0.0,
}
# Nudge (dx, dy) in points (+ right, + up) for labels above a panel, applied
# before colliding labels are staggered.
POLE_LABEL_OFFSET = {
    "Osler Volcanic Group reverse upper": (90.0, -50.0),
    "Jacobsville Formation": (42.0, -16.0),
    "Franklin event grand mean": (20.0, 0.0),
}
# Wider spacing than PITCH_FRACTION so closely spaced pole ages (1630/1590,
# 780/720 Ma) overlap less; colliding labels are staggered (stagger_labels).
POLE_ANCHORED_PITCH_FRACTION = 0.8

# Horizontal distance per 100 Myr, as a fraction of the widest projected
# continent; panels are placed in proportion to the time between them. Because
# the panels drift in paleolatitude they can be packed closer than their full
# width without colliding; lower this to tighten the figure, raise it toward 1
# to spread the panels out.
PITCH_FRACTION = 0.66
# Extra room (deg) left of the first panel and right of the last, beyond the
# panels' own extent; the larger left pad keeps the oldest panel off the axis.
LEFT_PAD = 12.0
RIGHT_PAD = 2.0
# White backing silhouette drawn behind each panel so overlapping continents stay
# legible. HALO_BUFFER is the tight outer margin (projection degrees) the white
# extends beyond the outline. CLOSE_BUFFER is a morphological closing applied
# first (buffer out then back in) so detached pieces within ~2x its value -- e.g.
# Greenland across the remaining gap to Baffin Island, or offshore islands --
# merge into one silhouette with the mainland instead of getting their own
# enclosure.
HALO_BUFFER = 1.0
CLOSE_BUFFER = 4.5
# Drop projected polygons smaller than this (deg^2). The merged province geometry
# carries near-degenerate slivers whose buffered halo inflates into stray
# circles/dangles on the margin; real provinces are orders of magnitude larger.
MIN_POLY_AREA = 1.0
# Sizes (pt) of the paleolatitude axis label, which the globe titles match,
# and of the panel letters.
AXIS_LABEL_FONTSIZE = 20
PANEL_LETTER_FONTSIZE = 28
# Size (pt) of the legends, age labels, latitude grid labels, globe pole
# labels and arrow text.
LABEL_FONTSIZE = 16
# Size (pt) of the pole names beneath the age labels on the ladder.
POLE_LABEL_FONTSIZE = 14
# Paleolatitude graticule lines (deg); the equator is emphasized.
LAT_GRID = [-60, -30, 0, 30, 60]

# The pole-ladder figure opens with a row of globes that orient the reader:
# the crust in present-day position with these poles, then the crust
# reconstructed from each pole in turn, as in the ladder. Keys are POLE_PANELS rock
# names; values are the colors of each pole, its A95 and locality.
ORIENTATION_POLES = {
    "Cleaver Dykes": "tab:blue",
    "Melville Bugt diabase dykes": "tab:red",
}
# Latitude (deg) the reconstructed globes are centered on, low enough that the
# spin axis shows near the upper limb.
ORIENTATION_RECON_CENTER_LAT = 30.0
# Meters per degree of arc on the cartopy globes (spherical Earth), which
# scales the polygon-size and halo thresholds that are set in degrees.
GLOBE_UNIT = 111195.0
# Modern land on the present-day globe, pale so the provinces stand out.
LAND_COLOR = "#efeadf"


def reconstruction_euler(plat, plon):
    """Euler pole [lat, lon, angle] that sends paleopole (plat, plon) to the spin
    axis -- the pure paleomagnetic reconstruction rotation. The resulting
    paleolongitude is arbitrary (the panel is re-centered on the continent)."""
    return [0.0, plon - 90.0, 90.0 - plat]


def sample_pole(path, age):
    """Interpolate the spline (plat, plon) at a reconstruction age. Longitude is
    interpolated through Cartesian components to avoid wrap artifacts."""
    plat = np.interp(age, path["age"], path["lat"])
    lon_rad = np.radians(path["lon"].to_numpy())
    cos_i = np.interp(age, path["age"], np.cos(lon_rad))
    sin_i = np.interp(age, path["age"], np.sin(lon_rad))
    plon = np.degrees(np.arctan2(sin_i, cos_i)) % 360.0
    return float(plat), float(plon)


def spherical_centroid(lats, lons):
    """Centroid (lat0, lon0) of points as the direction of their mean unit vector."""
    la, lo = np.radians(lats), np.radians(lons)
    x = np.mean(np.cos(la) * np.cos(lo))
    y = np.mean(np.cos(la) * np.sin(lo))
    z = np.mean(np.sin(la))
    return (np.degrees(np.arctan2(z, np.hypot(x, y))),
            np.degrees(np.arctan2(y, x)))


def laea(lats, lons, lat0, lon0):
    """Lambert azimuthal equal-area projection (deg-equivalent units) centered on
    (lat0, lon0). At the center the scale is ~1 deg of arc per output unit, so the
    panel can be stacked directly against a degree-valued paleolatitude axis."""
    la, lo = np.radians(lats), np.radians(lons)
    la0, lo0 = np.radians(lat0), np.radians(lon0)
    dlon = lo - lo0
    denom = 1.0 + np.sin(la0) * np.sin(la) + np.cos(la0) * np.cos(la) * np.cos(dlon)
    k = np.sqrt(2.0 / np.clip(denom, 1e-12, None))
    x = k * np.cos(la) * np.sin(dlon)
    y = k * (np.cos(la0) * np.sin(la) - np.sin(la0) * np.cos(la) * np.cos(dlon))
    scale = np.degrees(1.0)  # 180/pi: output units ~ degrees of arc near center
    return scale * x, scale * y


def iter_rings(geom):
    """Yield (exterior, [holes]) coordinate arrays for each polygon in a (Multi)Polygon."""
    polys = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
    for poly in polys:
        yield (np.asarray(poly.exterior.coords),
               [np.asarray(r.coords) for r in poly.interiors])


def rotate_lonlat(coords, euler):
    """Rotate an (N,2) array of (lon, lat) by the Euler pole; return (rlon, rlat)."""
    rlat, rlon = pmag.pt_rot(euler, list(coords[:, 1]), list(coords[:, 0]))
    return np.asarray(rlon), np.asarray(rlat)


def close_greenland(geom):
    """Rotate the Greenland polygons of a province (Multi)Polygon back against
    North America by GREENLAND_EULER; other polygons are returned unchanged.

    Args:
        geom: shapely Polygon or MultiPolygon in present-day (lon, lat).

    Returns:
        A shapely MultiPolygon (or the input geometry if nothing was rotated).
    """
    polys = list(geom.geoms) if geom.geom_type == "MultiPolygon" else [geom]
    out, rotated = [], False
    for poly in polys:
        if poly.representative_point().x <= GREENLAND_MIN_LON:
            out.append(poly)
            continue
        rotated = True
        ext = np.column_stack(rotate_lonlat(np.asarray(poly.exterior.coords),
                                            GREENLAND_EULER))
        holes = [np.column_stack(rotate_lonlat(np.asarray(r.coords),
                                               GREENLAND_EULER))
                 for r in poly.interiors]
        out.append(sgeom.Polygon(ext, holes))
    return sgeom.MultiPolygon(out) if rotated else geom


def stagger_labels(fig, label_groups, pad_pt=3.0, max_iter=50):
    """Lift label groups that would overlap an earlier (older) group.

    Panels placed in proportion to age can sit close together (e.g. 1630 and
    1590 Ma), so their stacked labels collide. Working oldest to youngest, each
    group of annotations is raised, together, until it clears every group
    already placed.

    Args:
        fig: the matplotlib Figure (drawn once here to measure the text).
        label_groups: list of tuples of Annotations offset in points.
        pad_pt: minimum clearance between groups (points).
        max_iter: lifts allowed per group before giving up.

    Raises:
        RuntimeError: if a group cannot be cleared within max_iter lifts.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    pad_px = pad_pt * fig.dpi / 72.0

    def group_bbox(group):
        bb = Bbox.union([t.get_window_extent(renderer) for t in group])
        return Bbox.from_extents(bb.x0 - pad_px, bb.y0 - pad_px,
                                 bb.x1 + pad_px, bb.y1 + pad_px)

    placed = []
    for group in label_groups:
        bb = group_bbox(group)
        for _ in range(max_iter):
            hits = [p for p in placed if bb.overlaps(p)]
            if not hits:
                break
            # Bbox.overlaps counts shared edges, so lift at least 1 px past them.
            lift_px = max(p.y1 for p in hits) - bb.y0 + 1.0
            for t in group:
                x, y = t.xyann
                t.xyann = (x, y + lift_px * 72.0 / fig.dpi)
            bb = group_bbox(group)
        else:
            raise RuntimeError("could not clear overlapping panel labels")
        placed.append(bb)


def slice_rings(provinces, age, euler=None, greenland_closed=True):
    """Province rings present at a reconstruction age, optionally rotated.

    Args:
        provinces: province features carrying ``_closed_geometry`` and
            ``_present_geometry``.
        age: reconstruction age (Ma); units with a younger ``appearance_age``
            are left out.
        euler: [lat, lon, angle] rotation, or None to keep present-day
            coordinates.
        greenland_closed: if True, use the geometry with Greenland restored
            to North America; if False, Greenland in its present position.

    Returns:
        list of (category, (lon, lat) exterior, [(lon, lat) holes]).
    """
    rings = []
    for feat in provinces:
        props = feat["properties"]
        if props["appearance_age"] < age:
            continue    # host crust not yet accreted at this reconstruction age
        cat = props["category"]
        # Reworking/intraplate units read as their host crust until emplaced,
        # then switch to their own color (e.g. Midcontinent Rift after ~1.2 Ga).
        if props.get("reworking") and age > props["magmatic_age"]:
            cat = props["host_category"]
        geom_key = "_closed_geometry" if greenland_closed else "_present_geometry"
        for ext, holes in iter_rings(feat[geom_key]):
            if euler is None:
                rings.append((cat, (ext[:, 0], ext[:, 1]),
                              [(h[:, 0], h[:, 1]) for h in holes]))
            else:
                rings.append((cat, rotate_lonlat(ext, euler),
                              [rotate_lonlat(h, euler) for h in holes]))
    return rings


def draw_continent(ax, rings, project, base_z, unit=1.0,
                   close_buffer=CLOSE_BUFFER):
    """Draw province rings over a white backing silhouette with a dark outline.

    Args:
        ax: matplotlib Axes (a cartopy GeoAxes takes projected coordinates).
        rings: list of (category, (lon, lat) exterior, [(lon, lat) holes]).
        project: function (lon, lat) -> (x, y) in the axes' data coordinates.
        base_z: zorder base for this continent.
        unit: data units per degree of arc, which scales MIN_POLY_AREA and the
            halo buffers (1 for the ladder; ~111 km for a map in meters).
        close_buffer: closing (deg) that merges nearby pieces into one
            silhouette; 0 outlines each piece on its own.

    Raises:
        ValueError: if a ring projects to non-finite coordinates (e.g. it
            falls on the far side of an orthographic globe).
    """
    cat_order = {c: i for i, c in enumerate(CATEGORY_COLOR)}

    # Project rings, dropping near-degenerate slivers (by exterior area) so
    # they neither inflate the halo nor add specks.
    kept, ext_polys = [], []
    for cat, ext_ll, holes in rings:
        xy_rings = [np.column_stack(project(lon, lat))
                    for lon, lat in [ext_ll] + holes]
        if not all(np.isfinite(xy).all() for xy in xy_rings):
            raise ValueError("province ring does not project to finite "
                             "coordinates")
        poly = sgeom.Polygon(xy_rings[0])
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly.area < MIN_POLY_AREA * unit ** 2:
            continue
        ext_polys.append(poly)
        kept.append((cat, xy_rings))

    # White silhouette: union of the kept outlines, closed to bridge small
    # gaps between pieces, then buffered tight, drawn behind the provinces.
    halo = (unary_union(ext_polys)
            .buffer(close_buffer * unit).buffer(-close_buffer * unit)
            .buffer(HALO_BUFFER * unit))
    for geom in (halo.geoms if halo.geom_type == "MultiPolygon" else [halo]):
        hx, hy = geom.exterior.xy
        # The white fill sits behind the colored provinces; the outline is
        # drawn on top of them so it cleanly frames the continent.
        ax.fill(hx, hy, facecolor="white", edgecolor="none", zorder=base_z)
        ax.plot(hx, hy, color="0.2", lw=1.2, zorder=base_z + 8)

    for cat, xy_rings in kept:
        codes = []
        for xy in xy_rings:
            ring_codes = np.full(len(xy), Path.LINETO)
            ring_codes[0], ring_codes[-1] = Path.MOVETO, Path.CLOSEPOLY
            codes.append(ring_codes)
        patch = PathPatch(
            Path(np.concatenate(xy_rings), np.concatenate(codes)),
            facecolor=CATEGORY_COLOR[cat], edgecolor="0.65", lw=0.15,
            zorder=base_z + 1 + cat_order[cat])
        ax.add_patch(patch)


def prepare_slices(provinces, panels):
    """Reconstruct each panel and find its projection center and extent.

    Args:
        provinces: province features carrying ``_closed_geometry``.
        panels: list of dicts with ``age``, ``plat``, ``plon``, ``label`` and
            optional label placement keys, oldest first.

    Returns:
        list of slice dicts: rotated rings, the continent centroid
        (``lat0``, ``lon0``; the panel's projection center and vertical
        position) and the projected extent.
    """
    slices = []
    for panel in panels:
        age, plat, plon = panel["age"], panel["plat"], panel["plon"]
        rings = slice_rings(provinces, age, reconstruction_euler(plat, plon))
        all_lon = np.concatenate([ext_ll[0] for _, ext_ll, _ in rings])
        all_lat = np.concatenate([ext_ll[1] for _, ext_ll, _ in rings])
        lat0, lon0 = spherical_centroid(all_lat, all_lon)
        px, py = laea(all_lat, all_lon, lat0, lon0)
        slices.append({
            "age": age, "plat": plat, "plon": plon, "label": panel["label"],
            "label_below": panel.get("label_below", False),
            "label_drop": panel.get("label_drop", 0.0),
            "label_offset": panel.get("label_offset", (0.0, 0.0)),
            "rings": rings, "lat0": lat0, "lon0": lon0,
            "width": px.max() - px.min(),
            "x_min": float(px.min()), "x_max": float(px.max()),
            "y_lo": lat0 + py.min(), "y_hi": lat0 + py.max(),
        })
    return slices


def ladder_layout(slices, pitch_fraction):
    """Horizontal panel centers and the (x_lo, x_hi, y_lo, y_hi) data limits.

    Horizontal position is proportional to age, so the gaps between panels
    show the time between reconstructions.
    """
    pitch = pitch_fraction * max(s["width"] for s in slices)
    x_centers = [(slices[0]["age"] - s["age"]) / 100.0 * pitch for s in slices]
    x_lo = x_centers[0] + slices[0]["x_min"] - LEFT_PAD
    x_hi = x_centers[-1] + slices[-1]["x_max"] + RIGHT_PAD
    y_lo = min(s["y_lo"] for s in slices) - 6
    y_hi = max(s["y_hi"] for s in slices) + 12
    return x_centers, (x_lo, x_hi, y_lo, y_hi)


def draw_ladder(ax, slices, x_centers, limits, labeled=False):
    """Draw the reconstructions on a shared paleolatitude axis.

    Args:
        ax: matplotlib Axes.
        slices: from prepare_slices, oldest first.
        x_centers: horizontal panel centers from ladder_layout.
        limits: (x_lo, x_hi, y_lo, y_hi) from ladder_layout.
        labeled: if True, print each panel's ``label`` (the pole it is
            reconstructed from) in small type with the age label.

    Returns:
        list of (pole label, age label) Annotation pairs above panels, oldest
        first, for stagger_labels.
    """
    x_lo, x_hi, y_lo, y_hi = limits
    for lat in LAT_GRID:
        if not (y_lo < lat < y_hi):
            continue
        ax.axhline(lat, color="0.85", lw=(1.4 if lat == 0 else 0.8), zorder=0)
        # Centered on the line with a white box behind, drawn on top of everything.
        ax.text(x_lo + 1.5, lat, f"{lat}°", va="center", ha="left",
                fontsize=LABEL_FONTSIZE, color="black", zorder=1000,
                bbox=dict(facecolor="white", edgecolor="none",
                          boxstyle="round,pad=0.15"))

    # zorder grows per panel so each white backing sits above the previous panel
    # (younger slices, drawn later and to the right, end up on top).
    label_groups = []
    for k, (s, xc) in enumerate(zip(slices, x_centers)):
        lat0, lon0 = s["lat0"], s["lon0"]
        base_z = 10 * k

        def project(lon, lat, xc=xc, lat0=lat0, lon0=lon0):
            px, py = laea(lat, lon, lat0, lon0)
            return xc + px, lat0 + py

        draw_continent(ax, s["rings"], project, base_z)

        n_lines = s["label"].count("\n") + 1 if s["label"] else 0
        # White backing keeps the labels legible where they fall over a
        # neighboring panel.
        label_box = dict(facecolor="white", edgecolor="none",
                         boxstyle="round,pad=0.1")
        if labeled and s["label_below"]:
            # Beneath the panel: age, then pole name, offset in points from
            # the panel bottom.
            ax.annotate(
                f"{s['age']} Ma", xy=(xc, s["y_lo"] - 1.5),
                xytext=(0, -s["label_drop"]),
                textcoords="offset points", ha="center", va="top",
                fontsize=LABEL_FONTSIZE, fontweight="bold", zorder=base_z + 9,
                bbox=label_box)
            ax.annotate(
                s["label"], xy=(xc, s["y_lo"] - 1.5),
                xytext=(0, -21 - s["label_drop"]),
                textcoords="offset points", ha="center", va="top",
                fontsize=POLE_LABEL_FONTSIZE, linespacing=1.0,
                zorder=base_z + 9, bbox=label_box)
        elif labeled:
            # Both labels are offsets (points) from the panel top, so the age
            # sits above the pole label at any figure scale and the pair can be
            # lifted together if it collides with a neighbor (stagger_labels).
            pole_label = ax.annotate(
                s["label"], xy=(xc, s["y_hi"] + 1.5),
                xytext=s["label_offset"],
                textcoords="offset points", ha="center", va="bottom",
                fontsize=POLE_LABEL_FONTSIZE, linespacing=1.0,
                zorder=base_z + 9, bbox=label_box)
            age_label = ax.annotate(
                f"{s['age']} Ma", xy=(xc, s["y_hi"] + 1.5),
                xytext=(s["label_offset"][0],
                        s["label_offset"][1]
                        + 1.15 * POLE_LABEL_FONTSIZE * n_lines + 3),
                textcoords="offset points",
                ha="center", va="bottom", fontsize=LABEL_FONTSIZE, fontweight="bold",
                zorder=base_z + 9, bbox=label_box)
            label_groups.append((pole_label, age_label))
        else:
            ax.text(xc, s["y_hi"] + 4, f"{s['age']} Ma", ha="center",
                    va="bottom", fontsize=LABEL_FONTSIZE, fontweight="bold",
                    zorder=base_z + 9)

    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks(LAT_GRID)
    ax.set_yticklabels([])
    ax.tick_params(length=0)
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)
    ax.set_ylabel("paleolatitude (°N)", fontsize=AXIS_LABEL_FONTSIZE)
    return label_groups


def legend_handles(slices):
    """Legend patches for the province categories drawn in the slices.

    The more minor, areally small categories are still drawn but omitted from
    the legend to keep it compact.
    """
    cat_order = {c: i for i, c in enumerate(CATEGORY_COLOR)}
    legend_skip = {"Belt-Purcell Supergroup", "Neoprot–Cambrian rift"}
    shown = sorted({cat for s in slices for cat, *_ in s["rings"]} - legend_skip,
                   key=lambda c: cat_order[c])
    return [Patch(facecolor=CATEGORY_COLOR[c], edgecolor="0.3", label=c)
            for c in shown]


def save_figure(fig, out_stem):
    """Write ``<out_stem>.pdf`` / ``.png`` to _static/ and close the figure."""
    os.makedirs(STATIC, exist_ok=True)
    for ext in ("pdf", "png"):
        out = os.path.join(STATIC, f"{out_stem}.{ext}")
        fig.savefig(out, bbox_inches="tight", dpi=300)
        print(f"Wrote {os.path.relpath(out, ROOT)}")
    plt.close(fig)


def build_ladder(provinces, panels, out_stem, labeled=False,
                 pitch_fraction=PITCH_FRACTION):
    """Draw one ladder figure and write ``<out_stem>.pdf`` / ``.png`` to _static/.

    Args:
        provinces: province features carrying ``_closed_geometry``.
        panels: list of dicts with ``age`` (Ma), ``plat``, ``plon`` (the
            reconstruction pole) and ``label``, oldest first.
        out_stem: output file name without extension.
        labeled: if True, print each panel's ``label`` (the pole it is
            reconstructed from) in small type beneath the age label.
        pitch_fraction: horizontal distance per 100 Myr as a fraction of the
            widest projected continent (see PITCH_FRACTION).
    """
    slices = prepare_slices(provinces, panels)
    x_centers, limits = ladder_layout(slices, pitch_fraction)
    x_lo, x_hi, y_lo, y_hi = limits
    # Size the figure to the data aspect so equal-area panels are not squashed.
    aspect = (y_hi - y_lo) / (x_hi - x_lo)
    fig_w = 1.55 * len(slices) + 1.5
    fig, ax = plt.subplots(figsize=(fig_w, fig_w * aspect + 1.6))
    label_groups = draw_ladder(ax, slices, x_centers, limits, labeled=labeled)
    if label_groups:
        stagger_labels(fig, label_groups)
    handles = legend_handles(slices)
    # Legend centered below the panel field. The projection, paleolongitude
    # caveat, and data source belong in the figure caption.
    ax.legend(handles=handles, loc="upper center", ncol=len(handles), fontsize=LABEL_FONTSIZE,
              frameon=False, bbox_to_anchor=(0.5, -0.01))
    save_figure(fig, out_stem)


def small_circle(lat, lon, radius, n=181):
    """Points at angular distance ``radius`` (deg) from (lat, lon).

    Returns:
        (lons, lats) arrays tracing the circle.
    """
    la, lo, d = np.radians(lat), np.radians(lon), np.radians(radius)
    az = np.linspace(0.0, 2.0 * np.pi, n)
    lat2 = np.arcsin(np.sin(la) * np.cos(d) + np.cos(la) * np.sin(d) * np.cos(az))
    lon2 = lo + np.arctan2(np.sin(az) * np.sin(d) * np.cos(la),
                           np.cos(d) - np.sin(la) * np.sin(lat2))
    return np.degrees(lon2), np.degrees(lat2)


def globe_projector(proj):
    """Function (lon, lat) -> projected (x, y) for a cartopy projection."""
    src = ccrs.Geodetic()

    def project(lon, lat):
        pts = proj.transform_points(src, np.asarray(lon, float),
                                    np.asarray(lat, float))
        return pts[:, 0], pts[:, 1]
    return project


def screen_angle(proj, start, end):
    """Direction (deg counterclockwise from +x) from one point to another as
    projected by a cartopy projection; equal to the on-screen angle on axes
    of equal aspect.

    Args:
        proj: cartopy projection.
        start, end: (lat, lon) points.
    """
    x, y = globe_projector(proj)([start[1], end[1]], [start[0], end[0]])
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("point is not visible on the globe")
    return float(np.degrees(np.arctan2(y[1] - y[0], x[1] - x[0])))


def draw_orientation_globe(ax, rings, poles, title, land=False,
                           spin_axis=True):
    """One orientation globe: continent, poles with their A95, and sampling sites.

    Args:
        ax: cartopy GeoAxes with an Orthographic projection.
        rings: province rings, in the globe's frame.
        poles: list of dicts with ``lat``, ``lon``, ``circle`` (the
            (lons, lats) of its A95 circle), ``site`` ((lat, lon) of the
            sampling locality) and ``color``, all in the globe's frame, plus
            an optional ``label`` written beside the pole and an optional
            ``site_rotation`` (deg counterclockwise) turning the locality's
            triangle with the crust.
        title: panel title.
        land: if True, draw modern land and coastlines beneath the provinces.
        spin_axis: if True, mark the geographic north pole with a cross.
    """
    proj = ax.projection
    project = globe_projector(proj)
    ax.set_global()
    ax.gridlines(xlocs=range(-180, 181, 30), ylocs=range(-60, 61, 30),
                 color="0.8", lw=0.6, zorder=0)
    ax.gridlines(xlocs=[], ylocs=[0], color="0.6", lw=1.1, zorder=0)
    if land:
        ax.add_feature(cfeature.LAND, facecolor=LAND_COLOR, edgecolor="0.45",
                       lw=0.5, zorder=1)
    # Over modern coastlines the silhouette is not closed, so it does not
    # bridge (and hide) Baffin Bay and the Labrador Sea.
    draw_continent(ax, rings, project, base_z=10, unit=GLOBE_UNIT,
                   close_buffer=0.0 if land else CLOSE_BUFFER)

    geo = ccrs.Geodetic()
    for pole in poles:
        # The A95 circle is projected here and filled in map coordinates:
        # handed to cartopy as a lon/lat ring it can be filled inside out.
        cx, cy = project(*pole["circle"])
        ax.fill(cx, cy, facecolor=pole["color"], alpha=0.25,
                edgecolor=pole["color"], lw=1.0, zorder=30)
        ax.plot(pole["lon"], pole["lat"], marker="o", ms=8,
                color=pole["color"], mec="black", mew=0.8, transform=geo,
                zorder=31)
        site_lat, site_lon = pole["site"]
        triangle = MarkerStyle("^").transformed(
            Affine2D().rotate_deg(pole.get("site_rotation", 0.0)))
        ax.plot(site_lon, site_lat, marker=triangle, ms=10,
                color=pole["color"], mec="black", mew=0.8, transform=geo,
                zorder=31)
        if pole.get("label"):
            px, py = project([pole["lon"]], [pole["lat"]])
            ax.annotate(pole["label"], xy=(px[0], py[0]), xytext=(14, 0),
                        textcoords="offset points", ha="left", va="center",
                        fontsize=LABEL_FONTSIZE, color=pole["color"], zorder=33,
                        bbox=dict(facecolor="white", edgecolor="none",
                                  alpha=0.8, boxstyle="round,pad=0.1"))
    if spin_axis:
        # Geographic (spin-axis) north pole.
        ax.plot(0, 90, marker="+", ms=14, mew=2.0, color="black",
                transform=geo, zorder=32)
    ax.set_title(title, fontsize=AXIS_LABEL_FONTSIZE)


def build_pole_ladder_with_orientation(provinces, panels, out_stem,
                                       pitch_fraction=POLE_ANCHORED_PITCH_FRACTION):
    """Pole ladder (panel b) beneath a row of globes that orient the reader (a).

    The first globe shows the crust of the youngest ladder panel in its
    present-day position, Greenland included, over modern coastlines,
    with each orientation pole (in the Laurentia frame) and its sampling
    locality. Each following globe shows the crust of one orientation pole's
    panel, with Greenland restored to North America, after the rotation that
    sends that pole to the spin axis, as in its panel of the ladder.

    Args:
        provinces: province features carrying ``_closed_geometry`` and
            ``_present_geometry``.
        panels: list of pole panel dicts from load_pole_panels, oldest first.
        out_stem: output file name without extension.
        pitch_fraction: horizontal distance per 100 Myr as a fraction of the
            widest projected continent.

    Raises:
        KeyError: if an ORIENTATION_POLES entry is not one of the ladder panels.
        RuntimeError: if a reconstruction does not send its pole to the spin
            axis.
    """
    by_rockname = {p["rockname"]: p for p in panels}
    missing = [r for r in ORIENTATION_POLES if r not in by_rockname]
    if missing:
        raise KeyError(f"{missing} are not ladder panels")

    present_poles, recon_globes = [], []
    for rockname, color in ORIENTATION_POLES.items():
        opanel = by_rockname[rockname]
        age, plat, plon = opanel["age"], opanel["plat"], opanel["plon"]
        euler = reconstruction_euler(plat, plon)
        plat_r, _ = pmag.pt_rot(euler, [plat], [plon])
        if abs(plat_r[0] - 90.0) > 1e-6:
            raise RuntimeError(f"{rockname} reconstruction left the pole at "
                               f"{plat_r[0]:.3f} N")
        name = opanel["label"].replace("\n", " ")
        # Present-day locality; a Greenland locality is restored to North
        # America along with its crust before the reconstruction rotation.
        # A second point 1 deg (present-day) north of the locality carries
        # its orientation through the rotations, so its triangle can turn with
        # the crust between globes.
        site = (opanel["slat"], opanel["slon"])
        site_pts = np.array([[site[1], site[0]], [site[1], site[0] + 1.0]])
        if opanel["terrane"] == "Laurentia-Greenland":
            site_pts = np.column_stack(rotate_lonlat(site_pts,
                                                     GREENLAND_EULER))
        rlon, rlat = rotate_lonlat(site_pts, euler)
        # The A95 circle is rotated with the continent rather than recomputed
        # about the spin axis, where the small-circle formula is degenerate.
        circle = small_circle(plat, plon, opanel["a95"])
        present_poles.append({"lat": plat, "lon": plon, "circle": circle,
                              "site": site, "color": color, "label": name})
        recon_rings = slice_rings(provinces, age, euler)
        all_lon = np.concatenate([e[0] for _, e, _ in recon_rings])
        all_lat = np.concatenate([e[1] for _, e, _ in recon_rings])
        _, lon0 = spherical_centroid(all_lat, all_lon)
        recon_globes.append({
            "rings": recon_rings, "lon0": lon0,
            "title": f"{age} Ma: {name} pole",
            "poles": [{"lat": 90.0, "lon": 0.0,
                       "circle": rotate_lonlat(np.column_stack(circle), euler),
                       "site": (rlat[0], rlon[0]), "color": color,
                       "site_north": (rlat[1], rlon[1])}],
            "site_present": (site, (site[0] + 1.0, site[1]))})
    # The present-day globe shows the crust of the youngest ladder panel, so
    # the reader sees all of the outline the reconstructions build toward.
    youngest = min(p["age"] for p in panels)
    present_rings = slice_rings(provinces, youngest, greenland_closed=False)

    slices = prepare_slices(provinces, panels)
    x_centers, limits = ladder_layout(slices, pitch_fraction)
    x_lo, x_hi, y_lo, y_hi = limits
    aspect = (y_hi - y_lo) / (x_hi - x_lo)

    # Layout in inches: a row of globes on top, with the legend to the left of
    # the present-day globe, and the ladder spanning beneath them.
    fig_w = 1.55 * len(slices) + 1.5
    left, right, bottom = 0.8, 0.2, 0.2
    legend_x, legend_w = 0.2, 3.0
    ladder_w = fig_w - left - right
    ladder_h = ladder_w * aspect
    n_globes = 1 + len(recon_globes)
    arrow_gap, globe_gap, top_gap, top_pad = 2.4, 0.6, 0.8, 0.6
    globe_d = (fig_w - right - legend_x - legend_w - arrow_gap
               - globe_gap * (n_globes - 2)) / n_globes
    fig_h = bottom + ladder_h + top_gap + globe_d + top_pad
    fig = plt.figure(figsize=(fig_w, fig_h))

    def frac(x, y, w, h):
        return [x / fig_w, y / fig_h, w / fig_w, h / fig_h]

    globe_y = bottom + ladder_h + top_gap
    globe_x = [legend_x + legend_w]
    globe_x.append(globe_x[0] + globe_d + arrow_gap)
    for _ in recon_globes[1:]:
        globe_x.append(globe_x[-1] + globe_d + globe_gap)

    proj_present = ccrs.Orthographic(central_longitude=-80,
                                     central_latitude=40)
    ax_present = fig.add_axes(frac(globe_x[0], globe_y, globe_d, globe_d),
                              projection=proj_present)
    draw_orientation_globe(ax_present, present_rings, present_poles,
                           "present-day orientation", land=True)
    globe_axes = [ax_present]
    for x, globe in zip(globe_x[1:], recon_globes):
        proj = ccrs.Orthographic(central_longitude=globe["lon0"],
                                 central_latitude=ORIENTATION_RECON_CENTER_LAT)
        ax = fig.add_axes(frac(x, globe_y, globe_d, globe_d), projection=proj)
        # The triangles stand upright on the present-day globe; here each is
        # turned by the change in on-screen direction of present-day north at
        # its locality, so it rotates with the crust.
        for pole in globe["poles"]:
            pole["site_rotation"] = (
                screen_angle(proj, pole["site"], pole["site_north"])
                - screen_angle(proj_present, *globe["site_present"]))
        # The pole circle already marks the spin axis on these globes.
        draw_orientation_globe(ax, globe["rings"], globe["poles"],
                               globe["title"], spin_axis=False)
        globe_axes.append(ax)
    ax_ladder = fig.add_axes(frac(left, bottom, ladder_w, ladder_h))

    # Arrow from the present-day globe to the reconstructions.
    arrow_y = globe_y + globe_d / 2
    x0 = globe_x[0] + globe_d + 0.15
    x1 = globe_x[1] - 0.15
    fig.add_artist(FancyArrowPatch(
        (x0 / fig_w, arrow_y / fig_h), (x1 / fig_w, arrow_y / fig_h),
        transform=fig.transFigure, arrowstyle="-|>", mutation_scale=25,
        lw=2.0, color="0.2"))
    # Wording split above and below the arrow to fit the gap.
    fig.text((x0 + x1) / 2 / fig_w, (arrow_y + 0.15) / fig_h,
             "rotate each pole\nto spin axis", ha="center", va="bottom",
             fontsize=LABEL_FONTSIZE, linespacing=1.1)
    fig.text((x0 + x1) / 2 / fig_w, (arrow_y - 0.15) / fig_h,
             "to reconstruct\nLaurentia", ha="center", va="top",
             fontsize=LABEL_FONTSIZE, linespacing=1.1)

    label_groups = draw_ladder(ax_ladder, slices, x_centers, limits,
                               labeled=True)
    stagger_labels(fig, label_groups)

    # Two panels: the row of globes (a) and the ladder (b), divided by a
    # horizontal rule, each lettered at the left edge of the figure. The rule
    # sits halfway between the highest ladder label and the bottom of the
    # globes, measured after the labels have been staggered.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    labels_top = max(t.get_window_extent(renderer).y1
                     for group in label_groups for t in group) / fig.dpi
    rule_y = (labels_top + globe_y) / 2
    fig.add_artist(Line2D([legend_x / fig_w, (fig_w - right) / fig_w],
                          [rule_y / fig_h, rule_y / fig_h],
                          transform=fig.transFigure, color="0.5", lw=1.0))
    fig.text(legend_x / fig_w, (globe_y + globe_d) / fig_h, "a",
             fontsize=PANEL_LETTER_FONTSIZE, fontweight="bold", ha="left",
             va="bottom")
    fig.text(legend_x / fig_w, (rule_y - 0.1) / fig_h, "b",
             fontsize=PANEL_LETTER_FONTSIZE, fontweight="bold", ha="left",
             va="top")

    # Province legend plus the globe symbols, beside the present-day globe.
    handles = legend_handles(slices) + [
        Line2D([], [], ls="none", marker="o", ms=8, color="0.6", mec="black",
               mew=0.8, label="pole (with A$_{95}$)"),
        Line2D([], [], ls="none", marker="^", ms=10, color="0.6",
               mec="black", mew=0.8, label="sampling locality"),
    ]
    fig.legend(handles=handles, loc="center left", fontsize=LABEL_FONTSIZE, frameon=False,
               borderaxespad=0.0,
               bbox_to_anchor=(legend_x / fig_w, arrow_y / fig_h))
    save_figure(fig, out_stem)


def load_pole_panels():
    """Look up the POLE_PANELS poles in the Laurentia frame.

    Returns:
        list of dicts (age, plat, plon, a95, slat, slon, rockname, label and
        label placement), oldest first.

    Raises:
        KeyError: if a POLE_PANELS rock name does not match exactly one pole.
    """
    poles = load_path(0, 4000, kent=True)
    panels = []
    for rockname, label in POLE_PANELS.items():
        match = poles[poles["ROCKNAME"] == rockname]
        if len(match) != 1:
            raise KeyError(f"{rockname!r} matched {len(match)} poles")
        row = match.iloc[0]
        panels.append({"age": int(row["nominal age"]), "plat": row["PLAT"],
                       "plon": row["PLONG"], "a95": row["A95"],
                       "slat": row["SLAT"], "slon": row["SLONG"],
                       "rockname": rockname, "terrane": row["Terrane"],
                       "label": label,
                       "label_below": rockname in POLE_LABELS_BELOW,
                       "label_drop": POLE_LABELS_BELOW.get(rockname, 0.0),
                       "label_offset": POLE_LABEL_OFFSET.get(rockname,
                                                             (0.0, 0.0))})
    return sorted(panels, key=lambda p: -p["age"])


def main():
    path = pd.read_csv(SPHEREUDE_PATH_CSV)
    with open(PROVINCES_GEOJSON) as fh:
        provinces = json.load(fh)["features"]
    # Restore Greenland to North America once, before any reconstruction.
    for feat in provinces:
        feat["_present_geometry"] = sgeom.shape(feat["geometry"])
        feat["_closed_geometry"] = close_greenland(feat["_present_geometry"])

    # Spline ladder at regular ages.
    spline_panels = []
    for age in RECON_AGES:
        plat, plon = sample_pole(path, age)
        spline_panels.append({"age": age, "plat": plat, "plon": plon,
                              "label": None})
    build_ladder(provinces, spline_panels, "Laurentia_reconstructions_ladder")

    # Pole ladder: each panel from one compiled pole at its nominal age.
    # Opened by two globes (a, b) that orient the reader to the polygons.
    build_pole_ladder_with_orientation(
        provinces, load_pole_panels(),
        "Laurentia_reconstructions_ladder_pole_ages")


if __name__ == "__main__":
    main()
