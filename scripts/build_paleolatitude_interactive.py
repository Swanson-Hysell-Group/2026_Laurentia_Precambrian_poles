"""Interactive (Bokeh) version of the 1800 Ma-present Duluth-paleolatitude figure.

Plots the same poles as ``build_paleolatitude_compilation_figure.py`` (the
updated Precambrian compilation, sedimentary units at their
inclination-shallowing-corrected positions, and the Phanerozoic Laurentia poles
of Torsvik et al., 2012), with the same categories, error bars and
supercontinent bands. Hovering over a pole gives its name, age, grade and
implied Duluth paleolatitude; clicking a pole of the compilation opens its
assessment page in a new tab. Categories can be hidden by clicking their legend
entries.

The plot is written as the committed output of a code cell (input removed) in
``paleolatitude_interactive.ipynb``, which ``paleolatitude.md`` embeds by its
label. As with the interactive pole map (see ``build_pole_map.py``), the
notebook output is raw HTML that MyST serves in its own frame, so the page links
are root-absolute and carry the deploy base path (``BASE_URL``).

Run with the project environment::

    python scripts/build_paleolatitude_interactive.py
"""

import html
import os
import sys

import numpy as np
import pandas as pd
from bokeh.embed import file_html
from bokeh.layouts import column
from bokeh.models import (BoxAnnotation, ColumnDataSource, CustomJS,
                          HoverTool, Label, Legend, LegendItem, Range1d,
                          TapTool)
from bokeh.plotting import figure
from bokeh.resources import CDN

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_pole_map import (  # noqa: E402
    BASE_URL, ROOT, is_published, myst_slug, summary_stem_by_rockname)
from build_paleolatitude_figure import CATEGORIES  # noqa: E402
from build_paleolatitude_compilation_figure import (  # noqa: E402
    AGE_MAX, AGE_MIN, EDIACARAN_ALPHA, EDIACARAN_BASE, PRECAMBRIAN_MIN,
    SUPERCONTINENTS, TIMESCALE_ERAS, TIMESCALE_PERIODS, TORSVIK_COLOR,
    TORSVIK_LABEL, load_torsvik, load_updated)

NOTEBOOK = os.path.join(ROOT, "paleolatitude_interactive.ipynb")
# Label by which paleolatitude.md embeds the plot cell.
CELL_LABEL = "duluth-paleolat-interactive"

# Bokeh markers standing in for the matplotlib markers of CATEGORIES.
BOKEH_MARKER = {"D": "diamond", "s": "square", "^": "triangle", "p": "hex",
                "v": "inverted_triangle", "d": "diamond", "o": "circle"}
MARKER_SIZE = 10
PLOT_HEIGHT = 520
TIMESCALE_HEIGHT = 110
# Approximate Myr per character of timescale label at the plot's typical width,
# used to choose between a full name and its abbreviation.
MYR_PER_CHAR = 13.0

TOOLTIP = """
<div style="font-size:14px;line-height:1.35;max-width:320px;">
  <b>@name</b><br>
  @age_text &middot; @group<br>
  Duluth paleolatitude: @plat_text<br>
  <span style="color:#555;">@link_text</span>
</div>
"""


def page_url(rockname, stem_by_rock):
    """Deployed URL of a pole's assessment page, or '' if it has none."""
    stem = stem_by_rock.get(str(rockname).strip())
    if stem is None or not is_published(stem):
        return ""
    return f"{BASE_URL}/{myst_slug(stem)}"


def fmt_age(age, lo, hi):
    """Age text, with the asymmetric range where there is one."""
    if lo == 0 and hi == 0:
        return f"{age:g} Ma"
    if np.isclose(lo, hi):
        return f"{age:g} &plusmn; {lo:g} Ma"
    return f"{age:g} +{hi:g}/&minus;{lo:g} Ma"


def compilation_source(sub, stem_by_rock, group):
    """ColumnDataSource of compilation poles for one category."""
    urls = [page_url(r, stem_by_rock) for r in sub["ROCKNAME"]]
    ages = sub["nominal age"].to_numpy(float)
    age_lo = sub["age_lo"].to_numpy(float)
    age_hi = sub["age_hi"].to_numpy(float)
    plat = sub["Duluth_plat"].to_numpy(float)
    err = sub["plat_err"].to_numpy(float)
    grade = sub["Grade"].astype(str).to_numpy()
    return ColumnDataSource(dict(
        age=ages, plat=plat,
        age_young=ages - age_lo, age_old=ages + age_hi,
        plat_lo=plat - err, plat_hi=plat + err,
        alpha=np.where(ages < EDIACARAN_BASE, EDIACARAN_ALPHA, 1.0),
        name=[html.escape(str(r)) for r in sub["ROCKNAME"]],
        age_text=[fmt_age(a, lo, hi) for a, lo, hi in
                  zip(ages, age_lo, age_hi)],
        group=[f"{group} (grade {g})" for g in grade],
        plat_text=[f"{p:.1f}&deg; &plusmn; {e:.1f}&deg;"
                   for p, e in zip(plat, err)],
        url=urls,
        link_text=["click to open its assessment page" if u
                   else "no assessment page" for u in urls]))


def torsvik_source(torsvik):
    """ColumnDataSource of the Phanerozoic Torsvik et al. (2012) poles."""
    ages = torsvik["Age"].to_numpy(float)
    plat = torsvik["Duluth_plat"].to_numpy(float)
    err = torsvik["A95"].fillna(0).to_numpy(float)
    return ColumnDataSource(dict(
        age=ages, plat=plat, age_young=ages, age_old=ages,
        plat_lo=plat - err, plat_hi=plat + err, alpha=np.ones(len(ages)),
        name=[html.escape(str(f)) for f in torsvik["Formation"]],
        age_text=[f"{a:g} Ma" for a in ages],
        group=["Torsvik et al. (2012)"] * len(ages),
        plat_text=[f"{p:.1f}&deg; &plusmn; {e:.1f}&deg;"
                   for p, e in zip(plat, err)],
        url=[""] * len(ages),
        link_text=[html.escape(str(r)) for r in
                   torsvik["GPDB RefNo/Reference"]]))


def add_poles(fig, source, color, marker):
    """Draw one group of poles with age and paleolatitude error bars.

    The error bars are segment glyphs rather than annotations so that hiding a
    group from the legend hides its error bars too.

    Returns:
        (marker renderer, list of all renderers of the group).
    """
    bars = [fig.segment("age_young", "plat", "age_old", "plat", source=source,
                        line_color=color, line_width=1, line_alpha="alpha"),
            fig.segment("age", "plat_lo", "age", "plat_hi", source=source,
                        line_color=color, line_width=1, line_alpha="alpha")]
    markers = fig.scatter("age", "plat", source=source, marker=marker,
                          size=MARKER_SIZE, fill_color=color,
                          fill_alpha="alpha", line_color="black",
                          line_width=0.5, line_alpha="alpha")
    return markers, bars + [markers]


def timescale_strip(x_range, width_policy):
    """Era (upper row) and period (lower row) boxes beneath the plot."""
    fig = figure(height=TIMESCALE_HEIGHT, x_range=x_range,
                 y_range=Range1d(0, 1), sizing_mode=width_policy,
                 toolbar_location=None, tools="", min_border_left=60,
                 min_border_right=20, outline_line_color=None)
    fig.yaxis.visible = False
    fig.grid.visible = False
    fig.xaxis.axis_label = "Age (Ma)"
    for items, y0, size in [(TIMESCALE_ERAS, 0.5, "11px"),
                            (TIMESCALE_PERIODS, 0.0, "10px")]:
        for name, abbr, top, base in items:
            x0, x1 = max(top, AGE_MIN), min(base, AGE_MAX)
            if x1 <= x0:
                continue
            fig.quad(left=x0, right=x1, bottom=y0, top=y0 + 0.5,
                     fill_color="white", line_color="black", line_width=0.6)
            span = x1 - x0
            text = (name if len(name) * MYR_PER_CHAR <= span
                    else abbr if len(abbr) * MYR_PER_CHAR <= span else None)
            if text:
                fig.add_layout(Label(x=(x0 + x1) / 2, y=y0 + 0.25, text=text,
                                     text_align="center",
                                     text_baseline="middle",
                                     text_font_size=size))
    return fig


def build_plot():
    """Build the Bokeh layout of the Duluth-paleolatitude plot."""
    updated = load_updated(PRECAMBRIAN_MIN, AGE_MAX)
    torsvik = load_torsvik()
    stem_by_rock = summary_stem_by_rockname()

    x_range = Range1d(AGE_MAX, AGE_MIN, bounds=(AGE_MIN, AGE_MAX))
    fig = figure(height=PLOT_HEIGHT, sizing_mode="stretch_width",
                 x_range=x_range, y_range=Range1d(-75, 75, bounds=(-90, 90)),
                 tools="xpan,xwheel_zoom,box_zoom,reset,save",
                 active_scroll=None, toolbar_location="above",
                 min_border_left=60, min_border_right=20,
                 title="Position of Duluth (lat = 46.79°N, lon = 92.10°W) "
                       "implied by Laurentia poles")
    fig.title.text_font_size = "15px"
    fig.yaxis.axis_label = "Paleolatitude (°)"
    fig.xaxis.visible = False   # ages are on the timescale strip beneath
    fig.min_border_bottom = 0
    fig.xgrid.visible = False

    for name, young, old, fill in SUPERCONTINENTS:
        fig.add_layout(BoxAnnotation(left=young, right=old, fill_color=fill,
                                     fill_alpha=0.14, line_alpha=0))
        fig.add_layout(Label(x=(young + old) / 2, y=72, text=name,
                             text_align="center", text_baseline="top",
                             text_font_style="bold", text_font_size="13px",
                             text_color="#333"))
    fig.line([AGE_MAX, AGE_MIN], [0, 0], line_color="grey", line_width=0.8,
             line_dash="dotted")
    # Path features named on the static figure.
    for x, y, text, align in [(1110, 68, "Logan Loop", "center"),
                              (1075, 32, "Keweenawan Track", "left"),
                              (915, -45, "Grenville Loop", "right")]:
        fig.add_layout(Label(x=x, y=y, text=text, text_align=align,
                             text_font_style="italic",
                             text_font_size="12px", text_color="#333"))

    items, hoverable, linked = [], [], []
    for label, color, marker in CATEGORIES:
        # Oldest first, so the legend swatch (drawn from the first point) is
        # not one of the faded Ediacaran poles.
        sub = updated[updated["cat_label"] == label].sort_values(
            "nominal age", ascending=False)
        if sub.empty:
            continue
        group = label.replace(" poles", "").replace(" A", "").replace(" B", "")
        markers, renderers = add_poles(
            fig, compilation_source(sub, stem_by_rock, group), color,
            BOKEH_MARKER[marker])
        items.append(LegendItem(label=label, renderers=renderers))
        hoverable.append(markers)
        linked.append(markers)
    torsvik = torsvik.sort_values("Age", ascending=False)
    markers, renderers = add_poles(fig, torsvik_source(torsvik), TORSVIK_COLOR,
                                   BOKEH_MARKER["o"])
    items.append(LegendItem(label=TORSVIK_LABEL, renderers=renderers))
    hoverable.append(markers)

    fig.add_tools(HoverTool(renderers=hoverable, tooltips=TOOLTIP,
                            point_policy="snap_to_data"))
    # Clicking a compilation pole opens its page in a new tab; the plot sits
    # in a frame, so the page is opened from the top-level window.
    open_page = CustomJS(code="""
        const source = cb_data.source;
        const i = source.selected.indices[0];
        if (i !== undefined && source.data.url[i]) {
            window.open(source.data.url[i], '_blank', 'noopener');
        }
        source.selected.indices = [];
    """)
    fig.add_tools(TapTool(renderers=linked, callback=open_page))

    legend = Legend(items=items, location="bottom_left",
                    click_policy="hide", label_text_font_size="12px",
                    background_fill_alpha=0.85)
    fig.add_layout(legend)
    return column(fig, timescale_strip(x_range, "stretch_width"),
                  sizing_mode="stretch_width")


def framed_html(layout):
    """Standalone Bokeh HTML wrapped in an iframe for the notebook output."""
    page = file_html(layout, CDN, "Duluth paleolatitude")
    height = PLOT_HEIGHT + TIMESCALE_HEIGHT + 60
    return (f'<iframe srcdoc="{html.escape(page, quote=True)}" '
            f'style="width:100%;height:{height}px;border:none;" '
            f'title="Interactive Duluth paleolatitude plot"></iframe>')


NOTEBOOK_MD = """\
# Interactive Duluth paleolatitude

Paleolatitude of Duluth, Minnesota implied by Laurentia poles from 1800 Ma to \
the present, as in the figure on the [paleolatitude page](paleolatitude.md). \
Hover over a pole for its name, age, grade and implied paleolatitude, and click \
a pole of the compilation to open its assessment page. Click a legend entry to \
hide or show that group of poles; drag or use the zoom tools to look at an \
interval in detail."""

CELL_SOURCE = f"""\
#| label: {CELL_LABEL}
import sys
sys.path.insert(0, "scripts")
from IPython.display import HTML
from build_paleolatitude_interactive import build_plot, framed_html

HTML(framed_html(build_plot()))"""


def write_notebook():
    """Write the notebook with the plot as a committed code-cell output."""
    import nbformat as nbf

    cell = nbf.v4.new_code_cell(source=CELL_SOURCE)
    cell.metadata = {"tags": ["remove-input"]}
    cell.execution_count = 1
    cell.outputs = [nbf.v4.new_output(
        "execute_result", data={"text/html": framed_html(build_plot()),
                                "text/plain": "<IPython.core.display.HTML object>"},
        metadata={}, execution_count=1)]
    nb = nbf.v4.new_notebook()
    nb.cells = [nbf.v4.new_markdown_cell(NOTEBOOK_MD), cell]
    nb.metadata["kernelspec"] = {
        "display_name": "Python 3", "language": "python", "name": "python3"}
    with open(NOTEBOOK, "w", encoding="utf-8") as fh:
        nbf.write(nb, fh)
    print(f"Wrote {os.path.relpath(NOTEBOOK, ROOT)}")


if __name__ == "__main__":
    write_notebook()
