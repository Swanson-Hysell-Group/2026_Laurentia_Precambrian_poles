# Laurentia paleolatitude through time

The poles in this compilation imply a paleolatitude for any locality on Laurentia through time. The figures below track the paleolatitude of Duluth, Minnesota (46.79°N, 92.10°W) — on the southern margin of the Superior province — implied by each pole, following the top panel of Figure 4.5 of [Swanson-Hysell (2021)](https://doi.org/10.1016/B978-0-12-818533-9.00009-6). Markers are colored and shaped by terrane and reliability grade; vertical bars are A{sub}`95` and horizontal bars are the age uncertainty. Poles uncertain by 50 Myr or more are omitted.

The compilation spans 1800 Ma to the present. Precambrian poles are the site-level recreations from the 2022 Kringerdalen and 2026 Iloranta workshops; Phanerozoic poles are the Laurentia subset of the Torsvik et al. (2012) compilation. Bands mark the durations of Nuna (1820–1380 Ma), Rodinia (1060–718 Ma), and Pangea (320–175 Ma).

:::{figure} _static/Laurentia_paleolatitude_compilation_1800_0.png
:alt: Duluth paleolatitude implied by Laurentia poles, 1800 Ma to present
:width: 100%

Paleolatitude of Duluth implied by Laurentia poles from 1800 Ma to the present.
:::

The same figure is interactive below: hover over a pole for its name, age, grade and implied paleolatitude, and click a pole of the compilation to open its assessment page. Clicking a legend entry hides or shows that group of poles, and the toolbar zooms and pans.

:::{embed} #duluth-paleolat-interactive
:::

The updated compilation is compared with the compilation as of the 2017 Nordic workshop for 1180–700 Ma interval. The upper panel is that 2017 compilation ([Evans et al., 2021](https://doi.org/10.1016/B978-0-12-818533-9.00007-2)) and the lower panel is the updated one. Bands mark the Grenvillian Orogeny (Rodinia assembly), the stable supercontinent interior, and Rodinia break-up.

:::{figure} _static/Laurentia_paleolatitude_comparison_1180_700.png
:alt: Duluth paleolatitude implied by Laurentia poles, 1180–700 Ma
:width: 100%

The 2017 and updated compilations over the 1180–700 Ma interval spanning the Keweenawan Track, the Grenville Loop, and the assembly and break-up of Rodinia.
:::

Detrital remanence is shallowed during compaction, so a sedimentary pole taken as measured implies a paleolatitude that is a minimum. The sedimentary units are therefore plotted here at their inclination-shallowing-corrected positions, with the vertical bar taken from the equal-area circular approximation to the 95% confidence ellipse of the Kent distribution that carries the flattening uncertainty. Where the data permit, the flattening factor *f* is determined from the directional distribution of the unit itself by the elongation/inclination method of [Tauxe and Kent (2004)](https://doi.org/10.1029/145GM08) or by SVEI; where they do not, *f* is resampled from the compilation of measured flattening factors of [Pierce et al. (2022)](https://doi.org/10.1029/2022GC010682). Each correction, and the as-measured pole it replaces, is tabulated in `data/nordic_summaries/kent_poles_combined.csv` and documented in that unit's assessment notebook. The 2017 comparison panel below is left as Evans et al. (2021) published it, so the two panels together show what correcting for compaction shallowing does to the Tonian and Mesoproterozoic record.

## Paleogeographic reconstructions

The paleolatitude and orientation of Laurentia through time can be visualized with reconstructions in which the continent is rotated so that a paleomagnetic pole sits at the spin axis. Paleolatitude and orientation are constrained in such a reconstruction, while paleolongitude is not. The continent is drawn as the basement provinces of Whitmeyer & Karlstrom (2007), with Greenland restored to North America by closing Baffin Bay and the Labrador Sea (Roest & Srivastava, 1989), and each panel shows only the crust that had formed by that time. Each panel is drawn in a Lambert azimuthal equal-area projection centered on the continent, with the centroid placed at its paleolatitude. Panels are placed from oldest to youngest with horizontal position proportional to age, so the gaps between panels show the time between reconstructions; horizontal position does not convey paleolongitude.

The first set of reconstructions uses individual poles from the compilation, each at its nominal age. Greenland poles are rotated into the Laurentia reference frame and sedimentary poles are corrected for inclination shallowing, as in the figures above. The ca. 1385 Ma reconstruction uses the Belt-Purcell pole (Pilcher, Garnet Range, and Libby formations) rather than the ca. 1382 Ma Greenland poles, which conflict with the rest of the path.

:::{figure} _static/Laurentia_reconstructions_ladder_pole_ages.png
:alt: Paleomagnetic reconstructions of Laurentia from individual poles, 1740 to 719 Ma
:width: 100%

Paleogeographic reconstructions of Laurentia based on compilation paleomagnetic poles. (a) The provinces of Laurentia colored by age and shown in the present-day orientation with the the Cleaver dykes and Melville Bugt dykes poles with the Melville Bugt dyke pole rotated into the Laurentia reference frame. These poles are then used to develop a ca. 1740 Ma and ca. 1630 Ma reconstructions. (b) Reconstructions from poles throughout the time span of the compilation where each time snapshot is a Lambert azimuthal equal-area projection centered on the continent.
:::

The second set samples a spherical spline path fit to the compilation (with SphereUDE; Sapienza et al., 2025) at regular 100 Myr intervals. Some of those ages fall in intervals that lack poles (e.g. 850 Ma), where the reconstruction is an interpolation of the spline rather than a direct constraint.

:::{figure} _static/Laurentia_reconstructions_ladder.png
:alt: Paleomagnetic reconstructions of Laurentia from the spline path every 100 Myr from 1750 to 750 Ma
:width: 100%

Reconstructions of Laurentia from the spline path every 100 Myr from 1750 to 750 Ma.
:::
