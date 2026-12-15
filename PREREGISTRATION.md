# Meteor Strength Ladder: pre-registration

Written 2026-12-11, before any trajectory beyond the 2019 file header was read.

## Question

A meteoroid hitting the air feels a ram (dynamic) pressure P = rho(h) v^2. If it breaks up when P passes its
strength, every meteor shower should sit on its own iso-pressure curve, and showers should line up on a
ladder from fragile to strong. Is that ladder visible in the Global Meteor Network (GMN) catalogue, and what
law sets the height where faint meteors start to glow?

## Data

GMN trajectory summary, all years 2018-2026 (CC BY 4.0), streamed year by year; only needed columns kept.
Air density from NRLMSIS 2.1 (pymsis) at each meteor's time, place and height. US Standard Atmosphere 1976
as a sensitivity check.

## Quality cuts (fixed before analysis)

- convergence angle Qc >= 15 deg
- begin and end both inside a camera field of view (otherwise begin/end heights are truncated)
- at least 2 stations
- median fit error at or below the catalogue median (the best half, as in Hemmelgarn et al. 2026)
- Vinit between 11 and 73 km/s, begin height between 60 and 160 km, peak height between begin and end
- radiant elevation >= 15 deg

## Quantities

- P_beg = rho(H_beg) * Vinit^2, P_peak = rho(H_peak) * Vinit^2 (Pa)
- KB = log10(rho_B [g/cm^3]) + 2.5 log10(v [cm/s]) - 0.5 log10(cos z), Ceplecha 1958, z = radiant zenith
- Matched comparisons use photometric mass bins (log10 m) and cos z as covariates:
  log10 P_peak ~ shower + spline(log10 m) + log10 cos z, fitted on all good meteors; the shower effect at the
  median mass is the "adjusted pressure".
- A shower counts if it has >= 300 good meteors.

## Hypotheses

- **H1 (ladder exists).** Adjusted P_peak differs between showers by more than a factor 2 from the
  10th to 90th percentile shower, and the shower ranking is stable between the two halves of the data
  (odd vs even years): Spearman >= 0.7.
- **H2 (what sets begin height).** For sporadic meteors, within each Tisserand class (TJ > 3, 2-3, < 2),
  the slope b in log10 rho_B = a + b log10 v + c log10 m + d log10 cos z is compared with three predictions:
  constant pressure (b = -2), Ceplecha KB (b = -2.5), constant heating flux (b = -3).
  The winner is the prediction inside the 95% CI (bootstrap over nights). If none is inside, the nearest
  is reported and H2 counts as "no simple law".
- **H3 (orbit predicts strength).** Among sporadic meteors at matched speed (5 km/s bins), mass and
  zenith, adjusted P_peak orders asteroidal (TJ > 3) > Jupiter-family (2 < TJ < 3) > Halley-type (TJ < 2).
  Holds if both gaps are positive in at least 70% of speed bins that hold >= 200 meteors of each class.
- **H4 (fragile peaks early).** Across showers, median F parameter (where along the path the light peaks)
  rises with adjusted P_peak: Spearman > 0.5.

## Known-answer checks (kill criteria)

- **K1.** Geminids must be in the top third of showers by adjusted P_peak, and Draconids (if >= 300 good
  meteors) in the bottom third. If not, the pressure pipeline is treated as broken and H1/H4 are void.
- **K2.** Shower ranking with NRLMSIS vs US Standard Atmosphere: Spearman >= 0.9. If lower, results
  depend on the atmosphere model and are reported as such.
- **K3.** Agreement with the independent ML hardness classes of Hemmelgarn, Moskovitz & Vida 2026
  (arXiv 2604.22986, Table 6/7): Geminids and Southern Delta Aquariids (class E) should be harder than
  Perseids, Orionids, Eta Aquariids (class G), which should be harder than Lyrids (class I) and
  tau Herculids (class K). Reported as agreement count out of these pairwise orderings; no threshold.

## Caveats known in advance

- Faint-meteor begin height is partly a detection threshold. Mass and zenith covariates and the
  both-ends-in-view cut reduce, not remove, this.
- Photometric mass depends on an assumed luminous efficiency that itself depends on speed.
- P at peak brightness is a proxy for strength, not a measured fragmentation pressure.
- Sputtering raises begin heights of fast, large meteoroids (Campbell-Brown); this biases H2 toward
  shallower slopes at high speed. A secondary fit below 50 km/s is reported alongside.
