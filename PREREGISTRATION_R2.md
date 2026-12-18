# Meteor Strength Ladder, round 2: pre-registration

Written 2026-12-18, after round 1 was published and before any perihelion (q) value was looked at
per shower or related to strength. Same data, same quality cuts and same 177 showers as round 1
unless stated.

## Strength metrics

- **S_sm (primary, from round 1 Deviation 1):** a meteor's log10 pressure at peak brightness minus a
  sporadic baseline fitted on spline(log v) + spline(log m) + log cos z. Shower strength is its median.
- **S_phys (new, physics yardstick).** Classical single-body ablation in an exponential atmosphere
  (no fragmentation, no deceleration) puts peak brightness where m^(1/3) has fallen to 2/3 of its
  initial value. That gives

      P_peak = rho_peak v^2 = m^(1/3) cos z / (3 c H)

  where H is the local density scale height and c = Lambda A / (6 Q rho_m^(2/3)) holds the material
  terms (heat transfer, shape, heat of ablation, bulk density). So
  S_phys = log10 P_peak - (1/3) log10 m - log10 cos z + log10 H = -log10(3c) is a per-meteor
  effective ablation constant. A low value means the body lights up higher than an intact body
  would: fragile. H comes from NRLMSIS 2.1 at the peak height and 1 km above.

## Hypotheses

- **H5 (Sun-baking, shower level).** Showers whose orbits pass closer to the Sun are stronger.
  Across the 177 showers: regression of shower S_sm on log10(median q) + median v + median TJ.
  Holds if the log q coefficient is negative and its 95% bootstrap CI (2,000 resamples of showers)
  excludes 0. Spearman(median q, S_sm) is also reported.
- **H5b (Sun-baking, sporadics).** Within cells of TJ class (<2, 2-3, >3) x 5 km/s speed bin with
  >= 500 sporadics, the slope of meteor S_sm on log10 q is negative. Holds if negative in >= 70% of
  cells.
- **H6 (single-body theory).** For sporadics, regress log10 P_peak on log10 m, log10 cos z,
  log10 H and log10 v. Theory predicts coefficients 1/3, 1, -1, 0. Holds if each estimate is within
  0.1 (mass), 0.25 (cos z, H) and 0.25 (v) of the prediction. Reported per TJ class too.
- **H7 (is H2 a camera effect?).** Repeat the round-1 H2 begin-height regression for sporadics in
  three brightness bins of peak absolute magnitude (<= -1, -1 to +1, > +1). If camera sensitivity
  drives the H2 failure, the slopes should move toward each other as meteors get brighter: holds if
  the spread of the three TJ-class slopes (max - min) is smaller in the brightest bin than in the
  faintest bin, at all speeds and below 50 km/s.

## Checks

- **K1b (Draconids).** With loosened cuts (Qc >= 10, radiant elevation >= 10, no fit-error or
  both-ends-in-view cut, US Standard Atmosphere density), the Draconids must fall in the bottom
  third of all showers with >= 100 loose meteors on S_sm (refitted on the loose set). The Geminids must
  stay in the top half. If the Draconids still have < 100 meteors, K1b is not testable.
- **K3b (tau Herculids).** Same loose ladder: tau Herculids (Hemmelgarn class K, the softest) must
  rank below the Lyrids (class I). Not testable if < 100 meteors.
- **K5 (shower membership).** Recompute S_sm using only each shower's velocity core (members within
  the central 50% of its geocentric speed). Spearman with the full ladder >= 0.9, and the
  Andromedids stay in the bottom 5.
- **K6 (mass control).** Replace photometric mass with peak absolute magnitude in the S_sm baseline.
  Spearman with the round-1 ladder >= 0.9.
- **K7 (two metrics agree).** Spearman(S_sm, S_phys) across showers is reported; if below 0.5,
  H5 is also run on S_phys and both results are given equal weight.

## Exploratory, not tests

- The two parallel bands in the round-1 begin-height plot: split by year and by network region
  (begin longitude) to see if they are camera groups.

## Caveats known in advance

- q is tied to orbit shape, so q, speed and TJ are correlated across showers; H5 controls speed and TJ
  but cannot remove every orbital confound.
- Thermal processing should act on meteoroids over many perihelion passages, so young streams with
  small q may not have had time to harden.
- The Andromedids (q near 0.8 AU, bottom of round 1) are consistent with H5 but were seen before
  this hypothesis was written, so they are not evidence for it.
