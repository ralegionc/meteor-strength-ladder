# Meteor Strength Ladder

**Can 1.6 million camera meteors rank meteor showers from fragile to strong, using nothing but how deep
they get before they flare?**

A meteoroid hitting the air feels a ram pressure P = ρv², where ρ is the air density at its height and v
its speed. Weak, fluffy bodies should crumble and flare high up, at low pressure. Strong, compact bodies
should survive deeper, to higher pressure. If that is true, each meteor shower should sit at its own
pressure, and showers should line up on a ladder.

I tested this on the full Global Meteor Network (GMN) catalogue, 2018 to 2026, with hypotheses and kill
criteria written down before the analysis ([PREREGISTRATION.md](PREREGISTRATION.md)). A second
pre-registered round ([PREREGISTRATION_R2.md](PREREGISTRATION_R2.md)) asked *why* some showers are strong.

![hero](figures/hero_height_speed.png)

*Each outlined cloud is a major shower in the plane of entry speed and height of peak brightness. Dots
are the medians of 162 minor showers. Dashed lines are equal ram pressure. Colour is each shower's
pressure compared with sporadic meteors of the same speed, mass and entry angle: yellow survives deeper
than expected, blue breaks up higher.*

## Short answer

- **Round 2: the Sun bakes meteoroids hard.** Showers whose orbits pass closer to the Sun survive deeper
  into the air: about 1.8 times the pressure for every tenfold step closer, at the same speed and orbit
  type. Among sporadic meteors the same direction appears in all 33 of 33 orbit-and-speed cells.
- **Round 2 known answers land at the very bottom.** With loosened cuts, the τ Herculids and Draconids,
  the softest showers on record, rank 361 and 359 of 361.
- **A ladder exists and it is very stable.** Among 177 showers with at least 300 good meteors, the 90th
  percentile shower reaches 3.0 times the pressure of the 10th. Ranking the showers separately from odd
  and even years gives the same order (Spearman 0.99).
- **It agrees with what is known.** The Geminids, from the rocky asteroid Phaethon, sit in the top third
  (rank 51 of 177, inside the pre-registered cut of 59). The Andromedids, debris of comet Biela, which
  famously broke apart in 1846, are dead last in both versions of the ladder. I did not pre-register that
  check, but it is the clearest single result here.
- **Speed matters as much as material.** Faster meteors peak at lower pressure whatever they are made of.
  After comparing each shower with sporadics at the same speed (a deviation from the plan, explained
  below), the ladder keeps its order (Spearman 0.92 with the planned version). It also matches the
  independent machine-learning hardness classes of Hemmelgarn, Moskovitz & Vida (2026) in 10 of 11
  pairs, against 8 of 11 for the planned version.
- **No single law sets the height where meteors first light up** (H2 failed). The answer depends on orbit
  type and speed range.
- **Orbit type predicts strength only for slow meteors** (H3 failed, 6 of 10 speed bins).
- **Where along the path a meteor peaks says nothing about strength** (H4 failed, Spearman 0.08).

## Round 2: baked by the Sun

Round 1 showed *that* showers differ. The top of the ladder held the Southern δ Aquariids, Geminids and
σ Hydrids, which all pass close to the Sun. Repeated heating at each pass could sinter loose dust into
stronger grains and drive off volatiles (Geminid meteors are known to be short of sodium). Round 2 tested
this, with the pre-registration committed before any perihelion value was compared with strength.

![sun baking](figures/r2_sun_baking.png)

| test | prediction | result | verdict |
|---|---|---|---|
| **H5** Sun-baking across showers | log q coefficient < 0, 95% CI excludes 0 (controls: speed, TJ) | −0.25 [−0.33, −0.17]; Spearman(q, strength) −0.65 | **holds** |
| **H5b** Sun-baking within sporadics | slope negative in ≥ 70% of orbit-class × speed cells | 33 of 33 | **holds** |
| **H6** single-body ablation theory | coefficients on mass, cos z, scale height, speed = 1/3, 1, −1, 0 | 0.27, 0.68, +3.37, −0.19 | **fails** |
| **H7** H2 failed because of camera sensitivity | orbit classes agree better for bright meteors | they disagree more (spread 1.35 bright vs 0.33 faint) | **fails** |
| **K1b** loose cuts: Draconids bottom third, Geminids top half | | Draconids 359 of 361, Geminids 99 | passes |
| **K3b** τ Herculids below Lyrids | | τ Herculids 361 of 361, Lyrids 296 | passes |
| **K5** only each shower's velocity core | Spearman ≥ 0.9, Andromedids bottom 5 | 0.993, Andromedids last | passes |
| **K6** peak magnitude instead of mass | Spearman ≥ 0.9 | 0.978 (H5 still holds, −0.23) | passes |
| **K7** physics yardstick vs sporadic yardstick | report | Spearman 0.905 | |

In plain numbers: the Southern δ Aquariids (perihelion 0.08 AU) reach 1.24 times the sporadic pressure
and the Geminids (0.15 AU) 1.06 times, while the Perseids (0.95 AU) reach 0.69 and the Leonids (0.99 AU)
0.50. The σ Hydrids, the round 1 surprise, pass at 0.26 AU, so much of their strength is no longer odd.

![sporadic cells](figures/r2_sporadic_cells.png)

![known answers](figures/r2_known_answers.png)

**The physics yardstick half works.** Classical single-body ablation predicts that pressure at peak
grows as mass^(1/3). The data give 0.27 to 0.32, close to that. But the entry-angle term is too weak, and
the scale-height term has the wrong sign. Scale height rises with altitude, so it mostly stands in for
height itself. The theory's ranking of showers still agrees with the sporadic yardstick (0.905), and H5
holds on both.

**H2's failure is not a camera effect.** If faint meteors were being caught late, the orbit classes
should agree once only bright meteors are used. They agree less. Begin height carries real differences
in what the meteoroids are made of.

**Exploratory: the two begin-height bands.** Round 1 showed two parallel bands among Jupiter-family
sporadics. They do not split by year, network region or number of stations, so they are not camera
groups. They split by perihelion: the share in the deep-starting band doubles from 24% at q > 0.9 AU to
48% at q < 0.2 AU. That is the same Sun-baking signal, seen at a different point of the trail (where it
starts rather than where it peaks). This was not pre-registered.

![begin bands](figures/r2_begin_bands.png)

**Round 2 caveats.** Perihelion is tied to orbit shape and to which part of the sky a meteor comes from,
so a speed and TJ control cannot remove every orbital confound. Stream age is not controlled: a young
stream with small q may not have had time to harden. The Andromedids were already known to be last
before H5 was written, so they are not evidence for it.

## Data and method

| step | what |
|---|---|
| Source | GMN trajectory summary, all years (CC BY 4.0): 3,771,341 trajectories, streamed and cut to 31 columns |
| Quality cuts | convergence angle ≥ 15°, both ends of the trail in a camera's view, fit error ≤ the catalogue median, 11 to 73 km/s, radiant ≥ 15° high: **1,640,613 meteors** |
| Air density | NRLMSIS 2.1 at each meteor's time, place and height (pymsis); US Standard Atmosphere 1976 as a check |
| Pressure | P = ρ(height of peak brightness) × v², with v the initial speed |
| Planned ladder | log P ~ shower + spline(log mass) + log cos(zenith angle), read off at the median mass and angle |
| Speed-matched ladder | each shower's median residual against sporadics fitted on spline(log speed) + spline(log mass) + log cos(zenith) |
| Uncertainty | Poisson bootstrap over observing nights, 200 draws |

## Results against the pre-registration

| test | prediction | result | verdict |
|---|---|---|---|
| **H1** ladder exists | 90/10 percentile ratio > 2 and odd/even-year Spearman ≥ 0.7 | ratio 3.02, Spearman 0.99 (177 showers) | **holds** |
| **H2** begin-height law | one of ρv² (slope −2), Ceplecha (−2.5) or ρv³ (−3) inside the 95% CI per orbit class | no prediction inside any CI | **fails** |
| **H3** orbit predicts strength | asteroidal > Jupiter-family > Halley-type in ≥ 70% of speed bins | 60% of bins | **fails** |
| **H4** fragile peaks early | Spearman(median F, pressure) > 0.5 | 0.08 | **fails** |
| **K1** Geminids in the top third | rank ≤ 59 of 177 | rank 51 | passes |
| K1 Draconids in the bottom third | needs ≥ 300 good meteors | only 92 | not testable |
| **K2** atmosphere model | ranking Spearman MSIS vs US Std ≥ 0.9 | 0.986 | passes |
| **K3** vs ML hardness classes | report agreement | 8 of 11 pairs (τ Herculids absent) | reported |

![ladder](figures/ladder.png)

### H2: what sets the height where a meteor first lights up

The begin height of a faint meteor is often explained by assuming the surface heats to a fixed
temperature. That predicts a slope of log density against log speed of −2.5 (Ceplecha's KB parameter).
Constant pressure predicts −2, and constant heating flux predicts −3.

| sporadic orbit class | all speeds | below 50 km/s |
|---|---|---|
| Halley-type (TJ < 2) | −3.34 [−3.35, −3.33] | −2.04 [−2.07, −2.02] |
| Jupiter-family (2 to 3) | −2.30 [−2.32, −2.28] | −1.89 [−1.90, −1.88] |
| asteroidal (TJ > 3) | −2.58 [−2.60, −2.56] | −2.47 [−2.49, −2.45] |

With hundreds of thousands of meteors per class, every interval is narrow, so no textbook exponent fits
exactly. The pattern is still readable:

- Asteroidal meteors stay close to Ceplecha's −2.5 at every speed.
- Slow cometary meteors are close to constant pressure (−2).
- Fast Halley-type meteors start far higher than any of the three laws predict.

That last point is what sputtering (atoms knocked off before true melting) and better camera sensitivity
to fast meteors would both do. The pre-registration wrongly said sputtering would make the slope
*shallower*. Raising begin heights at high speed lowers the density there, which makes the slope
*steeper*, as observed.

![begin height](figures/begin_height_law.png)

### H3: orbit and strength

![orbit classes](figures/orbit_classes.png)

Below 46 km/s the expected order holds in all 6 bins: asteroidal beats Jupiter-family by 5 to 34%, and
Jupiter-family beats Halley-type by 19 to 50%. Above 46 km/s the order reverses in most bins. Few
asteroidal or Jupiter-family orbits are that fast, and those that are probably include misclassified
orbits. By the pre-registered rule, H3 fails.

## Deviation from the plan

**Deviation 1** (added after a smoke test on 2018 to 2020, before the full run; see [LOG.md](LOG.md)).
The sporadic cloud in the hero figure crosses the iso-pressure lines. Pressure at peak falls with speed
for every kind of meteoroid, so the planned ladder, which adjusts for mass and angle but not speed,
partly ranks showers by speed (Spearman −0.52 between shower speed and planned pressure). The
speed-matched ladder cuts that to −0.26. Both ladders are reported. The planned one is the
pre-registered result.

## Surprises worth a second look

- **σ Hydrids** (60 km/s, Halley-type orbit) come out stronger than the Geminids once speed is taken into
  account. Fast cometary showers are not meant to do that.
- **Ursids** are the second most fragile major shower after the Andromedids.
- Among sporadics, the density at begin height splits into two parallel bands at the same speed (visible
  in the Jupiter-family panel). That could be two camera sensitivity classes. Not followed up.

## Caveats

- Pressure at peak brightness is a proxy for strength, not a measured fragmentation pressure. Bright
  fireball networks measure fragmentation directly; GMN video meteors are mostly millimetre-sized.
- Photometric mass assumes a luminous efficiency that itself depends on speed, so the mass adjustment and
  the speed adjustment are not independent.
- Begin heights of faint meteors partly reflect when the camera first sees them. Requiring both ends of
  the trail in view reduces this but does not remove it.
- Minor showers with a few hundred members can include misassociated sporadics. Treat single minor
  showers at the extremes of the ladder with care.
- Prior work: Hemmelgarn, Moskovitz & Vida (2026, arXiv 2604.22986) classify GMN and LO-CAMS meteors into
  ML hardness classes. They report class shares per shower but compute no physical pressure and test no
  scaling law.

## Reproduce

```
python src/fetch.py                 # streams ~3 GB, keeps ~490 MB of parquet
.venv/Scripts/python src/prepare.py # cuts + NRLMSIS densities (~20 min)
.venv/Scripts/python src/analyze.py # tests, writes results/
cd src && ../.venv/Scripts/python figures.py
# round 2 (run from src/)
../.venv/Scripts/python prepare2.py   # scale heights + loose-cut set (~15 min)
../.venv/Scripts/python analyze2.py
../.venv/Scripts/python figures2.py
```

Needs numpy, pandas, pyarrow, scipy, statsmodels/patsy, matplotlib and pymsis.

Data: Global Meteor Network, CC BY 4.0 (Vida et al. 2021, MNRAS 506, 5046).
