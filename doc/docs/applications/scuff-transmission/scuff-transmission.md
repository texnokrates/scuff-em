# scuff-transmission

The documentation for [[scuff-transmission]] has not yet been
ported from its earlier version. For the time being, please
[consult the archived upstream documentation][EarlierVersion]
(the upstream project has been unmaintained since 2018; its
documentation is frozen but still online).

[EarlierVersion]: https://homerreid.github.io/scuff-em-documentation/applications/scuff-transmission/scuff-transmission/

## Flux monitor planes (this fork)

The `.transmission` data-file columns 3--6 report the *net* time-averaged
Poynting flux through two horizontal monitor planes: the upward-normal
flux at `--ZAbove` (columns 3, 5) and the downward-normal flux at
`--ZBelow` (columns 4, 6), normalized to the incident plane-wave flux.
For incidence from below (the default), the upward-flux column equals
the transmittance $T$, while the downward-flux column equals $R-1$, so
the reflectance is $R = 1 + \text{{col}}_{4,6}$.

These plane-integrated fluxes equal the diffracted-channel power sums
only in the far field; monitors placed inside the evanescent near field
of the scatterer pick up reactive cross terms and can yield
$T>1$ or $R<0$ (upstream issue #64). Since this fork's batch-9 work,
when `--ZAbove`/`--ZBelow` are not given, the monitors default to the
geometry bounding box $\pm$ one free-space wavelength (per frequency),
which makes the columns energy-physical for ordinary far-field
questions. Near grazing diffraction anomalies (Rayleigh anomalies) the
convergence of the plane fluxes toward the channel-power sums is slow;
if you work exactly at an anomaly, push the monitors farther out
explicitly (e.g. several cell pitches) and/or compute channel-resolved
powers from the diffracted amplitudes.

