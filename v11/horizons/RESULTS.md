# Horizons make branches split for good (horizon_split.py)
**Set-up.** A mass held in a superposition of two places, separated by d. It is coupled to a massless scalar, the gravity stand-in (g^2 = 4 pi G). The superposition is held for proper time T, with smooth on/off ramps.

**Method.** Decoherence D(T) is taken from the field's two-point functions along the worldline(s): inertial, or uniformly accelerated with acceleration a, where the Rindler horizon makes the field thermal at a/2pi (Takagi's formulas).

**Decoherence by hold time** (d = 0.2, D/(G m^2)):

| T | 5 | 10 | 20 | 40 | 80 |
|---|---|---|---|---|---|
| inertial | 9.96e-3 | 9.90e-3 | 9.88e-3 | 9.87e-3 | 9.85e-3 |
| accelerated, a = 1 | 2.94e-2 | 3.99e-2 | 6.09e-2 | 1.03e-1 | 1.87e-1 |
| Gamma T | 1.05e-2 | 2.11e-2 | 4.21e-2 | 8.42e-2 | 1.68e-1 |

- **No horizon:** D saturates. Only the switching radiation remains, and slower ramps make it smaller.
- **With a horizon:** D grows linearly. The slope equals Gamma exactly (each doubling of T adds Gamma times the extra time), plus a constant switching offset.
- **Rate:** Gamma = (g^2 m^2/2) Sp(0) -> G m^2 d^2 a^3 / (6 pi) for a d << 1. This was checked against the exact Sp(0) for a from 0.5 to 2 and d from 0.1 to 0.4, agreeing to within 1-3% (from the a d corrections).
- The d^2 a^3 scaling is the same as Danielson, Satishchandran & Wald's electromagnetic result for Rindler / Killing horizons (2205.06279, 2301.00026), here with the scalar stand-in.
- **Caveat:** gravity proper radiates from the quadrupole, so the real gravitational rate has higher powers (DSW give their own formula).

**Rate in SI units:** Gamma = (m/m_P)^2 d^2 (a/c^2)^3 c / (6 pi), for the scalar stand-in.

| case | Gamma |
|---|---|
| BMV bead held at Earth's surface (a = g) | ~3e-61 per second |
| 1 microgram, 1 mm, a = 1e12 g | ~4e-14 per second |
| Planck mass, 1 mm, a = 1e20 g | ~2e+13 per second |

The last row is outside the formula's range (a d/c^2 is about 100, not << 1), so it only shows a trend. A lab on Earth is not eternally accelerated in flat space, so the a = g row only shows the scale.

**Reading under the branch law.** Without a horizon, gentle branches can rejoin. With one, the horizon keeps absorbing the 'which branch' difference, so the split grows the longer it is held. The tree branches for good at horizons, and slowness does not help. This reproduces DSW's mechanism in our framework. The same Rindler thermal state is the one behind the modular (Bisognano-Wichmann) clock we have used throughout.
