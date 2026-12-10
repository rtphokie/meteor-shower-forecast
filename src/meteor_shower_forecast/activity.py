"""Shower activity profiles: how a shower's ZHR rises and falls around its peak.

Two selectable models, so they can be compared against observations
(e.g. IMO Visual Meteor Database ZHR profiles):

  - PROFILE_LOGLINEAR ("loglinear", the default): the original model -- an asymmetric
    log-linear (double-exponential) decay, ZHR(t) = peak_zhr * 10^(-B*|t|),
    with B = b_rise before peak and b_decline after (Jenniskens 1994; the
    same form GMN and NASA MEO used). Rates per ShowerDef.decay_source.

  - PROFILE_MOORHEAD2024 ("moorhead2024"): the loglinear model,
    except for the showers where the shape fitted to 20 years of Canadian
    Meteor Orbit Radar (CMOR) data by

        Moorhead, A.V.; Campbell-Brown, M.D.; Brown, P.G. 2024, "The
        Activity Profiles and Peak Flux of Radar Meteor Showers", NASA
        Meteoroid Environment Office, OSMA/MEO/Report-13
        (NTRS 20240005599)

    is both well constrained and an improvement over the loglinear decay-rate data (see
    scripts/build_shower_catalog.py's MOORHEAD_2024_PROFILES for which and
    why). Those showers use the report's type IV generalized logistic
    ("GLD4") profile, eq. 11:

        g(x) ∝ (exp(-a*x/c) + exp(+b*x/c))^(-c),  x = λ☉ - λ0
        a = k(1 - ℓ)  (rise rate),  b = k(1 + ℓ)  (decay rate)

    a and b are natural-log rates per degree of solar longitude. Far from
    the peak this behaves exactly like the loglinear double exponential, but
    `c` rounds off the peak -- several strong showers (e.g. the Southern
    delta-Aquariids) have a broad maximum rather than a sharp spike, which
    the loglinear form can't represent. c -> 0 recovers the (asymmetric
    Laplace) loglinear shape; c is stored as 0 for showers the report fit
    with that form.

    Only the SHAPE is taken from radar. CMOR sees much smaller meteoroids
    than the naked eye does, so its flux amplitude isn't a visual ZHR, and
    its peak time can differ from the visual one through mass sorting.
    The curve is therefore normalized to 1 at its mode and centred on the
    catalog's (IMO visual) peak; peak_zhr still comes from IMO.
"""

from __future__ import annotations

import math

from .catalog import ShowerDef

PROFILE_LOGLINEAR = "loglinear"
PROFILE_MOORHEAD2024 = "moorhead2024"
PROFILES = (PROFILE_LOGLINEAR, PROFILE_MOORHEAD2024)
DEFAULT_PROFILE = PROFILE_LOGLINEAR

# Mean rate of change of solar longitude. The loglinear model treats its
# per-degree B values as per-day (~1.5% error); the radar profile converts
# properly.
DEG_PER_DAY = 360.0 / 365.2422


def _check(profile: str) -> None:
    if profile not in PROFILES:
        raise ValueError(f"Unknown activity profile {profile!r}; choose one of: {', '.join(PROFILES)}")


def uses_radar_profile(shower: ShowerDef, profile: str = DEFAULT_PROFILE) -> bool:
    """True if `shower` is evaluated with the Moorhead et al. 2024 radar
    shape under `profile` (rather than its loglinear decay rates)."""
    _check(profile)
    return profile == PROFILE_MOORHEAD2024 and shower.has_radar_profile


def loglinear_factor(days_from_peak: float, b_rise: float, b_decline: float) -> float:
    """Asymmetric log-linear decay, relative to peak: 10^(-B*|t|)."""
    b = b_rise if days_from_peak < 0 else b_decline
    return 10 ** (-b * abs(days_from_peak))


def _log_h(x: float, a: float, b: float, c: float) -> float:
    """ln(exp(-a*x/c) + exp(b*x/c)), overflow-safe."""
    u, v = -a * x / c, b * x / c
    m = max(u, v)
    return m + math.log(math.exp(u - m) + math.exp(v - m))


def gld4_factor(deg_from_mode: float, k: float, ell: float, c: float) -> float:
    """Moorhead et al. 2024 GLD4 profile (eq. 11), relative to its mode.

    `deg_from_mode` is solar-longitude degrees from the profile's peak
    (λpk, not the fit parameter λ0 -- they differ when the profile is
    asymmetric, eq. 20). c <= 0 means the asymmetric-Laplace limit.
    """
    a, b = k * (1 - ell), k * (1 + ell)
    if c <= 0:
        return math.exp(a * deg_from_mode) if deg_from_mode < 0 else math.exp(-b * deg_from_mode)
    x_pk = c / (a + b) * math.log(a / b)  # mode offset from λ0
    x = deg_from_mode + x_pk
    return math.exp(-c * (_log_h(x, a, b, c) - _log_h(x_pk, a, b, c)))


def activity_factor(shower: ShowerDef, days_from_peak: float, profile: str = DEFAULT_PROFILE) -> float:
    """Shower ZHR relative to its peak ZHR (1.0 at peak), `days_from_peak`
    days from the catalog peak (negative = before), under `profile`.
    Requires shower.has_rate_data.
    """
    if uses_radar_profile(shower, profile):
        return gld4_factor(days_from_peak * DEG_PER_DAY, shower.profile_k, shower.profile_l, shower.profile_c)
    return loglinear_factor(days_from_peak, shower.b_rise, shower.b_decline)


def shower_zhr(shower: ShowerDef, days_from_peak: float, profile: str = DEFAULT_PROFILE) -> float:
    """Activity-profile ZHR at `days_from_peak` (see activity_factor)."""
    if shower.peak_zhr <= 0:
        return 0.0
    return shower.peak_zhr * activity_factor(shower, days_from_peak, profile)


_WINDOW_STEP_DAYS = 0.05


def active_half_window(shower: ShowerDef, floor: float, profile: str = DEFAULT_PROFILE, max_days: float = 30.0) -> float:
    """Largest day-offset from peak (either side) at which the profile ZHR
    is still >= `floor` -- bounds the best-observing-time search. 0 if the
    peak itself is below `floor`."""
    if shower.peak_zhr <= floor:
        return 0.0
    widest = 0.0
    for sign in (-1, 1):
        d = 0.0
        while d < max_days and shower_zhr(shower, sign * (d + _WINDOW_STEP_DAYS), profile) >= floor:
            d += _WINDOW_STEP_DAYS
        widest = max(widest, d)
    return widest
