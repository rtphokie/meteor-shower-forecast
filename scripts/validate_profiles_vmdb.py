#!/usr/bin/env python3
"""Test the "loglinear" and "moorhead2024" activity profiles against
ground-truth visual observations from the IMO Visual Meteor Database.

Data: the VMDB's legacy public ASCII extracts, RATE_yy.TXT (1988-2007),
one record per observing interval with the observer's site, solar
longitude (J2000, mid-interval), effective observing time Teff, field
obstruction correction F, limiting magnitude lm, and per-shower meteor
counts -- including zeros for showers watched for but not seen. IMO's
rebuilt site (2026) no longer links them, so they are fetched from the
Internet Archive's captures of imo.net/files/data/vmdb/ and cached under
.cache/vmdb/. Daily radiant drift comes from the same set's VMDBRAD.TXT.

Method (forward model, Poisson likelihood -- see README/docs):

  expected N_i = Teff_i * sin(h_i) / (F_i * r^(6.5 - lm_i))
                 * (A_year * shape(dλ_i) + b)

  - shape(): activity.activity_factor() under each profile; everything
    else (r, radiant geometry, filters) is identical between the two.
  - A_year: a per-year amplitude (shower strength varies year to year,
    and both profiles share IMO's peak ZHR anyway), so what's compared is
    the profile SHAPE.
  - b: a constant background ZHR, absorbing sporadics misassigned to the
    shower. Fitted per profile, same model structure for both.

  A_year and b are fitted by EM (maximum likelihood). Neither profile was
  fitted to VMDB data, so log-likelihoods are compared directly; the
  uncertainty comes from a bootstrap over OBSERVERS (records from one
  observer share perception biases and aren't independent).

Usage:
    uv run --with numpy --with matplotlib python scripts/validate_profiles_vmdb.py
"""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import math
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

from meteor_shower_forecast import astro
from meteor_shower_forecast.activity import DEG_PER_DAY, PROFILE_LOGLINEAR, PROFILE_MOORHEAD2024, activity_factor
from meteor_shower_forecast.catalog import find_shower

REPO_ROOT = Path(__file__).resolve().parent.parent
CACHE = REPO_ROOT / ".cache" / "vmdb"
OUT_DIR = REPO_ROOT / "docs" / "profile-validation"

_spec = importlib.util.spec_from_file_location("build_shower_catalog", REPO_ROOT / "scripts" / "build_shower_catalog.py")
build = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(build)
PEAK_LAMBDA = {code: los for _, _, code, los, *_ in build.IMO_WORKING_LIST}

YEARS = range(1988, 2008)
CDX = "https://web.archive.org/cdx/search/cdx?url=imo.net/files/data/vmdb/{name}&output=txt&filter=statuscode:200"

# Quality cuts, IMO-standard style.
MIN_RADIANT_ALT = 20.0
MIN_LM = 5.5
MAX_F = 1.6
TEFF_RANGE = (0.25, 3.0)

PROFILES = (PROFILE_LOGLINEAR, PROFILE_MOORHEAD2024)

# Primary test: the showers the moorhead2024 profile actually changes and
# the VMDB can test (nighttime; GUM/NOO absent from these years).
# core_deg splits "near peak" from "tails" in the breakdown; bin_deg is the
# plot's bin width.
PRIMARY = {
    "LYR": dict(core_deg=1.0, bin_deg=0.5, exclude_years=()),
    "SDA": dict(core_deg=4.0, bin_deg=2.0, exclude_years=()),
}

# Exploratory: Moorhead et al. 2024 Table 3 shapes (k, ell, c) for the other
# overlapping nighttime showers, NOT used by the package -- tests whether the
# five-shower selection was right. Outburst years excluded (shape distortions
# a per-year amplitude can't absorb).
EXPLORATORY = {
    "QUA": dict(fit=(1.582, 0.0, 0.0), core_deg=0.5, bin_deg=0.25, exclude_years=()),
    "ETA": dict(fit=(0.2484, -0.229, 0.0), core_deg=4.0, bin_deg=2.0, exclude_years=()),
    "CAP": dict(fit=(0.33, 0.76, 1.5), core_deg=4.0, bin_deg=2.0, exclude_years=()),
    "PER": dict(fit=(1.05, 0.20, 0.0), core_deg=1.0, bin_deg=0.5, exclude_years=(1991, 1992, 1993, 1994, 2004)),
    "ORI": dict(fit=(0.239, 0.0, 0.0), core_deg=3.0, bin_deg=1.0, exclude_years=(2006, 2007)),
    "STA": dict(fit=(0.38, 0.0, 18.5), core_deg=8.0, bin_deg=4.0, exclude_years=(1998, 2005)),
    "GEM": dict(fit=(0.644, 0.503, 0.0), core_deg=1.0, bin_deg=0.5, exclude_years=()),
    "URS": dict(fit=(3.04, 0.0, 0.0), core_deg=0.5, bin_deg=0.25, exclude_years=(2000, 2007)),
}


# --------------------------------------------------------------------- data


def _fetch(name: str) -> Path:
    """Latest Internet Archive capture of imo.net/files/data/vmdb/<name>."""
    dest = CACHE / name
    if dest.exists():
        return dest
    CACHE.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(CDX.format(name=name), timeout=60) as r:
        rows = [ln.split() for ln in r.read().decode().splitlines() if ln.strip()]
    if not rows:
        raise FileNotFoundError(f"no archived capture of {name}")
    _, ts, original, *_ = max(rows, key=lambda row: row[1])
    print(f"downloading {name} (archived {ts})")
    with urllib.request.urlopen(f"https://web.archive.org/web/{ts}id_/{original}", timeout=120) as r:
        dest.write_bytes(r.read())
    return dest


@dataclasses.dataclass
class Record:
    observer: str
    lat: float
    lon: float
    mid_utc: datetime
    sollong: float
    teff: float
    f: float
    lm: float
    counts: dict[str, int]


def _parse_rate_line(line: str) -> Record | None:
    t = line.split()
    if len(t) < 15 or t[2] not in ("E", "W") or t[4] not in ("N", "S"):
        return None
    try:
        lon = float(t[1]) * (-1 if t[2] == "W" else 1)
        lat = float(t[3]) * (-1 if t[4] == "S" else 1)
        day, month, yy = int(t[5]), int(t[6]), int(t[7])
        year = 1900 + yy if yy >= 50 else 2000 + yy
        start = datetime(year, month, day, int(t[8][:2]), int(t[8][2:]), tzinfo=timezone.utc)
        end = start.replace(hour=int(t[9][:2]), minute=int(t[9][2:]))
        if end <= start:
            end += timedelta(days=1)
        sollong = float(t[10])
        rest = t[11:]
        i = next((j for j, tok in enumerate(rest) if tok.isalpha()), len(rest))
        teff, f, lm = float(rest[i - 4]), float(rest[i - 3]), float(rest[i - 2])
        counts = {rest[j]: int(rest[j + 1]) for j in range(i, len(rest) - 1, 2)}
    except (ValueError, IndexError):
        return None
    return Record(t[0], lat, lon, start + (end - start) / 2, sollong, teff, f, lm, counts)


def load_records() -> list[Record]:
    records = []
    for year in YEARS:
        path = _fetch(f"rate_{year % 100:02d}.txt")
        for line in path.read_text(encoding="latin-1").splitlines():
            rec = _parse_rate_line(line)
            if rec is not None:
                records.append(rec)
    return records


def load_drift() -> dict[str, tuple[float, float]]:
    """(dRA, dDec) deg/day per VMDB shower code, from VMDBRAD.TXT."""
    drift = {}
    for line in _fetch("vmdbrad.txt").read_text(encoding="latin-1").splitlines():
        t = line.split()
        if len(t) > 10 and len(t[0]) == 3 and t[0].isalpha() and t[0].isupper():
            # Columns from the right of the date fields: Sollong Alpha Delta dAlpha dDelta V r
            try:
                idx = next(j for j, tok in enumerate(t) if tok.count("/") == 1 and j > 2 and t[j - 1] == "-") + 2
                drift[t[0]] = (float(t[idx + 3]), float(t[idx + 4]))
            except (StopIteration, ValueError, IndexError):
                continue
    return drift


# -------------------------------------------------------------- the model


@dataclasses.dataclass
class ShowerData:
    code: str
    n: np.ndarray  # observed shower meteors
    g: np.ndarray  # Teff * sin(h) / (F * r^(6.5 - lm))
    dlam: np.ndarray  # solar longitude offset from catalog peak, deg
    year_idx: np.ndarray
    years: list[int]
    observer_idx: np.ndarray
    n_observers: int


def _activity_window(code: str) -> tuple[float, float]:
    """IMO activity period as solar-longitude offsets from peak."""
    (sm, sd), (em, ed) = build.IMO_ACTIVITY[code]
    peak = PEAK_LAMBDA[code]

    def off(m: int, d: int) -> float:
        lam = astro.solar_longitude(datetime(2027, m, d, 12, tzinfo=timezone.utc))
        return (lam - peak + 180) % 360 - 180

    return off(sm, sd), off(em, ed)


def select(records: list[Record], code: str, drift: dict, exclude_years=(), min_alt=MIN_RADIANT_ALT, min_lm=MIN_LM) -> ShowerData:
    shower = find_shower(code)
    lo, hi = _activity_window(code)
    d_ra, d_dec = drift.get(code, (0.0, 0.0))
    rows = []
    for rec in records:
        if code not in rec.counts or rec.mid_utc.year in exclude_years:
            continue
        if rec.lm < min_lm or rec.f > MAX_F or not TEFF_RANGE[0] <= rec.teff <= TEFF_RANGE[1]:
            continue
        dlam = (rec.sollong - PEAK_LAMBDA[code] + 180) % 360 - 180
        if not lo <= dlam <= hi:
            continue
        days = dlam / DEG_PER_DAY
        alt, _ = astro.alt_az(
            shower.radiant_ra_deg + d_ra * days, shower.radiant_dec_deg + d_dec * days, rec.lat, rec.lon, rec.mid_utc
        )
        if alt < min_alt:
            continue
        g = rec.teff * math.sin(math.radians(alt)) / (rec.f * shower.population_index ** (6.5 - rec.lm))
        rows.append((rec.counts[code], g, dlam, rec.mid_utc.year, rec.observer))
    years = sorted({r[3] for r in rows})
    observers = sorted({r[4] for r in rows})
    yi, oi = {y: i for i, y in enumerate(years)}, {o: i for i, o in enumerate(observers)}
    return ShowerData(
        code=code,
        n=np.array([r[0] for r in rows], float),
        g=np.array([r[1] for r in rows]),
        dlam=np.array([r[2] for r in rows]),
        year_idx=np.array([yi[r[3]] for r in rows]),
        years=years,
        observer_idx=np.array([oi[r[4]] for r in rows]),
        n_observers=len(observers),
    )


def shape(shower, dlam: np.ndarray, profile: str) -> np.ndarray:
    return np.array([activity_factor(shower, x / DEG_PER_DAY, profile) for x in dlam])


def fit_em(n, g, s, year_idx, n_years, w=None, background=True, iters=1500, init=None):
    """ML fit of mu = g * (A[year] * s + b) by EM. Returns (A, b, mu)."""
    w = np.ones_like(n) if w is None else w
    if init is None:
        a = np.bincount(year_idx, w * n, n_years) / np.maximum(np.bincount(year_idx, w * g * s, n_years), 1e-12)
        b = 0.05 * float(np.sum(w * n) / np.sum(w * g)) if background else 0.0
    else:
        a, b = init
        a = a.copy()
    gs_sum = np.maximum(np.bincount(year_idx, w * g * s, n_years), 1e-12)
    g_sum = float(np.sum(w * g))
    for _ in range(iters):
        lam = a[year_idx] * s
        resp = lam / np.maximum(lam + b, 1e-300)
        a = np.bincount(year_idx, w * n * resp, n_years) / gs_sum
        if background:
            b = float(np.sum(w * n * (1 - resp)) / g_sum)
    mu = g * (a[year_idx] * s + b)
    return a, b, mu


def loglik(n, mu, w=None) -> float:
    w = np.ones_like(n) if w is None else w
    mu = np.maximum(mu, 1e-300)
    return float(np.sum(w * (n * np.log(mu) - mu)))  # ln N! cancels between profiles


def deviance(n, mu) -> float:
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(n > 0, n * np.log(n / mu), 0.0) - (n - mu)
    return float(2 * np.sum(term))


def compare(data: ShowerData, shower_by_profile: dict, core_deg: float, n_boot: int = 300, seed: int = 1) -> dict:
    ny = len(data.years)
    shapes = {p: shape(shower_by_profile[p], data.dlam, p) for p in PROFILES}
    fits = {p: fit_em(data.n, data.g, shapes[p], data.year_idx, ny) for p in PROFILES}
    ll = {p: loglik(data.n, fits[p][2]) for p in PROFILES}

    def contrib(mask):
        return sum(
            (data.n[mask] * np.log(fits[PROFILE_MOORHEAD2024][2][mask]) - fits[PROFILE_MOORHEAD2024][2][mask])
            - (data.n[mask] * np.log(fits[PROFILE_LOGLINEAR][2][mask]) - fits[PROFILE_LOGLINEAR][2][mask])
        )

    zones = {
        "before peak, tail": data.dlam < -core_deg,
        "before peak, near": (data.dlam >= -core_deg) & (data.dlam < 0),
        "after peak, near": (data.dlam >= 0) & (data.dlam <= core_deg),
        "after peak, tail": data.dlam > core_deg,
    }
    by_zone = {k: dict(records=int(m.sum()), meteors=int(data.n[m].sum()), dlnL=round(float(contrib(m)), 1)) for k, m in zones.items()}

    # Sensitivity: no background term.
    nob = {p: loglik(data.n, fit_em(data.n, data.g, shapes[p], data.year_idx, ny, background=False)[2]) for p in PROFILES}

    # Bootstrap over observers (weights = times each observer was drawn).
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        draw = np.bincount(rng.integers(0, data.n_observers, data.n_observers), minlength=data.n_observers)
        w = draw[data.observer_idx].astype(float)
        l = {}
        for p in PROFILES:
            a, b, _ = fits[p]
            _, _, mu = fit_em(data.n, data.g, shapes[p], data.year_idx, ny, w=w, iters=200, init=(a, b))
            l[p] = loglik(data.n, mu, w)
        boots.append(l[PROFILE_MOORHEAD2024] - l[PROFILE_LOGLINEAR])
    boots = np.array(boots)

    return dict(
        records=int(len(data.n)),
        meteors=int(data.n.sum()),
        observers=data.n_observers,
        years=f"{data.years[0]}-{data.years[-1]} ({len(data.years)} with data)",
        lnL={p: round(ll[p], 1) for p in PROFILES},
        dlnL=round(ll[PROFILE_MOORHEAD2024] - ll[PROFILE_LOGLINEAR], 1),
        dlnL_ci95=[round(float(np.percentile(boots, 2.5)), 1), round(float(np.percentile(boots, 97.5)), 1)],
        frac_boot_moorhead_better=round(float(np.mean(boots > 0)), 3),
        deviance_per_record={p: round(deviance(data.n, fits[p][2]) / len(data.n), 3) for p in PROFILES},
        background_zhr={p: round(fits[p][1], 2) for p in PROFILES},
        dlnL_no_background=round(nob[PROFILE_MOORHEAD2024] - nob[PROFILE_LOGLINEAR], 1),
        by_zone=by_zone,
    )


def peak_offset_scan(data: ShowerData, shower_by_profile: dict, span: float = 3.0, step: float = 0.1) -> dict:
    """Best-fitting peak shift (deg) per profile -- separates timing from shape."""
    ny = len(data.years)
    out = {}
    for p in PROFILES:
        best = (-math.inf, 0.0)
        for delta in np.arange(-span, span + 1e-9, step):
            s = shape(shower_by_profile[p], data.dlam - delta, p)
            ll = loglik(data.n, fit_em(data.n, data.g, s, data.year_idx, ny, iters=400)[2])
            best = max(best, (ll, float(delta)))
        out[p] = dict(shift_deg=round(best[1], 2), lnL=round(best[0], 1))
    out["dlnL_at_best_shifts"] = round(out[PROFILE_MOORHEAD2024]["lnL"] - out[PROFILE_LOGLINEAR]["lnL"], 1)
    return out


# --------------------------------------------------------------------- plot

COLORS = {PROFILE_LOGLINEAR: "#257de0", PROFILE_MOORHEAD2024: "#f47230"}
OBS_COLOR = "#191919"
TEXT_2 = "#666666"


def plot_profile(data: ShowerData, shower_by_profile: dict, bin_deg: float, title: str, path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Stacked observed ZHR per bin (all years pooled), with Poisson errors.
    edges = np.arange(math.floor(data.dlam.min() / bin_deg) * bin_deg, data.dlam.max() + bin_deg, bin_deg)
    idx = np.digitize(data.dlam, edges) - 1
    nb = len(edges) - 1
    n_sum, g_sum = np.bincount(idx, data.n, nb), np.bincount(idx, data.g, nb)
    ok = g_sum > 0.5  # >= ~0.5 corrected hours per bin
    centers = (edges[:-1] + edges[1:]) / 2
    zhr = np.where(ok, n_sum / np.maximum(g_sum, 1e-9), np.nan)
    err = np.where(ok, np.sqrt(np.maximum(n_sum, 1)) / np.maximum(g_sum, 1e-9), np.nan)

    fig, ax = plt.subplots(figsize=(8, 4.2), dpi=150)
    ax.errorbar(centers[ok], zhr[ok], yerr=err[ok], fmt="o", ms=4, color=OBS_COLOR, ecolor="#999999",
                elinewidth=1, capsize=0, label="VMDB observed ZHR (all years pooled)", zorder=3)
    x = np.linspace(edges[0], edges[-1], 600)
    zeros = np.zeros_like(data.year_idx)
    for p in PROFILES:
        s_obs = shape(shower_by_profile[p], data.dlam, p)
        a, b, _ = fit_em(data.n, data.g, s_obs, zeros, 1)  # one pooled amplitude for display
        ax.plot(x, a[0] * shape(shower_by_profile[p], x, p) + b, color=COLORS[p], lw=2, label=p, zorder=2)
    ax.axvline(0, color="#cccccc", lw=1, zorder=1)
    ax.set_xlabel("solar longitude from IMO peak (°)", color=TEXT_2)
    ax.set_ylabel("ZHR", color=TEXT_2)
    ax.set_title(title, loc="left", fontsize=11)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#cccccc")
    ax.tick_params(colors=TEXT_2)
    ax.grid(axis="y", color="#eeeeee", lw=0.8)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# --------------------------------------------------------------------- main


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    records = load_records()
    drift = load_drift()
    print(f"parsed {len(records)} VMDB rate records, {YEARS.start}-{YEARS.stop - 1}")
    results: dict = {"primary": {}, "exploratory": {}, "sensitivity_strict_cuts": {}}

    for code, cfg in PRIMARY.items():
        shower = find_shower(code)
        by_profile = {p: shower for p in PROFILES}
        data = select(records, code, drift, cfg["exclude_years"])
        res = compare(data, by_profile, cfg["core_deg"])
        res["peak_offset_scan"] = peak_offset_scan(data, by_profile)
        results["primary"][code] = res
        strict = select(records, code, drift, cfg["exclude_years"], min_alt=30.0, min_lm=6.0)
        results["sensitivity_strict_cuts"][code] = compare(strict, by_profile, cfg["core_deg"], n_boot=100)
        plot_profile(data, by_profile, cfg["bin_deg"], f"{shower.name} ({code}): VMDB {data.years[0]}-{data.years[-1]}",
                     OUT_DIR / f"{code.lower()}.png")
        print(code, json.dumps({k: res[k] for k in ("records", "meteors", "dlnL", "dlnL_ci95")}))

    for code, cfg in EXPLORATORY.items():
        shower = find_shower(code)
        k, ell, c = cfg["fit"]
        radar = dataclasses.replace(shower, profile_k=k, profile_l=ell, profile_c=c, profile_source="moorhead2024")
        by_profile = {PROFILE_LOGLINEAR: shower, PROFILE_MOORHEAD2024: radar}
        data = select(records, code, drift, cfg["exclude_years"])
        res = compare(data, by_profile, cfg["core_deg"], n_boot=150)
        results["exploratory"][code] = res
        plot_profile(data, by_profile, cfg["bin_deg"], f"{shower.name} ({code}): radar shape, exploratory",
                     OUT_DIR / f"exploratory_{code.lower()}.png")
        print(code, json.dumps({k: res[k] for k in ("records", "meteors", "dlnL", "dlnL_ci95")}))

    (OUT_DIR / "results.json").write_text(json.dumps(results, indent=2))
    print(f"wrote {OUT_DIR / 'results.json'}")


if __name__ == "__main__":
    main()
