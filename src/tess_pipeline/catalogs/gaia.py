"""
catalogs/gaia.py — Gaia DR3 astrometry, photometry, astrophysical parameters
and neighbours for a TESS target.

What is queried (one ADQL join per target):

* ``gaiadr3.gaia_source`` — position, parallax, G/BP/RP photometry,
  GSP-Phot T_eff/logg/[M/H]/A_G, and the binarity indicators RUWE,
  ``non_single_star``, ``ipd_frac_multi_peak``, ``ipd_gof_harmonic_amplitude``,
  ``radial_velocity_error`` and ``rv_amplitude_robust``.
* ``gaiadr3.astrophysical_parameters`` — FLAME radius, mass, luminosity and age.
  (v1 read ``radius_val`` from ``gaia_source``, which does not exist in DR3,
  so the Gaia radius was never populated.)

The target is matched within 5 arcsec; when the TIC TESS magnitude is known,
the source whose Gaia-predicted TESS magnitude agrees best is chosen, so a
brighter neighbour is never mistaken for the target.

Values that Gaia does not provide are returned as ``None``. Nothing is estimated.
"""

from __future__ import annotations

import math
from typing import Any

from tess_pipeline.exceptions import GaiaQueryError
from tess_pipeline.utils.logging import get_logger

log = get_logger(__name__)

TARGET_RADIUS_ARCSEC = 5.0
TESS_PIXEL_ARCSEC = 21.0
NEIGHBOUR_RADIUS_ARCSEC = 3.0 * TESS_PIXEL_ARCSEC

_COLUMNS = """
    g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec,
    g.ruwe, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp,
    g.phot_g_mean_flux_over_error, g.phot_bp_mean_flux_over_error,
    g.phot_rp_mean_flux_over_error,
    g.non_single_star, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
    g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits, g.rv_amplitude_robust,
    g.teff_gspphot, g.teff_gspphot_lower, g.teff_gspphot_upper,
    g.logg_gspphot, g.logg_gspphot_lower, g.logg_gspphot_upper,
    g.mh_gspphot, g.mh_gspphot_lower, g.mh_gspphot_upper,
    g.ag_gspphot, g.distance_gspphot,
    ap.radius_flame, ap.radius_flame_lower, ap.radius_flame_upper,
    ap.mass_flame, ap.mass_flame_lower, ap.mass_flame_upper,
    ap.lum_flame, ap.lum_flame_lower, ap.lum_flame_upper,
    ap.age_flame, ap.age_flame_lower, ap.age_flame_upper,
    ap.radius_gspphot, ap.radius_gspphot_lower, ap.radius_gspphot_upper
"""


# ─── Photometric transformations ────────────────────────────────────────────

def gaia_to_tess_mag(g: float | None, bp_rp: float | None) -> float | None:
    """Predict the TESS magnitude from Gaia G and BP−RP.

    Uses the TIC v8 relation (Stassun et al. 2019, AJ 158, 138, eq. 1),
    valid for −0.2 < BP−RP < 3.0. Outside that range, or without a colour,
    T ≈ G − 0.430 is used (the TIC v8 fallback for sources without colours).
    """
    if g is None or not math.isfinite(g):
        return None
    if bp_rp is None or not math.isfinite(bp_rp) or not (-0.2 < bp_rp < 3.0):
        return g - 0.430
    c = bp_rp
    return g - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473


def flux_ratio(t_target: float, t_other: float) -> float:
    """TESS-band flux of *other* relative to *target*."""
    return 10.0 ** (-0.4 * (t_other - t_target))


# ─── Public API ─────────────────────────────────────────────────────────────

def query_gaia(
    *,
    ra: float | None = None,
    dec: float | None = None,
    tic_id: int | None = None,
    tmag: float | None = None,
    with_neighbours: bool = True,
) -> dict[str, Any]:
    """Query Gaia DR3 for the target (and optionally its neighbours).

    Parameters
    ----------
    ra, dec : float
        Target coordinates (deg, ICRS). Resolved from the TIC if missing.
    tic_id : int
        Used only to resolve coordinates when *ra*/*dec* are missing.
    tmag : float
        TIC TESS magnitude, used to pick the right Gaia source.
    with_neighbours : bool
        Also return every Gaia source within 3 TESS pixels (``neighbours``).

    Returns
    -------
    dict
        Flat dict of target quantities (``None`` where Gaia has no value),
        plus ``neighbours`` (list of dicts) and ``match_sep_arcsec``.
    """
    if ra is None or dec is None:
        if tic_id is not None:
            ra, dec = _coords_from_tic(tic_id)
        if ra is None or dec is None:
            log.warning("No coordinates available for Gaia query; returning empty dict")
            return _empty()

    radius = NEIGHBOUR_RADIUS_ARCSEC if with_neighbours else TARGET_RADIUS_ARCSEC
    try:
        rows = _cone_query(ra, dec, radius)
    except GaiaQueryError:
        raise
    except Exception as exc:  # noqa: BLE001
        log.warning("Gaia query failed: %s", exc)
        return _empty()

    if not rows:
        log.info("No Gaia DR3 source within %.0f arcsec of (%.5f, %.5f)", radius, ra, dec)
        return _empty()

    target = select_target(rows, tmag=tmag)
    if target is None:
        log.info("No Gaia DR3 source within %.1f arcsec of the target", TARGET_RADIUS_ARCSEC)
        out = _empty()
        out["neighbours"] = [_neighbour_summary(r, None) for r in rows]
        return out

    result = _target_summary(target)
    if with_neighbours:
        t_target = result["tmag_gaia"]
        result["neighbours"] = [
            _neighbour_summary(r, t_target) for r in rows if r["source_id"] != target["source_id"]
        ]
    return result


def select_target(rows: list[dict[str, Any]], *, tmag: float | None) -> dict[str, Any] | None:
    """Pick the Gaia source that is the TESS target.

    Candidates are sources within :data:`TARGET_RADIUS_ARCSEC`. With a TIC
    TESS magnitude, the candidate whose predicted TESS magnitude is closest
    (within 1 mag) wins; otherwise the nearest candidate is used.
    """
    cands = [r for r in rows if r.get("sep_arcsec", 1e9) <= TARGET_RADIUS_ARCSEC]
    if not cands:
        return None
    if tmag is not None and math.isfinite(tmag):
        scored = []
        for r in cands:
            t_pred = gaia_to_tess_mag(r.get("phot_g_mean_mag"), r.get("bp_rp"))
            if t_pred is not None:
                scored.append((abs(t_pred - tmag), r["sep_arcsec"], r))
        good = [s for s in scored if s[0] < 1.0]
        if good:
            return min(good, key=lambda s: (s[0], s[1]))[2]
        log.warning("No Gaia source within 5\" matches Tmag=%.2f to 1 mag; using the nearest", tmag)
    return min(cands, key=lambda r: r["sep_arcsec"])


# ─── Internals ──────────────────────────────────────────────────────────────

_AP_COLUMNS = [c.strip() for c in _COLUMNS.replace("\n", " ").split(",") if c.strip().startswith("ap.")]
_G_COLUMNS = [c.strip() for c in _COLUMNS.replace("\n", " ").split(",") if c.strip().startswith("g.")]
# Minimal set always needed for target matching, blends and binarity
_G_ESSENTIAL = ["g.source_id", "g.ra", "g.dec", "g.parallax", "g.parallax_error", "g.ruwe",
                "g.phot_g_mean_mag", "g.bp_rp", "g.phot_bp_mean_mag", "g.phot_rp_mean_mag",
                "g.non_single_star", "g.teff_gspphot"]


def _run_adql(adql: str, *, attempts: int = 3) -> Any:
    """Asynchronous ADQL job with retries (survives the sync-request timeout)."""
    import time as _time

    from astroquery.gaia import Gaia

    last_exc = None
    for attempt in range(attempts):
        try:
            return Gaia.launch_job_async(adql, verbose=False).get_results()
        except Exception as exc:  # noqa: BLE001
            last_exc = exc
            log.debug("Gaia ADQL attempt %d failed: %s", attempt + 1, exc)
            _time.sleep(3 * (attempt + 1))
    raise GaiaQueryError(f"Gaia DR3 ADQL query failed: {last_exc}")


def _rows(table: Any) -> list[dict[str, Any]]:
    """Table rows as dicts; source_id kept as an exact integer string (19 digits)."""
    rows = []
    id_col = next((c for c in table.colnames if c.lower() == "source_id"), None)
    for row in table:
        rec = {name.lower(): _to_py(row[name]) for name in table.colnames}
        rec["source_id"] = str(int(row[id_col])) if id_col is not None else None
        rows.append(rec)
    return rows


def _cone_query(ra: float, dec: float, radius_arcsec: float) -> list[dict[str, Any]]:
    """Gaia DR3 sources in a cone, nearest first, with FLAME parameters joined.

    Strategy: (1) one joined query; if the archive rejects it (it can fail to
    serialise particular rows), (2) query ``gaia_source`` alone — all columns,
    then the essential subset — and fetch ``astrophysical_parameters`` for
    those source_ids separately.
    """
    try:
        import astroquery.gaia  # noqa: F401
    except ImportError as exc:
        raise GaiaQueryError("astroquery is required for Gaia queries") from exc

    r_deg = radius_arcsec / 3600.0
    sep = f"DISTANCE(POINT(g.ra, g.dec), POINT({ra:.8f}, {dec:.8f})) * 3600.0 AS sep_arcsec"
    where = f"WHERE 1 = CONTAINS(POINT(g.ra, g.dec), CIRCLE({ra:.8f}, {dec:.8f}, {r_deg:.8f}))"
    join = "LEFT OUTER JOIN gaiadr3.astrophysical_parameters AS ap ON g.source_id = ap.source_id"
    try:
        return _rows(_run_adql(f"SELECT {_COLUMNS}, {sep} FROM gaiadr3.gaia_source AS g {join} {where} "
                               f"ORDER BY sep_arcsec ASC", attempts=2))
    except GaiaQueryError as exc:
        log.warning("Joined Gaia query failed (%s); querying tables separately", exc)

    rows = None
    for cols in (_G_COLUMNS, _G_ESSENTIAL):
        try:
            rows = _rows(_run_adql(f"SELECT {', '.join(cols)}, {sep} FROM gaiadr3.gaia_source AS g {where} "
                                   f"ORDER BY sep_arcsec ASC", attempts=2))
            if cols is _G_ESSENTIAL:
                log.warning("Gaia: only the essential gaia_source columns could be retrieved")
            break
        except GaiaQueryError as exc:
            log.warning("gaia_source query (%d columns) failed: %s", len(cols), exc)
    if rows is None:
        raise GaiaQueryError("Gaia DR3 gaia_source cone query failed")

    ids = ", ".join(r["source_id"] for r in rows if r["source_id"] not in ("None", ""))
    if ids:
        ap = _astrophysical_parameters(ids)
        for r in rows:
            r.update({k: v for k, v in ap.get(r["source_id"], {}).items() if k != "source_id"})
    return rows


def _astrophysical_parameters(ids: str) -> dict[str, dict[str, Any]]:
    """FLAME/GSP-Phot astrophysical parameters for a list of source_ids.

    The archive can fail to return particular columns for particular sources
    (seen for ``radius_flame_upper`` and ``age_flame``); columns that fail are
    dropped one at a time rather than losing every FLAME value.
    """
    cols = [c.replace("ap.", "") for c in _AP_COLUMNS]

    def q(cs: list[str]) -> dict[str, dict[str, Any]]:
        t = _run_adql(f"SELECT source_id, {', '.join(cs)} FROM gaiadr3.astrophysical_parameters "
                      f"WHERE source_id IN ({ids})", attempts=1)
        return {r["source_id"]: r for r in _rows(t)}

    try:
        return q(cols)
    except GaiaQueryError:
        pass
    merged: dict[str, dict[str, Any]] = {}
    failed = []
    for c in cols:
        try:
            for sid, rec in q([c]).items():
                merged.setdefault(sid, {"source_id": sid}).update(rec)
        except GaiaQueryError:
            failed.append(c)
    if failed:
        log.warning("Gaia astrophysical_parameters columns unavailable for this field: %s", failed)
    return merged


def _to_py(v: Any) -> Any:
    if v is None:
        return None
    if hasattr(v, "mask") and bool(getattr(v, "mask", False)):
        return None
    try:
        if isinstance(v, (bytes, str)):
            return v.decode() if isinstance(v, bytes) else v
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def _half_range(upper: float | None, lower: float | None, value: float | None = None) -> float | None:
    """Symmetric 1σ from Gaia 16th/84th percentile bounds.

    If one bound is missing, the distance from *value* to the other is used.
    """
    if upper is not None and lower is not None:
        diff = upper - lower
        return diff / 2.0 if diff >= 0 and math.isfinite(diff) else None
    if value is not None:
        for bound in (upper, lower):
            if bound is not None and math.isfinite(bound):
                return abs(value - bound)
    return None


def _target_summary(r: dict[str, Any]) -> dict[str, Any]:
    g, bprp = r.get("phot_g_mean_mag"), r.get("bp_rp")

    def mag_err(fov):
        return 1.0857 / fov if fov else None

    out = {
        "source_id": r["source_id"],
        "match_sep_arcsec": r.get("sep_arcsec"),
        "ra": r.get("ra"),
        "dec": r.get("dec"),
        "parallax": r.get("parallax"),
        "parallax_err": r.get("parallax_error"),
        "pmra": r.get("pmra"),
        "pmdec": r.get("pmdec"),
        # photometry
        "gmag": g,
        "gmag_err": mag_err(r.get("phot_g_mean_flux_over_error")),
        "bpmag": r.get("phot_bp_mean_mag"),
        "bpmag_err": mag_err(r.get("phot_bp_mean_flux_over_error")),
        "rpmag": r.get("phot_rp_mean_mag"),
        "rpmag_err": mag_err(r.get("phot_rp_mean_flux_over_error")),
        "bp_rp": bprp,
        "tmag_gaia": gaia_to_tess_mag(g, bprp),
        # binarity / astrometric quality
        "ruwe": r.get("ruwe"),
        "non_single_star": r.get("non_single_star"),
        "ipd_frac_multi_peak": r.get("ipd_frac_multi_peak"),
        "ipd_gof_harmonic_amplitude": r.get("ipd_gof_harmonic_amplitude"),
        "radial_velocity": r.get("radial_velocity"),
        "radial_velocity_error": r.get("radial_velocity_error"),
        "rv_nb_transits": r.get("rv_nb_transits"),
        "rv_amplitude_robust": r.get("rv_amplitude_robust"),
        # GSP-Phot
        "teff": r.get("teff_gspphot"),
        "teff_err": _half_range(r.get("teff_gspphot_upper"), r.get("teff_gspphot_lower")),
        "logg": r.get("logg_gspphot"),
        "logg_err": _half_range(r.get("logg_gspphot_upper"), r.get("logg_gspphot_lower")),
        "feh": r.get("mh_gspphot"),
        "feh_err": _half_range(r.get("mh_gspphot_upper"), r.get("mh_gspphot_lower")),
        "ag_gspphot": r.get("ag_gspphot"),
        "distance_gspphot": r.get("distance_gspphot"),
        # FLAME (astrophysical_parameters)
        "r_star": r.get("radius_flame"),
        "r_star_err": _half_range(r.get("radius_flame_upper"), r.get("radius_flame_lower"), r.get("radius_flame")),
        "m_star": r.get("mass_flame"),
        "m_star_err": _half_range(r.get("mass_flame_upper"), r.get("mass_flame_lower"), r.get("mass_flame")),
        "lum": r.get("lum_flame"),
        "lum_err": _half_range(r.get("lum_flame_upper"), r.get("lum_flame_lower"), r.get("lum_flame")),
        "age": r.get("age_flame"),
        "age_err": _half_range(r.get("age_flame_upper"), r.get("age_flame_lower"), r.get("age_flame")),
        "r_star_gspphot": r.get("radius_gspphot"),
        "neighbours": [],
    }
    for key in ("parallax", "ruwe", "r_star"):
        if out[key] is None:
            log.info("Gaia DR3: %s not available for source %s", key, out["source_id"])
    return out


def _neighbour_summary(r: dict[str, Any], t_target: float | None) -> dict[str, Any]:
    t = gaia_to_tess_mag(r.get("phot_g_mean_mag"), r.get("bp_rp"))
    return {
        "source_id": r["source_id"],
        "ra": r.get("ra"),
        "dec": r.get("dec"),
        "sep_arcsec": r.get("sep_arcsec"),
        "gmag": r.get("phot_g_mean_mag"),
        "bp_rp": r.get("bp_rp"),
        "tmag_gaia": t,
        "delta_tmag": (t - t_target) if (t is not None and t_target is not None) else None,
        "ruwe": r.get("ruwe"),
        "parallax": r.get("parallax"),
    }


def _coords_from_tic(tic_id: int) -> tuple[float | None, float | None]:
    """Resolve TIC coordinates via the MAST TIC catalogue."""
    try:
        from astroquery.mast import Catalogs

        t = Catalogs.query_object(f"TIC {tic_id}", catalog="TIC", radius=0.001)
        t = t[t["ID"] == str(tic_id)] if "ID" in t.colnames else t
        if len(t) == 0:
            return None, None
        return float(t["ra"][0]), float(t["dec"][0])
    except Exception as exc:  # noqa: BLE001
        log.warning("Could not resolve coordinates for TIC %d: %s", tic_id, exc)
        return None, None


def _empty() -> dict[str, Any]:
    keys = (
        "source_id match_sep_arcsec ra dec parallax parallax_err pmra pmdec gmag gmag_err bpmag "
        "bpmag_err rpmag rpmag_err bp_rp tmag_gaia ruwe non_single_star ipd_frac_multi_peak "
        "ipd_gof_harmonic_amplitude radial_velocity radial_velocity_error rv_nb_transits "
        "rv_amplitude_robust teff teff_err logg logg_err feh feh_err ag_gspphot distance_gspphot "
        "r_star r_star_err m_star m_star_err lum lum_err age age_err r_star_gspphot"
    ).split()
    out: dict[str, Any] = {k: None for k in keys}
    out["neighbours"] = []
    return out
