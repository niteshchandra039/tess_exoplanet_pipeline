"""
catalogs/stellar.py — Stellar characterization from multi-catalog merging.

Derives Teff, logg, R★, M★, ρ★ from an isochrone fit (isoclassify, when its
grid is installed) or, otherwise, by merging catalogues parameter by parameter:
    1. TIC v8.2  (Paegert et al. 2021, IV/39/tic82; VizieR, MAST fallback)
    2. Gaia DR3  (FLAME radius/mass/luminosity, GSP-Phot Teff/logg/[M/H])
    3. SIMBAD    (latest bibcode by year)
Nothing is estimated from scaling relations; gaps are reported through
``stellar_quality``.

All parameters carry source, reference (bibcode/DOI), and unit metadata
for full provenance tracking in downstream Bayesian transit modeling.
"""

from __future__ import annotations

import math
import warnings
from typing import Any

from tess_pipeline.utils.logging import get_logger

log = get_logger(__name__)

# Solar constants used for unit conversions
_R_SUN = 6.957e10    # cm
_M_SUN = 1.989e33    # g
_L_SUN = 3.828e33    # erg/s


def characterize_star(
    gaia_params: dict[str, Any] | None,
    *,
    method: str = "auto",
    tic_params: dict[str, Any] | None = None,
    simbad_params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """
    Resolve stellar parameters with explicit provenance and a quality flag.

    Priority
    --------
    1. Isochrone fit (isoclassify grid mode) when ``method`` is ``"isochrone"``
       or ``"auto"`` and the grid is installed. It uses T_eff/log g/[Fe/H],
       2MASS + Gaia photometry and the Gaia parallax.
    2. Otherwise, parameter by parameter: TIC v8.2 → Gaia DR3 (FLAME/GSP-Phot)
       → SIMBAD. [Fe/H] prefers SIMBAD spectroscopy.
    3. A Stefan–Boltzmann radius is computed only from a *measured* luminosity
       and T_eff, with propagated errors.

    No mass or radius is ever guessed from scaling relations. Missing
    quantities stay ``None`` and ``stellar_quality`` records what is available:

    ``isochrone``  isochrone fit succeeded
    ``catalog``    R★, M★ and their errors from catalogues
    ``partial``    R★ known but M★ (hence ρ★) missing, or errors missing
    ``missing``    no stellar radius
    """
    gaia_data = gaia_params or {}
    tic_id = gaia_data.get("tic_id")
    ra, dec = gaia_data.get("ra"), gaia_data.get("dec")

    vizier_params = tic_params if tic_params is not None else (
        query_tic(tic_id) if tic_id is not None else None)
    if simbad_params is None:
        simbad_params = _query_simbad(tic_id=tic_id, ra=ra, dec=dec)

    merged: dict[str, Any] = {"tic_id": tic_id, "ra": ra, "dec": dec}
    sources: dict[str, str] = {}

    def adopt(k: str, src: dict[str, Any] | None, label: str, ref: str | None = None) -> bool:
        if src is None or src.get(k) is None:
            return False
        merged[k] = src[k]
        merged[f"{k}_err"] = src.get(f"{k}_err")
        merged[f"{k}_ref"] = src.get(f"{k}_ref") or ref or label
        merged[f"{k}_unit"] = src.get(f"{k}_unit") or _DEFAULT_UNITS.get(k)
        sources[k] = label
        return True

    for k in ("r_star", "m_star", "teff", "logg", "parallax", "lum"):
        gaia_ref = {"r_star": "Gaia DR3 FLAME", "m_star": "Gaia DR3 FLAME", "lum": "Gaia DR3 FLAME",
                    "teff": "Gaia DR3 GSP-Phot", "logg": "Gaia DR3 GSP-Phot", "parallax": "Gaia DR3"}[k]
        adopt(k, vizier_params, "TIC v8.2") or adopt(k, gaia_data, "Gaia DR3", gaia_ref) or adopt(
            k, simbad_params, "SIMBAD")
    adopt("feh", simbad_params, "SIMBAD") or adopt("feh", vizier_params, "TIC v8.2") or adopt(
        "feh", gaia_data, "Gaia DR3", "Gaia DR3 GSP-Phot")

    # A TIC/Gaia value with no uncertainty is not usable as a prior: try the next source.
    for k in ("r_star", "m_star"):
        if merged.get(k) is not None and not merged.get(f"{k}_err"):
            if sources.get(k) == "TIC v8.2" and gaia_data.get(k) is not None and gaia_data.get(f"{k}_err"):
                adopt(k, gaia_data, "Gaia DR3", "Gaia DR3 FLAME")

    # Stefan–Boltzmann radius only from a measured luminosity.
    if merged.get("r_star") is None and merged.get("lum") and merged.get("teff"):
        lum, teff = merged["lum"], merged["teff"]
        r = math.sqrt(lum) * (5772.0 / teff) ** 2
        lum_err, teff_err = merged.get("lum_err"), merged.get("teff_err")
        r_err = (r * math.hypot(0.5 * lum_err / lum, 2.0 * teff_err / teff)
                 if lum_err and teff_err else None)
        merged.update(r_star=r, r_star_err=r_err, r_star_unit="R_sun",
                      r_star_ref=f"Stefan-Boltzmann from L ({sources.get('lum')}) and Teff ({sources.get('teff')})")
        sources["r_star"] = "Derived (Stefan-Boltzmann)"

    result = _assemble(merged)

    # Photometry and contamination from the TIC (used by isochrones and vetting).
    if vizier_params:
        for k in ("tmag", "tmag_err", "jmag", "jmag_err", "hmag", "hmag_err", "kmag", "kmag_err",
                  "contratio", "gaia_dr2_id", "dist", "dist_err"):
            if vizier_params.get(k) is not None:
                result[k] = vizier_params[k]

    # Isochrone fit takes precedence for R, M, rho, logg, L, age.
    if method in ("auto", "isochrone"):
        from tess_pipeline.catalogs.isochrone import fit_isochrone

        iso = fit_isochrone(result, gaia_data, vizier_params or {})
        if iso is not None:
            for k in ("r_star", "m_star", "rho_star", "logg", "lum", "age"):
                result[k] = iso[k]
                result[f"{k}_err"] = iso.get(f"{k}_err")
                sources[k] = "Isochrone (isoclassify)"
            for k in ("r_star_ep", "r_star_em", "m_star_ep", "m_star_em", "rho_star_ep", "rho_star_em"):
                result[k] = iso[k]
            result["isochrone_teff"] = iso["teff"]
            result["isochrone_dust"] = iso["isochrone_dust"]
            result["method"] = "isochrone"
            result["stellar_quality"] = "isochrone"
        elif method == "isochrone":
            log.warning("Isochrone fit requested but unavailable; using catalogue parameters (flagged)")

    if result.get("stellar_quality") != "isochrone":
        result["method"] = "catalog"
        if result.get("r_star") is None:
            result["stellar_quality"] = "missing"
        elif (result.get("rho_star") is not None and result.get("rho_star_err")
              and result.get("r_star_err")):
            result["stellar_quality"] = "catalog"
        else:
            result["stellar_quality"] = "partial"

    refs = []
    for k in ("r_star", "m_star", "teff", "logg", "feh", "parallax"):
        ref = merged.get(f"{k}_ref")
        if sources.get(k) == "Isochrone (isoclassify)":
            ref = "isoclassify (MIST)"
        if ref and ref not in refs:
            refs.append(ref)
    result["reference"] = "+".join(refs) if refs else "none"
    for k, src in sources.items():
        result[f"{k}_source"] = src
        if merged.get(f"{k}_ref"):
            result[f"{k}_ref"] = merged[f"{k}_ref"]
        if merged.get(f"{k}_unit"):
            result[f"{k}_unit"] = merged[f"{k}_unit"]

    if result["stellar_quality"] in ("partial", "missing"):
        log.warning("Stellar parameters incomplete for TIC %s (quality=%s)", tic_id,
                    result["stellar_quality"])
    return result


_DEFAULT_UNITS = {"teff": "K", "logg": "dex", "parallax": "mas", "r_star": "R_sun",
                  "m_star": "M_sun", "lum": "L_sun", "feh": "dex"}


def _assemble(params: dict[str, Any]) -> dict[str, Any]:
    """Collect merged parameters into the stellar result dict (no fabrication)."""
    r_star, m_star = params.get("r_star"), params.get("m_star")
    result: dict[str, Any] = {
        "tic_id": params.get("tic_id"),
        "ra": params.get("ra"),
        "dec": params.get("dec"),
        "r_star": r_star, "r_star_err": params.get("r_star_err"),
        "m_star": m_star, "m_star_err": params.get("m_star_err"),
        "teff": params.get("teff"), "teff_err": params.get("teff_err"),
        "logg": params.get("logg"), "logg_err": params.get("logg_err"),
        "feh": params.get("feh"), "feh_err": params.get("feh_err"),
        "lum": params.get("lum"), "lum_err": params.get("lum_err"),
        "parallax": params.get("parallax"), "parallax_err": params.get("parallax_err"),
        "age": None, "age_err": None,
        "r_star_unit": "R_sun", "m_star_unit": "M_sun", "rho_star_unit": "g/cm^3",
    }
    result["rho_star"], result["rho_star_err"] = _compute_rho(
        m_star, r_star, params.get("m_star_err"), params.get("r_star_err"))
    return result


# Ordered list of VizieR mirror hostnames to try in sequence.
# astroquery.vizier.conf.server accepts a bare hostname (no protocol/path).
# If the primary CDS server is unreachable or slow, the query is
# automatically retried on the next available mirror.
_VIZIER_MIRRORS = [
    "vizier.cds.unistra.fr",     # primary (Strasbourg, France)
    "vizier.iucaa.ernet.in",     # India (IUCAA, Pune)
    "vizier.cfa.harvard.edu",    # USA (CfA)
    "vizier.nao.ac.jp",          # Japan (NAOJ)
    "vizier.hia.nrc.ca",         # Canada (HIA)
]
# Per-mirror timeout (s). astroquery's default of 60 s made five unreachable mirrors cost
# ~2.5 min per target (Dec 2026 CDS outage); a reachable mirror answers a one-row TIC
# query in a few seconds.
VIZIER_TIMEOUT = 15


def query_tic(tic_id: int) -> dict[str, Any] | None:
    """TIC v8.2 row for one star: MAST first, VizieR mirrors as fallback.

    MAST serves the TIC itself and is the most reliable source; VizieR (IV/39/tic82) holds
    the same catalogue. The values are identical; only the provenance labels differ
    (``"MAST TIC v8.2"`` vs per-parameter VizieR source columns), and MAST also returns
    the TIC luminosity.
    """
    return query_tic_mast(tic_id) or _query_vizier_tic(tic_id)


def _query_vizier_tic(tic_id: int) -> dict[str, Any] | None:
    """Query VizieR TIC v8.2 (IV/39/tic82) for stellar parameters.

    Tries each mirror in ``_VIZIER_MIRRORS`` in order and returns the
    first successful result.  Falls back to ``None`` only if every
    mirror fails.
    """
    try:
        from astroquery.vizier import Vizier
        from astroquery.vizier import conf as vizier_conf

        last_exc: Exception | None = None
        result_list = None

        for server in _VIZIER_MIRRORS:
            try:
                log.debug("Querying VizieR TIC v8.2 via %s", server)
                v = Vizier(catalog="IV/39/tic82", columns=["**"], vizier_server=server,
                           timeout=VIZIER_TIMEOUT)
                result_list = v.query_constraints(TIC=str(tic_id))
                if result_list and len(result_list) > 0:
                    log.info("VizieR TIC v8.2 query succeeded via %s", server)
                    break
                # Empty result from this mirror — try the next
                result_list = None
            except Exception as exc:
                log.warning("VizieR mirror %s failed: %s — trying next mirror", server, exc)
                last_exc = exc
                result_list = None

        if result_list is None or len(result_list) == 0:
            if last_exc is not None:
                log.warning("All VizieR mirrors exhausted. Last error: %s", last_exc)
            return None

        table = result_list[0]
        if len(table) == 0:
            return None

        row = table[0]

        # Helper to extract value
        def _val(col_name: str) -> float | None:
            actual_col = None
            for c in row.colnames:
                if c.lower() == col_name.lower():
                    actual_col = c
                    break
            if actual_col is None:
                return None
            val = row[actual_col]
            if val is None or str(val) in ("--", "nan", "NaN", ""):
                return None
            try:
                return float(val)
            except (TypeError, ValueError):
                return None

        # Helper to extract string
        def _str(col_name: str) -> str | None:
            actual_col = None
            for c in row.colnames:
                if c.lower() == col_name.lower():
                    actual_col = c
                    break
            if actual_col is None:
                return None
            val = row[actual_col]
            if val is None or str(val) in ("--", "nan", "NaN", ""):
                return None
            if isinstance(val, bytes):
                return val.decode("utf-8")
            return str(val)

        # Helper to extract unit
        def _unit(col_name: str) -> str | None:
            actual_col = None
            for c in row.colnames:
                if c.lower() == col_name.lower():
                    actual_col = c
                    break
            if actual_col is None:
                return None
            col_obj = table[actual_col]
            if hasattr(col_obj, "unit") and col_obj.unit:
                u_str = str(col_obj.unit).replace(" ", "").replace("**", "")
                if u_str == "unit-degK":
                    return "K"
                if u_str in ("cm/s2", "cm/s**2"):
                    return "dex"
                return u_str
            return None

        # Extract values
        teff = _val("teff")
        teff_err = _val("e_teff") or _val("eneg_teff") or _val("epos_teff")
        teff_ref = _str("teffsrc") or "TIC v8.2"
        teff_unit = _unit("teff") or "K"

        logg = _val("logg")
        logg_err = _val("e_logg")
        logg_ref = _str("loggsrc") or "TIC v8.2"
        logg_unit = _unit("logg") or "dex"

        feh = _val("MH") or _val("feh")
        feh_err = _val("e_MH") or _val("e_feh")
        feh_ref = _str("MHsrc") or _str("fehsrc") or "TIC v8.2"
        feh_unit = _unit("MH") or _unit("feh") or "dex"

        r_star = _val("rad")
        r_star_err = _val("e_rad")
        r_star_ref = _str("radsrc") or "TIC v8.2"
        r_star_unit = _unit("rad") or "R_sun"

        m_star = _val("mass")
        m_star_err = _val("e_mass")
        m_star_ref = _str("masssrc") or "TIC v8.2"
        m_star_unit = _unit("mass") or "M_sun"

        parallax = _val("plx")
        parallax_err = _val("e_plx")
        parallax_ref = _str("plxsrc") or "TIC v8.2"
        parallax_unit = _unit("plx") or "mas"

        phot = {
            "tmag": _val("Tmag"), "tmag_err": _val("e_Tmag"),
            "jmag": _val("Jmag"), "jmag_err": _val("e_Jmag"),
            "hmag": _val("Hmag"), "hmag_err": _val("e_Hmag"),
            "kmag": _val("Kmag"), "kmag_err": _val("e_Kmag"),
            "contratio": _val("contratio"),
            "gaia_dr2_id": _str("GAIA"),
            "dist": _val("Dist"), "dist_err": _val("e_Dist"),
        }

        viz_params = {
            **phot,
            "teff": teff,
            "teff_err": teff_err,
            "teff_ref": teff_ref,
            "teff_unit": teff_unit,
            "logg": logg,
            "logg_err": logg_err,
            "logg_ref": logg_ref,
            "logg_unit": logg_unit,
            "feh": feh,
            "feh_err": feh_err,
            "feh_ref": feh_ref,
            "feh_unit": feh_unit,
            "r_star": r_star,
            "r_star_err": r_star_err,
            "r_star_ref": r_star_ref,
            "r_star_unit": r_star_unit,
            "m_star": m_star,
            "m_star_err": m_star_err,
            "m_star_ref": m_star_ref,
            "m_star_unit": m_star_unit,
            "parallax": parallax,
            "parallax_err": parallax_err,
            "parallax_ref": parallax_ref,
            "parallax_unit": parallax_unit,
            "source": "VizieR (TIC v8.2)",
        }

        if any(v is not None for v in (teff, logg, feh, r_star, m_star, parallax)):
            log.info("VizieR (TIC8.2) query successful: Teff=%s, logg=%s, feh=%s, r_star=%s, m_star=%s, parallax=%s", teff, logg, feh, r_star, m_star, parallax)
            return viz_params

        return None
    except Exception as exc:
        log.warning("VizieR TIC query failed: %s", exc)
        return None


def query_tic_mast(tic_id: int) -> dict[str, Any] | None:
    """TIC v8.2 parameters from MAST (fallback when every VizieR mirror fails)."""
    try:
        from astroquery.mast import Catalogs

        t = Catalogs.query_object(f"TIC {tic_id}", catalog="TIC", radius=0.001)
        if "ID" in t.colnames:
            t = t[t["ID"] == str(tic_id)]
        if len(t) == 0:
            return None
        row = t[0]

        def g(col):
            return _safe(row[col]) if col in t.colnames else None

        out = {
            "teff": g("Teff"), "teff_err": g("e_Teff"),
            "logg": g("logg"), "logg_err": g("e_logg"),
            "feh": g("MH"), "feh_err": g("e_MH"),
            "r_star": g("rad"), "r_star_err": g("e_rad"),
            "m_star": g("mass"), "m_star_err": g("e_mass"),
            "parallax": g("plx"), "parallax_err": g("e_plx"),
            "lum": g("lum"), "lum_err": g("e_lum"),
            "tmag": g("Tmag"), "tmag_err": g("e_Tmag"),
            "jmag": g("Jmag"), "jmag_err": g("e_Jmag"),
            "hmag": g("Hmag"), "hmag_err": g("e_Hmag"),
            "kmag": g("Kmag"), "kmag_err": g("e_Kmag"),
            "contratio": g("contratio"),
            "dist": g("d"), "dist_err": g("e_d"),
            "gaia_dr2_id": str(row["GAIA"]) if "GAIA" in t.colnames else None,
            "source": "MAST TIC v8.2",
        }
        for k in ("teff", "logg", "feh", "r_star", "m_star", "parallax", "lum"):
            if out.get(k) is not None:
                out[f"{k}_ref"] = "TIC v8.2 (MAST)"
        return out
    except Exception as exc:  # noqa: BLE001
        log.warning("MAST TIC query failed: %s", exc)
        return None


def _compute_rho(
    m_star: float | None,
    r_star: float | None,
    m_err: float | None,
    r_err: float | None,
) -> tuple[float | None, float | None]:
    """
    Compute stellar density ρ★ in g/cm³ from M★ and R★ in solar units.

    Formula:
        rho = rho_sun * (M★ / R★³)
    Source/Reference:
        IAU 2015 Resolution B3 (Prša et al. 2016, AJ 152, 41) defining nominal solar constants:
        - Nominal Solar Mass Parameter: G*M_sun = 1.3271244e20 m³/s²
        - Nominal Solar Radius: R_sun = 6.957e8 m
        - Newtonian Gravity Constant: G = 6.6743e-11 m³/(kg*s²)
        - Resulting Nominal Solar Density: rho_sun ≈ 1.4098 g/cm³ (precisely 1.4098418 g/cm³)
    """
    if m_star is None or r_star is None or r_star <= 0:
        return None, None

    rho_sun = 1.40984
    rho = rho_sun * m_star / (r_star**3)

    rho_err: float | None = None
    if m_err is not None and r_err is not None:
        # Gaussian error propagation: σρ/ρ = sqrt((σM/M)² + (3σR/R)²)
        rho_err = rho * math.sqrt((m_err / m_star) ** 2 + (3.0 * r_err / r_star) ** 2)

    return rho, rho_err


def _safe(value: Any) -> float | None:
    if value is None:
        return None
    try:
        f = float(value)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def _query_simbad(
    tic_id: int | None = None,
    ra: float | None = None,
    dec: float | None = None,
) -> dict[str, Any] | None:
    """Query SIMBAD for stellar parameters as a fallback."""
    try:
        from astroquery.simbad import Simbad
        import astropy.units as u
        from astropy.coordinates import SkyCoord

        # Enable the necessary fields on the Simbad instance
        Simbad.add_votable_fields("fe_h", "plx")

        # Initialize default values
        teff, logg, feh, parallax = None, None, None, None
        teff_bib, logg_bib, feh_bib, parallax_bib = None, None, None, None
        teff_unit, logg_unit, feh_unit, parallax_unit = None, None, None, None

        # Helper to extract the 4-digit year from a bibcode
        def _get_year(bibcode: str | None) -> int:
            if not bibcode:
                return 0
            try:
                year_str = bibcode[:4]
                if year_str.isdigit():
                    return int(year_str)
            except Exception:
                pass
            return 0

        # 1. Try SIMBAD TAP query for latest measurements
        tap_table = None
        if tic_id is not None:
            log.info("Querying SIMBAD TAP for TIC %d measurements", tic_id)
            try:
                query = f"""
                SELECT fe_h, teff, log_g, bibcode
                FROM mesfe_h
                WHERE oidref IN (
                    SELECT oidref FROM ident WHERE id = 'TIC {tic_id}'
                )
                """
                tap_table = Simbad.query_tap(query)
            except Exception as e:
                log.debug("SIMBAD TAP query by TIC ID failed: %s", e)

        if (tap_table is None or len(tap_table) == 0) and ra is not None and dec is not None:
            log.info("Querying SIMBAD TAP at coordinates RA=%s, DEC=%s for measurements", ra, dec)
            try:
                query = f"""
                SELECT m.fe_h, m.teff, m.log_g, m.bibcode
                FROM mesfe_h m
                JOIN basic b ON b.oid = m.oidref
                WHERE contains(point('ICRS', b.ra, b.dec), circle('ICRS', {ra}, {dec}, 0.000833)) = 1
                """
                tap_table = Simbad.query_tap(query)
            except Exception as e:
                log.debug("SIMBAD TAP query by coordinates failed: %s", e)

        if tap_table is not None and len(tap_table) > 0:
            def _get_val(row_data, col):
                if col not in tap_table.colnames:
                    return None
                v = row_data[col]
                if v is None or str(v) in ("--", "nan", "NaN", ""):
                    return None
                try:
                    return float(v)
                except (TypeError, ValueError):
                    return None

            best_teff_year = 0
            best_logg_year = 0
            best_feh_year = 0

            for r in tap_table:
                bib = r["bibcode"]
                if isinstance(bib, bytes):
                    bib = bib.decode("utf-8")
                bib_str = str(bib) if bib else None
                year = _get_year(bib_str)

                # Process Teff
                t_val = _get_val(r, "teff")
                if t_val is not None:
                    if year > best_teff_year or teff is None:
                        teff = t_val
                        teff_bib = bib_str
                        best_teff_year = max(year, 1)
                        teff_unit = "K"
                        col_obj = tap_table["teff"]
                        if hasattr(col_obj, "unit") and col_obj.unit:
                            u_str = str(col_obj.unit).replace(" ", "").replace("**", "")
                            if u_str == "unit-degK":
                                teff_unit = "K"
                            else:
                                teff_unit = u_str

                # Process logg
                g_val = _get_val(r, "log_g")
                if g_val is not None:
                    if year > best_logg_year or logg is None:
                        logg = g_val
                        logg_bib = bib_str
                        best_logg_year = max(year, 1)
                        logg_unit = "dex"
                        col_obj = tap_table["log_g"]
                        if hasattr(col_obj, "unit") and col_obj.unit:
                            u_str = str(col_obj.unit).replace(" ", "").replace("**", "")
                            if u_str in ("cm/s2", "cm/s**2"):
                                logg_unit = "dex"
                            else:
                                logg_unit = u_str

                # Process feh
                f_val = _get_val(r, "fe_h")
                if f_val is not None:
                    if year > best_feh_year or feh is None:
                        feh = f_val
                        feh_bib = bib_str
                        best_feh_year = max(year, 1)
                        feh_unit = "dex"
                        col_obj = tap_table["fe_h"]
                        if hasattr(col_obj, "unit") and col_obj.unit:
                            feh_unit = str(col_obj.unit)

        # 2. Query basic object info for parallax and fallback values
        main_table = None
        if tic_id is not None:
            try:
                main_table = Simbad.query_object(f"TIC {tic_id}")
            except Exception:
                pass

        if (main_table is None or len(main_table) == 0) and ra is not None and dec is not None:
            try:
                coord = SkyCoord(ra=ra, dec=dec, unit=(u.deg, u.deg), frame="icrs")
                main_table = Simbad.query_region(coord, radius=3 * u.arcsec)
            except Exception:
                pass

        if main_table is not None and len(main_table) > 0:
            main_row = main_table[0]

            def _main_val(col_name: str) -> float | None:
                if col_name not in main_table.colnames:
                    return None
                val = main_row[col_name]
                if val is None or str(val) in ("--", "nan", "NaN", ""):
                    return None
                try:
                    return float(val)
                except (TypeError, ValueError):
                    return None

            def _main_str(col_name: str) -> str | None:
                if col_name not in main_table.colnames:
                    return None
                val = main_row[col_name]
                if val is None or str(val) in ("--", "nan", "NaN", ""):
                    return None
                if isinstance(val, bytes):
                    return val.decode("utf-8")
                return str(val)

            def _main_unit(col_name: str) -> str | None:
                col_obj = main_table[col_name]
                if hasattr(col_obj, "unit") and col_obj.unit:
                    u_str = str(col_obj.unit).replace(" ", "").replace("**", "")
                    if u_str == "unit-degK":
                        return "K"
                    if u_str in ("cm/s2", "cm/s**2"):
                        return "dex"
                    return u_str
                return None

            # Parse parallax
            for col in main_table.colnames:
                col_lower = col.lower()
                if col_lower in ("plx", "parallax", "plx_value") or col_lower.endswith(".plx") or col_lower.endswith(".parallax"):
                    p_val = _main_val(col)
                    if p_val is not None:
                        parallax = p_val
                        parallax_unit = _main_unit(col) or "mas"
                elif col_lower == "coo_bibcode" or (col_lower.endswith(".bibcode") and ("plx" in col_lower or "parallax" in col_lower)):
                    p_bib = _main_str(col)
                    if p_bib:
                        parallax_bib = p_bib

            # Fallbacks for teff, logg, feh if TAP was empty or didn't find them
            for col in main_table.colnames:
                col_lower = col.lower()
                if "err" in col_lower or "qual" in col_lower:
                    continue

                if col_lower == "teff" or col_lower.endswith(".teff"):
                    if teff is None:
                        teff = _main_val(col)
                        teff_unit = _main_unit(col) or "K"
                elif col_lower in ("logg", "log_g") or col_lower.endswith(".log_g") or col_lower.endswith(".logg"):
                    if logg is None:
                        logg = _main_val(col)
                        logg_unit = _main_unit(col) or "dex"
                elif col_lower in ("fe_h", "feh") or col_lower.endswith(".fe_h") or col_lower.endswith(".feh"):
                    if feh is None:
                        feh = _main_val(col)
                        feh_unit = _main_unit(col) or "dex"

                # Bibcodes fallback
                if col_lower.endswith(".bibcode") or col_lower.endswith("_bibcode"):
                    val = _main_str(col)
                    if val:
                        if "fe_h" in col_lower or "feh" in col_lower:
                            if feh_bib is None:
                                feh_bib = val
                            if teff_bib is None:
                                teff_bib = val
                            if logg_bib is None:
                                logg_bib = val

        simbad_params = {
            "teff": teff,
            "logg": logg,
            "feh": feh,
            "parallax": parallax,
            "teff_ref": teff_bib,
            "logg_ref": logg_bib,
            "feh_ref": feh_bib,
            "parallax_ref": parallax_bib,
            "teff_unit": teff_unit,
            "logg_unit": logg_unit,
            "feh_unit": feh_unit,
            "parallax_unit": parallax_unit,
            "source": "SIMBAD",
        }

        if any(v is not None for v in (teff, logg, feh, parallax)):
            log.info("SIMBAD query successful: Teff=%s, logg=%s, feh=%s, parallax=%s", teff, logg, feh, parallax)
            return simbad_params

        return None
    except Exception as exc:
        log.warning("SIMBAD query failed: %s", exc)
        return None


