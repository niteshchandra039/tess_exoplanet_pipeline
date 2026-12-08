"""
catalogs/isochrone.py — Isochrone-based stellar parameters with isoclassify.

Uses the *grid* mode of isoclassify (Huber et al. 2017; Berger et al. 2020),
which marginalises over MIST models given any subset of

* spectroscopic / catalogue T_eff, log g, [Fe/H],
* 2MASS J, H, K and Gaia G, BP, RP photometry,
* the Gaia DR3 parallax.

Outputs are posterior medians with asymmetric 1σ errors for R★, M★, ρ★,
log g, L★, T_eff and age. The stellar density ρ★ is fitted directly, so its
uncertainty keeps the R★–M★ correlation that v1 discarded.

Requirements
------------
* ``isoclassify`` (installed in the ``exo_model`` environment).
* The MIST grid ``mesa.h5`` in ``$ISOCLASSIFY`` (default ``~/.isoclassify``).
* Optional: ``mwdust`` with dust maps (``dust="allsky"`` or ``"green19"``).
  Without it, extinction is fitted from the colours (``dust="none"``).

If any requirement is missing, :func:`fit_isochrone` returns ``None`` and the
caller records a quality flag. No value is invented.
"""

from __future__ import annotations

import contextlib
import io
import math
import os
from pathlib import Path
from typing import Any

import numpy as np

from tess_pipeline.utils.logging import get_logger

log = get_logger(__name__)

GRID_NAME = "mesa"
RHO_SUN_CGS = 1.40984  # g cm^-3 (IAU 2015 nominal R_sun, GM_sun)


def grid_dir() -> Path:
    """Directory that holds the isoclassify grids (``$ISOCLASSIFY`` or ``~/.isoclassify``)."""
    return Path(os.environ.get("ISOCLASSIFY", Path.home() / ".isoclassify"))


def isochrone_available(grid: str = GRID_NAME) -> tuple[bool, str]:
    """Return (available, reason)."""
    try:
        import isoclassify  # noqa: F401
        from isoclassify.grid import classify  # noqa: F401
    except Exception as exc:  # noqa: BLE001
        return False, f"isoclassify not importable: {exc}"
    path = grid_dir() / f"{grid}.h5"
    if not path.exists():
        return False, f"isochrone grid not found: {path} (set $ISOCLASSIFY)"
    return True, "ok"


_MODEL_CACHE: dict[str, dict[str, np.ndarray]] = {}


def _load_grid(grid: str = GRID_NAME) -> dict[str, np.ndarray]:
    """Load the isoclassify MIST grid once per process (as isoclassify's PipelineGrid does)."""
    if grid in _MODEL_CACHE:
        return _MODEL_CACHE[grid]
    import h5py

    fn = grid_dir() / f"{grid}.h5"
    with h5py.File(fn, "r") as f:
        model = {
            "age": np.array(f["age"]), "mass": np.array(f["mass"]),
            "feh_init": np.array(f["feh"]), "feh": np.array(f["feh_act"]),
            "teff": np.array(f["teff"]), "logg": np.array(f["logg"]),
            "rad": np.array(f["rad"]), "rho": np.array(f["rho"]),
            "dage": np.array(f["dage"]), "dmass": np.array(f["dmass"]),
            "dfeh": np.array(f["dfeh"]), "eep": np.array(f["eep"]),
            "fdnu": np.array(f["fdnu"]),
        }
        for band in ("bmag", "vmag", "btmag", "vtmag", "gmag", "rmag", "imag", "zmag",
                     "jmag", "hmag", "kmag", "bpmag", "gamag", "rpmag"):
            model[band] = np.array(f[band])
    model["rho"] = np.log10(model["rho"])
    model["lum"] = model["rad"] ** 2 * (model["teff"] / 5772.0) ** 4
    model["avs"] = np.zeros(len(model["teff"]))
    model["dis"] = np.zeros(len(model["teff"]))
    _MODEL_CACHE[grid] = model
    return model


def _cardelli_vector() -> dict[str, float]:
    """Extinction vector shipped with isoclassify, read without importing mwdust."""
    import isoclassify

    path = Path(isoclassify.__file__).parent / "data" / "extinction-vector-cardelli-iso.txt"
    out = {}
    for line in path.read_text().splitlines():
        if line.strip():
            k, v = line.split(",")
            out[k.strip()] = float(v)
    return out


def _dust(ra: float, dec: float, dust: str):
    if dust == "none":
        return 0, _cardelli_vector()
    from isoclassify.extinction import query_dustmodel_coords  # needs mwdust

    return query_dustmodel_coords(ra, dec, dust)


def build_inputs(stellar: dict[str, Any], gaia: dict[str, Any], tic_phot: dict[str, Any]) -> dict[str, Any]:
    """Collect isoclassify constraints; missing values are -99 (isoclassify's convention)."""
    def v(x):
        return -99.0 if x is None or not math.isfinite(float(x)) else float(x)

    def e(x, default):
        return default if x is None or not math.isfinite(float(x)) or float(x) <= 0 else float(x)

    return {
        "ra": v(gaia.get("ra") or stellar.get("ra")),
        "dec": v(gaia.get("dec") or stellar.get("dec")),
        "teff": v(stellar.get("teff")), "teff_err": e(stellar.get("teff_err"), 150.0),
        "logg": v(stellar.get("logg")), "logg_err": e(stellar.get("logg_err"), 0.2),
        "feh": v(stellar.get("feh")), "feh_err": e(stellar.get("feh_err"), 0.2),
        "jmag": v(tic_phot.get("jmag")), "jmag_err": e(tic_phot.get("jmag_err"), 0.03),
        "hmag": v(tic_phot.get("hmag")), "hmag_err": e(tic_phot.get("hmag_err"), 0.03),
        "kmag": v(tic_phot.get("kmag")), "kmag_err": e(tic_phot.get("kmag_err"), 0.03),
        "gamag": v(gaia.get("gmag")), "gamag_err": max(e(gaia.get("gmag_err"), 0.01), 0.01),
        "bpmag": v(gaia.get("bpmag")), "bpmag_err": max(e(gaia.get("bpmag_err"), 0.01), 0.01),
        "rpmag": v(gaia.get("rpmag")), "rpmag_err": max(e(gaia.get("rpmag_err"), 0.01), 0.01),
        # isoclassify expects parallax in arcsec
        "parallax": v(gaia.get("parallax")) / 1000.0 if gaia.get("parallax") else -99.0,
        "parallax_err": e(gaia.get("parallax_err"), 0.05) / 1000.0,
    }


def fit_isochrone(
    stellar: dict[str, Any],
    gaia: dict[str, Any],
    tic_phot: dict[str, Any],
    *,
    dust: str = "auto",
    grid: str = GRID_NAME,
) -> dict[str, Any] | None:
    """Run isoclassify grid mode for one star.

    Returns ``None`` when isoclassify or its grid is unavailable, or when there
    are not enough constraints (no parallax and no spectroscopic log g).
    """
    ok, reason = isochrone_available(grid)
    if not ok:
        log.info("Isochrone fit skipped: %s", reason)
        return None

    inp = build_inputs(stellar, gaia, tic_phot)
    has_band = any(inp[k] > -99 for k in ("kmag", "jmag", "gamag"))
    if inp["parallax"] <= 0 and inp["logg"] <= -99:
        log.info("Isochrone fit skipped: no parallax and no log g")
        return None
    if inp["teff"] <= -99 and not has_band:
        log.info("Isochrone fit skipped: no T_eff and no photometry")
        return None

    from isoclassify.grid import classify as cg

    if dust == "auto":
        try:
            import mwdust  # noqa: F401
            dust = "allsky"
        except Exception:  # noqa: BLE001
            dust = "none"

    x = cg.obsdata()
    if inp["ra"] > -99:
        x.addcoords(inp["ra"], inp["dec"])
    x.addspec([inp["teff"], inp["logg"], inp["feh"]],
              [inp["teff_err"], inp["logg_err"], inp["feh_err"]])
    x.addjhk([inp["jmag"], inp["hmag"], inp["kmag"]],
             [inp["jmag_err"], inp["hmag_err"], inp["kmag_err"]])
    x.addgaia([inp["gamag"], inp["bpmag"], inp["rpmag"]],
              [inp["gamag_err"], inp["bpmag_err"], inp["rpmag_err"]])
    if inp["parallax"] > 0:
        x.addplx(inp["parallax"], inp["parallax_err"])
    band = "kmag" if inp["kmag"] > -99 else ("gamag" if inp["gamag"] > -99 else "jmag")

    try:
        dustmodel, ext = _dust(inp["ra"], inp["dec"], dust)
        model = _load_grid(grid)
        with contextlib.redirect_stdout(io.StringIO()):  # isoclassify prints a lot
            res = cg.classify(input=x, model=model, dustmodel=dustmodel, ext=ext,
                              plot=0, useav=0, band=band)
    except Exception as exc:  # noqa: BLE001
        log.warning("Isochrone fit failed: %s", exc)
        return None

    return parse_result(res, dust=dust, band=band)


def parse_result(res: Any, *, dust: str, band: str) -> dict[str, Any] | None:
    """Convert an isoclassify ``resdata`` object into our stellar dict."""
    def triple(name):
        val = float(getattr(res, name, 0.0) or 0.0)
        ep = float(getattr(res, name + "ep", 0.0) or 0.0)
        em = float(getattr(res, name + "em", 0.0) or 0.0)
        return val, ep, em

    rad, rad_ep, rad_em = triple("rad")
    mass, mass_ep, mass_em = triple("mass")
    if not (rad > 0 and mass > 0):
        log.warning("Isochrone fit returned no valid radius/mass")
        return None
    rho, rho_ep, rho_em = triple("rho")
    teff, teff_ep, teff_em = triple("teff")
    logg, logg_ep, logg_em = triple("logg")
    lum, lum_ep, lum_em = triple("lum")
    age, age_ep, age_em = triple("age")
    feh, feh_ep, feh_em = triple("feh")

    def sym(ep, em):
        return 0.5 * (abs(ep) + abs(em))

    # Units of the grid density are not documented: detect them from M/R^3.
    rho_solar_units = mass / rad**3
    if rho > 0:
        ratio = rho / rho_solar_units
        if abs(ratio - 1.0) < 0.2:          # reported in solar units → convert to g cm^-3
            rho, rho_ep, rho_em = (x * RHO_SUN_CGS for x in (rho, rho_ep, rho_em))
        elif abs(ratio - RHO_SUN_CGS) > 0.3 * RHO_SUN_CGS:
            log.warning("Isochrone rho (%.3g) inconsistent with M/R^3; recomputing", rho)
            rho = RHO_SUN_CGS * rho_solar_units
            rel = math.hypot(sym(mass_ep, mass_em) / mass, 3 * sym(rad_ep, rad_em) / rad)
            rho_ep = rho_em = rel * rho
    else:
        rho = RHO_SUN_CGS * rho_solar_units
        rel = math.hypot(sym(mass_ep, mass_em) / mass, 3 * sym(rad_ep, rad_em) / rad)
        rho_ep = rho_em = rel * rho

    return {
        "r_star": rad, "r_star_err": sym(rad_ep, rad_em), "r_star_ep": rad_ep, "r_star_em": rad_em,
        "m_star": mass, "m_star_err": sym(mass_ep, mass_em), "m_star_ep": mass_ep, "m_star_em": mass_em,
        "rho_star": rho, "rho_star_err": sym(rho_ep, rho_em), "rho_star_ep": rho_ep, "rho_star_em": rho_em,
        "teff": teff, "teff_err": sym(teff_ep, teff_em),
        "logg": logg, "logg_err": sym(logg_ep, logg_em),
        "lum": lum, "lum_err": sym(lum_ep, lum_em),
        "age": age, "age_err": sym(age_ep, age_em),
        "feh": feh, "feh_err": sym(feh_ep, feh_em),
        "method": "isochrone",
        "isochrone_dust": dust,
        "isochrone_band": band,
        "reference": "isoclassify grid mode (MIST); Huber et al. 2017; Berger et al. 2020",
    }
