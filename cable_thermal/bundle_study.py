"""Bundle study: validation against NASA's measurements, comparison with standards, derating of database wires.

Run:  python -m cable_thermal bundle-study --out results/bundles        (about one minute on 4 cores)
"""
from __future__ import annotations

import csv
import json
import os
from concurrent.futures import ProcessPoolExecutor
from importlib import resources

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .bundle import CONTACT_RATIO, WireBundle, cables_from_parts, hexagonal_positions, plot_bundle
from .cables import CableSpec, get_cable
from .iec import iec60287_free_air
from .model import CableThermalModel, without_range_warnings
from .properties import constant_material
from .reference2d import compare
from .reproduce import AQUA, BLUE, GREY, INK, INK2, ORANGE, RED, VIOLET, YELLOW, _style
from .wires import find_part

AMBIENT = 30.0
COUNTS = (1, 2, 3, 4, 5, 6, 7, 9, 12, 16, 19, 24, 30, 37)
PARTS = ("3047", "3049", "3051", "3053", "3055", "3057", "391000", "5856")
# IEC 60364-5-52 Table B.52.17, item 1 "bunched in air ...": number of circuits or multi-core cables -> factor
IEC_60364 = {1: 1.0, 2: 0.80, 3: 0.70, 4: 0.65, 5: 0.60, 6: 0.57, 7: 0.54, 8: 0.52, 9: 0.50, 12: 0.45, 16: 0.41, 20: 0.38}
# NEC Table 310.15(C)(1): (from, to, factor), relative to the rating of not more than three conductors
NEC = ((4, 6, 0.80), (7, 9, 0.70), (10, 20, 0.50), (21, 30, 0.45), (31, 40, 0.40))
# hook-up wire tables of distributors (Standard Wire & Cable, Multicable), relative to one wire in free air
HANDBOOK = ((2, 5, 0.80), (6, 15, 0.70), (16, 30, 0.50))
# 22 AWG XL-ETFE, 200 °C, 20 °C air, emissivity 0.93: wires -> (SAE AS50881F, NASA model), Rickman & Iannello 2017
SAE = {7: (9.68, 10.26), 19: (6.34, 7.54), 37: (4.71, 6.12)}


def nasa_tests() -> dict:
    return json.loads(resources.files("cable_thermal.data").joinpath("bundle_tests_nasa.json").read_text(encoding="utf-8"))


def nasa_wire(name: str, emissivity=None) -> CableSpec:
    w = nasa_tests()["wires"][name]
    m = constant_material(name, 1700.0, 1500.0, w["k"])         # density and c_p are not used in steady state
    t = (w["wire_diameter_mm"] - w["conductor_diameter_mm"]) / 4e3
    return CableSpec(name, f"{name} (NASA/TM-2018-220114)", w["conductor_diameter_mm"] * 1e-3, t, t, 1.0, w["r20"],
                     w["alpha"], insulation_material=m, jacket_material=m, emissivity=emissivity or w["emissivity"],
                     max_continuous_temperature=1000.0)


# --- jobs (module level: run in worker processes) ------------------------------------------------------------
@without_range_warnings
def _nasa_run(a):
    row, n, kw = a
    s = WireBundle.of(nasa_wire(row[1]), n, vacuum=row[2], **kw).steady_state(row[4], row[3], tol=1e-6)
    return float(s.T_conductor.max())


@without_range_warnings
def _ampacity(a):
    kind, name, n, T, Ta, kw = a
    if kind == "part":
        c = find_part(name).to_cable(Ta)
    elif kind == "nasa":
        c = nasa_wire(name, 0.93)
    else:
        c = get_cable(name).with_(elevation=0.0)
    pattern = kw.pop("pattern", 1.0) if kw else 1.0
    P = kw.pop("positions", None) if kw else None
    if kw and "pitch" in kw:
        P = hexagonal_positions(n, kw.pop("pitch") * c.outer_diameter)
    s = WireBundle([c] * n, P, **(kw or {})).ampacity(T, pattern, Ta, tol=1e-6)
    return float(s.currents.max())


def _grid(a):
    return compare(*a)


@without_range_warnings
def _heating(a):
    part, n, Tlim = a
    c = find_part(part).to_cable(AMBIENT)
    b = WireBundle.of(c, n, angular_growth=2.0)
    s = b.ampacity(Tlim, ambient=AMBIENT, tol=1e-5)
    h = [(1.0, 10), (1.0, 20), (1.0, 60), (1.0, 210), (1.0, 900), (1.0, 2400)]
    t, T = [0.0], [AMBIENT]
    x = AMBIENT
    for (f, d), dt in zip(h, (0.25, 0.5, 1.5, 5, 15, 50)):
        r = b.simulate([(s.currents[0], d)], ambient=AMBIENT, dt=dt, T_init=x, tol=1e-4)
        t += list(t[-1] + r.t[1:])
        T += list(r.T_conductor[1:].max(axis=1))
        x = r.T_end
    return float(s.currents[0]), t, T


def loading_pattern(P, k, where):
    """k of the wires at P carry current: 'centre' = the innermost, 'outside' = the outermost, 'spread' = evenly."""
    d = np.round(np.hypot(P[:, 0], P[:, 1]), 9)
    o = np.lexsort((np.arctan2(P[:, 1], P[:, 0]), d))
    p = np.zeros(len(P))
    if where == "centre":
        p[o[:k]] = 1
    elif where == "outside":
        p[o[::-1][:k]] = 1
    else:
        p[o[np.round(np.linspace(0, len(P) - 1, k)).astype(int)]] = 1
    return p


# --- figures ------------------------------------------------------------------------------------------------
def fig_validation(rows, path):
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.6))
    for ax, kind, title in ((axs[0], "single", "Single wires, 48 runs"), (axs[1], "bundle", "Bundles of 32 wires, 27 runs")):
        lo, hi = -70, 240
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=1, label="perfect agreement")
        for lab, sel, col, mk in (("in air (predicted)", lambda r: not r["vacuum"], BLUE, "o"),
                                  ("in vacuum (predicted)", lambda r: r["vacuum"] and not r["calibration"], AQUA, "s"),
                                  ("in vacuum (used to fit the contact width)", lambda r: r["calibration"], ORANGE, "D")):
            q = [r for r in rows if r["kind"] == kind and sel(r)]
            if q:
                ax.plot([r["measured_C"] for r in q], [r["model_C"] for r in q], mk, color=col, ms=6.5, mec="white",
                        mew=0.7, ls="none", label=lab)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xlabel("Measured conductor temperature [°C]")
        ax.set_ylabel("Calculated conductor temperature [°C]")
        ax.set_title(title, loc="left")
        ax.legend(fontsize=8.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_derating(table, path):
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.4), sharey=True)
    f = np.array([[r[n] / r[1] for n in COUNTS] for r in table.values()])
    for ax in axs:
        ax.fill_between(COUNTS, f.min(axis=0), f.max(axis=0), color=ORANGE, alpha=0.25, lw=0)
        ax.plot(COUNTS, np.median(f, axis=0), color=ORANGE, label=f"model, all wires loaded ({len(f)} wire types)")
        ax.set_xlabel("Number of loaded wires in the bundle")
        ax.set_xlim(0, 38)
        ax.set_ylim(0.2, 1.05)
    ax = axs[0]
    ax.plot(list(IEC_60364), list(IEC_60364.values()), "o", color=BLUE, ms=6, label="IEC 60364-5-52 (bunched cables)")
    f3 = np.interp(3, COUNTS, np.median(f, axis=0))
    for i, (a, b, v) in enumerate(NEC):
        ax.plot([a - 0.4, b + 0.4], [v * f3] * 2, color=VIOLET, lw=2.5, solid_capstyle="butt",
                label="NEC 310.15(C)(1) x model factor for 3 wires" if i == 0 else None)
    ax.set_ylabel("Current per wire / current of a single wire")
    ax.set_title("Installation standards", loc="left")
    ax.legend(fontsize=8.5)
    ax = axs[1]
    for i, (a, b, v) in enumerate(HANDBOOK):
        ax.plot([a - 0.4, b + 0.4], [v] * 2, color=RED, lw=2.5, solid_capstyle="butt",
                label="hook-up wire tables of distributors" if i == 0 else None)
    x = np.linspace(1, 38, 100)
    ax.plot(x, x ** (-1 / 3), color=INK2, lw=1, ls="--", label="rule of thumb: N$^{-1/3}$")
    ax.set_title("Hook-up wire tables", loc="left")
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


@without_range_warnings
def fig_fields(path):
    a = WireBundle(cables_from_parts([("3051", 19)], AMBIENT))
    sa = a.ampacity(105.0, ambient=AMBIENT)
    b = WireBundle(cables_from_parts([("3057", 3), ("3051", 16)], AMBIENT))
    I = np.array([15.0] * 3 + [2.0] * 16)
    sb = b.steady_state(I, AMBIENT)
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.8))
    for ax, m, s, t in ((axs[0], a, sa, f"19 x 22 AWG PVC, {sa.currents[0]:.2f} A each"),
                        (axs[1], b, sb, "3 x 16 AWG at 15 A in the centre, 16 x 22 AWG at 2 A")):
        im = plot_bundle(m, s, ax, vmin=min(sa.T.min(), sb.T.min()) - 5, vmax=max(sa.T.max(), sb.T.max()), fontsize=9)
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm]")
        ax.set_title(t, loc="left")
        lim = 1.05e3 * max(np.max(np.abs(q.P) + q.r[:, None]) for q in (a, b))
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
    cb = fig.colorbar(im, ax=axs, shrink=0.85, pad=0.02)
    cb.set_label("Temperature [°C]")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return dict(equal=dict(I=float(sa.currents[0]), T=sa.T_conductor.tolist(), envelope=sa.T_envelope),
                mixed=dict(T_power=sb.T_conductor[:3].tolist(), T_signal=sb.T_conductor[3:].tolist(), envelope=sb.T_envelope))


def fig_loading(load, heat, path):
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.2))
    ax = axs[0]
    for where, col, lab in (("outside", BLUE, "loaded wires on the outside"), ("spread", AQUA, "spread over the bundle"),
                            ("centre", ORANGE, "loaded wires in the centre")):
        k = sorted(load[where])
        ax.plot(k, [load[where][i] for i in k], "o-", color=col, ms=5, label=lab)
    ax.set_xlabel("Number of loaded wires (of 37)")
    ax.set_ylabel("Current per loaded wire / current of a single wire")
    ax.set_ylim(0.2, 1.25)
    ax.set_title("37 x 22 AWG PVC, partly loaded", loc="left")
    ax.legend(fontsize=9)
    ax = axs[1]
    for n, col in zip(heat, (GREY, BLUE, ORANGE)):
        I, t, T = heat[n]
        ax.plot(np.array(t)[1:], np.array(T)[1:], color=col, label=f"{n} wire{'s' if n > 1 else ''}, {I:.2f} A each")
    ax.set_xscale("log")
    ax.set_xlim(1, 3600)
    ax.set_xlabel("Time after switching on [s]")
    ax.set_ylabel("Hottest conductor [°C]")
    ax.set_title("Heating to 105 °C at the permissible current, 22 AWG PVC", loc="left")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def _stats(e):
    e = np.asarray(e)
    return dict(n=len(e), bias=float(e.mean()), rms=float(np.sqrt(np.mean(e**2))), max=float(np.abs(e).max()), low=float(e.min()))


def _time_to(t, T, frac):
    T = np.asarray(T)
    return float(np.interp(T[0] + frac * (T[-1] - T[0]), T, t))


# --- study ----------------------------------------------------------------------------------------------------
@without_range_warnings
def run_bundle_study(out="results/bundles", workers=None):
    os.makedirs(os.path.join(out, "figures"), exist_ok=True)
    _style()
    D = nasa_tests()
    B, S1 = D["bundle_of_32"], D["single_wire"]
    cal = [r[1] == "20 XL-ETFE" and r[2] for r in B]
    d70, d150 = get_cable("cable70").outer_diameter, get_cable("cable150").outer_diameter
    touch = {"cable70": np.array([[0, 0], [d70, 0]]), "cable150": np.array([[0, 0], [d150, 0]])}
    P37 = WireBundle.of(find_part("3051").to_cable(AMBIENT), 37).P
    ks = (1, 4, 7, 13, 19, 25, 31, 37)
    with ProcessPoolExecutor(workers or min(4, os.cpu_count() or 1)) as ex:
        J = dict(
            heat=[ex.submit(_heating, ("3051", n, 105.0)) for n in (1, 7, 19)],
            grid=[ex.submit(_grid, a) for a in ((19, "equal"), (7, "equal", (80, 120)), (7, "centre", (80, 120)), (3, "equal", (80, 160)))],
            bundle=[ex.submit(_nasa_run, (r, 32, {})) for r in B],
            single=[ex.submit(_nasa_run, (r, 1, {})) for r in S1],
            single_cc=[ex.submit(_nasa_run, (r, 1, dict(convection_model="churchill_chu"))) for r in S1],
            parts={(p, n): ex.submit(_ampacity, ("part", p, n, None, AMBIENT, {})) for p in PARTS for n in COUNTS},
            sae={n: ex.submit(_ampacity, ("nasa", "22 XL-ETFE", n, 200.0, 20.0, {})) for n in SAE},
            iec={(c, k): ex.submit(_ampacity, ("cable", c, n, 90.0, 30.0, {"positions": touch[c]} if n == 2 else {}))
                 for c in ("cable70", "cable150") for k, n in (("single", 1), ("two touching", 2), ("trefoil", 3))},
            load={(w, k): ex.submit(_ampacity, ("part", "3051", 37, None, AMBIENT, {"pattern": loading_pattern(P37, k, w)}))
                  for w in ("centre", "spread", "outside") for k in ks},
            loose={(g, n): ex.submit(_ampacity, ("part", "3051", n, None, AMBIENT, {"pitch": 1 + g}))
                   for g in (0.0, 0.05, 0.1, 0.2) for n in (7, 19, 37)},
            contact={(c, n): ex.submit(_ampacity, ("part", "3051", n, None, AMBIENT, {"contact_ratio": c}))
                     for c in (0.0, CONTACT_RATIO, 0.02, 0.1) for n in (7, 19, 37)},
        )
        R = {k: ({a: f.result() for a, f in v.items()} if isinstance(v, dict) else [f.result() for f in v]) for k, v in J.items()}

    rows = []
    for kind, src, T in (("single", S1, R["single"]), ("bundle", B, R["bundle"])):
        for i, (r, x) in enumerate(zip(src, T)):
            rows.append(dict(kind=kind, run=r[0], wire=r[1], vacuum=r[2], shroud_C=r[3], current_A=r[4], measured_C=r[5],
                             model_C=round(x, 2), error_K=round(x - r[5], 2), nasa_model_C=r[6],
                             calibration=kind == "bundle" and cal[i]))
    with open(os.path.join(out, "nasa_validation.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    table = {p: {n: R["parts"][p, n] for n in COUNTS} for p in PARTS}
    with open(os.path.join(out, "bundle_ampacity.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["part", "awg", "insulation", "T_max_C"] + [f"I_{n}_A" for n in COUNTS])
        for p in PARTS:
            q = find_part(p)
            w.writerow([p, q.awg, q.insulation_label, q.temp_max_C] + [round(table[p][n], 3) for n in COUNTS])
    sel = lambda kind, vac, c=False: [r for r in rows if r["kind"] == kind and r["vacuum"] == vac and r["calibration"] == c]
    err = lambda q: _stats([r["error_K"] for r in q])
    nasa = lambda q: _stats([r["nasa_model_C"] - r["measured_C"] for r in q])
    rise = lambda q: float(np.mean([(r["model_C"] - r["shroud_C"]) / (r["measured_C"] - r["shroud_C"]) - 1 for r in q]) * 100)
    air1 = [i for i, r in enumerate(S1) if not r[2]]
    s = dict(
        validation={k: dict(model=err(q), nasa_model=nasa(q), rise_error_percent=rise(q)) for k, q in (
            ("single_air", sel("single", False)), ("single_vacuum", sel("single", True)),
            ("bundle_calibration", sel("bundle", True, True)), ("bundle_vacuum", sel("bundle", True)), ("bundle_air", sel("bundle", False)))},
        single_air_churchill_chu=_stats([R["single_cc"][i] - S1[i][5] for i in air1]),
        grid_check=dict(zip(("19 equal", "7 equal", "7 centre", "3 equal"), R["grid"])),
        sae={n: dict(model=R["sae"][n], sae=SAE[n][0], nasa=SAE[n][1]) for n in SAE},
        contact={f"{c:g}": {n: R["contact"][c, n] for n in (7, 19, 37)} for c in (0.0, CONTACT_RATIO, 0.02, 0.1)},
        loose={f"{g:g}": {n: R["loose"][g, n] for n in (7, 19, 37)} for g in (0.0, 0.05, 0.1, 0.2)},
        time_90_percent={n: _time_to(h[1], h[2], 0.9) for n, h in zip((1, 7, 19), R["heat"])},
        time_63_percent={n: _time_to(h[1], h[2], 0.632) for n, h in zip((1, 7, 19), R["heat"])},
    )
    s["iec60287"] = {}
    for c in ("cable70", "cable150"):
        q = get_cable(c)
        kB, kC = float(q.insulation_material.k(75.0)), float(q.jacket_material.k(75.0))
        for k, z in (("single", (0.21, 3.94, 0.60)), ("two touching", (0.29, 2.35, 0.50)), ("trefoil", (0.96, 1.25, 0.20))):
            s["iec60287"][f"{c} {k}"] = dict(model=R["iec"][c, k], iec=float(iec60287_free_air(q, 90.0, 30.0, kB, kC, *z)["I"]))
    I1 = table["3051"][1]
    load = {w: {k: R["load"][w, k] / I1 for k in ks} for w in ("centre", "spread", "outside")}
    s["partial_load_factor"] = load
    f = np.array([[r[n] / r[1] for n in COUNTS] for r in table.values()])
    s["derating"] = {n: dict(min=float(a.min()), median=float(np.median(a)), max=float(a.max())) for n, a in zip(COUNTS, f.T)}
    fd = os.path.join(out, "figures")
    fig_validation(rows, f"{fd}/fig27_nasa_validation.png")
    fig_derating(table, f"{fd}/fig28_bundle_derating.png")
    s["examples"] = fig_fields(f"{fd}/fig29_bundle_temperature_field.png")
    fig_loading(load, dict(zip((1, 7, 19), R["heat"])), f"{fd}/fig30_partial_load_and_heating.png")
    with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(s, fh, indent=1, default=float)
    write_report(s, table, os.path.join(out, "RESULTS_BUNDLES.md"))
    return s, table


def write_report(s, table, path):
    v, L = s["validation"], []
    a = L.append
    a("# Bundled wires: results\n\nGenerated by `python -m cable_thermal bundle-study`. Model and assumptions: "
      "[docs/BUNDLES.md](../../docs/BUNDLES.md).\n")
    a("## 1. Validation with measurements\n\nNASA/TM-2018-220114 ([NTRS](https://ntrs.nasa.gov/citations/20180007922)): "
      "20, 22 and 26 AWG wires, alone and in bundles of 32 with the same current in every wire, in a black chamber at "
      "-50 to +80 °C, in air and in vacuum. The width of the contact strip was fitted to 5 runs; everything else is prediction.\n")
    a("| Data set | runs | mean error | rms error | largest | most too cold | NASA's own model (rms) |\n|---|---|---|---|---|---|---|")
    for k, lab in (("bundle_calibration", "32 wires, vacuum, 20 AWG XL-ETFE (fitted)"), ("bundle_air", "**32 wires, air (predicted)**"),
                   ("bundle_vacuum", "32 wires, vacuum, other wires (predicted)"), ("single_air", "single wire, air (predicted)"),
                   ("single_vacuum", "single wire, vacuum (predicted)")):
        m = v[k]["model"]
        a(f"| {lab} | {m['n']} | {m['bias']:+.1f} K | {m['rms']:.1f} K | {m['max']:.1f} K | {m['low']:+.1f} K | {v[k]['nasa_model']['rms']:.1f} K |")
    a("\nThe column 'most too cold' is the one that matters for safety: keep a margin of about 10 K to the insulation limit.")
    a("\nNASA's model has several parameters fitted to these tests, including tests in air. "
      f"In vacuum this model is too hot, for single wires as well ({v['single_vacuum']['rise_error_percent']:+.0f} % of the temperature "
      "rise). NASA saw the same and explained it with insulation that lets part of the heat radiation through; this is not modelled here "
      "(result on the safe side).\n\n![](figures/fig27_nasa_validation.png)\n")
    c = s["single_air_churchill_chu"]
    a(f"**Convection of thin wires.** The Morgan (1975) correlation gives {v['single_air']['model']['rms']:.1f} K rms for the single wires "
      f"in air; Churchill & Chu, used in the wire-database study, gives {c['rms']:.1f} K (mean {c['bias']:+.1f} K, too hot). "
      "Bundles therefore use Morgan. The single-wire study has not been changed.\n")
    a("## 2. Check against an independent field solution\n\nFull 2-D conduction on a fine grid (copper, insulation and air voids resolved, "
      "`reference2d.py`), constant properties, no radiation.\n\n| Bundle | hottest conductor, grid | model | difference | "
      "spread between conductors, grid | model |\n|---|---|---|---|---|---|")
    for k, (g, m) in s["grid_check"].items():
        n, h = k.split()
        a(f"| {n} wires, {'heat in all wires' if h == 'equal' else 'heat in the centre wire'} | {g[0]:.2f} K | {m[0]:.2f} K | "
          f"{100 * (m[0] / g[0] - 1):+.1f} % | {g[1]:.2f} K | {m[1]:.2f} K |")
    a("\n## 3. Comparison with standards\n\n**IEC 60287, cables in free air** (90 °C conductor, 30 °C air; current per cable):\n\n"
      "| Cable, arrangement | IEC 60287 | model | factor IEC | factor model |\n|---|---|---|---|---|")
    for k, q in s["iec60287"].items():
        b = s["iec60287"][k.split()[0] + " single"]
        a(f"| {k.replace('cable70', '70 mm²,').replace('cable150', '150 mm²,')} | {q['iec']:.0f} A | {q['model']:.0f} A | "
          f"{q['iec'] / b['iec']:.2f} | {q['model'] / b['model']:.2f} |")
    a("\n**Aerospace, SAE AS50881F** (22 AWG XL-ETFE, 200 °C, 20 °C air; values quoted by "
      "[Rickman & Iannello 2017](https://ntrs.nasa.gov/citations/20170006077)):\n\n| Wires | SAE AS50881F | model | NASA model |\n|---|---|---|---|")
    for n, q in s["sae"].items():
        a(f"| {n} | {q['sae']:.2f} A | {q['model']:.2f} A | {q['nasa']:.2f} A |")
    a(f"\nThe model allows {(s['sae'][37]['model'] / s['sae'][37]['sae'] - 1) * 100:.0f} % more current than the standard for 37 wires. "
      "Where AS50881 applies, use the standard.")
    a("\n**Grouping factors** (current per wire / current of one wire, all wires loaded to their rated temperature, 30 °C air):\n\n"
      "| Wires | model (range over 8 wire types) | IEC 60364-5-52, bunched | NEC 310.15(C)(1) x model factor for 3 | distributor tables |\n|---|---|---|---|---|")
    f3 = s["derating"][3]["median"]
    band = lambda t, n: next((x for p, q, x in t if p <= n <= q), None)
    for n in COUNTS[1:]:
        d = s["derating"][n]
        nec = band(NEC, n)
        a(f"| {n} | **{d['median']:.2f}** ({d['min']:.2f}-{d['max']:.2f}) | {IEC_60364.get(n, '')} | {f'{nec * f3:.2f}' if nec else ''} | {band(HANDBOOK, n) or ''} |")
    a("\nThe factor hardly depends on the wire. N^(-1/3) is a good rule of thumb. The tables of hook-up wire distributors are too high "
      "if all wires carry full current at the same time; they presumably assume that only part of the wires is loaded.\n\n"
      "![](figures/fig28_bundle_derating.png)\n")
    a("## 4. Permissible current per wire [A]\n\nAll wires loaded, hottest conductor at the rated temperature of the wire, 30 °C still air, "
      "free-hanging horizontal bundle. More columns: `bundle_ampacity.csv`.\n")
    cols = (1, 2, 3, 7, 12, 19, 37)
    a("| Part | AWG | Insulation | T max | " + " | ".join(f"{n}" for n in cols) + " |\n|" + "---|" * (4 + len(cols)))
    for p, r in table.items():
        q = find_part(p)
        a(f"| {p} | {q.awg} | {q.insulation_label} | {q.temp_max_C} °C | " + " | ".join(f"{r[n]:.2f}" for n in cols) + " |")
    e = s["examples"]
    a(f"\n## 5. Temperature inside a bundle\n\n19 x 22 AWG PVC at {e['equal']['I']:.2f} A each: hottest conductor {max(e['equal']['T']):.0f} °C, "
      f"coolest {min(e['equal']['T']):.0f} °C, envelope {e['equal']['envelope']:.0f} °C. Most of the temperature drop is between the bundle and "
      "the air, not inside the bundle.\n\n"
      f"Mixed bundle (3 x 16 AWG at 15 A in the centre, 16 x 22 AWG at 2 A): power wires {max(e['mixed']['T_power']):.0f} °C; the signal wires, "
      f"which would stay close to 30 °C alone, reach {min(e['mixed']['T_signal']):.0f} to {max(e['mixed']['T_signal']):.0f} °C.\n\n"
      "![](figures/fig29_bundle_temperature_field.png)\n")
    p = s["partial_load_factor"]
    a("## 6. Partly loaded bundles and heating time\n\nCurrent per loaded wire / current of a single wire, 37 x 22 AWG PVC:\n\n"
      "| Loaded wires | centre | spread | outside |\n|---|---|---|---|")
    for k in p["centre"]:
        a(f"| {k} | {p['centre'][k]:.2f} | {p['spread'][k]:.2f} | {p['outside'][k]:.2f} |")
    a("\nA single loaded wire in a bundle can carry more than alone, because the unloaded wires around it act as a cooling fin.")
    t9, t6 = s["time_90_percent"], s["time_63_percent"]
    a("\nHeating at the permissible current of each bundle, 22 AWG PVC: time to 63 % / 90 % of the final temperature rise: "
      + "; ".join(f"{n} wire{'s' if n > 1 else ''} {t6[n]:.0f} / {t9[n]:.0f} s" for n in t9)
      + " (time-step error: 1 to 2 % too long).\n\n![](figures/fig30_partial_load_and_heating.png)\n")
    a("## 7. Sensitivity to the contact between the wires\n\nPermissible current per wire [A], 22 AWG PVC, in air:\n\n"
      "| contact half-width / radius | 7 wires | 19 wires | 37 wires |\n|---|---|---|---|")
    for c, q in s["contact"].items():
        a(f"| {c}{' (calibrated)' if float(c) == CONTACT_RATIO else ''} | " + " | ".join(f"{q[n]:.2f}" for n in (7, 19, 37)) + " |")
    a("\nIn air the contact does not matter, because the heat crosses the thin air wedges next to it. (In vacuum it does.)\n")
    a("**Loose bundles.** Real bundles are not perfectly packed. Same calculation with an air gap between all wires:\n\n"
      "| gap / wire diameter | 7 wires | 19 wires | 37 wires |\n|---|---|---|---|")
    for g, q in s["loose"].items():
        a(f"| {float(g) * 100:.0f} % | " + " | ".join(f"{q[n]:.2f}" for n in (7, 19, 37)) + " |")
    k = [s["loose"][g][n] / s["loose"]["0"][n] - 1 for g in s["loose"] for n in (7, 19, 37)]
    a(f"\nThe effect is small ({min(k) * 100:+.0f} to {max(k) * 100:+.0f} %): the gaps insulate, but the bundle also becomes larger and "
      "cools better.\n")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))
