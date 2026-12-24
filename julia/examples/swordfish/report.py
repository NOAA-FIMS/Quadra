#!/usr/bin/env python3
"""Render only fresh outputs from assessment.jl; no reference/saved-fit fallback.

Dependencies: matplotlib, reportlab. Python >=3.11. Exports standalone SVG/PNG
charts, a self-contained HTML report and a print PDF with the same narrative.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
import os
from pathlib import Path
import tempfile
import tomllib

# Renderer caches are process-local settings, never writes into the user's home.
_cache = Path(tempfile.gettempdir()) / "quadra-swordfish-report-cache"
os.environ.setdefault("MPLCONFIGDIR", str(_cache / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(_cache / "xdg"))
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
Path(os.environ["XDG_CACHE_HOME"]).mkdir(parents=True, exist_ok=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
import numpy as np
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Image,
                               PageBreak, Table, TableStyle)

NAVY, TEAL, GOLD, CORAL = "#102F43", "#087F83", "#D69A35", "#C85C50"
INK, MUTED, PAPER, GRID = "#1D3645", "#586F7B", "#F6F8F7", "#DEE7E9"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": GRID,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
    "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.alpha": .65,
    "grid.linewidth": .6, "axes.axisbelow": True, "savefig.facecolor": "white",
    "svg.fonttype": "path", "pdf.fonttype": 42})


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def col(records, key):
    values = np.array([float(row[key]) for row in records])
    if not np.all(np.isfinite(values)):
        raise ValueError(f"Nonfinite values in {key}")
    return values


def save(fig, directory, name):
    fig.savefig(directory / f"{name}.svg", bbox_inches="tight")
    fig.savefig(directory / f"{name}.png", dpi=230, bbox_inches="tight")
    plt.close(fig)
    return name


def labeled_matrix(path):
    records = rows(path)
    if not records:
        raise ValueError(f"Empty matrix: {path.name}")
    columns = list(records[0])[1:]
    matrix = np.array([[float(row[c]) for c in columns] for row in records])
    if not np.all(np.isfinite(matrix)):
        raise ValueError(f"Nonfinite matrix: {path.name}")
    return [r["quantity"] for r in records], columns, matrix


def load_uncertainty(bundle, run, metadata, annual, indices, lengths, refs):
    if not run.get("uncertainty_calculated", False):
        return None
    if not run["converged"] or run["mode"] != "fit":
        raise ValueError("Confidence bands require a converged fit")
    summary = json.loads((bundle / "historical_uncertainty_summary.json").read_text())
    reference_summary = json.loads((bundle / "reference_uncertainty_summary.json").read_text())
    for s in (summary, reference_summary):
        if (not s["passed"] or s["regularization_used"] or s["saved_covariance_used"]
                or s["process_uncertainty_included"] or s["confidence_level"] != .95
                or s["coordinates"] != run["nparameters"]):
            raise ValueError("Unvalidated or incompatible uncertainty calculation")
    if (not summary["pointwise"] or not summary["ratio_denominator_uncertainty_included"]
            or summary["maximum_historical_SE_step_change"] > 1e-3
            or reference_summary["minimum_eigenvalue"] <= 0
            or reference_summary["maximum_parameter_SE_step_change"] > 1e-3
            or reference_summary["maximum_reference_SE_step_change"] > 1e-3):
        raise ValueError("Uncertainty numerical validation failed")
    intervals = rows(bundle / "historical_uncertainty.csv")
    reference_intervals = rows(bundle / "management_reference_point_uncertainty.csv")
    lookup = {(r["kind"],r["key"],r["quantity"]):r for r in intervals}
    if len(lookup) != len(intervals) or len(intervals) != summary["quantities"]:
        raise ValueError("Duplicate or missing uncertainty quantities")
    ref_lookup = {(r["benchmark"],r["quantity"]):r for r in reference_intervals}
    names = [r["name"] for r in metadata["coordinates"]]
    rnames,cnames,cov = labeled_matrix(bundle / "reference_coordinate_covariance.csv")
    labels,jnames,jac = labeled_matrix(bundle / "historical_jacobian_fine.csv")
    expected_labels = [f"{r['kind']}/{r['key']}/{r['quantity']}" for r in intervals]
    if rnames != names or cnames != names or jnames != names or labels != expected_labels:
        raise ValueError("Covariance/Jacobian coordinate order mismatch")
    if not np.allclose(cov,cov.T,atol=1e-10,rtol=1e-10) or np.linalg.eigvalsh(cov).min() <= 0:
        raise ValueError("Parameter covariance is not positive definite")
    # Independently reconstruct marginal variances using every off-diagonal.
    variance = np.einsum("ij,jk,ik->i",jac,cov,jac)
    se = col(intervals,"standard_error")
    if np.any(variance < 0) or not np.allclose(se**2,variance,atol=1e-16,rtol=1e-7):
        raise ValueError("Historical SEs disagree with full J V J-transpose")
    for r in intervals:
        value,standard_error = float(r["estimate"]),float(r["standard_error"])
        lower,upper = float(r["lower95"]),float(r["upper95"])
        if not np.all(np.isfinite([value,standard_error,lower,upper])) or standard_error<0 or not lower<=value<=upper:
            raise ValueError("Invalid confidence bounds")
        if r["interval_method"] == "log_Wald_95":
            if value<=0 or lower<=0: raise ValueError("Invalid positive interval")
            expected = value*np.exp(np.array([-1.,1.])*1.95996398454005*standard_error/value)
        elif r["interval_method"] == "identity_Wald_95":
            expected = value+np.array([-1.,1.])*1.95996398454005*standard_error
        else: raise ValueError("Unknown interval method")
        if not np.allclose([lower,upper],expected,atol=1e-12,rtol=1e-9):
            raise ValueError("Confidence endpoints disagree with interval method")
    def matches(r,value):
        if not np.isclose(float(r["estimate"]),float(value),atol=1e-7,rtol=1e-8):
            raise ValueError("Uncertainty centers do not match this assessment")
    annual_columns = ["biomass_january","age1plus_biomass_january","spawning_biomass",
        "recruitment_thousands","annual_F_SS3_units4_ages1_10","dead_catch_tonnes"]
    for row in annual:
        for quantity in annual_columns: matches(lookup[("annual",row["year"],quantity)],row[quantity])
        for ratio,num,benchmark,den in [("SSB_over_SSB_MSY","spawning_biomass","MSY","SSB_tonnes"),
                ("F_over_F_MSY","annual_F_SS3_units4_ages1_10","MSY","annual_F_SS3_units4_ages1_10"),
                ("SSB_over_SSB0","spawning_biomass","unfished","SSB_tonnes")]:
            matches(lookup[("ratio",row["year"],ratio)],float(row[num])/float(refs[benchmark][den]))
    for kind,records,quantity in [("index",indices,"expected"),("length",lengths,"expected_mean")]:
        for i,row in enumerate(records): matches(lookup[(kind,str(i),quantity)],row[quantity])
    for r in metadata["recruitment_deviations"]:
        matches(lookup[("recruitment_deviation",str(r["year"]),"log_deviation")],r["value"])
    for (benchmark,quantity),r in ref_lookup.items():
        if quantity in refs[benchmark]: matches(r,refs[benchmark][quantity])
    # Reconstruct ratio derivatives independently: this detects silently treating
    # a fitted MSY denominator as a fixed reference line.
    rl,rc,rjac = labeled_matrix(bundle / "reference_jacobian_fine.csv")
    if rc != names: raise ValueError("Reference Jacobian coordinate mismatch")
    jlookup = {label:jac[i] for i,label in enumerate(labels)}
    for row in annual:
        for ratio,num,benchmark,den in [("SSB_over_SSB_MSY","spawning_biomass","MSY","SSB_tonnes"),
                ("F_over_F_MSY","annual_F_SS3_units4_ages1_10","MSY","annual_F_SS3_units4_ages1_10"),
                ("SSB_over_SSB0","spawning_biomass","unfished","SSB_tonnes")]:
            a,b=float(row[num]),float(refs[benchmark][den])
            expected=jlookup[f"annual/{row['year']}/{num}"]/b-a*rjac[rl.index(f"{benchmark}/{den}")]/b**2
            if not np.allclose(expected,jlookup[f"ratio/{row['year']}/{ratio}"],atol=1e-10,rtol=1e-7):
                raise ValueError("Ratio Jacobian omits or misorders denominator uncertainty")
    tr,tc,terminal_cov = labeled_matrix(bundle / "terminal_log_ratio_covariance.csv")
    terminal_labels=["log_SSB_over_SSB_MSY","log_F_over_F_MSY"]
    if tr != terminal_labels or tc != terminal_labels or np.linalg.eigvalsh(terminal_cov).min()<=0:
        raise ValueError("Invalid terminal joint log-ratio covariance")
    last=annual[-1]["year"]
    tj=np.stack([jlookup[f"ratio/{last}/{q}"]/float(lookup[("ratio",last,q)]["estimate"])
                 for q in ["SSB_over_SSB_MSY","F_over_F_MSY"]])
    if not np.allclose(terminal_cov,tj@cov@tj.T,atol=1e-12,rtol=1e-7):
        raise ValueError("Terminal joint covariance mismatch")
    return {"lookup":lookup,"reference":ref_lookup,"summary":summary,
            "reference_summary":reference_summary,"terminal_covariance":terminal_cov}


def bounds(uncertainty,kind,keys,quantity):
    records=[uncertainty["lookup"][(kind,str(k),quantity)] for k in keys]
    return col(records,"lower95"),col(records,"upper95")


def charts(bundle, annual, refs, metadata, indices, lengths, components, fleet_names, uncertainty=None):
    assets = bundle / "charts"
    assets.mkdir(exist_ok=True)
    years = col(annual, "year")
    ssb = col(annual, "spawning_biomass")
    mortality = col(annual, "annual_F_SS3_units4_ages1_10")
    catch = col(annual, "dead_catch_tonnes")
    b0, bmsy = float(refs["unfished"]["SSB_tonnes"]), float(refs["MSY"]["SSB_tonnes"])
    fmsy = float(refs["MSY"]["annual_F_SS3_units4_ages1_10"])

    fig, ax = plt.subplots(figsize=(10, 3.55), layout="constrained")
    if uncertainty:
        lower,upper=bounds(uncertainty,"annual",[int(y) for y in years],"spawning_biomass")
        ax.fill_between(years,lower/1000,upper/1000,color=TEAL,alpha=.20,label="Pointwise 95% parameter CI")
    else:
        ax.fill_between(years, ssb / 1000, color=TEAL, alpha=.10)
    ax.plot(years, ssb / 1000, color=TEAL, lw=2.6)
    ax.axhline(bmsy / 1000, color=CORAL, ls=(0, (4, 4)), lw=1.3,
               label="MSY reference (terminal biology / fishing pattern)")
    ax.scatter(years[-1], ssb[-1] / 1000, s=55, color=NAVY, zorder=5)
    ax.annotate(f"{int(years[-1])}  |  {ssb[-1]/1000:,.1f} kt", (years[-1], ssb[-1]/1000),
                xytext=(-10, 15), textcoords="offset points", ha="right", weight="bold")
    ax.set(xlabel="Year", ylabel="Spawning biomass (thousand tonnes)",
           xlim=(years[0], years[-1]+1), ylim=(0, max((upper.max() if uncertainty else ssb.max())/1000*1.22, bmsy/1000*1.3)))
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    save(fig, assets, "overview")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), layout="constrained")
    ax = axes[0]
    x, y = ssb / bmsy, mortality / fmsy
    xmax, ymax = max(2.2, x.max()*1.18), max(1.6, y.max()*1.2)
    if uncertainty:
        eig,vec=np.linalg.eigh(uncertainty["terminal_covariance"])
        angle=np.linspace(0,2*np.pi,240)
        ellipse=np.exp(np.log([x[-1],y[-1]])[:,None]+vec@np.diag(np.sqrt(5.991464547107979*eig))@np.stack([np.cos(angle),np.sin(angle)]))
        xmax=max(xmax,ellipse[0].max()*1.08);ymax=max(ymax,ellipse[1].max()*1.08)
    for left, bottom, width, height, shade in [
        (0, 0, 1, 1, "#FAEDCE"), (1, 0, xmax-1, 1, "#E1F1ED"),
        (0, 1, 1, ymax-1, "#F4DEDA"), (1, 1, xmax-1, ymax-1, "#E7EDF2")]:
        ax.add_patch(Rectangle((left, bottom), width, height, color=shade, zorder=0))
    ax.plot(x, y, color=MUTED, alpha=.55, lw=1)
    if uncertainty:
        ax.fill(ellipse[0],ellipse[1],facecolor=NAVY,alpha=.08,zorder=2)
        ax.plot(ellipse[0],ellipse[1],color=NAVY,lw=1.1,label="Terminal 95% joint region")
        ax.legend(loc="upper right",frameon=False,fontsize=6)
    points = ax.scatter(x, y, c=years, cmap="viridis", s=26, edgecolor="white", lw=.35, zorder=3)
    ax.scatter(x[-1], y[-1], s=120, facecolor=NAVY, edgecolor="white", lw=1.5, zorder=4)
    ax.annotate(str(int(years[-1])), (x[-1], y[-1]), xytext=(8, 9), textcoords="offset points", weight="bold")
    ax.axhline(1, color=MUTED, lw=.7); ax.axvline(1, color=MUTED, lw=.7)
    ax.set(xlim=(0, xmax), ylim=(0, ymax), xlabel="SSB / SSB at MSY", ylabel="Annual F / F at MSY",
           title="Historical status trajectory")
    fig.colorbar(points, ax=ax, label="Year", shrink=.65, pad=.02)
    ax = axes[1]
    if uncertainty:
        for q,c in [("SSB_over_SSB_MSY",TEAL),("F_over_F_MSY",CORAL)]:
            lower,upper=bounds(uncertainty,"ratio",[int(y) for y in years],q)
            ax.fill_between(years,lower,upper,color=c,alpha=.17)
    ax.plot(years, x, color=TEAL, lw=2, label="SSB / SSB at MSY")
    ax.plot(years, y, color=CORAL, lw=2, label="F / F at MSY")
    ax.axhline(1, color=MUTED, ls="--", lw=.9)
    ax.set(title="Distance from reference levels", xlabel="Year", ylabel="Ratio", ylim=(0, None))
    ax.legend(frameon=False, fontsize=8)
    save(fig, assets, "status")

    fig, axes = plt.subplots(3, 1, figsize=(10, 6.3), sharex=True, layout="constrained")
    axes[0].bar(years, catch/1000, color=TEAL, width=.8, alpha=.85)
    if uncertainty:
        lower,upper=bounds(uncertainty,"annual",[int(y) for y in years],"dead_catch_tonnes")
        axes[0].errorbar(years,catch/1000,yerr=np.stack([catch-lower,upper-catch])/1000,fmt="none",ecolor=NAVY,lw=.6)
    axes[0].set(ylabel="Dead catch (kt)", title="Removals, fishing pressure and replenishment")
    axes[1].plot(years, mortality, color=CORAL, lw=2)
    if uncertainty:
        lower,upper=bounds(uncertainty,"annual",[int(y) for y in years],"annual_F_SS3_units4_ages1_10")
        axes[1].fill_between(years,lower,upper,color=CORAL,alpha=.18)
    axes[1].axhline(fmsy, color=MUTED, ls="--", lw=.9, label="Terminal-pattern F at MSY")
    axes[1].set(ylabel="Annual F (SS3 units 4)"); axes[1].legend(frameon=False, fontsize=8)
    axes[2].bar(years, col(annual, "recruitment_thousands")/1000, color=GOLD, width=.8)
    if uncertainty:
        lower,upper=bounds(uncertainty,"annual",[int(y) for y in years],"recruitment_thousands")
        mean=col(annual,"recruitment_thousands")
        axes[2].errorbar(years,mean/1000,yerr=np.stack([mean-lower,upper-mean])/1000,fmt="none",ecolor=NAVY,lw=.6,capsize=1.5)
    axes[2].set(ylabel="Recruitment (million fish)", xlabel="Year")
    save(fig, assets, "population")

    deviations = metadata["recruitment_deviations"]
    dy, dv = col(deviations, "year"), col(deviations, "value")
    fig, ax = plt.subplots(figsize=(10, 2.55), layout="constrained")
    ax.bar(dy, dv, color=np.where(dv >= 0, TEAL, CORAL), width=.8)
    if uncertainty:
        lower,upper=bounds(uncertainty,"recruitment_deviation",[int(y) for y in dy],"log_deviation")
        ax.errorbar(dy,dv,yerr=np.stack([dv-lower,upper-dv]),fmt="none",ecolor=NAVY,lw=.6,capsize=1)
    ax.axhline(0, color=MUTED, lw=.8)
    ax.set(xlabel="Recruitment year (includes early age-structure effects)",
           ylabel="Log deviation", title="Estimated recruitment deviations")
    save(fig, assets, "recruitment")

    fleets = sorted({int(row["fleet"]) for row in indices})
    if not fleets:
        raise ValueError("No index fits available")
    fig, axes = plt.subplots(math.ceil(len(fleets)/2), 2, figsize=(10, 7.1), layout="constrained", squeeze=False)
    for ax, fleet in zip(axes.flat, fleets):
        subset = sorted([r for r in indices if int(r["fleet"]) == fleet], key=lambda r: (float(r["year"]),float(r["season"])))
        t = col(subset, "year") + (col(subset, "season")-.5)/4
        scale = np.exp(np.mean(np.log(col(subset, "expected"))))
        if uncertainty:
            keys=[i for i,r in enumerate(indices) if int(r["fleet"])==fleet]
            keys=sorted(keys,key=lambda i:(float(indices[i]["year"]),float(indices[i]["season"])))
            lower,upper=bounds(uncertainty,"index",keys,"expected")
            ax.fill_between(t,lower/scale,upper/scale,color=TEAL,alpha=.17)
        ax.plot(t, col(subset, "expected")/scale, color=TEAL, lw=1.6, label="Expected")
        ax.scatter(t, col(subset, "observed")/scale, s=12, facecolor="white", edgecolor=NAVY, lw=.65,
                   zorder=3, label="Observed")
        name = fleet_names.get(fleet, str(fleet)).replace("_Area1", "").replace("_", " ")
        ax.set(title=f"{name}  |  n={len(subset)}", yscale="log", ylabel="Relative index")
        ax.title.set_fontsize(8)
        ax.tick_params(labelsize=8)
    for ax in axes[-1]: ax.set_xlabel("Year")
    for ax in list(axes.flat)[len(fleets):]: ax.set_visible(False)
    axes.flat[0].legend(frameon=False, fontsize=7, ncol=2)
    save(fig, assets, "indices")

    fig, axes = plt.subplots(2, 1, figsize=(10, 5.6), layout="constrained", height_ratios=[2, 1])
    # Aggregate multiple seasons by their arithmetic mean standardized log residual.
    grouped = {}
    for row in indices:
        se = float(row["se"])
        if se <= 0: raise ValueError("Nonpositive index log-SE")
        key = (int(row["fleet"]), int(row["year"]))
        grouped.setdefault(key, []).append(float(row["log_residual"])/se)
    xs, ys, zs = [], [], []
    for (fleet, year), residuals in grouped.items():
        xs.append(year); ys.append(fleets.index(fleet)); zs.append(np.mean(residuals))
    limit = max(2., max(abs(np.asarray(zs))))
    sc = axes[0].scatter(xs, ys, c=zs, s=34, cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
    axes[0].set_yticks(range(len(fleets)), [f"Fleet {f}" for f in fleets])
    axes[0].set(title="Index residual structure", xlabel="Year")
    fig.colorbar(sc, ax=axes[0], label="Mean log residual / input log-SE", shrink=.85)
    residual = col(indices, "log_residual") / col(indices, "se")
    axes[1].hist(residual, bins=30, color=TEAL, alpha=.85, edgecolor="white")
    axes[1].axvline(0, color=NAVY, lw=1)
    axes[1].set(xlabel="Log residual / input log-SE", ylabel="Observations")
    save(fig, assets, "residuals")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    observed, expected = col(lengths, "observed_mean"), col(lengths, "expected_mean")
    n = col(lengths, "sample_size")
    axes[0].scatter(observed, expected, s=8+30*np.sqrt(n/n.max()), color=TEAL, alpha=.35, edgecolor="none")
    if uncertainty:
        lower,upper=bounds(uncertainty,"length",range(len(lengths)),"expected_mean")
        axes[0].errorbar(observed,expected,yerr=np.stack([expected-lower,upper-expected]),fmt="none",ecolor=TEAL,alpha=.12,lw=.5,zorder=0)
    lo, hi = min(observed.min(), expected.min())-3, max(observed.max(), expected.max())+3
    axes[0].plot([lo, hi], [lo, hi], color=CORAL, ls="--", lw=1)
    axes[0].set(xlabel="Observed mean length (cm)", ylabel="Expected mean length (cm)",
                title="Length-composition summary", xlim=(lo, hi), ylim=(lo, hi))
    selected = sorted([r for r in components if r["component"] != "TOTAL" and abs(float(r["value"])) > 1e-8],
                      key=lambda r: abs(float(r["value"])))
    values = col(selected, "value")
    axes[1].barh([r["component"].replace("_", " ") for r in selected], values,
                 color=np.where(values >= 0, TEAL, GOLD))
    axes[1].axvline(0, color=MUTED, lw=.8)
    axes[1].set(xlabel="Contribution to penalized negative log-likelihood", title="Objective accounting")
    save(fig, assets, "fit")
    if uncertainty:
        fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
        for ax,quantity,scale,xlabel in [(axes[0],"SSB_tonnes",1000,"Spawning biomass (kt)"),
                (axes[1],"annual_F_SS3_units4_ages1_10",1,"Annual F (SS3 units 4)")]:
            labels=["unfished","Btgt20","SPR20","MSY"]
            r=[uncertainty["reference"][(label,quantity)] for label in labels]
            mean=col(r,"estimate")/scale;lower=col(r,"lower95")/scale;upper=col(r,"upper95")/scale
            ax.errorbar(mean,range(len(labels)),xerr=np.stack([mean-lower,upper-mean]),fmt="o",color=TEAL,
                        ecolor=TEAL,capsize=4,lw=1.7,ms=6)
            ax.set_yticks(range(len(labels)),labels);ax.invert_yaxis()
            ax.set(xlabel=xlabel,title="Fresh model-derived reference intervals")
            ax.title.set_fontsize(10)
        save(fig,assets,"uncertainty")


def build(bundle):
    with (bundle / "run.toml").open("rb") as stream: run = tomllib.load(stream)
    metadata = json.loads((bundle / "assessment.json").read_text())
    source = (bundle / "model_input.json").read_bytes()
    if hashlib.sha256(source).hexdigest() != run["input_sha256"]:
        raise ValueError("Input provenance hash mismatch")
    native = json.loads(source)
    annual = rows(bundle / "quadra_fitted_annual.csv")
    indices = rows(bundle / "quadra_fitted_index_fits.csv")
    lengths = rows(bundle / "quadra_fitted_length_fits.csv")
    components = rows(bundle / "quadra_fitted_likelihood.csv")
    refs = {r["benchmark"]:r for r in rows(bundle / "management_reference_points.csv")}
    gradients = rows(bundle / "objective_gradient.csv")
    total = next(float(r["value"]) for r in components if r["component"] == "TOTAL")
    if not np.isclose(total, run["objective"], atol=1e-7, rtol=1e-10):
        raise ValueError("Reported likelihood does not match the Julia objective")
    if not np.isclose(sum(float(r["value"]) for r in components if r["component"] != "TOTAL"), total, atol=1e-7):
        raise ValueError("Likelihood components do not add to the total")
    if len(gradients) != run["nparameters"] or not np.isclose(np.max(np.abs(col(gradients,"gradient"))), run["gradient_norm_inf"]):
        raise ValueError("Gradient provenance mismatch")
    if run["mode"] == "fit" and (not run["converged"] or run["gradient_norm_inf"] > run["tolerance"]):
        raise ValueError("Cannot publish a converged-fit report for an unconverged run")
    if [int(r["year"]) for r in annual] != list(range(native["model"]["dimensions"]["first_year"], native["model"]["dimensions"]["last_year"]+1)):
        raise ValueError("Annual trajectory is incomplete")
    for benchmark in ("unfished", "MSY", "Btgt20", "SPR20"):
        if float(refs[benchmark]["SSB_tonnes"]) <= 0: raise ValueError("Invalid biomass reference")
    fleet_names = {int(f["id"]): f["name"] for f in native["model"]["fleets"]}
    uncertainty = load_uncertainty(bundle,run,metadata,annual,indices,lengths,refs)
    charts(bundle, annual, refs, metadata, indices, lengths, components, fleet_names,uncertainty)
    first, last = annual[0], annual[-1]
    start, end = int(first["year"]), int(last["year"])
    bmsy, b0 = float(refs["MSY"]["SSB_tonnes"]), float(refs["unfished"]["SSB_tonnes"])
    fmsy = float(refs["MSY"]["annual_F_SS3_units4_ages1_10"])
    b, f = float(last["spawning_biomass"]), float(last["annual_F_SS3_units4_ages1_10"])
    if fmsy <= 0: raise ValueError("Invalid F at MSY")
    metrics = [(f"{b/bmsy:.2f}x", f"{end} SSB / SSB at MSY"),
               (f"{f/fmsy:.2f}x", f"{end} F / F at MSY"),
               (f"{100*b/b0:.1f}%", "SSB / equilibrium unfished SSB")]
    recruitment = native["model"]["recruitment"]
    main_deviations = [r["value"] for r in metadata["recruitment_deviations"]
                       if recruitment["main_start"] <= r["year"] <= recruitment["main_end"]]
    if abs(sum(main_deviations)) > 1e-8: raise ValueError("Main recruitment deviations violate sum-zero constraint")
    max_standardized = float(np.max(np.abs(col(indices,"log_residual")/col(indices,"se"))))
    status = "Converged joint fit" if run["converged"] else "Initial-state evaluation (not a fitted assessment)"
    pages = [
        {"tag":"01 / ASSESSMENT AT A GLANCE", "title":"North Pacific\nswordfish", "subtitle":f"Quadra + Julia  |  {start}-{end} reconstruction", "chart":"overview", "metrics":metrics,
         "text":[f"{status}. This example evaluates the repository's implementation of the 2023 PIFSC/ISC setup, with {run['nparameters']} independent coordinates, four seasons, two sexes and 19 fishing fleets. The last modeled year is {end}; this is not a new assessment of present-day stock status.",
                 f"At the terminal modeled year, spawning biomass is {b:,.0f} tonnes and annual F is {f:.3f}. The terminal-pattern MSY comparisons are {b/bmsy:.2f} and {f/fmsy:.2f}, respectively. These are point estimates, without status probabilities or confidence bands."]},
        {"tag":"02 / STOCK AND REFERENCE POINTS", "title":"Put the trajectory\nin context", "subtitle":"Historical ratios, one explicitly defined reference system", "chart":"status",
         "text":["Each point is a historical year. Reference lines use freshly calculated model MSY quantities based on terminal-year biology and the terminal fishing mixture. Historical fleet and seasonal patterns can differ; these ratios are descriptive comparisons, not annually recalculated MSY assessments.",
                 "The colored regions show the geometry of the reference ratios only. They are not a decision rule, official stock classification, confidence region or management recommendation. SSB is spawning biomass; F is the pooled ages 1-10 SS3 units-4 convention."]},
        {"tag":"03 / POPULATION DYNAMICS", "title":"Pressure and\nreplenishment", "subtitle":"Annual removals and recruitment, with the fitted deviation structure", "chart":"population", "second_chart":"recruitment",
         "text":["Catch is total dead-catch biomass in tonnes. Recruitment numbers originate in thousands of fish and are displayed in millions. Early deviations influence initial age structure; main-period log recruitment deviations are constrained to sum to zero, including the dependent final year.",
                 f"The main-period deviation sum is {sum(main_deviations):.2e}. Deviations are jointly estimated with penalties, not integrated out by a Laplace approximation. Their bars are estimates, not posterior draws or prediction intervals."]},
        {"tag":"04 / THE OBSERVATION LENS", "title":"Eight views\nof abundance", "subtitle":f"{len(indices):,} index observations across {len(set(r['fleet'] for r in indices))} index fleets", "chart":"indices",
         "text":["Open circles are observed indices and teal lines are expected indices. Each series is divided by its own expected geometric mean and plotted on a logarithmic axis. This preserves within-series contrasts while removing arbitrary catchability units; magnitudes are not directly comparable between fleets.",
                 "Expectations and catchabilities are recalculated from this run. Connecting lines are visual guides between observed occasions, not additional interpolated data. No observation or parameter-confidence intervals are shown."]},
        {"tag":"05 / MODEL CHECKS", "title":"Look for structure\nin the residuals", "subtitle":"Visual diagnostics complement optimizer convergence", "chart":"residuals",
         "text":["The upper panel averages log residual / input log-SE within each fleet-year. The lower panel retains individual observations. Neither display adjusts residuals for leverage, parameter estimation, temporal dependence or effective sample size; they are screening diagnostics rather than calibrated goodness-of-fit tests.",
                 f"The largest absolute log residual / input log-SE is {max_standardized:.2f}. Patterns and outliers merit inspection even when the numerical optimizer converges. Fitting a penalized likelihood does not by itself establish that the population model or observation assumptions are adequate."]},
        {"tag":"06 / FIT AND REPRODUCIBILITY", "title":"A transparent\nassessment trail", "subtitle":"Exact C++ gradients, Julia fitting, native biological reporting", "chart":"fit",
         "text":[f"{len(lengths):,} length-composition records are summarized by observed and expected mean length; bubble area increases with the square root of input sample size. This compresses each composition and cannot diagnose every bin-level mismatch. Negative likelihood components are possible because densities and retained constants can exceed one; component heights alone are not measures of data influence.",
                 f"The joint objective is {run['objective']:.9f}; infinity-norm gradient {run['gradient_norm_inf']:.3g} versus tolerance {run['tolerance']:.1g}. Mode: {run['mode']}; optimizer: {run['optimizer']}; iterations: {run['iterations']}. Initial objective: {run['initial_objective']:.9f}; initial gradient norm: {run.get('initial_gradient_norm_inf',float('nan')):.3g}. The full {run['nparameters']}-coordinate observed Hessian and confidence intervals were not requested.",
                 f"A centered directional difference gives {run['directional_gradient_fd']:.6g}, versus exact AD {run['directional_gradient_ad']:.6g}. These independent calculations check bridge ordering; they do not establish a unique global optimum."]},
        {"tag":"07 / METHODS AND PROVENANCE", "title":"Built to be\nreproduced", "subtitle":"A research example with explicit scope", "chart":None,
         "text":["Model: the existing swordfish::SwordfishModel, with seasonal two-sex population dynamics, bounded-logit fitting coordinates, native selectivity and catchability treatment, recruitment penalties and the main-deviation constraint. No logit density Jacobian is added to this maximum-likelihood objective. Julia uses Quadra.compile_model and Quadra.fit; biological reports and reference points use the assessment's existing C++ routines.",
                 f"Initialization: explicit parameter values in the supplied normalized JSON, which may already be fitted, with an optional deterministic {run.get('start_offset',0):g}*sin(i) offset in independent fitting coordinates. This is a warm-start demonstration, not an independent cold-start recovery. Fixed biology and hyperparameters remain fixed. No projections, future process variation, retrospective analysis, bootstrap, model averaging, parameter-confidence bands or status probabilities are supplied.",
                 f"Runtime: Julia {run['julia_version']}; Quadra {run['quadra_version']}. Compile/load {run['build_seconds']:.2f} s; fit plus final gradient {run['fit_seconds']:.2f} s on this run. Times are descriptive, not cross-engine benchmarks.",
                 "Source guide: examples/NMFS/pifsc_swordfish/docs/MODEL_AND_COMPARISON.md; docs/NATIVE_INPUT.md; include/swordfish/model.hpp; include/swordfish/report.hpp. This example is not an official NOAA/PIFSC assessment or advice product. All charts use this run's exported outputs, without silently substituting historical saved fits."], "provenance":True},
    ]
    if uncertainty:
        get = lambda kind,key,q: uncertainty["lookup"][(kind,str(key),q)]
        sb = get("annual",end,"spawning_biomass")
        fr = get("annual",end,"annual_F_SS3_units4_ages1_10")
        br = get("ratio",end,"SSB_over_SSB_MSY")
        fmr = get("ratio",end,"F_over_F_MSY")
        pages[0]["subtitle"] += "  |  pointwise 95% parameter CIs"
        pages[0]["text"][1] = (f"Terminal spawning biomass is {b:,.0f} tonnes (95% CI {float(sb['lower95']):,.0f}-{float(sb['upper95']):,.0f}); annual F is {f:.3f} ({float(fr['lower95']):.3f}-{float(fr['upper95']):.3f}). "
            f"SSB/SSB at MSY is {b/bmsy:.2f} ({float(br['lower95']):.2f}-{float(br['upper95']):.2f}); F/F at MSY is {f/fmsy:.2f} ({float(fmr['lower95']):.2f}-{float(fmr['upper95']):.2f}). Shading shows pointwise local parameter-confidence intervals, not simultaneous trajectory or future-prediction bands.")
        pages[1]["text"][1] = ("Background colors label reference-ratio quadrants. The terminal outline is a 95% joint local confidence region in log-ratio coordinates; ribbons on the right are separate pointwise 95% intervals. Both numerator and denominator uncertainty, and their full covariance, are propagated. These are not stock-status probabilities or management advice. F retains pooled ages 1-10 SS3 units-4 reporting.")
        pages[2]["text"][1] = (f"The main-period deviation sum is {sum(main_deviations):.2e}. Shading and error bars are pointwise 95% parameter-confidence intervals; signed log deviations use identity-scale Wald intervals. Joint estimation and the final sum-zero constraint are retained. Recruitment process variation is not added; fixed/input-conditioned quantities can have negligible intervals.")
        pages[3]["text"][1] = ("Teal ribbons are pointwise 95% confidence intervals for expected indices, including recalculation of profiled catchability at every parameter perturbation. They exclude new-observation noise. The fitted series' geometric-mean divisor is held fixed as a plotting unit. Lines and ribbons connect observed occasions as visual guides; they do not add observations.")
        pages[5]["text"][0] += " Faint vertical intervals show pointwise 95% uncertainty in expected mean length, conditional on this model, rather than prediction intervals for sampled fish."
        pages[5]["text"][1] = pages[5]["text"][1].replace(
            f"The full {run['nparameters']}-coordinate observed Hessian and confidence intervals were not requested.",
            f"Fresh full {run['nparameters']}-coordinate curvature supplies correlated local parameter intervals.")
        pages[-1]["tag"] = "08 / METHODS AND PROVENANCE"
        pages[-1]["text"][1] = (f"Initialization uses explicit normalized-JSON values, which may already be fitted, with a deterministic {run.get('start_offset',0):g}*sin(i) offset in independent coordinates. This is a warm-start demonstration, not a cold-start or global-optimum claim. Confidence intervals condition on fixed biology, hyperparameters, supplied data and the joint penalized-likelihood model. Projections, future process noise, retrospective, bootstrap and model-selection uncertainty are not included.")
        rs,hs = uncertainty["reference_summary"],uncertainty["summary"]
        pages.insert(-1,{"tag":"07 / UNCERTAINTY AUDIT","title":"Confidence, with\nthe correlations", "subtitle":"Pointwise 95% local intervals from fresh full joint curvature", "chart":"uncertainty",
            "text":["The full observed Hessian is formed by centered differences of exact Quadra AD gradients at steps 1e-4 and 5e-5, then inverted only after positive-definiteness, symmetry and step-stability checks pass. No ridge, eigenvalue clipping, diagonal-only approximation or previously saved covariance is used. Historical, expected-observation and recruitment quantities use two-step Jacobians through the same native population and likelihood routines.",
                "Positive outputs use log-scale Wald endpoints; signed recruitment log deviations use identity-scale endpoints. The delta method retains every coordinate correlation. Ratios use the joint derivatives of their historical numerator and fitted equilibrium denominator. The terminal two-ratio region uses a bivariate 95% Wald contour in log space. These are local parameter intervals, not simultaneous bands, posterior draws, stock-status probabilities or forecast prediction intervals.",
                f"Minimum Hessian eigenvalue: {rs['minimum_eigenvalue']:.5g}. Maximum relative parameter-SE step change: {rs['maximum_parameter_SE_step_change']:.3g}; reference SE change: {rs['maximum_reference_SE_step_change']:.3g}; historical/predicted SE change: {hs['maximum_historical_SE_step_change']:.3g}. The acceptance limit is 0.001. For nearly fixed derived quantities, the SE-comparison denominator has an explicit 1e-7 relative magnitude floor; no variance is changed. Uncertainty calculation took {run['uncertainty_seconds']:.1f} s."]})
    render_html(bundle, pages, run, refs, status)
    render_pdf(bundle, pages, run, refs, status)
    (bundle / "report_checks.json").write_text(json.dumps({"input_hash_matches":True,
        "objective_matches_native_reporting":True,"likelihood_components_sum":True,
        "gradient_matches_run_manifest":True,"complete_annual_trajectory":True,
        "main_recruitment_deviations_sum":sum(main_deviations),"pages":len(pages),
        "uncertainty_validated":uncertainty is not None,
        "full_JVJ_reconstructed":uncertainty is not None,
        "ratio_denominator_jacobians_verified":uncertainty is not None},indent=2)+"\n")
    print(f"Created {bundle/'assessment.pdf'} and {bundle/'assessment.html'}")


def reference_table(refs):
    table = [["Reference", "SSB (t)", "Dead catch (t)", "Annual F", "SPR"]]
    for name in ("unfished", "Btgt20", "SPR20", "MSY"):
        r = refs[name]
        table.append([name, f"{float(r['SSB_tonnes']):,.0f}",f"{float(r['dead_catch_tonnes']):,.0f}",
                      f"{float(r['annual_F_SS3_units4_ages1_10']):.3f}",f"{float(r['SPR']):.3f}"])
    return table


def render_html(bundle, pages, run, refs, status):
    escape = html.escape
    chunks = []
    for page in pages:
        text = f"<div class='tag'>{escape(page['tag'])}</div><h1>{escape(page['title']).replace(chr(10),'<br>')}</h1><div class='subtitle'>{escape(page['subtitle'])}</div>"
        if "metrics" in page:
            text += "<div class='cards'>"+"".join(f"<div><strong>{escape(v)}</strong><span>{escape(label)}</span></div>" for v,label in page['metrics'])+"</div>"
        for key in ("chart", "second_chart"):
            if page.get(key):
                svg = (bundle/"charts"/f"{page[key]}.svg").read_text()
                text += "<figure>"+svg[svg.index('<svg'):]+"</figure>"
        text += "".join(f"<p>{escape(paragraph)}</p>" for paragraph in page["text"])
        if page.get("provenance"):
            text += "<h2>Model-derived reference points</h2><table>"+"".join("<tr>"+"".join(f"<{'th' if i==0 else 'td'}>{escape(c)}</{'th' if i==0 else 'td'}>" for c in row)+"</tr>" for i,row in enumerate(reference_table(refs)))+"</table>"
            text += "<h2>Provenance</h2><pre>"+escape("\n".join(f"{k}: {run[k]}" for k in ("input_sha256","git_revision","wrapper_sha256","native_library_sha256")))+"</pre>"
        chunks.append("<section>"+text+"</section>")
    document = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Quadra + Julia | North Pacific swordfish</title><style>
    :root{--ink:#102f43;--teal:#087f83}*{box-sizing:border-box}body{margin:0;background:#e9efef;color:var(--ink);font:16px/1.7 system-ui,sans-serif}header{background:var(--ink);color:white;padding:22px max(24px,calc((100vw - 1040px)/2));letter-spacing:.15em;font-size:12px}main{max-width:1120px;margin:32px auto}section{background:white;padding:58px 64px;margin:24px 0;box-shadow:0 8px 40px #1834440a;border-top:4px solid var(--teal)}.tag{color:var(--teal);font-size:12px;font-weight:750;letter-spacing:.18em}h1{font-size:clamp(36px,5vw,64px);line-height:1.05;letter-spacing:-.045em;margin:20px 0}h2{font-size:20px}.subtitle{color:#586f7b;margin-bottom:30px}.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:16px;margin:30px 0}.cards>div{background:#f1f7f6;padding:20px;border-radius:4px}.cards strong{display:block;font-size:38px;color:var(--teal);letter-spacing:-.04em}.cards span{font-size:12px;line-height:1.5;display:block}figure{margin:20px 0 28px}svg{width:100%;height:auto;display:block}p{max-width:85ch;color:#334e5c;font-size:15px}table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:12px;border-bottom:1px solid #dce5e8;text-align:right}td:first-child,th:first-child{text-align:left}th{background:#102f43;color:white}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f3f6f6;padding:20px;font:11px/1.8 ui-monospace,monospace}@media(max-width:700px){main{margin:0}section{padding:30px 20px;margin:12px 0}.cards{gap:6px}.cards>div{padding:10px}.cards strong{font-size:28px}}@media print{body{background:white}main{margin:0;max-width:none}header{display:none}section{break-before:page;margin:0;box-shadow:none;padding:15mm;border-top:0}section:first-child{break-before:auto}h1{font-size:38px}p{font-size:11px}figure{break-inside:avoid}.cards strong{font-size:30px}}
    </style><header>QUADRA + JULIA / RESEARCH ASSESSMENT EXAMPLE</header><main>"""+"".join(chunks)+"</main></html>"
    (bundle / "assessment.html").write_text(document)


def render_pdf(bundle, pages, run, refs, status):
    fontdir = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    pdfmetrics.registerFont(TTFont("QSans", str(fontdir/"DejaVuSans.ttf")))
    pdfmetrics.registerFont(TTFont("QBold", str(fontdir/"DejaVuSans-Bold.ttf")))
    body = ParagraphStyle("QBody",fontName="QSans",fontSize=9.2,leading=14.4,textColor=colors.HexColor(INK),spaceAfter=10)
    tag = ParagraphStyle("QTag",fontName="QBold",fontSize=8,leading=11,textColor=colors.HexColor(TEAL),spaceAfter=12)
    title = ParagraphStyle("QTitle",fontName="QBold",fontSize=35,leading=36,textColor=colors.HexColor(NAVY),spaceAfter=12)
    sub = ParagraphStyle("QSub",parent=body,fontSize=10,textColor=colors.HexColor(MUTED),spaceAfter=14)
    tiny = ParagraphStyle("QTiny",parent=body,fontSize=7.2,leading=11,wordWrap="CJK")
    story, width = [], 516
    for number,page in enumerate(pages):
        if number: story.append(PageBreak())
        story.extend([Paragraph(html.escape(page["tag"]),tag),
                      Paragraph(html.escape(page["title"]).replace("\n","<br/>"),title),
                      Paragraph(html.escape(page["subtitle"]),sub)])
        if page.get("metrics"):
            metricstyle = ParagraphStyle("Metric",parent=title,fontSize=25,leading=29,textColor=colors.HexColor(TEAL),spaceAfter=2)
            labelstyle = ParagraphStyle("MetricLabel",parent=tiny,fontSize=7.3,leading=10)
            table = Table([[ [Paragraph(html.escape(v),metricstyle),Paragraph(html.escape(label),labelstyle)] for v,label in page["metrics"]]],colWidths=[172]*3)
            table.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,-1),colors.HexColor("#EDF5F3")),("LEFTPADDING",(0,0),(-1,-1),12),("RIGHTPADDING",(0,0),(-1,-1),12),("TOPPADDING",(0,0),(-1,-1),12),("BOTTOMPADDING",(0,0),(-1,-1),12)]))
            story.extend([table,Spacer(1,12)])
        for key in ("chart","second_chart"):
            if page.get(key):
                path = bundle/"charts"/f"{page[key]}.png"
                iw,ih = ImageReader(str(path)).getSize()
                # The two-chart population page has a deliberately compact scale.
                w = width if number != 2 else 440
                story.extend([Image(str(path),width=w,height=w*ih/iw),Spacer(1,8)])
        story.extend(Paragraph(html.escape(text),body) for text in page["text"])
        if page.get("provenance"):
            table = Table(reference_table(refs),colWidths=[85,110,120,100,101],repeatRows=1)
            table.setStyle(TableStyle([("FONTNAME",(0,0),(-1,-1),"QSans"),("FONTSIZE",(0,0),(-1,-1),8),("BACKGROUND",(0,0),(-1,0),colors.HexColor(NAVY)),("TEXTCOLOR",(0,0),(-1,0),colors.white),("ROWBACKGROUNDS",(0,1),(-1,-1),[colors.HexColor(PAPER),colors.white]),("ALIGN",(1,0),(-1,-1),"RIGHT"),("TOPPADDING",(0,0),(-1,-1),8),("BOTTOMPADDING",(0,0),(-1,-1),8)]))
            story.extend([Spacer(1,4),table,Spacer(1,12)])
            for key in ("input_sha256","git_revision","wrapper_sha256","native_library_sha256"):
                story.append(Paragraph(html.escape(f"{key}: {run[key]}"),tiny))
    def frame(canvas,doc):
        canvas.setFillColor(colors.HexColor(TEAL));canvas.rect(0,784,612,8,fill=1,stroke=0)
        canvas.setStrokeColor(colors.HexColor(GRID));canvas.line(48,36,564,36)
        canvas.setFont("QSans",7);canvas.setFillColor(colors.HexColor(MUTED))
        canvas.drawString(48,23,"QUADRA + JULIA / NORTH PACIFIC SWORDFISH / RESEARCH EXAMPLE")
        canvas.drawRightString(564,23,f"{doc.page:02d}")
    SimpleDocTemplate(str(bundle/"assessment.pdf"),pagesize=(612,792),leftMargin=48,rightMargin=48,
        topMargin=38,bottomMargin=48,title="North Pacific swordfish | Quadra + Julia",
        author="Quadra research example",pageCompression=1).build(story,onFirstPage=frame,onLaterPages=frame)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle",type=Path)
    build(parser.parse_args().bundle.resolve())
