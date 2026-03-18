from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


DATA_PATH = Path("laser_pdc_processing_master.csv")
DERIVED_PATH = Path("laser_pdc_derived_metrics.csv")
SUMMARY_PATH = Path("laser_pdc_statistical_summary.md")
PLOT_PATH = Path("laser_pdc_statistical_plots.png")

# Reference values used only to build order-of-magnitude dimensionless groups.
ALPHA_REF_M2_S = 1.0e-6
RHO_CP_REF_J_M3_K = 2.5e6
DELTA_T_REF_K = 1200.0


@dataclass
class RegressionResult:
    x: str
    y: str
    n: int
    intercept: float
    slope: float
    r_value: float
    p_value: float
    stderr: float
    spearman_rho: float
    spearman_p: float

    @property
    def r_squared(self) -> float:
        return self.r_value**2


def load_data(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, encoding="utf-8")
    text_cols = ["paper", "process", "precursor", "target", "atmosphere"]
    for col in df.columns:
        if col not in text_cols:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def classify_regime(ceramic_fraction: float) -> str:
    if pd.isna(ceramic_fraction):
        return "unknown"
    if ceramic_fraction == 0:
        return "crosslink_only"
    if ceramic_fraction < 1:
        return "partial"
    return "full_or_more"


def derive_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["pulse_duration_s"] = out["pulse_duration_fs"] * 1e-15
    out["scan_dwell_s"] = (out["spot_diameter_um"] / 1000.0) / out["scan_speed_mm_s"]
    out.loc[out["scan_speed_mm_s"] <= 0, "scan_dwell_s"] = np.nan

    # Use raster dwell when a scan speed is available, otherwise fall back to pulse duration.
    out["interaction_time_s"] = out["scan_dwell_s"].fillna(out["pulse_duration_s"])
    out["green_thickness_m"] = out["green_thickness_um"] * 1e-6
    out["ceramic_fraction"] = out["ceramic_thickness_um"] / out["green_thickness_um"]
    out["conversion_regime"] = out["ceramic_fraction"].map(classify_regime)

    out["fourier_green"] = (
        ALPHA_REF_M2_S * out["interaction_time_s"] / np.square(out["green_thickness_m"])
    )
    out["thermal_penetration_ratio"] = np.sqrt(ALPHA_REF_M2_S * out["interaction_time_s"]) / out[
        "green_thickness_m"
    ]
    required_areal_j_m2 = RHO_CP_REF_J_M3_K * DELTA_T_REF_K * out["green_thickness_m"]
    out["dose_number"] = (out["fluence_per_pass_J_cm2"] * 1e4) / required_areal_j_m2
    out["overlap_number"] = (
        out["rep_rate_MHz"] * 1e6 * (out["spot_diameter_um"] * 1e-6) / (out["scan_speed_mm_s"] * 1e-3)
    )
    out.loc[(out["rep_rate_MHz"] <= 0) | (out["scan_speed_mm_s"] <= 0), "overlap_number"] = np.nan

    out["fluence_per_thickness"] = out["fluence_per_pass_J_cm2"] / out["green_thickness_um"]
    out["ceramic_per_fluence"] = out["ceramic_thickness_um"] / out["fluence_per_pass_J_cm2"]
    out["ceramic_per_line_energy"] = out["ceramic_thickness_um"] / out["line_energy_J_mm"]
    return out


def positive_subset(df: pd.DataFrame, cols: Iterable[str]) -> pd.DataFrame:
    subset = df.loc[:, list(cols)].dropna()
    for col in cols:
        if col in subset.columns:
            subset = subset[subset[col] > 0]
    return subset


def fit_loglog(df: pd.DataFrame, x: str, y: str) -> RegressionResult:
    subset = positive_subset(df, [x, y])
    xlog = np.log10(subset[x].to_numpy())
    ylog = np.log10(subset[y].to_numpy())
    reg = stats.linregress(xlog, ylog)
    rho, rho_p = stats.spearmanr(xlog, ylog)
    return RegressionResult(
        x=x,
        y=y,
        n=len(subset),
        intercept=float(reg.intercept),
        slope=float(reg.slope),
        r_value=float(reg.rvalue),
        p_value=float(reg.pvalue),
        stderr=float(reg.stderr),
        spearman_rho=float(rho),
        spearman_p=float(rho_p),
    )


def summarize_regime_difference(df: pd.DataFrame, column: str) -> dict[str, float | int]:
    partial = df.loc[df["conversion_regime"] == "partial", column].dropna()
    full = df.loc[df["conversion_regime"] == "full_or_more", column].dropna()
    partial = partial[partial > 0]
    full = full[full > 0]
    partial_log = np.log10(partial.to_numpy())
    full_log = np.log10(full.to_numpy())
    test = stats.mannwhitneyu(partial_log, full_log, alternative="two-sided")
    return {
        "n_partial": int(len(partial_log)),
        "n_full": int(len(full_log)),
        "partial_median": float(np.median(partial)),
        "full_median": float(np.median(full)),
        "u_stat": float(test.statistic),
        "p_value": float(test.pvalue),
    }


def short_paper_label(name: str) -> str:
    return name.replace(" ", "\n", 1)


def plot_scatter(ax: plt.Axes, df: pd.DataFrame, x: str, y: str, title: str, fit: RegressionResult | None) -> None:
    colors = {
        "crosslink_only": "#c45b2c",
        "partial": "#2d6da8",
        "full_or_more": "#2e8b57",
        "unknown": "#666666",
    }
    markers = {
        "crosslink_only": "s",
        "partial": "o",
        "full_or_more": "^",
        "unknown": "X",
    }

    subset = df[[x, y, "paper", "conversion_regime"]].dropna()
    subset = subset[(subset[x] > 0) & (subset[y] > 0)]

    for regime, group in subset.groupby("conversion_regime"):
        ax.scatter(
            group[x],
            group[y],
            s=70,
            color=colors.get(regime, "#666666"),
            marker=markers.get(regime, "o"),
            alpha=0.9,
            label=regime.replace("_", " "),
        )
        for _, row in group.iterrows():
            ax.annotate(
                short_paper_label(row["paper"]),
                (row[x], row[y]),
                textcoords="offset points",
                xytext=(5, 5),
                fontsize=8,
            )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(title, fontsize=11)
    ax.grid(True, which="both", alpha=0.25)
    ax.set_xlabel(x.replace("_", " "))
    ax.set_ylabel(y.replace("_", " "))

    if fit and fit.n >= 3:
        xvals = np.geomspace(subset[x].min(), subset[x].max(), 200)
        yvals = 10 ** (fit.intercept + fit.slope * np.log10(xvals))
        ax.plot(xvals, yvals, color="#111111", linewidth=1.2)
        ax.text(
            0.03,
            0.03,
            f"log10(y) = {fit.intercept:.2f} + {fit.slope:.2f} log10(x)\nR^2 = {fit.r_squared:.2f}, p = {fit.p_value:.3g}",
            transform=ax.transAxes,
            fontsize=8,
            va="bottom",
            bbox={"facecolor": "white", "alpha": 0.75, "edgecolor": "none"},
        )


def plot_dimensionless_map(ax: plt.Axes, df: pd.DataFrame) -> None:
    colors = {
        "crosslink_only": "#c45b2c",
        "partial": "#2d6da8",
        "full_or_more": "#2e8b57",
        "unknown": "#666666",
    }
    subset = df[["paper", "fourier_green", "dose_number", "ceramic_fraction", "conversion_regime"]].dropna()
    subset = subset[(subset["fourier_green"] > 0) & (subset["dose_number"] > 0)]

    sizes = 70 + 25 * np.clip(subset["ceramic_fraction"], 0, 4)
    ax.scatter(
        subset["fourier_green"],
        subset["dose_number"],
        s=sizes,
        c=subset["conversion_regime"].map(colors),
        alpha=0.9,
    )
    for _, row in subset.iterrows():
        ax.annotate(
            short_paper_label(row["paper"]),
            (row["fourier_green"], row["dose_number"]),
            textcoords="offset points",
            xytext=(5, 5),
            fontsize=8,
        )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title("Dimensionless dose vs thermal diffusion", fontsize=11)
    ax.set_xlabel("fourier_green")
    ax.set_ylabel("dose_number")
    ax.grid(True, which="both", alpha=0.25)
    ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0, alpha=0.75)
    ax.axvline(1.0, color="#555555", linestyle="--", linewidth=1.0, alpha=0.75)
    ax.text(0.03, 0.03, "Dashed lines mark O(1) thresholds", transform=ax.transAxes, fontsize=8)


def make_plot(df: pd.DataFrame, fits: dict[tuple[str, str], RegressionResult]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))

    plot_scatter(
        axes[0, 0],
        df,
        "pulse_duration_fs",
        "peak_irradiance_W_cm2",
        "Peak irradiance vs pulse duration",
        fits[("pulse_duration_fs", "peak_irradiance_W_cm2")],
    )
    plot_scatter(
        axes[0, 1],
        df,
        "fluence_per_pass_J_cm2",
        "ceramic_thickness_um",
        "Ceramic thickness vs fluence",
        fits[("fluence_per_pass_J_cm2", "ceramic_thickness_um")],
    )
    plot_scatter(
        axes[1, 0],
        df,
        "line_energy_J_mm",
        "ceramic_thickness_um",
        "Ceramic thickness vs line energy",
        fits[("line_energy_J_mm", "ceramic_thickness_um")],
    )
    plot_dimensionless_map(axes[1, 1], df)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    unique = dict(zip(labels, handles))
    fig.legend(unique.values(), unique.keys(), loc="upper center", ncol=3, frameon=False)
    fig.suptitle("Exploratory statistics for laser/PDC processing master table", fontsize=14, y=0.98)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(PLOT_PATH, dpi=220, bbox_inches="tight")
    plt.close(fig)


def format_regression(result: RegressionResult) -> str:
    return (
        f"- `{result.y}` vs `{result.x}`: n={result.n}, "
        f"log10(y) = {result.intercept:.3f} + {result.slope:.3f} log10(x), "
        f"R^2={result.r_squared:.3f}, OLS p={result.p_value:.3g}, "
        f"Spearman rho={result.spearman_rho:.3f} (p={result.spearman_p:.3g})"
    )


def write_summary(
    df: pd.DataFrame,
    fits: dict[tuple[str, str], RegressionResult],
    irradiance_shift: dict[str, float | int],
) -> None:
    dose_sorted = df[
        [
            "paper",
            "conversion_regime",
            "dose_number",
            "fourier_green",
            "overlap_number",
            "ceramic_fraction",
            "ceramic_per_fluence",
        ]
    ].sort_values("dose_number")

    overlap_rows = df[df["overlap_number"].notna()][["paper", "overlap_number", "conversion_regime"]]

    summary = f"""# Laser/PDC Statistical Exploration

This file was generated from `{DATA_PATH.name}`.

## Assumptions for derived groups

- `interaction_time_s`: raster dwell (`spot_diameter / scan_speed`) when available, otherwise pulse duration.
- `fourier_green = alpha_ref * interaction_time / green_thickness^2` using `alpha_ref = {ALPHA_REF_M2_S:.1e} m^2/s`.
- `dose_number = areal_fluence / (rho_cp_ref * delta_T_ref * green_thickness)` using `rho_cp_ref = {RHO_CP_REF_J_M3_K:.2e} J/m^3/K` and `delta_T_ref = {DELTA_T_REF_K:.0f} K`.
- `overlap_number`: pulses per nominal spot transit, only defined when both repetition rate and scan speed are reported.

These are exploratory, order-of-magnitude collapses rather than calibrated material-property models.

## Strongest relationships in this table

{format_regression(fits[("pulse_duration_fs", "peak_irradiance_W_cm2")])}
{format_regression(fits[("fluence_per_pass_J_cm2", "ceramic_thickness_um")])}
{format_regression(fits[("line_energy_J_mm", "ceramic_thickness_um")])}

## Regime-separation observation

- Comparing only positive-ceramic entries, `partial` rows have a much higher median peak irradiance than `full_or_more` rows: {irradiance_shift["partial_median"]:.2e} vs {irradiance_shift["full_median"]:.2e} W/cm^2.
- Mann-Whitney on log10 peak irradiance gives `U = {irradiance_shift["u_stat"]:.1f}`, `p = {irradiance_shift["p_value"]:.3g}` with `n_partial = {irradiance_shift["n_partial"]}` and `n_full = {irradiance_shift["n_full"]}`.
- Interpreting this cautiously: the rows that fully convert or densify through thickness do not require the highest peak intensity; the highest intensities cluster in localized or partial-conversion regimes.

## Dimensionless takeaways

- The only `crosslink_only` row has `dose_number = {df.loc[df["conversion_regime"] == "crosslink_only", "dose_number"].iloc[0]:.4f}`.
- Every row with nonzero ceramic output has `dose_number >= {df.loc[df["ceramic_thickness_um"] > 0, "dose_number"].min():.3f}` in this table.
- Among scan-based thermal rows, `fourier_green > 1` appears in Tangermann 2016, Horcher 2024, and Peters 2023, which is consistent with more through-thickness thermal diffusion during the interaction time.
- `overlap_number` spans five orders of magnitude in the few pulsed-scan rows where it can be estimated, from isolated UV pulses up to extreme oversampling in the two-photon case.

## Derived metrics snapshot

```text
{dose_sorted.to_string(index=False)}
```

## Overlap-only rows

```text
{overlap_rows.to_string(index=False)}
```
"""

    SUMMARY_PATH.write_text(summary, encoding="utf-8")


def main() -> None:
    df = derive_columns(load_data(DATA_PATH))
    df.to_csv(DERIVED_PATH, index=False, encoding="utf-8")

    fit_pairs = [
        ("pulse_duration_fs", "peak_irradiance_W_cm2"),
        ("fluence_per_pass_J_cm2", "ceramic_thickness_um"),
        ("line_energy_J_mm", "ceramic_thickness_um"),
    ]
    fits = {pair: fit_loglog(df, *pair) for pair in fit_pairs}

    irradiance_shift = summarize_regime_difference(df[df["ceramic_thickness_um"] > 0], "peak_irradiance_W_cm2")

    make_plot(df, fits)
    write_summary(df, fits, irradiance_shift)

    print(f"Saved {DERIVED_PATH}")
    print(f"Saved {SUMMARY_PATH}")
    print(f"Saved {PLOT_PATH}")


if __name__ == "__main__":
    main()
