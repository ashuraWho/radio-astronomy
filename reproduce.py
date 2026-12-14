from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
BLUE, GOLD, TEAL, INK = "#21559a", "#b75519", "#00816d", "#142e48"


def canvas(*args, **kwargs):
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.titleweight": "bold",
            "axes.titlepad": 12,
            "axes.labelpad": 6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#9cacba",
            "axes.labelcolor": INK,
            "axes.axisbelow": True,
            "axes.grid": True,
            "grid.color": "#e6edf2",
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.fontsize": 10,
            "legend.frameon": False,
            "lines.linewidth": 2.2,
            "lines.markersize": 5,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )
    return plt.subplots(*args, **kwargs, layout="constrained")


def save(fig, name):
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(
        ROOT / "figures" / (name + ".png"),
        dpi=170,
        facecolor="white",
        bbox_inches="tight",
        pad_inches=0.16,
    )
    plt.close(fig)


def table(name, header, rows):
    (ROOT / "results").mkdir(exist_ok=True)
    with (ROOT / "results" / (name + ".csv")).open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split(","))
        writer.writerows(rows)


from linefit import C_KMS, H2O_GHZ, fit_line, gaussian, radio_velocity, switched


def experiment(seed=2024):
    rng = np.random.default_rng(seed)
    f = H2O_GHZ * (1 - np.linspace(-53, -35, 361) / C_KMS)
    v = radio_velocity(f)
    sky = 85 + 0.008 * (v + 44)
    line = gaussian(v, 8.0, -44.3, 0.46)
    on = sky + (line + 0.5 + 0.045 * (v + 44)) / 5.0 + rng.normal(0, 0.022, len(v))
    off = sky + rng.normal(0, 0.022, len(v))
    flux = switched(on, off, calibrator_jy=6.0, calibrator_counts=1.2)
    result = fit_line(v, flux, (-47, -41), fractional_scale=0.05)
    return f, on, off, flux, result


def run():
    f, on, off, flux, fit = experiment()
    v = radio_velocity(f)
    a, centre, width = fit.params[:3]
    signal = flux - fit.baseline
    g = gaussian(v, a, centre, width)
    table(
        "synthetic_spectrum",
        "frequency_GHz,on_counts,off_counts,velocity_km_s,flux_Jy,baseline_Jy",
        [[f"{x:.11f}" for x in row] for row in zip(f, on, off, v, flux, fit.baseline)],
    )
    stats = np.sqrt(np.diag(fit.covariance))
    table(
        "recovery",
        "parameter,input,estimate,statistical_se,scale_se",
        [
            (name, f"{p:.6f}", f"{val:.6f}", f"{se:.6f}", f"{scale:.6f}")
            for name, p, val, se, scale in [
                ("peak_Jy", 8, a, stats[0], 0.05 * a),
                ("centre_km_s", -44.3, centre, stats[1], 0),
                ("sigma_km_s", 0.46, width, stats[2], 0),
                (
                    "area_Jy_km_s",
                    8 * 0.46 * np.sqrt(2 * np.pi),
                    fit.area,
                    fit.area_stat,
                    fit.area_scale,
                ),
            ]
        ],
    )
    fig, (top, bot) = canvas(
        2, 1, sharex=True, figsize=(10, 5.6), height_ratios=(2.3, 1)
    )
    top.axvspan(-47, -41, color=BLUE, alpha=0.065, label="Line window")
    top.step(v, signal, where="mid", color=BLUE, lw=1.45, label="Baseline removed")
    top.plot(v, g, color=GOLD, label="Gaussian fit")
    top.set_title("Synthetic 22 GHz water line", loc="left")
    top.set_ylabel("Flux density (Jy)")
    top.legend(loc="upper left")
    bot.axhspan(-2, 2, color=TEAL, alpha=0.09)
    bot.axhline(0, color=INK, lw=0.8)
    bot.plot(v, (signal - g) / fit.noise, color=TEAL, lw=1.1)
    bot.set(
        xlabel=r"Radio velocity (km s$^{-1}$)",
        ylabel="Residual / RMS",
        xlim=(v.min(), v.max()),
    )
    save(fig, "line")


if __name__ == "__main__":
    run()
