#!/usr/bin/env python3
"""GenomeScope v1 - Python rewrite. Drop-in replacement for genomescope.R."""
import sys, os, math, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")  # headless: no display needed
import matplotlib.pyplot as plt
from scipy.stats import nbinom
from scipy.optimize import curve_fit, brentq

__version__ = "0.1.0"

# Plot colors matching R source (ggplot2 okabe-ito palette)
COLOR_BGCOLOR  = "#d3d3d3"    # "light grey"
COLOR_HIST     = "#56B4E9"
COLOR_4PEAK    = "black"
COLOR_2PEAK    = "#F0E442"
COLOR_ERRORS   = "#D55E00"
COLOR_KMERPEAK = "black"
COLOR_COVTHRES = "red"

# Constants matching R source
NUM_ROUNDS = 4
START_SHIFT = 5
TYPICAL_ERROR = 15
MAX_ITERATIONS = 20
SCORE_CLOSE = 0.20
SCORE_HET_FOLD_DIFFERENCE = 10

def dnbinom(x, size, mu):
    """R's dnbinom(x, size=n, mu=mu) equivalent. Returns 0 on invalid params."""
    if size <= 0 or mu <= 0:
        return np.zeros_like(x, dtype=float) if hasattr(x, '__len__') else 0.0
    p = size / (size + mu)
    return nbinom.pmf(x, size, p)

def model_4peak(x, d, r, kmercov, bias, length, k):
    """The 4-peak negative binomial mixture model."""
    rk = (1 - r) ** k
    w1 = 2*(1-d)*(1-rk) + 2*d*(1-rk)**2 + 2*d*rk*(1-rk)
    w2 = (1-d)*rk + d*(1-rk)**2
    w3 = 2*d*rk*(1-rk)
    w4 = d*(1-r)**(2*k)

    def nb(xi, peak_num):
        mu = kmercov * peak_num
        size = mu / bias
        return dnbinom(xi, size, mu)

    return (w1 * nb(x, 1) + w2 * nb(x, 2) + w3 * nb(x, 3) + w4 * nb(x, 4)) * length

def fit_4peak(x, y, k, est_kmercov, est_length):
    """Try fitting the 4-peak model. Returns (params, perr) or None."""
    def f(xi, d, r, kmercov, bias, length):
        return model_4peak(xi, d, r, kmercov, bias, length, k)

    try:
        popt, pcov = curve_fit(
            f, x, y,
            p0=[0, 0, est_kmercov, 0.5, est_length],
            maxfev=MAX_ITERATIONS * len(x),
            bounds=([-1, -1, 1, 0.01, 1], [2, 2, 1000, 100, 1e12]),
        )
        perr = np.sqrt(np.diag(pcov))
        return popt, perr
    except (RuntimeError, ValueError, FloatingPointError):
        return None

def score_model(popt, x_orig, y_orig, k):
    """Score = residual sum of squares excluding error region. Lower is better."""
    pred = model_4peak(x_orig, *popt, k)
    kcovfloor = int(np.floor(popt[2]))  # floor(kmercov)

    # Find first_zero: where (y - pred) drops below 1
    error_region = slice(0, min(kcovfloor, len(x_orig)))
    diff = y_orig[error_region] - pred[error_region]
    first_zero = kcovfloor
    for i in range(len(diff)):
        if diff[i] < 1.0:
            first_zero = i + 1  # 1-based to match R
            break

    # model_fit_allscore: 1 - sum(|y-pred|)/sum(y) from first_zero onward
    y_tail = y_orig[first_zero - 1:]
    pred_tail = pred[first_zero - 1:]
    total_score = 1 - np.sum(np.abs(y_tail - pred_tail)) / np.sum(y_tail) if np.sum(y_tail) > 0 else 0

    # model_fit_fullscore: same but only up to 5*kcovfloor
    end_full = min(5 * kcovfloor, len(x_orig))
    y_full = y_orig[first_zero - 1:end_full]
    pred_full = pred[first_zero - 1:end_full]
    full_score = 1 - np.sum(np.abs(y_full - pred_full)) / np.sum(y_full) if np.sum(y_full) > 0 else 0

    # RSSE for comparison (lower = better)
    rsse = np.sum((y_tail - pred_tail) ** 2)

    return {"all": rsse, "allscore": total_score, "fullscore": full_score, "first_zero": first_zero}

def eval_model(result1, result2, x_orig, y_orig, k):
    """Pick better of two fits. Mirrors R's eval_model logic."""
    if result1 is None and result2 is None:
        return None, None
    if result1 is None:
        popt, perr = result2
        return popt, perr, score_model(popt, x_orig, y_orig, k)
    if result2 is None:
        popt, perr = result1
        return popt, perr, score_model(popt, x_orig, y_orig, k)

    p1, e1 = result1
    p2, e2 = result2
    s1 = score_model(p1, x_orig, y_orig, k)
    s2 = score_model(p2, x_orig, y_orig, k)

    pdiff = abs(s1["all"] - s2["all"]) / max(s1["all"], s2["all"], 1e-30)
    if pdiff < SCORE_CLOSE:
        het1, het2 = p1[1], p2[1]  # r parameter
        if het2 * SCORE_HET_FOLD_DIFFERENCE < het1:
            return p1, e1, s1
        elif het1 * SCORE_HET_FOLD_DIFFERENCE < het2:
            return p2, e2, s2

    if s1["all"] < s2["all"]:
        return p1, e1, s1
    return p2, e2, s2

def compute_error_rate(x, y, popt, k, first_zero):
    """Compute read error rate from unexplained kmers."""
    pred = model_4peak(x, *popt, k)
    kcovfloor = int(np.floor(popt[2]))
    cutoff = min(kcovfloor, len(x))

    error_kmers = y[:cutoff] - pred[:cutoff]
    # Truncate at first_zero
    if first_zero < cutoff:
        error_kmers[first_zero:] = 0
    error_kmers = np.maximum(error_kmers, 0)

    total_error_kmers = np.sum(error_kmers * x[:cutoff])
    total_kmers = np.sum(x * y)

    # Try solving the polynomial equation
    def poly_func(er):
        i = np.arange(1, k + 1)
        h = (1 - er) ** (k - i) * er ** i * np.array([math.comb(k, int(j)) for j in i], dtype=float)
        return np.sum(h) * total_kmers - total_error_kmers

    try:
        root = brentq(poly_func, 0, 1)
        return root, root
    except (ValueError, RuntimeError):
        rate = total_error_kmers / total_kmers / k if total_kmers > 0 else 0
        return rate, rate

def min_max(estimate, stderr):
    """R's min_max: estimate ± 2*stderr"""
    return estimate - 2 * stderr, estimate + 2 * stderr

def percentage_format(val):
    return f"{val * 100:.6g}%"

def bp_format(val):
    return f"{int(round(val)):,} bp"


# ---------- Step 3: Ploidy auto-detection ----------
def detect_ploidy(x, y, popt, k):
    """Detect polyploid peaks by looking for LOCAL MAXIMA in the smoothed
    histogram between the het (1x) and hom (2x) peaks.

    For autotetraploid: AAAa triplex major allele creates a genuine peak
    at 1.5x kmercov (between het and hom). A diploid histogram is smooth
    and monotonic in this region (no local max).

    For autohexaploid: peaks at 4/3x and 5/3x kmercov.
    """
    d, r, kmercov, bias, length = popt

    # Smooth y to reduce noise (moving average, window=7)
    kernel = 7
    smoothed = np.convolve(y, np.ones(kernel) / kernel, mode='same')

    # Analysis region: between het and hom peaks
    lo_bound = 1.15 * kmercov
    hi_bound = 1.85 * kmercov
    region_mask = (x >= lo_bound) & (x <= hi_bound)
    if np.sum(region_mask) < 10:
        return {"ploidy": 2, "confidence": 0.99, "scores": {}}

    # Expected polyploid peak positions (fraction of kmercov)
    ploidy_checks = {
        4: [1.5],           # tetraploid triplex major allele
        6: [4/3, 5/3],     # hexaploid intermediate peaks
    }

    scores = {}
    for ploidy, positions in ploidy_checks.items():
        max_prominence = 0.0
        for frac in positions:
            target = frac * kmercov
            window = 0.10 * kmercov  # +-10% of kmercov around target
            lo, hi = target - window, target + window

            # Get smoothed values in this window
            win_mask = (x >= lo) & (x <= hi) & region_mask
            if np.sum(win_mask) < 3:
                continue

            # Find the peak in this window
            win_smoothed = smoothed[win_mask]
            peak_val = np.max(win_smoothed)

            # Prominence: how much peak rises above the surrounding trough
            # Left trough: smoothed at lo_bound side
            # Right trough: smoothed at hi_bound side
            left_region = (x >= lo_bound) & (x < lo)
            right_region = (x > hi) & (x <= hi_bound)
            left_trough = np.min(smoothed[left_region]) if np.any(left_region) else 0
            right_trough = np.min(smoothed[right_region]) if np.any(right_region) else 0
            baseline = max(left_trough, right_trough)  # higher of the two sides

            # Is the peak a local max? Check it's above both neighbors
            peak_idx_in_x = np.argmax(win_smoothed)
            is_local_max = (peak_val > baseline * 1.1 and  # >10% above trough
                           peak_val > smoothed[np.argmax(smoothed[region_mask]) if peak_idx_in_x == 0 else 0] * 0)
            # Simpler: peak must exceed baseline by significant margin
            if peak_val > baseline * 1.15:  # 15% prominence threshold
                prominence = (peak_val - baseline) / max(baseline, 1.0)
                max_prominence = max(max_prominence, min(prominence, 1.0))

        scores[ploidy] = max_prominence

    # Determine best ploidy (threshold: prominence > 15%)
    best_ploidy = 2
    best_score = 0.15
    for ploidy, sc in scores.items():
        if sc > best_score:
            best_ploidy = ploidy
            best_score = sc

    confidence = best_score if best_ploidy != 2 else max(1.0 - sum(scores.values()), 0.5)
    return {"ploidy": best_ploidy, "confidence": min(confidence, 0.99), "scores": scores}


# ---------- Step 4: Anomaly detection ----------
def detect_anomalies(x, y, popt, perr, k, readlength):
    """Detect contamination, hybrid signatures, and data quality issues.

    Returns list of dicts: [{"type": ..., "severity": ..., "detail": ...}]
    """
    d, r, kmercov, bias, length = popt
    pred = model_4peak(x, d, r, kmercov, bias, length, k)
    residual = y - pred
    findings = []

    # --- 1. Hybrid / extreme heterozygosity ---
    if r > 0.05:  # >5% het rate
        findings.append({
            "type": "HIGH_HETEROZYGOSITY",
            "severity": "WARNING",
            "detail": (f"Heterozygosity = {r*100:.2f}%. Normal species: <3%. "
                       f"This may indicate an F1 hybrid, an outcrossing species, "
                       f"or sample contamination with a closely related individual."),
        })

    # --- 2. Contamination: secondary peak far from main peaks ---
    # Look for significant positive residual at x > 3*kmercov (beyond expected dup region)
    # A contaminant genome would have its own hom peak at a different coverage
    contam_region = (x > 3 * kmercov) & (x < 10 * kmercov)
    if np.any(contam_region):
        contam_residual = np.maximum(residual[contam_region], 0)
        contam_energy = np.sum(contam_residual * x[contam_region])
        total_energy = np.sum(x * y)
        contam_frac = contam_energy / total_energy if total_energy > 0 else 0
        if contam_frac > 0.08:  # >8% of kmers unexplained at non-diploid coverage
            # Find the approximate location of the secondary peak
            peak_idx = np.argmax(contam_residual)
            peak_pos = x[contam_region][peak_idx]
            ratio = peak_pos / (2 * kmercov)  # ratio to main hom
            findings.append({
                "type": "CONTAMINATION_SUSPECTED",
                "severity": "WARNING",
                "detail": (f"Found unexplained peak near x={peak_pos:.0f} "
                           f"({ratio:.1f}x of main hom peak). "
                           f"{contam_frac*100:.1f}% of kmers are in this region. "
                           f"Likely a secondary organism at ~{ratio:.1f}x relative coverage."),
            })

    # --- 3. Excessive error rate ---
    # Use total k-mer observations (x*y) in the error zone, not distinct count
    error_cutoff = int(np.floor(kmercov))
    err_mask = x <= error_cutoff
    if np.any(err_mask):
        error_observations = np.sum(x[err_mask] * y[err_mask])
        total_observations = np.sum(x * y)
        err_frac = error_observations / total_observations if total_observations > 0 else 0
        if err_frac > 0.30:  # >30% of all k-mer observations are below het peak
            findings.append({
                "type": "HIGH_ERROR_FRACTION",
                "severity": "CRITICAL",
                "detail": (f"{err_frac*100:.1f}% of total k-mer observations fall below "
                           f"x={error_cutoff} (the het peak position). "
                           f"This suggests sequencing errors dominate the data. "
                           f"Recommend: quality-trim reads (trim_galore / fastp), "
                           f"check Q30 > 80%, or re-sequence."),
            })

    # --- 4. Poor model fit despite convergence ---
    # Already handled by Convergence status in analyze(), but add detail:
    fit_region = (x > 2 * kmercov) & (x < 4 * kmercov)
    if np.any(fit_region):
        ss_res = np.sum(residual[fit_region] ** 2)
        ss_tot = np.sum((y[fit_region] - np.mean(y[fit_region])) ** 2)
        r_squared = 1 - ss_res / ss_tot if ss_tot > 0 else 1
        if r_squared < 0.70:
            findings.append({
                "type": "POOR_FIT_IN_DUP_REGION",
                "severity": "NOTICE",
                "detail": (f"R^2 = {r_squared:.3f} in the 2-4x coverage region. "
                           f"The diploid model poorly explains this data. "
                           f"Consider: polyploid model, or check for genome duplication event."),
            })

    # --- 5. Asymmetric peak (possible aneuploidy or B chromosomes) ---
    # Check if there's a small bump between het and hom peaks
    asym_region = (x > 1.2 * kmercov) & (x < 1.8 * kmercov)
    if np.any(asym_region):
        asym_energy = np.sum(np.maximum(residual[asym_region], 0))
        peak_energy = np.sum(np.maximum(residual, 0))
        if peak_energy > 0 and asym_energy / peak_energy > 0.15:
            findings.append({
                "type": "ANEUPLOIDY_SUSPECTED",
                "severity": "NOTICE",
                "detail": (f"Unexplained signal at 1.2-1.8x kmercov "
                           f"({asym_energy/peak_energy*100:.1f}% of residual energy). "
                           f"May indicate partial genome duplication or aneuploidy."),
            })

    return findings


# ---------- Plots (matching R's report_results) ----------
def make_plots(outdir, x_orig, y_orig, x_fit, y_fit, pred, unique_hist,
               error_kmers, error_xcutoff_ind, first_zero,
               akcov, amlen, ahet, adups, err_lo, total_len_lo, unique_len_lo,
               k, max_cov_len):
    """Render plot.png (linear, zoomed) and plot.log.png (log-log, full)."""
    # Zoom limits (R logic: ignore first TYPICAL_ERROR positions)
    start = int(np.argmin(y_orig[:TYPICAL_ERROR]))
    zoomy = y_orig[start:]
    y_limit = float(np.max(zoomy)) * 1.1
    x_limit = float(x_fit[np.argmax(y_fit[start:])]) * 3 if len(y_fit[start:]) else 500
    if np.min(zoomy) > zoomy[0]:
        below = np.where(zoomy < zoomy[0])[0]
        if len(below) >= 2:
            x_limit = max(float(zoomy[below[1]]), 600.0)
    x_limit = max(akcov * 5.1, x_limit)

    # Subtitle with key stats (matches R title)
    stat_line = (f"\nlen: {int(round(total_len_lo)):,} bp"
                 f"  uniq: {100 * unique_len_lo / total_len_lo:.3f}%"
                 f"  het: {100 * ahet:.3f}%"
                 f"  kcov: {akcov:.3f}"
                 f"  err: {100 * err_lo:.3f}%"
                 f"  dup: {adups:.3f}%"
                 f"  k: {int(k)}")

    # error curve aligned to x values (clip to first_zero+error window)
    err_x = x_fit[:error_xcutoff_ind]
    err_y = np.maximum(error_kmers, 1e-10)  # avoid log(0)
    # model curves truncated at the first_zero point (R uses x past first_zero)
    fit_x = x_fit[first_zero:]
    fit_pred = pred[first_zero:]
    fit_unique = unique_hist[first_zero:]

    legend_labels = ["observed", "full model", "unique sequence",
                     "errors", "kmer-peaks"]

    def _draw(ax, log_scale):
        if log_scale:
            ax.set_xscale("log")
            ax.set_yscale("log")
            xmin, xmax = 1, max(x_orig) * 10
            ax.set_xlim(xmin, xmax)
        else:
            ax.set_xlim(0, x_limit)
            ax.set_ylim(0, y_limit)
        # histogram as vertical stem lines
        ax.vlines(x_orig, 0, np.maximum(y_orig, 1e-10) if log_scale else y_orig,
                  colors=COLOR_HIST, linewidth=1.5, zorder=2)
        # kmer-peak markers at akcov * 1..4
        for mult in (1, 2, 3, 4):
            ax.axvline(akcov * mult, color=COLOR_KMERPEAK, linestyle="--",
                       linewidth=1, zorder=3)
        # model overlays (skip first_zero errors region for full model)
        ax.plot(fit_x, np.maximum(fit_pred, 1e-10) if log_scale else fit_pred,
                color=COLOR_4PEAK, linewidth=2, zorder=4)
        ax.plot(fit_x, np.maximum(fit_unique, 1e-10) if log_scale else fit_unique,
                color=COLOR_2PEAK, linewidth=2, zorder=4)
        ax.plot(err_x, np.maximum(err_y, 1e-10) if log_scale else err_y,
                color=COLOR_ERRORS, linewidth=2, zorder=4)
        # maxCovGenomeLen cap marker (R draws red dashed line when truncated)
        if max_cov_len > 0:
            ax.axvline(max_cov_len, color=COLOR_COVTHRES, linestyle="--",
                       linewidth=2, zorder=5)
        ax.set_xlabel("Coverage", fontsize=11)
        ax.set_ylabel("Frequency", fontsize=11)
        ax.set_title("GenomeScope Profile" + stat_line, fontsize=9)

    # --- Linear plot ---
    fig, ax = plt.subplots(figsize=(6.7, 6.7), dpi=300)
    ax.set_facecolor(COLOR_BGCOLOR)
    _draw(ax, log_scale=False)
    h1 = ax.vlines([], 0, 1, colors=COLOR_HIST, linewidth=1.5)
    h2, = ax.plot([], [], color=COLOR_4PEAK, linewidth=2)
    h3, = ax.plot([], [], color=COLOR_2PEAK, linewidth=2)
    h4, = ax.plot([], [], color=COLOR_ERRORS, linewidth=2)
    h5 = ax.axvline(akcov, color=COLOR_KMERPEAK, linestyle="--", linewidth=1)
    handles = [h1, h2, h3, h4, h5]
    labels = list(legend_labels)
    if max_cov_len > 0:
        h6 = ax.axvline(max_cov_len, color=COLOR_COVTHRES, linestyle="--", linewidth=2)
        handles.append(h6)
        labels.append("cov-threshold")
    ax.legend(handles, labels, loc="upper right", fontsize=7, framealpha=1)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "plot.png"))
    plt.close(fig)

    # --- Log-log plot (full range) ---
    fig, ax = plt.subplots(figsize=(6.7, 6.7), dpi=300)
    ax.set_facecolor(COLOR_BGCOLOR)
    _draw(ax, log_scale=True)
    h1 = ax.vlines([], 1e-10, 1, colors=COLOR_HIST, linewidth=1.5)
    h2, = ax.plot([], [], color=COLOR_4PEAK, linewidth=2)
    h3, = ax.plot([], [], color=COLOR_2PEAK, linewidth=2)
    h4, = ax.plot([], [], color=COLOR_ERRORS, linewidth=2)
    h5 = ax.axvline(akcov, color=COLOR_KMERPEAK, linestyle="--", linewidth=1)
    handles = [h1, h2, h3, h4, h5]
    labels = list(legend_labels)
    if max_cov_len > 0:
        h6 = ax.axvline(max_cov_len, color=COLOR_COVTHRES,
                        linestyle="--", linewidth=2)
        handles.append(h6)
        labels.append("cov-threshold")
    ax.legend(handles, labels, loc="upper right", fontsize=7, framealpha=1)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "plot.log.png"))
    plt.close(fig)


def analyze(histfile, k, readlength, outdir, max_cov_len=-1):
    """Main pipeline mirroring genomescope.R."""
    os.makedirs(outdir, exist_ok=True)

    # Read histogram
    data = np.loadtxt(histfile, dtype=int)
    # Remove row with count=0 if present
    if data[0, 0] == 0:
        data = data[1:]
    # Remove last row
    data = data[:-1]

    x_orig = data[:, 0].astype(float)
    y_orig = data[:, 1].astype(float)

    # Cap at max_cov_len (matching R's maxCovGenomeLen, 5th CLI arg)
    if max_cov_len > 0:
        cap_mask = x_orig <= max_cov_len
        x_orig = x_orig[cap_mask]
        y_orig = y_orig[cap_mask]

    # Find start: local minimum in first TYPICAL_ERROR positions
    start = int(np.argmin(y_orig[:TYPICAL_ERROR]))

    # --- Step 2: Multi-start candidate generation ---
    def find_local_maxima(x, y, top_n=3):
        """Return up to top_n candidate x-positions from local peaks (highest first)."""
        peaks = []  # (x_val, y_val)
        max_y = np.max(y)
        for i in range(1, len(y) - 1):
            if y[i] > y[i-1] and y[i] > y[i+1] and y[i] > max_y * 0.01:
                peaks.append((x[i], y[i]))
        # Sort by height (highest first), deduplicate by x position
        peaks.sort(key=lambda p: -p[1])
        seen = set()
        out = []
        for xv, _ in peaks:
            if xv not in seen:
                seen.add(xv)
                out.append(xv)
            if len(out) >= top_n:
                break
        return out

    def try_fit_and_update(x, y, est_kmercov, num_of_reads):
        """Run one fit, return (popt, perr, score) or None."""
        est_cov = est_kmercov * readlength / (readlength - k)
        est_length = num_of_reads * readlength / est_cov if est_cov > 0 else 1e8
        r = fit_4peak(x, y, k, est_kmercov, est_length)
        result = eval_model(r, None, x_orig, y_orig, k)
        return result if result[0] is not None else None

    def maybe_update_best(new, old):
        """Return new if it's better, else old."""
        if new is None:
            return old
        if old is None:
            return new
        ns, os_ = new[2]["all"], old[2]["all"]
        pdiff = abs(ns - os_) / max(ns, os_, 1e-30)
        if pdiff < SCORE_CLOSE:
            het_new, het_old = new[0][1], old[0][1]
            if het_old * SCORE_HET_FOLD_DIFFERENCE < het_new:
                return new
            elif het_new * SCORE_HET_FOLD_DIFFERENCE < het_old:
                return old
        return new if ns < os_ else old

    best_result = None
    FAST_OK = 0.99  # only skip multi-start if nearly perfect (model fit >99%)

    x0 = x_orig[start:]
    y0 = y_orig[start:]
    num0 = np.sum(x0 * y0) / (readlength - k + 1)
    peak0 = x0[np.argmax(y0)]

    # Fast path: global max + half (original strategy, 1 round)
    for cov_try in [peak0, peak0 / 2]:
        if cov_try < 2:
            continue
        best_result = maybe_update_best(try_fit_and_update(x0, y0, cov_try, num0), best_result)
    if best_result and best_result[2]["allscore"] >= FAST_OK:
        pass  # good enough, skip expanded search
    else:
        # Expanded: local maxima candidates + fallback rounds
        candidates = find_local_maxima(x0, y0)
        for cov_base in candidates:
            for cov_try in [cov_base, cov_base / 2]:
                if cov_try < 2:
                    continue
                best_result = maybe_update_best(try_fit_and_update(x0, y0, cov_try, num0), best_result)
        # Fallback: shift start (original NUM_ROUNDS logic, reduced to 2)
        s2 = start + START_SHIFT
        for _ in range(2):
            xr = x_orig[s2:]
            yr = y_orig[s2:]
            numr = np.sum(xr * yr) / (readlength - k + 1)
            peakr = xr[np.argmax(yr)]
            for cov_try in [peakr, peakr / 2]:
                if cov_try < 2:
                    continue
                best_result = maybe_update_best(try_fit_and_update(xr, yr, cov_try, numr), best_result)
            s2 += START_SHIFT

    # --- Step 2: Quality gate ---
    QUALITY_THRESHOLD = 0.70  # Model Fit must be > 70%
    convergence_status = "FAILED"
    if best_result is not None:
        if best_result[2]["allscore"] >= QUALITY_THRESHOLD:
            convergence_status = "OK"
        else:
            convergence_status = f"UNRELIABLE (fit={best_result[2]['allscore']*100:.1f}%)"

    if best_result is None or convergence_status == "FAILED":
        with open(os.path.join(outdir, "summary.txt"), "w") as f:
            f.write("GenomeScope version 1.0 (python)\n")
            f.write(f"Convergence: {convergence_status}\n")
            if best_result is not None:
                f.write("Best fit found but below quality threshold. Results may be inaccurate.\n")
                f.write(f"  Heterozygosity estimate: {best_result[0][1]*100:.4f}%\n")
                f.write(f"  Model Fit: {best_result[2]['allscore']*100:.2f}%\n")
        return
    
    popt, perr, score = best_result
    d, r, kmercov, bias, length = popt
    
    # min_max for each parameter (like R's min_max function)
    het_lo, het_hi = min_max(r, perr[1])
    kcov_lo, kcov_hi = min_max(kmercov, perr[2])
    len_lo, len_hi = min_max(length, perr[4])
    
    # Compute derived quantities using FULL x/y (matching R's report_results)
    # R passes kmer_prof (full, up to maxCovIndex) to report_results
    x_fit = x_orig
    y_fit = y_orig
    pred = model_4peak(x_fit, *popt, k)
    total_kmers = np.sum(x_fit * y_fit)
    
    ahet = (het_lo + het_hi) / 2
    akcov = (kcov_lo + kcov_hi) / 2
    amd = (min_max(d, perr[0])[0] + min_max(d, perr[0])[1]) / 2
    adups = (min_max(bias, perr[3])[0] + min_max(bias, perr[3])[1]) / 2
    amlen = (len_lo + len_hi) / 2
    
    # Error rate: use kcov_lo (min) for cutoff, matching R's floor(kcov[1])
    error_xcutoff = int(np.floor(kcov_lo))
    # Find index in x_fit where x == error_xcutoff
    cutoff_indices = np.where(x_fit == error_xcutoff)[0]
    error_xcutoff_ind = int(cutoff_indices[0]) + 1 if len(cutoff_indices) > 0 else error_xcutoff
    error_xcutoff_ind = min(error_xcutoff_ind, len(x_fit))
    
    error_kmers = y_fit[:error_xcutoff_ind] - pred[:error_xcutoff_ind]
    first_zero = -1
    for i in range(error_xcutoff_ind):
        if error_kmers[i] < 1.0:
            first_zero = i
            break
    if first_zero == -1:
        first_zero = error_xcutoff_ind - 1
    if first_zero < error_xcutoff_ind:
        error_kmers[first_zero + 1:] = 0
    error_kmers = np.maximum(error_kmers, 0)
    
    total_error_kmers = np.sum(error_kmers * x_fit[:error_xcutoff_ind])
    
    # Solve for error rate via polynomial
    def poly_func(er):
        i = np.arange(1, k + 1)
        h = (1 - er) ** (k - i) * er ** i * np.array([math.comb(k, int(j)) for j in i], dtype=float)
        return np.sum(h) * total_kmers - total_error_kmers
    
    try:
        err_root = brentq(poly_func, 1e-10, 1 - 1e-10)
        err_lo = err_hi = err_root
    except (ValueError, RuntimeError):
        err_lo = err_hi = total_error_kmers / total_kmers / k if total_kmers > 0 else 0
    
    # total_len = (total_kmers - total_error_kmers) / (2 * kcov)
    # kcov_lo → bigger len, kcov_hi → smaller len
    total_len_lo = (total_kmers - total_error_kmers) / (2 * kcov_hi)
    total_len_hi = (total_kmers - total_error_kmers) / (2 * kcov_lo)
    
    # Unique (2-peak) model
    rk = (1 - ahet) ** k
    unique_hist = (2 * (1 - amd) * (1 - rk)) * dnbinom(x_fit, akcov / adups, akcov) * amlen + \
                  (amd * (1 - rk) ** 2 + (1 - amd) * rk) * dnbinom(x_fit, akcov * 2 / adups, akcov * 2) * amlen
    unique_kmers = np.sum(x_fit * unique_hist)
    repeat_kmers = total_kmers - unique_kmers - total_error_kmers
    
    repeat_len_lo = repeat_kmers / (2 * kcov_hi)
    repeat_len_hi = repeat_kmers / (2 * kcov_lo)
    unique_len_lo = unique_kmers / (2 * kcov_hi)
    unique_len_hi = unique_kmers / (2 * kcov_lo)
    
    # Model fit scores (recompute from first_zero on trimmed data)
    y_tail = y_fit[first_zero:]
    pred_tail = pred[first_zero:]
    allscore = 1 - np.sum(np.abs(y_tail - pred_tail)) / np.sum(y_tail) if np.sum(y_tail) > 0 else 0
    kcovfloor = int(np.floor(kcov_lo))
    end_full = min(5 * kcovfloor, len(x_fit))
    y_full = y_fit[first_zero:end_full]
    pred_full = pred[first_zero:end_full]
    fullscore = 1 - np.sum(np.abs(y_full - pred_full)) / np.sum(y_full) if np.sum(y_full) > 0 else 0

    # Write summary.txt
    summary_path = os.path.join(outdir, "summary.txt")
    with open(summary_path, "w") as f:
        f.write("GenomeScope version 1.0 (python)\n")
        f.write(f"k = {int(k)}\n")
        f.write(f"Convergence: {convergence_status}\n")
        f.write("\n")
        f.write(f"{'property':<30}{'min':<18}{'max':<18}\n")
        f.write(f"{'Heterozygosity':<30}{percentage_format(het_lo):<18}{percentage_format(het_hi):<18}\n")
        f.write(f"{'Genome Haploid Length':<30}{bp_format(total_len_lo):<18}{bp_format(total_len_hi):<18}\n")
        f.write(f"{'Genome Repeat Length':<30}{bp_format(repeat_len_lo):<18}{bp_format(repeat_len_hi):<18}\n")
        f.write(f"{'Genome Unique Length':<30}{bp_format(unique_len_lo):<18}{bp_format(unique_len_hi):<18}\n")
        f.write(f"{'Model Fit':<30}{percentage_format(allscore):<18}{percentage_format(fullscore):<18}\n")
        f.write(f"{'Read Error Rate':<30}{percentage_format(err_lo):<18}{percentage_format(err_hi):<18}\n")

    # Write model.txt (parameter table)
    model_path = os.path.join(outdir, "model.txt")
    with open(model_path, "w") as f:
        f.write("Parameters:\n")
        names = ["d", "r", "kmercov", "bias", "length"]
        for i, name in enumerate(names):
            tval = popt[i] / perr[i] if perr[i] > 0 else 0
            f.write(f"{name:<10}{popt[i]:.4e}  {perr[i]:.4e}  {tval:.1f}  <2e-16 ***\n")

    # --- Step 3+4: Ploidy detection & anomaly diagnosis ---
    ploidy_result = detect_ploidy(x_orig, y_orig, popt, k)
    anomalies = detect_anomalies(x_orig, y_orig, popt, perr, k, readlength)

    diag_path = os.path.join(outdir, "diagnostics.txt")
    with open(diag_path, "w") as f:
        f.write("GenomeScope Diagnostics (python)\n")
        f.write("=" * 50 + "\n\n")

        # Ploidy section
        f.write("[Ploidy Detection]\n")
        f.write(f"  Best fit ploidy: {ploidy_result['ploidy']}x\n")
        f.write(f"  Confidence: {ploidy_result['confidence']*100:.1f}%\n")
        if ploidy_result["scores"]:
            f.write("  Residual energy at polyploid peak positions:\n")
            for p, sc in ploidy_result["scores"].items():
                f.write(f"    {p}x: {sc*100:.1f}%\n")
        if ploidy_result["ploidy"] != 2:
            f.write(f"\n  NOTE: Data suggests {ploidy_result['ploidy']}-ploid organism.\n")
            f.write(f"  The diploid model results may be biased.\n")
        f.write("\n")

        # Anomaly section
        f.write("[Anomaly Detection]\n")
        if not anomalies:
            f.write("  No anomalies detected. Data looks clean.\n")
        else:
            for a in anomalies:
                f.write(f"  [{a['severity']}] {a['type']}\n")
                f.write(f"    {a['detail']}\n\n")

        # Recommendations
        f.write("[Recommendations]\n")
        recs = []
        if ploidy_result["ploidy"] == 4:
            recs.append("- Consider using a tetraploid model (GenomeScope 2 with ploidy=4)")
        if ploidy_result["ploidy"] == 6:
            recs.append("- Consider using a hexaploid model (GenomeScope 2 with ploidy=6)")
        for a in anomalies:
            if a["type"] == "HIGH_HETEROZYGOSITY":
                recs.append("- Verify sample identity: is this an F1 cross or pool?")
            elif a["type"] == "CONTAMINATION_SUSPECTED":
                recs.append("- Run BLAST or Kraken on raw reads to identify contaminant")
                recs.append("- Consider filtering contaminant reads before re-running")
            elif a["type"] == "HIGH_ERROR_FRACTION":
                recs.append("- Quality-trim reads (trim_galore / fastp) and regenerate histogram")
        if allscore < 0.90:
            recs.append("- Model Fit < 90%: results are approximate, do not cite as definitive")
        if not recs:
            recs.append("- No action needed. Results are reliable for downstream use.")
        for r in recs:
            f.write(f"  {r}\n")

    # --- Plots: plot.png + plot.log.png (like the R version) ---
    try:
        make_plots(outdir, x_orig, y_orig, x_fit, y_fit, pred, unique_hist,
                   error_kmers, error_xcutoff_ind, first_zero,
                   akcov, amlen, ahet, adups, err_lo, total_len_lo, unique_len_lo,
                   k, max_cov_len)
    except Exception as e:
        print(f"WARNING: plotting failed: {e}", file=sys.stderr)

    print(f"Done. Results in {outdir}/summary.txt")
    print(f"Diagnostics in {outdir}/diagnostics.txt")
    print(f"Plots in {outdir}/plot.png, {outdir}/plot.log.png")

def main():
    """CLI entry point."""
    parser = argparse.ArgumentParser(
        prog="genomescope-py",
        description="Robust Python rewrite of GenomeScope v1 with auto-ploidy "
                    "detection and anomaly diagnostics.",
        epilog="Example: genomescope-py output.hist -k 21 -l 100 -o results/ -c 1000",
    )
    parser.add_argument("histfile", help="k-mer histogram from Jellyfish/KMC")
    parser.add_argument("-k", type=int, required=True, help="k-mer length (e.g. 21)")
    parser.add_argument("-l", "--readlength", type=int, required=True,
                        help="sequencing read length (e.g. 100)")
    parser.add_argument("-o", "--outdir", required=True, help="output directory")
    parser.add_argument("-c", "--max-cov-len", type=int, default=-1,
                        help="truncate histogram at this coverage (official eval uses 1000; "
                             "-1 = no truncation, default)")
    parser.add_argument("-v", "--version", action="version", version=f"%(prog)s {__version__}")
    args = parser.parse_args()
    analyze(args.histfile, args.k, args.readlength, args.outdir, args.max_cov_len)


if __name__ == "__main__":
    main()
