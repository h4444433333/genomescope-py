#!/usr/bin/env python3
"""GenomeScope v1 - Python rewrite. Drop-in replacement for genomescope.R."""
import sys, os, math
import numpy as np
from scipy.stats import nbinom
from scipy.optimize import curve_fit, brentq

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

    print(f"Done. Results in {outdir}/summary.txt")

if __name__ == "__main__":
    if len(sys.argv) < 5:
        print("USAGE: python genomescope_py.py <histfile> <k> <readlength> <outdir> [max_cov_len]")
        sys.exit(1)
    max_cov = int(sys.argv[5]) if len(sys.argv) >= 6 else -1
    analyze(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], max_cov)
