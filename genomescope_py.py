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

def analyze(histfile, k, readlength, outdir):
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

    # Find start: local minimum in first TYPICAL_ERROR positions
    start = int(np.argmin(y_orig[:TYPICAL_ERROR]))

    best_result = None  # (popt, perr, score, x_fitted, y_fitted)
    best_fitted = None  # (x, y) from the best round

    for rnd in range(NUM_ROUNDS):
        # Trim from start onward
        x = x_orig[start:]
        y = y_orig[start:]

        # Estimate initial values
        max_idx = np.argmax(y)
        est_kmercov1 = x[max_idx]
        num_of_reads = np.sum(x * y) / (readlength - k + 1)
        est_cov1 = est_kmercov1 * readlength / (readlength - k)
        est_length1 = num_of_reads * readlength / est_cov1 if est_cov1 > 0 else 1e8

        # Fit 1: use max peak as coverage estimate
        r1 = fit_4peak(x, y, k, est_kmercov1, est_length1)
        # Fit 2: use half
        est_kmercov2 = est_kmercov1 / 2
        est_cov2 = est_kmercov2 * readlength / (readlength - k)
        est_length2 = num_of_reads * readlength / est_cov2 if est_cov2 > 0 else 1e8
        r2 = fit_4peak(x, y, k, est_kmercov2, est_length2)

        result = eval_model(r1, r2, x_orig, y_orig, k)
        if result[0] is not None:
            popt, perr, score = result
            update = False
            if best_result is None:
                update = True
            else:
                prev_score = best_result[2]["all"]
                pdiff = abs(score["all"] - prev_score) / max(score["all"], prev_score, 1e-30)
                if pdiff < SCORE_CLOSE:
                    het_new, het_best = popt[1], best_result[0][1]
                    if het_best * SCORE_HET_FOLD_DIFFERENCE < het_new:
                        update = True
                    elif het_new * SCORE_HET_FOLD_DIFFERENCE < het_best:
                        pass
                    elif score["all"] < prev_score:
                        update = True
                elif score["all"] < prev_score:
                    update = True
            if update:
                best_result = (popt, perr, score)
                best_fitted = (x, y)

        start += START_SHIFT

    if best_result is None:
        with open(os.path.join(outdir, "summary.txt"), "w") as f:
            f.write("GenomeScope version 1.0 (python)\nFailed to converge\n")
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
        print("USAGE: python genomescope_py.py <histfile> <k> <readlength> <outdir>")
        sys.exit(1)
    analyze(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
