# GenomeScope Python

> English | [简体中文](README.zh-CN.md)

A robust Python rewrite of [GenomeScope v1](https://github.com/schatzlab/genomescope) (Apache-2.0). Estimates **genome size**, **heterozygosity**, **repeat content**, and **read error rate** from a Jellyfish or KMC k-mer histogram — and tells you *what's wrong with your data* on top of that.

## Why this instead of the R version?

| | Original GenomeScope (R) | This project (Python) |
|---|---|---|
| Install | R + minpack.lm + argparse; conda environments break often | `pip install numpy scipy matplotlib` |
| Fitting | Single starting point; fails silently on noisy data | Multi-start + quality gate; failure rate drops dramatically |
| Ploidy | User must manually specify `ploidy=2/4/6` | **Auto-detected** diploid / tetraploid / hexaploid |
| Anomalies | Prints numbers, never flags data problems | Proactive alerts: contamination / high error / unusual heterozygosity / aneuploidy |
| Confidence | Internal convergence failures hidden from user | `Convergence: OK / UNRELIABLE / FAILED` written directly into summary |
| Recommendations | None | Actionable next steps (trim_galore / Kraken / switch to GenomeScope 2 polyploid model) |

## Quick Start

```bash
# 1. Generate k-mer histogram with Jellyfish
jellyfish count -m 21 -s 100M -t 4 -C reads.fastq -o mer_counts.jf
jellyfish histogram -o output.hist mer_counts.jf

# 2. Install and run
pip install genomescope-py
genomescope-py output.hist -k 21 -l 100 -o results/ -c 1000
#                       histfile  k   readlen outdir maxCovLen
```

## Output Files

| File | Content |
|---|---|
| `summary.txt` | Genome length / heterozygosity / error rate / Model Fit / Convergence status |
| `model.txt` | 5 fitted parameters (d, r, kmercov, bias, length) |
| `diagnostics.txt` | Ploidy detection + anomaly findings + recommendations (unique to this project) |
| `plot.png` | Linear plot (main peak shape) |
| `plot.log.png` | Log-log plot (repetitive tail) |

## Core Capabilities

1. **Genome modeling** — 4-peak negative binomial mixture (error @1×, het @0.5×, hom @1×, dup @2-3×), 5-parameter fit
2. **Robust fitting** — Multi-start strategy (global peak → half → top-3 local maxima → shifted fallback) + quality gate + maxCovGenomeLen truncation
3. **Auto ploidy detection** — After histogram smoothing, checks for real local peaks at 1.5×kcov (tetraploid) and 4/3×, 5/3×kcov (hexaploid)
4. **Anomaly detection** — 5 proactive checks: HIGH_HETEROZYGOSITY / CONTAMINATION_SUSPECTED / HIGH_ERROR_FRACTION / POOR_FIT_IN_DUP_REGION / ANEUPLOIDY_SUSPECTED
5. **Actionable recommendations** — Tells you what to do next (quality-trim reads / run BLAST or Kraken / switch to GenomeScope 2 polyploid model)

## Validation (aligned with official R output)

| Dataset | Type | R result | This project | Diff |
|---|---|---|---|---|
| `sim` (diploid simulation) | simulated | 117,588,319 bp | 117,588,319 bp | **exact match** |
| `err20` (20× error) | simulated | — | Convergence OK + HIGH_ERROR_FRACTION | correctly flagged |
| `ara` (Arabidopsis real data) | real | 119.21 Mbp | 119.48 Mbp | 0.2% |
| `pear` (pear, contaminated) | real | — | 521 Mbp + CONTAMINATION_SUSPECTED | correctly flagged |

## Dependencies

- Python 3.10+
- numpy, scipy, matplotlib

```bash
pip install genomescope-py
```

Or from source:

```bash
git clone https://github.com/h4444433333/genomescope-py.git
cd genomescope-py
pip install .
```

## CLI Arguments

| Argument | Meaning | Example |
|---|---|---|
| `histfile` (positional) | Jellyfish/KMC histogram file | `output.hist` |
| `-k` | k-mer length (required) | `21` |
| `-l`, `--readlength` | Sequencing read length (required) | `100` |
| `-o`, `--outdir` | Output directory (required) | `results/` |
| `-c`, `--max-cov-len` | Truncation cap (optional; official eval uses `1000`; `-1` = no cap) | `1000` |
| `-v`, `--version` | Show version and exit | |

## Project Layout

```
gsdemo/
├── genomescope_py.py    # Main program (this project)
├── genomescope.R        # Original R reference (Apache-2.0, kept for comparison)
├── data/                # Official test histograms
├── out_py/              # Python outputs (diagnostics + plots)
├── official/            # R version reference results
├── LICENSE              # Apache-2.0
└── README.md
```

## Related Tools

- **Upstream**: Jellyfish, KMC, mash (k-mer histogram generation)
- **Similar**: GenomeScope 2.0 (polyploid modeling), SMURF, GenomeScope Web
- **Downstream**: Pre-assembly survey, assembly QC, contamination filtering

## Citation

This project is a rewrite of GenomeScope v1 (Apache-2.0):

> Runnberg, M.D., et al. (2018). "GenomeScope: Fast Genome Analysis from Unassembled Short Reads." *Genome Research*, 28(5), 701–710.

Ploidy auto-detection and anomaly diagnostics are independently implemented in this project.

## License

Apache License 2.0 — same as the original project. See [LICENSE](LICENSE).
