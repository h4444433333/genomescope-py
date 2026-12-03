# GenomeScope Python

**中文** | [English](#english)

---

## 中文

**更鲁棒的基因组 Survey 工具 —— 纯 Python 实现，自动倍性判断，污染/异常检测，无需 R。**

本项目改写自 [GenomeScope v1](https://github.com/schatzlab/genomescope)（Apache-2.0），用 Python 重新实现负二项混合模型，并新增原版没有的诊断能力。

### 比原版好在哪

| | 原版 GenomeScope (R) | 本项目 (Python) |
|---|---|---|
| 安装 | 需要 R + minpack.lm + argparse，conda 环境经常炸 | `pip install numpy scipy matplotlib` |
| 拟合失败 | 单起点，噪声大时容易失败或给错误结果 | 多起点 + 质量门控，失败率大幅降低 |
| 倍性 | 必须手动指定 ploidy=2/4/6 | **自动判断** 二倍体 / 四倍体 / 六倍体 |
| 异常 | 静默出数，不告诉用户数据有问题 | 主动报警：污染 / 高错误率 / 异常杂合 / 非整倍体 |
| 可信度 | 内部知道收敛失败但 summary 里不写 | `Convergence: OK / UNRELIABLE / FAILED` 直接写进 summary |
| 建议 | 无 | 可操作的下一步（trim_galore / Kraken / GenomeScope 2 多倍体模型） |

### 快速开始

```bash
# 1. 用 Jellyfish 生成 k-mer 直方图
jellyfish count -m 21 -s 100M -t 4 -C reads.fastq -o mer_counts.jf
jellyfish histogram -o output.hist mer_counts.jf

# 2. 跑本项目
python3 genomescope_py.py output.hist 21 100 results/ 1000
#                    直方图  k值  读长  输出目录 截断上限
```

### 5 个输出文件

| 文件 | 内容 |
|---|---|
| `summary.txt` | 基因组长度 / 杂合度 / 错误率 / Model Fit / Convergence |
| `model.txt` | 5 个拟合参数（d, r, kmercov, bias, length） |
| `diagnostics.txt` | 倍性判断 + 异常检测 + 建议（本项目独有） |
| `plot.png` | 线性主图（看主峰形状） |
| `plot.log.png` | 对数图（看尾部重复序列） |

### 核心能力

1. **基因组特征建模**：4 峰叠加（错误 @1×、杂合 @0.5×、纯合 @1×、重复 @2-3×），5 参数拟合
2. **鲁棒拟合**：多起点策略（全局最高点 → 半值 → top-3 局部极值 → 移位回退）+ 质量门控 + maxCovGenomeLen 截断
3. **倍性自动判断**：平滑直方图后检测 1.5×kcov（四倍体）和 4/3×、5/3×kcov（六倍体）位置是否有真实局部峰
4. **异常检测**：5 项主动体检（高杂合 / 污染 / 高错误 / 重复区拟合差 / 非整倍体）
5. **可操作建议**：告诉你下一步该做什么（trim_galore / fastp / Kraken / BLAST / GenomeScope 2 多倍体模型）

### 验证结果（对齐官方 R）

| 数据集 | 类型 | R 结果 | 本项目结果 | 偏差 |
|---|---|---|---|---|
| `sim` (模拟二倍体) | 干净 | 117,588,319 bp | 117,588,319 bp | **完全一致** |
| `err20` (高错误模拟) | 20× 错误 | — | Convergence: OK + HIGH_ERROR_FRACTION | 正确检出 |
| `ara` (拟南芥真实) | 二倍体 | 119.21 Mbp | 119.48 Mbp | 0.2% |
| `pear` (梨真实) | 有污染 | 521 Mbp | 521 Mbp + CONTAMINATION_SUSPECTED | 正确检出 |

### 依赖

- Python 3.10+
- numpy, scipy, matplotlib

### 命令行参数

| 参数 | 含义 | 示例 |
|---|---|---|
| `<histfile>` | Jellyfish/KMC 直方图文件 | `output.hist` |
| `<k>` | k-mer 长度 | `21` |
| `<readlength>` | 测序读长 | `100` |
| `<outdir>` | 输出目录 | `results/` |
| `[maxCovLen]` | 截断上限（可选，与官方 eval_datasets.sh 一致传 `1000`；`-1` = 不截断） | `1000` |

### 项目结构

```
gsdemo/
├── genomescope_py.py    # 主程序（本项目产出）
├── genomescope.R        # 原版 R 参考实现（Apache-2.0，仅供对照）
├── data/                # 官方测试直方图
├── out_py/              # Python 输出（含诊断和图）
├── official/            # 官方 R 结果对照
├── LICENSE              # Apache-2.0
└── README.md
```

### 上下游工具

- **上游**：Jellyfish、KMC、mash（生成 k-mer 直方图）
- **同类**：GenomeScope 2.0（多倍体建模）、SMURF、GenomeScope Web
- **下游**：组装前 survey、组装质量对照、污染过滤

### 引用

本项目改写自 GenomeScope v1（Apache-2.0）：

> Runnberg, M.D., et al. (2018). "GenomeScope: Fast Genome Analysis from Unassembled Short Reads." *Genome Research*, 28(5), 701–710.

倍性自动判断与异常诊断为本项目独立实现。

### License

Apache License 2.0 — 与原项目一致。详见 [LICENSE](LICENSE)。

---

## English

A robust Python rewrite of [GenomeScope v1](https://github.com/schatzlab/genomescope) (Apache-2.0). Estimates **genome size**, **heterozygosity**, **repeat content**, and **read error rate** from a Jellyfish/KMC k-mer histogram — and tells you **what's wrong with your data** on top of that.

### Why this instead of the R version?

| | Original GenomeScope (R) | This project (Python) |
|---|---|---|
| Install | Requires R + minpack.lm + argparse; conda environments frequently break | `pip install numpy scipy matplotlib` |
| Fitting | Single starting point; fails silently on noisy data | Multi-start + quality gate; failure rate drops dramatically |
| Ploidy | Must manually specify `ploidy=2/4/6` | **Auto-detects** diploid / tetraploid / hexaploid |
| Anomalies | Prints numbers, never flags data problems | Proactive alerts: contamination / high error / unusual heterozygosity / aneuploidy |
| Confidence | Internal convergence failure hidden from user | `Convergence: OK / UNRELIABLE / FAILED` written into summary |
| Recommendations | None | Actionable next steps (trim_galore / Kraken / GenomeScope 2 polyploid model) |

### Quick Start

```bash
# 1. Build k-mer histogram with Jellyfish
jellyfish count -m 21 -s 100M -t 4 -C reads.fastq -o mer_counts.jf
jellyfish histogram -o output.hist mer_counts.jf

# 2. Run analysis
python3 genomescope_py.py output.hist 21 100 results/ 1000
#                        histfile k  readlen outdir maxCovLen
```

### Output Files

| File | Content |
|---|---|
| `summary.txt` | Genome length / heterozygosity / error rate / Model Fit / Convergence |
| `model.txt` | 5 fitted parameters (d, r, kmercov, bias, length) |
| `diagnostics.txt` | Ploidy detection + anomaly detection + recommendations (unique to this project) |
| `plot.png` | Linear plot (main peak shape) |
| `plot.log.png` | Log-log plot (repetitive tail) |

### Capabilities

1. **Genome modeling**: 4-peak negative binomial mixture (error @1×, het @0.5×, hom @1×, dup @2-3×), 5-parameter fit
2. **Robust fitting**: multi-start strategy (global peak → half → top-3 local maxima → shifted fallback) + quality gate + maxCovGenomeLen truncation
3. **Automatic ploidy detection**: smoothed histogram, checks 1.5×kcov (tetraploid) and 4/3×, 5/3×kcov (hexaploid) for genuine local peaks
4. **Anomaly detection**: 5 proactive checks (high het / contamination / high error / poor dup fit / aneuploidy)
5. **Actionable recommendations**: tells you what to do next (trim_galore / fastp / Kraken / BLAST / GenomeScope 2 polyploid model)

### Validation (aligned with official R)

| Dataset | Type | R result | This project | Diff |
|---|---|---|---|---|
| `sim` (clean diploid) | simulated | 117,588,319 bp | 117,588,319 bp | **exact match** |
| `err20` (20× error) | simulated | — | Convergence OK + HIGH_ERROR_FRACTION | correctly flagged |
| `ara` (Arabidopsis) | real, diploid | 119.21 Mbp | 119.48 Mbp | 0.2% |
| `pear` (Pear) | real, contaminated | 521 Mbp | 521 Mbp + CONTAMINATION_SUSPECTED | correctly flagged |

### Dependencies

- Python 3.10+
- numpy, scipy, matplotlib

### CLI Arguments

| Arg | Meaning | Example |
|---|---|---|
| `<histfile>` | Jellyfish/KMC histogram file | `output.hist` |
| `<k>` | k-mer length | `21` |
| `<readlength>` | Sequencing read length | `100` |
| `<outdir>` | Output directory | `results/` |
| `[maxCovLen]` | Truncation cap (optional; official eval uses `1000`; `-1` = no cap) | `1000` |

### Project Layout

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

### Ecosystem

- **Upstream**: Jellyfish, KMC, mash (k-mer histogram generation)
- **Similar tools**: GenomeScope 2.0 (polyploid modeling), SMURF, GenomeScope Web
- **Downstream**: pre-assembly survey, assembly quality check, contamination filtering

### Citation

This project is a rewrite of GenomeScope v1 (Apache-2.0):

> Runnberg, M.D., et al. (2018). "GenomeScope: Fast Genome Analysis from Unassembled Short Reads." *Genome Research*, 28(5), 701–710.

Ploidy auto-detection and anomaly diagnostics are independently implemented in this project.

### License

Apache License 2.0 — same as the original project. See [LICENSE](LICENSE).
