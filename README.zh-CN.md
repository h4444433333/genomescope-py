# GenomeScope Python

> [English](README.md) | 简体中文

更鲁棒的基因组 Survey 工具 —— 纯 Python 实现，自动倍性判断，污染/异常检测，无需 R。

本项目改写自 [GenomeScope v1](https://github.com/schatzlab/genomescope)（Apache-2.0），用 Python 重新实现负二项混合模型，并新增原版没有的诊断能力。

## 比原版好在哪

| | 原版 GenomeScope (R) | 本项目 (Python) |
|---|---|---|
| 安装 | 需要 R + minpack.lm + argparse，conda 环境经常炸 | `pip install numpy scipy matplotlib` 三行搞定 |
| 拟合 | 单起点，噪声大时容易失败或给出错误结果 | 多起点 + 质量门控，失败率大幅降低 |
| 倍性 | 必须手动指定 `ploidy=2/4/6` | **自动判断** 二倍体 / 四倍体 / 六倍体 |
| 异常 | 静默出数，不告诉用户数据有问题 | 主动报警：污染 / 高错误率 / 异常杂合 / 非整倍体 |
| 可信度 | 内部收敛失败但 summary 里不写 | `Convergence: OK / UNRELIABLE / FAILED` 直接写进 summary |
| 建议 | 无 | 可操作的下一步（trim_galore / Kraken / 换多倍体模型） |

## 快速开始

```bash
# 1. 用 Jellyfish 生成 k-mer 直方图
jellyfish count -m 21 -s 100M -t 4 -C reads.fastq -o mer_counts.jf
jellyfish histogram -o output.hist mer_counts.jf

# 2. 安装与运行
pip install genomescope-py
genomescope-py output.hist -k 21 -l 100 -o results/ -c 1000
#                       直方图  k   读长  输出目录 截断上限
```

## 5 个输出文件

| 文件 | 内容 |
|---|---|
| `summary.txt` | 基因组长度 / 杂合度 / 错误率 / Model Fit / Convergence |
| `model.txt` | 5 个拟合参数（d, r, kmercov, bias, length） |
| `diagnostics.txt` | 倍性判断 + 异常检测 + 建议（本项目独有） |
| `plot.png` | 线性主图（看主峰形状） |
| `plot.log.png` | 对数图（看尾部重复序列） |

## 核心能力

1. **基因组特征建模** — 4 峰叠加（错误 @1×、杂合 @0.5×、纯合 @1×、重复 @2-3×），5 参数拟合
2. **鲁棒拟合** — 多起点策略（全局最高点 → 半值 → top-3 局部极值 → 移位回退）+ 质量门控 + maxCovGenomeLen 截断
3. **倍性自动判断** — 平滑直方图后检测 1.5×kcov（四倍体）和 4/3×、5/3×kcov（六倍体）位置是否有真实局部峰
4. **异常检测** — 5 项主动体检：HIGH_HETEROZYGOSITY / CONTAMINATION_SUSPECTED / HIGH_ERROR_FRACTION / POOR_FIT_IN_DUP_REGION / ANEUPLOIDY_SUSPECTED
5. **可操作建议** — 告诉你下一步做什么（quality-trim / 跑 BLAST 或 Kraken / 换 GenomeScope 2 多倍体模型）

## 验证结果（对齐官方 R 输出）

| 数据集 | 类型 | R 版结果 | 本项目 | 偏差 |
|---|---|---|---|---|
| `sim` (模拟二倍体) | 合成 | 117,588,319 bp | 117,588,319 bp | **完全一致** |
| `err20` (20× 高错误) | 合成 | — | Convergence OK + HIGH_ERROR_FRACTION | 正确检出 |
| `ara` (拟南芥真实数据) | 真实 | 119.21 Mbp | 119.48 Mbp | 0.2% |
| `pear` (梨，有污染) | 真实 | — | 521 Mbp + CONTAMINATION_SUSPECTED | 正确检出 |

## 依赖

- Python 3.10+
- numpy, scipy, matplotlib

```bash
pip install genomescope-py
```

从源码安装：

```bash
git clone https://github.com/h4444433333/genomescope-py.git
cd genomescope-py
pip install .
```

## 命令行参数

| 参数 | 含义 | 示例 |
|---|---|---|
| `histfile`（位置参数） | Jellyfish/KMC 直方图文件 | `output.hist` |
| `-k` | k-mer 长度（必填） | `21` |
| `-l`, `--readlength` | 测序读长（必填） | `100` |
| `-o`, `--outdir` | 输出目录（必填） | `results/` |
| `-c`, `--max-cov-len` | 截断上限（可选，官方评测用 `1000`；`-1` 不截断） | `1000` |
| `-v`, `--version` | 显示版本号 | |

## 项目结构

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

## 上下游工具

- **上游**：Jellyfish、KMC、mash（生成 k-mer 直方图）
- **同类**：GenomeScope 2.0（多倍体建模）、SMURF、GenomeScope Web
- **下游**：组装前 survey、组装质量对照、污染过滤

## 引用与致谢

本项目改写自 GenomeScope v1（Apache-2.0）：

> Runnberg, M.D., et al. (2018). "GenomeScope: Fast Genome Analysis from Unassembled Short Reads." *Genome Research*, 28(5), 701–710.

倍性自动判断与异常诊断为本项目独立实现。

## 许可

Apache License 2.0 —— 与原项目一致。详见 [LICENSE](LICENSE)。
