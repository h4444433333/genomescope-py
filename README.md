# GenomeScope Python

**基于 k-mer 直方图的基因组 Survey 工具——纯 Python 实现，自动倍性判断，污染与非整倍体检测。**

A robust Python rewrite of [GenomeScope v1](https://github.com/schatzlab/genomescope) (Apache-2.0). Estimates **genome size**, **heterozygosity rate**, **repeat content**, and **read error rate** from a Jellyfish or KMC k-mer histogram — and tells you *what's wrong with your data* on top of that.

---

## 为什么用它，而不是原版 R

| 场景 | 原版 GenomeScope (R) | 本项目 (Python) |
|---|---|---|
| 安装 | 需要 R + minpack.lm + argparse，conda 环境常炸 | `pip install numpy scipy matplotlib` |
| 拟合失败 | 单起点，噪声数据容易陷入局部最优 | 多起点 + 质量门控，失败率显著下降 |
| 倍性判断 | 必须手动指定 `ploidy=2/4/6` | **自动检测**二倍体 / 四倍体 / 六倍体信号 |
| 数据异常 | 静默出数，不告诉你数据有问题 | **主动报警**：污染 / 高错误率 / 非整倍体 / 高杂合 |
| 结果可信度 | 无 | `Convergence: OK / UNRELIABLE / FAILED` 直接写进 summary |
| 建议 | 无 | 每种异常给出可操作的下一步（trim_galore / Kraken / 换模型…） |

---

## 快速开始

```bash
# 1. 从测序数据生成 k-mer 直方图（用 Jellyfish）
jellyfish count -m 21 -s 100M -t 4 -C reads.fastq -o mer_counts.jf
jellyfish histogram -o output.hist mer_counts.jf

# 2. 跑分析
python3 genomescope_py.py output.hist 21 100 results/ 1000
#                    ↑kmer  ↑k  ↑read_len  ↑输出目录  ↑maxCovGenomeLen
```

**输出 5 个文件：**

| 文件 | 内容 |
|---|---|
| `summary.txt` | 基因组长度 / 杂合度 / 重复序列比例 / 错误率 / Model Fit / Convergence |
| `model.txt` | 5 个拟合参数（d, r, kmercov, bias, length） |
| `diagnostics.txt` | **倍性判断 + 异常检测 + 操作建议**（本项目独有） |
| `plot.png` | 线性坐标主图（看主峰形状） |
| `plot.log.png` | 对数坐标全景图（看尾部重复序列） |

---

## 核心能力

### 1. 基因组特征估计（负二项混合模型）
4 峰叠加：错误峰 @1× / 杂合峰 @0.5× / 纯合峰 @1× / 重复峰 @2-3×。
5 参数拟合：`d`（重复比例）、`r`（杂合度）、`kmercov`（覆盖度）、`bias`（组装偏差）、`length`（单倍体长度）。

### 2. 鲁棒拟合
- **多起点策略**：全局最高点 → 半值 → top-3 局部极值 → 移位回退
- **质量门控**：`allscore < 0.70` → 直接标 FAILED，不硬给数
- **maxCovGenomeLen 截断**：与 R 版第 5 个 CLI 参数行为一致，避免尾部噪声污染 total_kmers

### 3. 倍性自动判断（原版没有）
平滑直方图后，检测 `1.5×kcov`（四倍体杂合峰）和 `4/3×, 5/3×kcov`（六倍体）位置是否存在**真实局部极大值**（prominence > 15%）。

### 4. 异常检测（原版没有）
5 项主动体检：
- `HIGH_HETEROZYGOSITY` — r > 5%，疑似 F1 杂交或近缘种污染
- `CONTAMINATION_SUSPECTED` — 3-10×kcov 有未解释二次峰，疑似微生物污染
- `HIGH_ERROR_FRACTION` — 错误 k-mer 观测占比 > 30%，建议 quality-trim
- `POOR_FIT_IN_DUP_REGION` — 重复区 R² < 0.7，二倍体模型不适用
- `ANEUPLOIDY_SUSPECTED` — 1.2-1.8×kcov 残差 > 15%，可能部分重复或非整倍体

### 5. 可操作建议
每条异常都告诉你下一步做什么：`trim_galore` / `fastp` / `Kraken` / `BLAST` / 换 GenomeScope 2 多倍体模型。

---

## 验证结果（对齐官方 R 版）

| 数据集 | 类型 | R 版长度 | 本项目长度 | 偏差 |
|---|---|---|---|---|
| `sim_het0.001_cov100_err0.001_21.hist` | 模拟二倍体 | 117,588,319 bp | 117,588,319 bp | **完全一致** |
| `sim_err0.02.hist` | 高错误模拟 | — | — | Convergence: OK + HIGH_ERROR_FRACTION 检出 |
| `ara_F1_21.hist` | 拟南芥真实数据 | 119.21 Mbp | 119.48 Mbp | 0.2% |
| `pear_21.hist` | 梨真实数据 | — | 521 Mbp | **CONTAMINATION_SUSPECTED 检出**（x=219 二次峰） |

---

## 依赖

- Python ≥ 3.10
- `numpy`
- `scipy`
- `matplotlib`

```bash
pip install numpy scipy matplotlib
```

---

## 什么时候用哪个 k 值 / read_length

- `-m 21`（Jellyfish k）与命令行 `<k>` 保持一致
- `<readlength>` 填你的测序读长（PE150 就填 150）
- 最后那个 `1000` 是 maxCovGenomeLen，与官方 `eval_datasets.sh` 参数一致；改成 `-1` 就不截断

---

## 项目结构

```
gsdemo/
├── genomescope_py.py    # 主程序（本项目产出）
├── genomescope.R        # 原版 R 参考实现（Apache-2.0，仅对照用）
├── data/                # 官方测试直方图
├── out_py/              # Python 版输出（含诊断和图）
├── official/            # 官方 R 版结果对照
├── LICENSE              # Apache-2.0（继承自原项目）
└── README.md
```

---

## 相关工具与生态

- **上游**：Jellyfish、KMC、mash（生成 k-mer 直方图）
- **同类**：GenomeScope 2.0（多倍体建模）、SMURF、GenomeScope Web
- **下游**：组装前 survey、组装质量对照、污染筛查

---

## 引用与致谢

本项目改写自 GenomeScope v1（[schatzlab/genomescope](https://github.com/schatzlab/genomescope), Apache-2.0）：

> Runnberg, M.D., et al. (2018). "GenomeScope: Fast Genome Analysis from Unassembled Short Reads." *Genome Research*, 28(5), 701–710.

诊断与倍性检测能力为本项目独立实现。

---

## License

Apache License 2.0 — 与原项目一致。详见 [LICENSE](LICENSE)。
