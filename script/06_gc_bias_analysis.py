#!/usr/bin/env python3
import random
import numpy as np
import pandas as pd
from pyfaidx import Fasta
from scipy.stats import mannwhitneyu
import matplotlib.pyplot as plt
import seaborn as sns

# =========================
# 输入文件
# =========================
BED_FILE = "erv.bed"
FASTA_FILE = "GCF_037993035.2_T2T-MFA8v1.1_genomic.fna"
CHROMSIZES_FILE = "genome.chrom.sizes.txt"

# =========================
# 参数
# =========================
N_PERM = 1000                 # permutation 次数
MAX_N_FRACTION = 0.20         # 序列中 N 比例超过该值就跳过
OUT_PREFIX = "erv_gc"
RANDOM_SEED = 42

random.seed(RANDOM_SEED)
np.random.seed(RANDOM_SEED)

# =========================
# 读取 BED
# 默认 BED 至少 3 列：chrom, start, end
# 坐标按 BED 标准：0-based, half-open
# =========================
def read_bed(bed_file):
    df = pd.read_csv(bed_file, sep="\t", header=None, comment="#", encoding="gbk")
    if df.shape[1] < 3:
        raise ValueError("BED 文件至少需要 3 列：chrom, start, end")
    df = df.iloc[:, :3]
    df.columns = ["chrom", "start", "end"]
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    return df

# =========================
# 读取染色体长度
# =========================
def read_chrom_sizes(chrom_file):
    chrom_sizes = {}
    with open(chrom_file) as f:
        for line in f:
            if not line.strip():
                continue
            chrom, size = line.strip().split()[:2]
            chrom_sizes[chrom] = int(size)
    return chrom_sizes

# =========================
# GC 计算
# 忽略 N；只对 A/C/G/T 计算
# =========================
def calc_gc(seq):
    seq = seq.upper()
    valid = [b for b in seq if b in "ACGT"]
    if len(valid) == 0:
        return np.nan
    gc = sum(1 for b in valid if b in "GC")
    return gc / len(valid)

def calc_n_fraction(seq):
    seq = seq.upper()
    if len(seq) == 0:
        return np.nan
    return seq.count("N") / len(seq)

# =========================
# 提取序列
# pyfaidx 坐标：0-based, end-exclusive，与 BED 一致
# =========================
def fetch_seq(genome, chrom, start, end, chrom_sizes):
    if chrom not in chrom_sizes:
        return None
    start = max(0, int(start))
    end = min(chrom_sizes[chrom], int(end))
    if start >= end:
        return None
    try:
        return str(genome[chrom][start:end])
    except Exception:
        return None

# =========================
# 计算真实 ERV 的 GC
# =========================
def get_observed_gc(bed_df, genome, chrom_sizes):
    gcs = []
    intervals = []

    for _, row in bed_df.iterrows():
        chrom, start, end = row["chrom"], row["start"], row["end"]
        seq = fetch_seq(genome, chrom, start, end, chrom_sizes)
        if seq is None:
            continue
        if calc_n_fraction(seq) > MAX_N_FRACTION:
            continue
        gc = calc_gc(seq)
        if np.isnan(gc):
            continue
        gcs.append(gc)
        intervals.append((chrom, start, end))

    return np.array(gcs), intervals

# =========================
# 生成背景随机区间
# 每个真实区间对应一个同长度、同染色体的随机区间
# =========================
def sample_background_means(real_intervals, chrom_sizes, genome, n_iter=1000):
    bg_means = []
    bg_all = []

    for _ in range(n_iter):
        bg_gcs = []

        for chrom, start, end in real_intervals:
            length = end - start
            if length <= 0:
                continue
            if chrom not in chrom_sizes:
                continue

            max_start = chrom_sizes[chrom] - length
            if max_start <= 0:
                continue

            found = False
            for _try in range(1000):
                rand_start = random.randint(0, max_start)
                rand_end = rand_start + length
                seq = fetch_seq(genome, chrom, rand_start, rand_end, chrom_sizes)
                if seq is None:
                    continue
                if calc_n_fraction(seq) > MAX_N_FRACTION:
                    continue
                gc = calc_gc(seq)
                if np.isnan(gc):
                    continue
                bg_gcs.append(gc)
                found = True
                break

            if not found:
                continue

        if len(bg_gcs) > 0:
            bg_gcs = np.array(bg_gcs)
            bg_all.append(bg_gcs)
            bg_means.append(np.mean(bg_gcs))

    return np.array(bg_means), bg_all

# =========================
# 主程序
# =========================
def main():
    print("[1/5] Reading input files...")
    bed_df = read_bed(BED_FILE)
    chrom_sizes = read_chrom_sizes(CHROMSIZES_FILE)
    genome = Fasta(FASTA_FILE, as_raw=True, sequence_always_upper=True)

    print("[2/5] Calculating observed ERV GC...")
    observed_gc, observed_intervals = get_observed_gc(bed_df, genome, chrom_sizes)

    if len(observed_gc) == 0:
        raise RuntimeError("没有得到任何可用的 ERV GC 值。请检查 BED / FASTA / chrom.sizes 是否匹配。")

    observed_mean = float(np.mean(observed_gc))
    observed_median = float(np.median(observed_gc))

    print("[3/5] Sampling background intervals...")
    bg_means, bg_all = sample_background_means(observed_intervals, chrom_sizes, genome, n_iter=N_PERM)

    if len(bg_means) == 0:
        raise RuntimeError("背景抽样失败。请检查染色体大小、BED 区间长度或 N 阈值设置。")

    # permutation p-value：双侧
    null_mean = np.mean(bg_means)
    perm_p = (np.sum(np.abs(bg_means - null_mean) >= np.abs(observed_mean - null_mean)) + 1) / (len(bg_means) + 1)

    # 也给一个基于单次背景样本的 U 检验（可选）
    bg_example = bg_all[0]
    u_stat, u_p = mannwhitneyu(observed_gc, bg_example, alternative="two-sided")

    print("[4/5] Writing results...")
    summary = pd.DataFrame([{
        "n_observed": len(observed_gc),
        "observed_mean_gc": observed_mean,
        "observed_median_gc": observed_median,
        "background_perm_mean_gc": float(np.mean(bg_means)),
        "background_perm_sd_gc": float(np.std(bg_means, ddof=1)),
        "perm_p_two_sided": float(perm_p),
        "mannwhitney_u_p": float(u_p),
        "max_n_fraction": MAX_N_FRACTION,
        "n_perm": N_PERM,
        "random_seed": RANDOM_SEED
    }])

    summary.to_csv(f"{OUT_PREFIX}.summary.tsv", sep="\t", index=False)
    pd.DataFrame({"observed_gc": observed_gc}).to_csv(f"{OUT_PREFIX}.observed_gc.tsv", sep="\t", index=False)
    pd.DataFrame({"perm_mean_gc": bg_means}).to_csv(f"{OUT_PREFIX}.perm_means.tsv", sep="\t", index=False)

    print("[5/5] Plotting...")
    sns.set(style="whitegrid")
    plt.figure(figsize=(8, 5))
    sns.kdeplot(bg_means, fill=True, color="steelblue", label="Permuted background mean GC")
    plt.axvline(observed_mean, color="red", linewidth=2, label=f"Observed mean GC = {observed_mean:.3f}")
    plt.xlabel("Mean GC fraction")
    plt.ylabel("Density")
    plt.title("ERV GC bias analysis")
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{OUT_PREFIX}.png", dpi=300)

    print("\n===== Done =====")
    print(summary.to_string(index=False))
    print(f"\nOutput files:")
    print(f"  - {OUT_PREFIX}.summary.tsv")
    print(f"  - {OUT_PREFIX}.observed_gc.tsv")
    print(f"  - {OUT_PREFIX}.perm_means.tsv")
    print(f"  - {OUT_PREFIX}.png")

if __name__ == "__main__":
    main()

