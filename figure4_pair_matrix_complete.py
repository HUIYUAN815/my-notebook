"""图 4A、4B、4C 各自绘制六环境分面图，另输出总体不分层置换图。
直接运行：python figure4_pair_matrix_complete.py
依赖：Python 3.9+、numpy、pandas、scipy>=1.11、matplotlib>=3.6、openpyxl。
直接采用 Excel 八张系统表中的检出值（0/1），按样本编号匹配。4A 单侧，
4B 比较两组可计算的 SES，4C 双侧（距零均值的绝对距离），按 64 项 BH 校正。
"""
from pathlib import Path
from fractions import Fraction
from math import ceil, floor
from tempfile import TemporaryDirectory
import os
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, mannwhitneyu

# 输入、输出绝对路径。主图和补充图分别存放，每图保存 PNG、PDF 和统计表。
INPUT_DIR = Path(r"C:\Users\jingqing\Documents\ChatGPT\HY_论文\code")
MATRIX_FILE = INPUT_DIR / "pair_sample_matrix.xlsx"
OUTPUT_DIR = INPUT_DIR / "Fig4_pair_matrix_results"
MAIN_FOLDER = "01_environment_facets"
SUPPLEMENT_FOLDER = "02_overall_unrestricted"
N_PERM = 10_000
SEED = 42

DS = ["Dnd", "Cas", "RM", "CBASS", "Thoeris", "Retron", "Pycsar", "Gabija"]
ADS = ["Anti_Dnd", "Anti_CRISPR", "Anti_RM", "Anti_CBASS", "Anti_Thoeris",
       "Anti_Retron", "Anti_Pycsar", "Anti_Gabija"]


def load_pair_matrix(path):
    """按样本编号横向合并八张表，并核对二元值以及各表样本和环境是否相符。"""
    sheets = pd.read_excel(path, sheet_name=None, dtype=object, keep_default_na=False,
                           engine="openpyxl")
    parts = []
    env = None
    for ds, ads in zip(DS, ADS):
        if ds not in sheets:
            raise ValueError(f"{path}: 缺少工作表 {ds}")
        sheet = sheets[ds].copy()
        sheet.columns = sheet.columns.astype(str).str.strip()
        cols = ["Sample", "Environment", ds, ads]
        if not sheet.columns.is_unique or not set(cols).issubset(sheet):
            raise ValueError(f"{ds}: 需要唯一列 {cols}")
        frame = sheet[cols].copy()
        for key in ["Sample", "Environment"]:
            frame[key] = frame[key].astype(str).str.strip()
        if frame.empty or frame[["Sample", "Environment"]].eq("").any().any():
            raise ValueError(f"{ds}: 样本或环境缺失")
        frame = frame.set_index("Sample", verify_integrity=True).sort_index()
        if env is None:
            env = frame.Environment
        elif not frame.Environment.equals(env):
            raise ValueError(f"{ds}: 样本集合或对应的环境标签与首张表不一致")
        binary = frame[[ds, ads]].apply(pd.to_numeric, errors="coerce")
        invalid = ~binary.isin([0, 1])
        if invalid.any().any():
            i, j = np.argwhere(invalid.to_numpy())[0]
            raise ValueError(f"{ds}: {binary.index[i]} 的 {binary.columns[j]} 为空或非 0/1")
        parts.append(binary.astype("int64"))
    return pd.concat([env, *parts], axis=1)


def analyze_one_pool(data, permutations, seed):
    """仅在传入的样本中置换；调用方决定传入一个环境或所有样本。"""
    ds = data[DS].to_numpy(dtype=np.int64)
    ads = data[ADS].to_numpy(dtype=np.int64)
    observed = ds.T @ ads
    n = len(data)
    d, a = ds.sum(axis=0), ads.sum(axis=0)
    centers = np.empty(observed.shape, dtype=object)
    for i, j in np.ndindex(observed.shape):
        centers[i, j] = Fraction(int(d[i]) * int(a[j]), n)
    # 单一交换池的超几何方差。零方差表示无论怎样打乱，共现数都相同。
    variance = np.zeros(observed.shape)
    if n > 1:
        dx, ay = d / n, a / n
        variance = n**2 / (n-1) * np.outer(dx * (1-dx), ay * (1-ay))
    expected = centers.astype(float)
    sd = np.sqrt(variance)
    ses = np.divide(observed - expected, sd, out=np.full(sd.shape, np.nan), where=sd > 0)
    lower = np.empty_like(observed)
    upper = np.empty_like(observed)
    for i, j in np.ndindex(observed.shape):
        obs = int(observed[i, j])
        reflected = 2 * centers[i, j] - obs
        lower[i, j] = floor(min(obs, reflected))
        upper[i, j] = ceil(max(obs, reflected))

    rng = np.random.default_rng(seed)
    one_tail = np.zeros_like(observed)
    two_tail = np.zeros_like(observed)
    for _ in range(permutations):
        simulated = ds.T @ ads[rng.permutation(n)]
        one_tail += simulated >= observed
        two_tail += (simulated <= lower) | (simulated >= upper)
    p_enrich = (one_tail + 1) / (permutations + 1)
    p_two = (two_tail + 1) / (permutations + 1)
    q_two = false_discovery_control(p_two.ravel()).reshape(observed.shape)

    n = len(data)
    both = observed.diagonal()
    ds_only = ds.sum(axis=0) - both
    ads_only = ads.sum(axis=0) - both
    panel_a = pd.DataFrame({
        "DS": DS, "ADS": ADS, "N": n, "Both": both, "DS_only": ds_only,
        "ADS_only": ads_only, "Neither": n - both - ds_only - ads_only,
        "Expected": expected.diagonal(), "P_enrichment": p_enrich.diagonal(),
        "Testable": sd.diagonal() > 0,
        "Q_BH_8": false_discovery_control(p_enrich.diagonal()),
    })
    panel_a["Fold_enrichment"] = panel_a.Both / panel_a.Expected.replace(0, np.nan)
    for col in ["Both", "DS_only", "ADS_only", "Neither"]:
        panel_a[col + "_pct"] = panel_a[col] * 100 / n

    panel_c = pd.DataFrame({
        "DS": np.repeat(DS, len(ADS)), "ADS": np.tile(ADS, len(DS)),
        "Cognate": np.eye(len(DS), dtype=bool).ravel(), "N": n,
        "Observed": observed.ravel(), "Expected": expected.ravel(),
        "Null_SD": sd.ravel(), "SES": ses.ravel(),
        "P_two_sided": p_two.ravel(), "Q_BH_64": q_two.ravel(),
    })
    # 与旧图保持相同的双侧组间比较。组合共享系统，U 检验的 P 值仅作探索性描述。
    cognate = panel_c.loc[panel_c.Cognate, "SES"].dropna()
    other = panel_c.loc[~panel_c.Cognate, "SES"].dropna()
    u_stat, p_u = np.nan, np.nan
    if len(cognate) and len(other):
        u_stat, p_u = mannwhitneyu(cognate, other, alternative="two-sided")
    panel_b = pd.DataFrame([{
        "N_cognate": len(cognate), "N_uncognate": len(other),
        "Median_SES_cognate": cognate.median(), "Median_SES_uncognate": other.median(),
        "Mann_Whitney_U": u_stat, "P_two_sided_exploratory": p_u,
    }])
    return panel_a, panel_b, panel_c


STATUS = [
    ("Both_pct", "Both", "#df796b"),
    ("DS_only_pct", "DS only", "#77b4d4"),
    ("ADS_only_pct", "ADS only", "#f2c45a"),
    ("Neither_pct", "Neither", "#cbced1"),
]
LABELS = {"bee-gut": "Bee gut", "human-gut": "Human gut", "pig-gut": "Pig gut"}
MISSING = "#d8dce0"


def draw_counts(ax, a):
    y = np.arange(len(a))
    left = np.zeros(len(a))
    for field, _, color in STATUS:
        values = a[field].to_numpy()
        ax.barh(y, values, left=left, color=color, height=.74)
        left += values
    ax.set(xlim=(0, 100), ylim=(len(a)-.5, -.5), yticks=y, yticklabels=a.index,
           xticks=[0, 25, 50, 75, 100])
    for i, row in enumerate(a.itertuples()):
        label = f"{row.P_enrichment:.3g}" if row.Testable else "–"
        ax.text(1.03, i, label, transform=ax.get_yaxis_transform(), va="center", fontsize=8)
    ax.text(1.03, 1.015, "P", transform=ax.transAxes, fontsize=8, fontstyle="italic")
    ax.tick_params(axis="y", length=0)


def draw_groups(ax, b, c, limit, rng):
    ax.set(ylim=(-limit, limit), xlim=(.48, 2.52), xticks=[1, 2])
    ax.set_xticklabels([f"Cognate ({int(b.N_cognate)})", f"Other ({int(b.N_uncognate)})"], fontsize=8)
    ax.axhline(0, color="#a8adb2", linestyle="--", linewidth=.7)
    for x, group, color in [(1, True, "#df796b"), (2, False, "#77b4d4")]:
        vals = c.loc[c.Cognate.eq(group), "SES"].dropna().to_numpy()
        if len(vals) > 1:
            ax.boxplot(vals, positions=[x], widths=.43, showfliers=False, patch_artist=True,
                       boxprops={"facecolor": color}, medianprops={"color": "black"},
                       manage_ticks=False)
        if len(vals):
            ax.scatter(x + rng.uniform(-.09, .09, len(vals)), vals, s=12, color="#283744", zorder=3)
    if not c.SES.notna().any():
        ax.text(.5, .63, "All overlaps fixed", ha="center", transform=ax.transAxes,
                fontsize=9, color="#515d65")
    p = b.P_two_sided_exploratory
    label = f"U test: P = {p:.3f}" if np.isfinite(p) else "U test unavailable"
    ax.text(.5, .99, label, va="top", ha="center", transform=ax.transAxes, fontsize=8)


def draw_heatmap(ax, c, ds_names, ads_names, cmap, norm):
    # 按系统名对齐列和行；不依赖 CSV 行的物理顺序。
    def matrix(column):
        return c.pivot(index="DS", columns="ADS", values=column).loc[ds_names, ads_names].to_numpy()
    im = ax.imshow(matrix("SES"), cmap=cmap, norm=norm, aspect="equal", interpolation="nearest")
    for (i, j), q in np.ndenumerate(matrix("Q_BH_64")):
        if i == j:
            ax.add_patch(Rectangle((j-.5, i-.5), 1, 1, fill=False, edgecolor="#343c43", lw=.85))
        stars = "*" * sum(q < cutoff for cutoff in (.05, .01, .001))
        if stars:
            ax.text(j, i, stars, ha="center", va="center", fontsize=10,
                    color="white" if abs(im.get_array()[i, j]) > .6 * norm.vmax else "black")
    ax.set(xticks=range(len(ads_names)), yticks=range(len(ds_names)), yticklabels=ds_names)
    ax.set_xticklabels([a.removeprefix("Anti_") for a in ads_names], rotation=45, ha="right", fontsize=8)
    ax.tick_params(length=0, pad=2)
    return im


def draw_panel_figure(panel, datasets, folder, pooled):
    """每次只绘制同一面板。主图按环境分面；补充图只有一个总体面板。"""
    cols = 1 if pooled else min(3, len(datasets))
    rows = ceil(len(datasets) / cols)
    fig, axes = plt.subplots(rows, cols, squeeze=False,
                             figsize=(6.6 if pooled else 4.25 * cols,
                                      (4.4 if pooled else 3.25 * rows) + 1.25))
    fig.subplots_adjust(left=.13 if pooled else .068, right=.88 if panel == "C" else .92,
                        top=.82 if pooled else .86, bottom=.21 if panel == "C" else .19,
                        hspace=.55 if panel == "C" else .46, wspace=.49)
    titles = {"A": "Co-occurrence states", "B": "SES by pair type",
              "C": "Co-occurrence relative to random pairing"}
    heading = "All samples | unrestricted permutation" if pooled else "Within each environment"
    fig.suptitle(f"Figure 4{panel}   {titles[panel]}\n{heading}", fontsize=15, weight="bold", y=.982)
    values = pd.concat([c.SES for _, _, _, c in datasets]).dropna().abs()
    limit = max(1., ceil(values.max())) if len(values) else 1.
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(MISSING)
    norm = Normalize(-limit, limit)
    rng = np.random.default_rng(0)
    for ax, (env, a, b, c) in zip(axes.flat, datasets):
        n = int(a.N.iloc[0])
        name = "Overall" if pooled else LABELS.get(env, env.capitalize())
        ax.set_title(f"{name}  ·  {n} paired samples", fontsize=11, pad=10)
        if panel == "A":
            draw_counts(ax, a.set_index("DS").loc[DS])
            ax.set_xlabel("Paired samples (%)", fontsize=9)
        elif panel == "B":
            draw_groups(ax, b.iloc[0], c, limit+.4, rng)
            ax.set_ylabel("SES")
        else:
            im = draw_heatmap(ax, c, DS, ADS, cmap, norm)
            ax.set_xlabel("ADS (Anti-)", fontsize=8)
    for ax in list(axes.flat)[len(datasets):]:
        ax.set_visible(False)
    if panel == "A":
        handles = [Patch(facecolor=color, label=label) for _, label, color in STATUS]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5,.065), ncol=4, frameon=False)
        note = "One-sided permutation P; dash = fixed overlap."
    elif panel == "B":
        note = "Dots represent estimable system pairs; group labels give their counts.\nExploratory two-sided Mann–Whitney U test."
    else:
        fig.colorbar(im, cax=fig.add_axes([.905,.36,.015,.34]), label="SES")
        fig.legend(handles=[Patch(facecolor=MISSING, label="Fixed overlap (SES undefined)"),
                            Patch(facecolor="none", edgecolor="#343c43", label="Cognate pair")],
                   loc="lower center", bbox_to_anchor=(.5,.055), ncol=2, frameon=False)
        scope = "all-sample test" if pooled else "each environment"
        note = f"Two-sided permutation tests; BH correction over 64 pairs ({scope}). * q < .05, ** q < .01, *** q < .001."
    fig.text(.5,.022,note,ha="center",va="bottom",fontsize=8)
    stem = f"Fig4{panel}_" + ("overall_unrestricted" if pooled else "six_environments")
    fig.savefig(folder / (stem+".png"), dpi=300, facecolor="white")
    fig.savefig(folder / (stem+".pdf"), dpi=300, facecolor="white")
    plt.close(fig)


def export_set(datasets, folder, pooled):
    folder.mkdir(parents=True, exist_ok=True)
    for pos, panel in enumerate("ABC", start=1):
        tables = [entry[pos].assign(Analysis_unit=entry[0], N_samples=int(entry[1].N.iloc[0]))
                  for entry in datasets]
        table = pd.concat(tables, ignore_index=True)
        if not pooled and panel in ("A", "C"):
            p_col = "P_enrichment" if panel == "A" else "P_two_sided"
            table["Q_BH_all_environments"] = false_discovery_control(table[p_col].to_numpy())
        table.to_csv(folder / f"Fig4{panel}_statistics.csv",index=False,na_rep="NA",encoding="utf-8-sig")
        draw_panel_figure(panel, datasets, folder, pooled)


def main():
    data = load_pair_matrix(MATRIX_FILE)
    plt.rcParams.update({"font.size":9, "pdf.fonttype":42, "axes.spines.top":False, "axes.spines.right":False})
    groups = data.groupby("Environment", sort=True)
    seeds = np.random.SeedSequence(SEED).spawn(groups.ngroups)
    by_env = [(env, *analyze_one_pool(samples, N_PERM, child_seed))
              for (env, samples), child_seed in zip(groups, seeds)]
    # 总体检验从全部样本直接计算，只建立一个交换池；不累加分环境的置换统计量。
    overall = [("Overall_unrestricted", *analyze_one_pool(data, N_PERM, SEED))]
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    # 先完整导出，再替换。Windows 临时文件继承输出目录权限，普通账户可读。
    with TemporaryDirectory(dir=OUTPUT_DIR) as tmp:
        stage = Path(tmp)
        if os.name == "nt":
            subprocess.run(["icacls", str(stage), "/inheritance:e"], check=True, stdout=subprocess.DEVNULL)
        export_set(by_env, stage / MAIN_FOLDER, pooled=False)
        export_set(overall, stage / SUPPLEMENT_FOLDER, pooled=True)
        data.to_csv(stage / "paired_detection_matrix.csv", encoding="utf-8-sig")
        for path in list(stage.rglob("*")):
            if path.is_file():
                final = OUTPUT_DIR / path.relative_to(stage)
                final.parent.mkdir(parents=True, exist_ok=True)
                path.replace(final)
    print(f"六环境分面图：{OUTPUT_DIR / MAIN_FOLDER}")
    print(f"总体不分层置换图：{OUTPUT_DIR / SUPPLEMENT_FOLDER}")


if __name__ == "__main__":
    main()
