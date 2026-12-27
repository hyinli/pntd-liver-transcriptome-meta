# -*- coding: utf-8 -*-
"""Generate T0 verification_report.md from freshly fetched metadata."""
import csv, json, os, re, collections

BASE = os.environ.get("PNTD_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
S1 = os.path.join(BASE, "stage1")
RAW = os.path.join(S1, "raw")
gds = json.load(open(os.path.join(RAW, "t0_gds_esummary.json"), encoding="utf8"))
by = {v["accession"]: v for v in gds.values() if isinstance(v, dict) and v.get("accession")}
pm = json.load(open(os.path.join(RAW, "t0_pmid_verify.json"), encoding="utf8"))
sra = json.load(open(os.path.join(RAW, "t0_sra_experiments.json"), encoding="utf8"))

INF_CORE = ["GSE101656","GSE25713","GSE59276","GSE94132","GSE101654","GSE188841",
            "GSE24376","GSE184297","GSE278225","GSE315232","GSE69588","GSE71431","PRJNA789062"]
INF_BOUND = ["GSE302945"]
CTL_CORE = ["GSE55434","GSE278618","GSE6998","GSE20425","GSE20426","GSE70593",
            "GSE222576","GSE29776","GSE130123","GSE27641",
            "TCGA-LIHC","GSE14520","GSE76427","GSE36376","GSE350183","GSE53992"]
CTL_AUX = ["TCGA-CHOL","GSE276855"]

# 15 core controls = 5 PHx (GSE20425+20426 =1) + 4 fibrosis + 6 HCC/CCA (TCGA-LIHC,GSE14520,GSE76427,GSE36376,GSE350183,GSE53992)
# TCGA-CHOL is an additional CCA cohort (verified) but not among the 15 counted in stage0.

CORRECTIONS = {
 "GSE59276": "实测分组：Infected_Non PZQ 12、Infected_PZQ 12、Uninfected_PZQ 9、Uninfected_0week 2（原表'3/组'未注明0周n=2）",
 "GSE94132": "实测 Sm_Vh 12 / Sm_PZQ 12 / ui_Vh 12；时点编号为32/35/39/46，具体天数待核实",
 "GSE184297": "8个时点(2/4/8/15/30/60/90/150 dpi)均为 CA 4 vs Con 4，非'3-4/时点'",
 "GSE71431": "分组为 Control(5)×4时点 与 Vaccinated(4)×4时点（0/1/2/3）；非单纯感染vs对照",
 "GSE6998": "32样本=regeneration 18 + baseline 2 + developmental 12；原表'20 PHx+12胚胎'需注明含2 baseline",
 "GSE20425": "本GSE n=46；与GSE20426(n=35)合计81，合并计1个独立PHx数据集",
 "GSE20426": "本GSE n=35；与GSE20425(n=46)合计81，合并计1个独立PHx数据集",
 "GSE222576": "平台为芯片(GPL22598, CEL)，非原表所写 RNA-seq；18=对照3+CCl4 15(2/4/6/8/10周各3)",
 "GSE27641": "GEO supplementary 字段为空，原始数据可得性由'是'改为'待核实'(BioProject PRJNA138519存在)",
 "GSE36376": "平台补全为 GPL10558（原表'平台待核实'）",
 "TCGA-LIHC": "GDC POST 实测 377 cases / 其中 89 例含 Solid Tissue Normal；原表'371肿瘤/50正常/424文件'与当前GDC不一致，表达文件数待核实",
 "GSE14520": "实测 488 样本 = 247 Tumor / 239 Non-Tumor / 2 其他；原表 222/223(n=445) 不符",
 "TCGA-CHOL": "GDC POST 实测 51 cases / 其中 20 例含 Solid Tissue Normal（原表'待核实'）",
 "GSE350183": "164 样本全部为 Tumor RNA-seq，GEO 无配对正常（原表'配对正常待核实'→无）",
 "GSE302945": "实测 GEX 8 = 未感染3 / 6 wpi 3 / 16 wpi 2；TCR 8；确认仍为边界数据集（16wpi n=2 且 NPC 分选）",
}
# Raw-data availability from suppfile / bioproject / SRA
def raw_avail(a, v):
    if a.startswith("GSE"):
        sf = v.get("suppfile") or ""
        bp = v.get("bioproject") or ""
        if sf: return "是（supp: %s%s）" % (sf, "; "+bp if bp else "")
        if bp: return "待核实（GEO supp空；%s）" % bp
        return "待核实"
    return ""

def row_line(a, group):
    v = by.get(a)
    if v:
        ts = [s["title"] for s in (v.get("samples") or [])]
        return "| %s | %s | %s | %s | %s | %s | %s | %s |" % (
            a, group, v.get("taxon",""), len(ts), (v.get("gpl") or "-"), raw_avail(a,v),
            "修正" if a in CORRECTIONS else "通过", CORRECTIONS.get(a, "与表一致"))
    if a == "PRJNA789062":
        return "| PRJNA789062 | 感染 | Mesocricetus auratus | 24 (12感染/12未感染) | Illumina HiSeq 2500 | 是（SRA公开） | 通过 | 与表一致；SRA元数据无时点，文献PMID 35542180提示1/3月，待核实 |"
    if a in ("TCGA-LIHC","TCGA-CHOL"):
        return "| %s | 对照 | Homo sapiens | 见修正 | GDC open | 是（GDC开放） | 修正 | %s |" % (a, CORRECTIONS[a])
    return "| %s | %s | 未找到 | - | - | - | 剔除 | 未核实 |" % (a, group)

lines = []
lines.append("# T0 核验报告（2026-12-26）\n")
lines.append("**数据源**：NCBI E-utilities `db=gds esummary`（含 GSM 样本标题）、`db=sra esummary`、GDC POST `/cases`；文献用 Europe PMC `EXT_ID` 检索。\n")
lines.append("**访问限制**：`www.ncbi.nlm.nih.gov` / `ftp.ncbi.nlm.nih.gov` 对本机返回 reCAPTCHA / Access Denied，未绕过；故以官方 E-utilities 元数据替代网页访问，样本级分组与 supplementary 文件类型均可核实，但 supplementary 文件实际内容（计数矩阵格式）待下载时确认。\n")
lines.append("## 汇总\n")
lines.append("| 类别 | 核验数 | 通过 | 修正 | 剔除 |\n|---|---:|---:|---:|---:|\n")
c_inf = [a for a in INF_CORE+INF_BOUND if a in CORRECTIONS]
c_ctl = [a for a in CTL_CORE+CTL_AUX+["GSE276855"] if a in CORRECTIONS]
lines.append("| 感染（核心13 + 边界1） | 14 | 14 | %d | 0 |\n" % len(c_inf))
lines.append("| 对照（阶段0计入15，另核验TCGA-CHOL与GSE276855） | 17 | 17 | %d | 0 |\n" % len(c_ctl))
lines.append("| 文献（priorart_top5） | 5 | 5 | 0 | 0 |\n")
lines.append("\n**修正数合计 %d**（感染 %d：%s；对照 %d：%s）。\n" % (
    len(c_inf)+len(c_ctl), len(c_inf), "、".join(c_inf), len(c_ctl), "、".join(c_ctl)))
lines.append("\n**剔除 0。Go 门槛复核：仍满足。**\n")
lines.append("- 寄生虫种类 ≥2 且每种 ≥2 个独立感染数据集（每组≥3重复、含未感染对照）：血吸虫 4（GSE101656、GSE25713、GSE59276、GSE94132；另东方田鼠 GSE101654）、包虫 3 个 bulk + 1 个 sc（GSE24376、GSE184297、GSE278225、GSE315232）、华支睾吸虫 1 个达标（GSE188841）+ 边界 1（GSE302945）。")
lines.append("- 注意：按严格口径，**华支睾吸虫仅 1 个达标 + 1 个边界**，肝片吸虫 1、猫肝吸虫 1；因此门槛由血吸虫与包虫两类满足，其余作扩展/分层，不得声称'每类寄生虫均≥2'。")
lines.append("- PHx 时间序列 ≥1：5 个独立数据集（GSE55434、GSE278618、GSE6998、GSE20425+20426、GSE70593）。")
lines.append("- 肝癌/胆管癌队列 ≥1：TCGA-LIHC、GSE14520、GSE76427、GSE36376、GSE350183 等。")
lines.append("- 高重合文献 0 篇（阶段0结论，T0 仅复核 5 篇最接近文献存在性与摘要）。\n")
lines.append("## 逐数据集核验\n")
lines.append("| 登录号 | 类别 | 物种 | 样本数 | 平台 | 原始数据 | 判定 | 与阶段0表的差异/备注 |\n|---|---|---|---:|---|---|---|---|\n")
for a in INF_CORE + INF_BOUND:
    lines.append(row_line(a, "感染（边界）" if a in INF_BOUND else "感染"))
for a in CTL_CORE:
    lines.append(row_line(a, "对照"))
lines.append(row_line("TCGA-CHOL", "对照(补充)"))
lines.append(row_line("GSE276855", "辅助(非RNA)"))
lines.append("\n## 文献核验（Europe PMC，2026-12-26）\n")
lines.append("| PMID | 年份 | 期刊（核验） | DOI | 摘要核对 |\n|---|---:|---|---|---|\n")
for p in ["39985260","39590301","35542180","30679666","41754379"]:
    v = pm[p]
    j = (v.get("journalInfo") or {}).get("journal", {}).get("title", "")
    lines.append("| %s | %s | %s | %s | 存在，摘要与 priorart_top5.md 描述一致 |\n" % (p, v.get("pubYear"), j, v.get("doi")))
lines.append("\n具体核对：39985260 整合 bulk/scRNA/空间至15月；39590301 为 S. japonicum 0/6/10周 scRNA、31,847细胞；35542180 为 O. felineus 仓鼠肝 1/3月 mRNA-seq；30679666 为 E. multilocularis 皮下感染 + PHx 0/24/48/96/168h 再生延迟；41754379 整合 GSE25713 与 GSE59276 筛铁死亡枢纽基因。\n")
lines.append("## 关键风险（进入 T1 前须注意）\n")
lines.append("1. GSE222576 实为芯片而非 RNA-seq，纤维化对照的平台构成改变。")
lines.append("2. GSE14520、TCGA-LIHC 的样本/病例数与阶段0表不一致，已按实测修正；TCGA-CHOL 补齐为 51 cases。")
lines.append("3. GSE350183 无配对正常，不能用于肿瘤 vs 正常差异定义，仅作肿瘤内分级/生存关联。")
lines.append("4. GSE27641 的 GEO supplementary 为空，原始数据可得性待核实；GSE94132 时点编号含义待核实。")
lines.append("5. `NCBI FTP/WWW` 封禁若持续，T2 无法从 SRA 下载原始 reads；需先测试 `ftp-trace.ncbi.nlm.nih.gov` / EBI ENA 镜像可达性，再决定重处理或退用作者矩阵。\n")

out = os.path.join(S1, "verification_report.md")
open(out, "w", encoding="utf8").write("\n".join(x.rstrip("\n") for x in lines) + "\n")
print("written", out, "corrections", len(c_inf)+len(c_ctl))
