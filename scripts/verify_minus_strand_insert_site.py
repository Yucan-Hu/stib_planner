#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_minus_strand_insert_site.py — 负链插入位点的回归套件。

═══════════════════════════════════════════════════════════════════════
这个脚本存在的原因
═══════════════════════════════════════════════════════════════════════

v0.0.11 及之前，`SgRna.insert_site` 的负链值算错了 **127 bp**，而且：

  - 不报错
  - `selftest` 15 项全绿（那条负链检查只断言「存在 strand == '-'」，没验坐标）
  - 论文锚点 10/10 全过（锚点都是正链）
  - 报告读起来完全正常

直到湿实验发现引物落在错位置才可能暴露 —— 而那时已经白做一轮。

所以本文件的定位不是「补充测试」，而是**补上唯一能抓住这类静默错误的检查**：
用**手工可算**的合成底物，断言绝对坐标。

═══════════════════════════════════════════════════════════════════════
坐标口径（必须与 stib/sequence.insert_site_from_pam 一致）
═══════════════════════════════════════════════════════════════════════

  正链 '+'：PAM 占 [pam_start, pam_start+pam_len)，3' 末端在高端；
            下游 = 坐标递增 → insert = pam_start + pam_len + offset

  负链 '-'：pam_start 是 PAM 的**低端**坐标；负链按 5'→3' 读时 5' 端在高端，
            故 3' 末端 = pam_start；下游 = 坐标递减 → insert = pam_start − offset

  ⚠️ 二者相差 pam_len + 2×offset；负链写反会让所有负链引物错位。

用法：
    python scripts/verify_minus_strand_insert_site.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from stib.sequence import (                        # noqa: E402
    scan_sgrnas, revcomp, insert_site_from_pam,
    PAM_LEN, SPACER_LEN, INSERT_OFFSET_FROM_PAM3,
    INSERT_WINDOW, PAM_REGEX, _scan_strand,
)

RESULTS: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, note: str = "") -> None:
    RESULTS.append((name, bool(ok), note))


# ---------------------------------------------------------------------------
# 合成底物：手工可算
# ---------------------------------------------------------------------------
#
# 取一条唯一、非回文的 spacer，避免重复命中把断言搞复杂。
SPACER = "ACGTACGTACGTACGTACGTACG"      # 23 nt
N = len(SPACER)
assert N == SPACER_LEN, f"spacer 必须 {SPACER_LEN} nt，当前 {N}"

BLOCK = PAM_REGEX.replace("N", "T") + SPACER   # 'GTT' + 23 nt = 26 nt
L_BLK = len(BLOCK)
PAD_L = 100


def build_construct() -> tuple[str, str]:
    """返回 (正链构型, 负链构型)。两者 mem 同一 block，方向相反。"""
    plus = "A" * PAD_L + BLOCK + "C" * 100
    # 负链构型：把 block 的反向互补放到正链 PAD_L 处
    minus = "A" * PAD_L + revcomp(BLOCK) + "C" * 100
    return plus, minus


def find(cands, strand: str, spacer: str):
    return [c for c in cands if c.strand == strand and c.spacer == spacer]


PLUS_G, MINUS_G = build_construct()

# --- 正链基线 ---------------------------------------------------------------
pos = find(scan_sgrnas(PLUS_G, 0, len(PLUS_G), flank=0), "+", SPACER)
exp_pam_start = PAD_L
exp_insert = exp_pam_start + PAM_LEN + INSERT_OFFSET_FROM_PAM3
check("正链：命中唯一", len(pos) == 1, f"n={len(pos)}")
if pos:
    check("正链：pam_start", pos[0].pam_start == exp_pam_start,
          f"{pos[0].pam_start} == {exp_pam_start}")
    check("正链：insert_site", pos[0].insert_site == exp_insert,
          f"{pos[0].insert_site} == {exp_insert} (pam_start + {PAM_LEN} + {INSERT_OFFSET_FROM_PAM3})")

# --- 负链（这个文件的核心）-------------------------------------------------
# ⚠️ `SgRna.spacer` 一律按**该链自身 5'→3'** 报告，所以负链命中的 spacer
#    是 revcomp(SPACER)，不是 SPACER。此处不能把它当正链那样查。
neg = find(scan_sgrnas(MINUS_G, 0, len(MINUS_G), flank=0), "-", revcomp(SPACER))
# 手工推导：
#   block 的反向互补占正链 [100, 100+L_BLK)
#   负链 5' 端在正链高端 → PAM(GTT) 落在正链 [100+L_BLK-PAM_LEN, 100+L_BLK)
#   pam_start（低端）= 100 + L_BLK − PAM_LEN
exp_neg_pam_start = PAD_L + L_BLK - PAM_LEN
exp_neg_insert = exp_neg_pam_start - INSERT_OFFSET_FROM_PAM3
check("负链：命中唯一", len(neg) == 1, f"n={len(neg)}")
if neg:
    check("负链：pam_start 是低端坐标",
          neg[0].pam_start == exp_neg_pam_start,
          f"{neg[0].pam_start} == {exp_neg_pam_start} (100 + {L_BLK} − {PAM_LEN})")
    check("负链：insert_site 方向（核心）",
          neg[0].insert_site == exp_neg_insert,
          f"{neg[0].insert_site} == {exp_neg_insert} (pam_start − {INSERT_OFFSET_FROM_PAM3})")

    # 变异检测：v0.0.11 的错法（负链用加号）会产生多大偏差
    # 旧 = pam_start + PAM_LEN + offset ；新 = pam_start − offset
    # ⟹ 偏差 = PAM_LEN + 2×offset = 3 + 126 = 129
    legacy = neg[0].pam_start + PAM_LEN + INSERT_OFFSET_FROM_PAM3
    drift = legacy - neg[0].insert_site
    exp_drift = PAM_LEN + 2 * INSERT_OFFSET_FROM_PAM3
    check("负链：能检出 v0.0.11 那类偏差",
          drift == exp_drift,
          f"旧算法偏差 {drift} bp（应恒为 {exp_drift} = {PAM_LEN} + 2×{INSERT_OFFSET_FROM_PAM3}）")

# --- 两条负链代码路径必须一致 ----------------------------------------------
# `_scan_strand(seq, 0, '-')` 与 `scan_sgrnas(...)` 是两条独立实现，
# 历史上用了不同常数（61 vs 63）。这里断言它们给出同一个答案。
#
# ⚠️ `_scan_strand` 的 '-' 分支要求传入的是**反向互补后的序列**
#    （与 scan_sgrnas 内部 `rc_seq = revcomp(fwd)` 的用法一致）。
#    传正向序列会 0 命中 —— 这不代表代码错，是调用约定。
dash_seq = revcomp(MINUS_G)
dash = find(_scan_strand(dash_seq, 0, "-"), "-", revcomp(SPACER))
exp_dash_pam = PAD_L + L_BLK - PAM_LEN        # 同 scan_sgrnas 的负链
exp_dash_ins = exp_dash_pam - INSERT_OFFSET_FROM_PAM3
if dash:
    check("_scan_strand 负链：pam_start",
          dash[0].pam_start == exp_dash_pam,
          f"{dash[0].pam_start} == {exp_dash_pam}")
    check("_scan_strand 负链：insert_site 与 scan_sgrnas 一致",
          dash[0].insert_site == exp_dash_ins
          and (not neg or dash[0].insert_site == neg[0].insert_site),
          f"_scan_strand={dash[0].insert_site}  scan_sgrnas={neg[0].insert_site if neg else '—'}"
          f"  期望={exp_dash_ins}")
else:
    check("_scan_strand 负链：命中", False, "n=0")

# --- 偏移常数单一真源 -------------------------------------------------------
w_mid = (INSERT_WINDOW[0] + INSERT_WINDOW[1]) // 2
check("偏移常数未退回窗口中点",
      INSERT_OFFSET_FROM_PAM3 != w_mid,
      f"offset={INSERT_OFFSET_FROM_PAM3}  窗口中点={w_mid}")
check("insert_site_from_pam 是唯一来源",
      insert_site_from_pam(0, PAM_LEN, "+") == PAM_LEN + INSERT_OFFSET_FROM_PAM3
      and insert_site_from_pam(0, PAM_LEN, "-") == -INSERT_OFFSET_FROM_PAM3
      and insert_site_from_pam(OH := 0, 3, "+", offset=0) == 3,
      f"+→{insert_site_from_pam(0, PAM_LEN, '+')}, −→{insert_site_from_pam(0, PAM_LEN, '-')}")

# 非法 strand 必须炸，不能静默当正链处理
try:
    insert_site_from_pam(0, 3, "*")
    check("非法 strand 抛错", False, "没有抛错")
except ValueError:
    check("非法 strand 抛错", True, "")

# --- 真实基因组抽样（若存在） ----------------------------------------------
GENOME = Path(__file__).resolve().parents[1] / "data" / "NC_004663.1.fasta"
if GENOME.exists():
    from stib.genome import load_genome_any                      # noqa: E402
    _, gseq, _, _ = load_genome_any(str(GENOME))
    win_start, win_end = 2_800_000, 2_802_000
    cands = scan_sgrnas(gseq, win_start, win_end, flank=0)
    mn = [c for c in cands if c.strand == "-"]
    if mn:
        # 不变式：负链 insert 必须恒等于 pam_start − offset，且落在窗口内
        dist = {c.pam_start - c.insert_site for c in mn}
        check("真实基因组：负链距离恒为 offset",
              dist == {INSERT_OFFSET_FROM_PAM3},
              f"distinct={sorted(dist)}，期望 {{{INSERT_OFFSET_FROM_PAM3}}}")
        # 反向不变式：插入位点必须在该 PAM 的负链下游（坐标更小）
        check("真实基因组：负链 insert < pam_start",
              all(c.insert_site < c.pam_start for c in mn),
              f"{len(mn)} 条负链候选")
    else:
        check("真实基因组：窗口内无负链候选（跳过）", True, "样本为空")
else:
    check("真实基因组：文件不存在（跳过）", True, str(GENOME))


# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 70)
    print("verify_minus_strand_insert_site — 负链插入位点回归")
    print("=" * 70)
    w = max(len(r[0]) for r in RESULTS)
    n_ok = 0
    for name, ok, note in RESULTS:
        flag = "PASS" if ok else "FAIL"
        n_ok += 1 if ok else 0
        print(f"  [{flag}] {name:<{w}}  {note}")
    print("-" * 70)
    print(f"  {n_ok}/{len(RESULTS)} passed")
    print(f"  RESULT: {'ALL PASS' if n_ok == len(RESULTS) else 'FAILED'}")
    return 0 if n_ok == len(RESULTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
