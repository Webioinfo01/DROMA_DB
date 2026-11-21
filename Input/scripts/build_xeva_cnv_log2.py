#!/usr/bin/env python3
"""把 Xeva_cnv（绝对拷贝数）转成 log2 ratio，写入 droma.sqlite 的新表 Xeva_cnv_log2。

来源
  droma.sqlite: Xeva_cnv   19,112 基因 × 190 PDX 样本，绝对拷贝数（CN）

转换
  log2(CN / 2)  —— 二倍体基线 CN=2 → 0
  口径依据 Input/README.md：「CNV：Xeva 绝对拷贝数可用 log2(CN/2) 与 CCLE/gCSI log2 ratio 对齐」

产出
  droma.sqlite: Xeva_cnv_log2   列结构与 Xeva_cnv 完全一致（[样本..., feature_id]），外加
  idx_Xeva_cnv_log2_feature_id 索引；源表 Xeva_cnv 不动。

用法
  python3 build_xeva_cnv_log2.py --check    只打印统计，不动库
  python3 build_xeva_cnv_log2.py            事务写入
  python3 build_xeva_cnv_log2.py --table Xeva_cnv_log2   自定义目标表名
"""

import argparse
import os
import sqlite3
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DB = os.path.join(ROOT, "droma.sqlite")

SRC_TABLE = "Xeva_cnv"
DST_TABLE = "Xeva_cnv_log2"
PLOIDY = 2.0          # 二倍体拷贝数基线
FLOOR = 1e-3          # CN 下限，防止 log2 下溢；当前数据最小 0.04，不会触发

# 对照组：库内已是 log2 ratio 的 CNV 表，用来核对转换后是否落在同一区间
REF_TABLES = ["CCLE_cnv", "GDSC_cnv", "gCSI_cnv", "LICOB_cnv", "UMPDO2_cnv"]


def pct(v):
    q = [0, 1, 5, 25, 50, 75, 95, 99, 100]
    return " ".join(f"p{q}={np.percentile(v, q):.3g}" for q in q)


def load_wide(con, table):
    """读宽矩阵 → (样本列名, feature_id 数组, 值数组 [基因 × 样本])"""
    cur = con.execute(f'SELECT * FROM "{table}"')
    cols = [d[0] for d in cur.description]
    rows = cur.fetchall()
    if not rows:
        sys.exit(f"{table} 是空表")
    if cols[-1] != "feature_id":
        sys.exit(f"{table} 末列不是 feature_id，实际为 {cols[-1]!r}")
    feat = [r[-1] for r in rows]
    vals = np.array(
        [[np.nan if v is None else float(v) for v in r[:-1]] for r in rows], dtype=float
    )
    return cols[:-1], feat, vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="只打印统计，不写库")
    ap.add_argument("--table", default=DST_TABLE, help=f"目标表名（默认 {DST_TABLE}）")
    args = ap.parse_args()

    con = sqlite3.connect(DB)
    try:
        cols, feat, cn = load_wide(con, SRC_TABLE)
    finally:
        con.close()

    n_feat, n_samp = cn.shape
    finite = cn[np.isfinite(cn)]
    print(f"源表 {SRC_TABLE}: {n_feat} 基因 × {n_samp} 样本")
    print(f"  绝对拷贝数 CN  非空 {finite.size}/{cn.size} ({100*finite.size/cn.size:.2f}%)"
          f"  {pct(finite)}")

    # 非法值检查：CN 必须为正，否则 log2 无定义
    bad = np.sum(finite <= 0)
    if bad:
        # Xeva_cnv 现在已经是 log2(CN/2)：负值与中位数 0 正是二倍体基线的特征。
        # 再跑一次转换会二次取 log2，把尺度弄坏。
        print(f"源表 {SRC_TABLE} 有 {bad} 个 <= 0 的值，绝对拷贝数不可能为负。")
        print("Xeva_cnv 在 2026-11-21 复核后确认已是 log2(CN/2)（中位数 0.0000、"
              "45.8% 为负），本脚本已过时：再跑会把 log2 ratio 二次取 log2。")
        print("Xeva_cnv 现在与 CCLE/gCSI/GDSC 的 CNV 同尺度，可直接比较，无需转换。")
        sys.exit("源表已是对数尺度，不做转换")
    below_floor = np.sum(finite < FLOOR)
    if below_floor:
        print(f"  警告: {below_floor} 个 CN < {FLOOR}，将被截断到 {FLOOR}")

    src = np.clip(cn, FLOOR, None)
    ratio = np.log2(src / PLOIDY)

    print(f"  转换 log2(CN/{PLOIDY:g})  {pct(ratio[np.isfinite(ratio)])}")
    # 校验：CN=2 的位点必须严格为 0
    diploid = np.isclose(src, PLOIDY)
    err = np.abs(ratio[diploid] - 0.0).max() if diploid.any() else 0.0
    print(f"  二倍体位点 CN==2 共 {int(diploid.sum())} 个，转换后最大绝对误差 {err:.2e}")

    print("\n与库内既有 log2 ratio CNV 表的量纲对照：")
    print(f"  {SRC_TABLE}→{args.table:<16} {pct(ratio[np.isfinite(ratio)])}")
    con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    try:
        for t in REF_TABLES:
            _, _, v = load_wide(con, t)
            f = v[np.isfinite(v)]
            print(f"  {t:<20} {pct(f)}")
    finally:
        con.close()

    if args.check:
        print(f"\n--check 模式，未写库。目标表 {args.table}")
        return

    con = sqlite3.connect(DB)
    cur = con.cursor()
    try:
        cur.execute("BEGIN")
        cur.execute(f'DROP TABLE IF EXISTS "{args.table}"')
        cur.execute(f'CREATE TABLE "{args.table}" ('
                    + ", ".join(f'"{c}" REAL' for c in cols) + ', "feature_id" TEXT)')
        place = ",".join("?" * (len(cols) + 1))
        payload = [
            tuple(None if np.isnan(ratio[i, j]) else float(ratio[i, j]) for j in range(n_samp))
            + (feat[i],)
            for i in range(n_feat)
        ]
        cur.executemany(f'INSERT INTO "{args.table}" VALUES ({place})', payload)
        cur.execute(f'CREATE INDEX "idx_{args.table}_feature_id" ON "{args.table}"(feature_id)')
        con.commit()
    except Exception:
        con.rollback()
        raise
    finally:
        con.close()

    print(f"\n已写入 {args.table}: {n_feat} 基因 × {n_samp} 样本（源表 {SRC_TABLE} 未改动）")


if __name__ == "__main__":
    main()
