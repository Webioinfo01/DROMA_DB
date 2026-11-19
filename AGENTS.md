# AGENTS.md

DROMA 数据资产驱动的药物响应预测研究：新仓名 `dromas`（2026-11-18 从
`droma` 改名并重构目录）。三机一个仓——mac 写代码、服务器跑、git 对齐、
rsync 搬数据。

**算力端点：mlab、biotrainee、dinglab。** mac 是写代码端，不算算力。

## 机器与路径

| 机器 | 连接 | 仓库根 | 职责 |
|---|---|---|---|
| mac | 本机 | `~/Desktop/Project/phd/dromas` | 唯一写代码端；测试、提交、推送、汇总 |
| mlab | `ssh pengyz@10.112.31.28` | `~/dromas` | 主算力：RTX A4000 16G / 256 核 / 881G，完整出网；数据构建、预训练、训练 |
| biotrainee | `ssh -p 8051 t040734@biotrainee.cn` | `~/Project/yzpeng/dromas` | 备用 GPU：RTX 3080 20G；微调臂、探针性实验 |
| dinglab | `ssh pengyuzhong@10.119.31.169` | `~/dromas`（待建） | 实验室共享机：RTX 5090 D 32G（sm_120）/ 32 核 / 91G，完整出网；大显存探针/外测 |

mac 上配三个 remote：`origin`（GitHub，私有）、`mlab`、`biotrainee`。

### 资源上限

| 机器 | CPU | 内存 | 磁盘 |
|---|---|---|---|
| mlab | ≤96 核（实测 256，共享按空闲核给） | ≤400G（物理 881G） | `/home` 131T，起跑前 `df` 看一眼 |
| biotrainee | ≤40 核 | ≤200G（物理 2003G，共享） | `/home/data` 73T |
| dinglab | 32 核（共享，按空闲核用） | 91G 物理上限 | 家目录 1.8T；`/data` 3.6T 但 `pengyuzhong` 子目录 root 属主，写不进 |





## 代码流（铁律）

### 1. 每次代码修改都要提交 GitHub

**任何对代码的修改——哪怕一行——都要在同一个会话里走完：**

```bash
# 在 dromas/ 根目录
git status                      # 确认要入库的只有代码与文档
git add -A
git commit -m "..."             # 提交信息写清楚改了什么、为什么
git push origin main            # 推到 GitHub（origin = mugpeng/dromas，私有）
```

- **不许留未提交的改动过夜**，不许把「下次一起提交」当常态。GitHub 是唯一的
  备份与溯源点，服务器上的工作区是三边里最容易被覆盖的一环。
- **不许在服务器上直接改代码**。服务器上必须紧急改：当场 commit，mac 侧
  `git fetch <remote> main` 收回，再走上面的推送流程。
- 提交前先在 mac 跑通最小验证（`python -m compileall`、`python -m pytest`、
  或对应脚本的 smoke）；验证不过不提交。
- 一次提交只做一件事：数据构建脚本的改动不要跟论文表格的改动混在一起。

### 2. 推送顺序

```bash
git push origin main && git push mlab main && git push biotrainee main
```

origin 必推，服务器按需（服务器不跑就不推，免得白白制造 diff）。

### 3. 三边同 HEAD

- 服务器工作区保持干净：`git status --porcelain` 恒为 0 行；**不留 stash、
  不留就地改**。
- 正式 run 从三边同一 HEAD + 干净树启动；起跑前各 `git log --oneline -1`
  对一眼。

### 4. 推送时机 vs 实验

- **单进程实验**（一条命令跑到底）：随时推，互不干扰——运行中的进程代码已进
  内存，`scratch/` 与产物目录不受 git 跟踪。
- **队列链**（queue 脚本串行起进程）：链未跑完**不推**，否则同一 run 目录前后
  两半是两版代码。等 run 目录出现 `complete.json` 再推。

## 数据

- 数据以mac 的Input/droma.sqlite 为准
- **数据库是 WAL 模式**：直接 `sqlite3 -readonly` 会报 `database is locked`
  （残留 `-wal` / `-shm` 文件），要用 URI 免锁打开：
  `sqlite3 "file:droma.sqlite?immutable=1" "SELECT ..."`。
- `ctrdb.sqlite`（350M，46 张队列表表达）三边一致。响应标注在
  `droma.sqlite` 的 `sample_anno` / `CTRDB_raw`，不在 ctrdb 里。
- **尺度口径不能混**（详见 `Input/README.md`）：
  - `*_drug_auc` 是**归一化活力 AUC**（0–1，**高 = 不敏感/耐药**），与 Sanger 官方
    AUC **同向**，不是 AAC（2026-11-18 复核实测：`AUC <- 1 - aac/100` 载入）。
    `*_drug_ic50_log10` 是 **log10(µM)**，同向（都是高 = 耐药）。两者量纲不同，
    不许混用。µM 原值用 `10 ** log10表` 还原。
  - 表达谱：`GDSC_mRNA` / `CCLE_mRNA` / `UMPDO*_mRNA` / `Xeva_mRNA` 是
    log2(TPM+1)；`LICOB_mRNA_zscore` / `HKUPDO_mRNA_zscore` 是 z-score，
    **不可逆**，单独使用。
  - **跨数据集 AUC 分布差一个量级**（各研究最高测试浓度不同，天花板效应），
    混训前必须 per-drug 归一化，否则模型学的是"数据集指纹"而不是药效。
- 数据走 rsync，永不进 git。

## 脏测试

- 脏尝试放 `scratch/`（已 gitignore），三边同名。
- **不进** `preprocess/tests/`（那是入库的回归门禁），**不进** `article/`
  （会被论文素材扫描带进去）。

