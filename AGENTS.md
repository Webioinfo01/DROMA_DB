# AGENTS.md — dromas 协作协议

DROMA 数据资产驱动的药物响应预测研究：新仓名 `dromas`（2026-11-18 从
`droma` 改名并重构目录）。三机一个仓——mac 写代码、服务器跑、git 对齐、
rsync 搬数据。

**算力端点：mlab、biotrainee、dinglab。** mac 是写代码端，不算算力。

## 机器与路径

| 机器 | 连接 | 仓库根 | 职责 |
|---|---|---|---|
| mac | 本机 | `~/Desktop/Project/phd/dromas` | 唯一写代码端；测试、提交、推送、汇总 |
| mlab | `ssh pengyz@10.112.31.28` | `~/dromas` | 主算力：RTX A4000 16G / 256 核 / 881G 内存；数据构建、预训练、训练 |
| biotrainee | `ssh -p 8051 t040734@biotrainee.cn` | `~/Project/yzpeng/dromas` | 备用 GPU：RTX 3080 20G；微调臂、探针性实验 |
| dinglab | `ssh pengyuzhong@10.119.31.169` | `~/dromas`（待建） | 实验室共享机：RTX 5090 D 32G（sm_120）/ 32 核 / 91G；完整出网；大显存探针/外测 |

mac 上配三个 remote：`origin`（GitHub，私有）、`mlab`、`biotrainee`。

### 资源

| 机器 | GPU | CPU | 内存 | 磁盘 |
|---|---|---|---|---|
| mlab | RTX A4000 16G | 256 | 881G | `/home` 131T，已用 82%，余 23T |
| biotrainee | RTX 3080 20G | 256 可见 | 2003G（共享，剩 ~1T） | `/home/data` 73T，已用 68%，余 23T |
| dinglab | RTX 5090 D **32G（sm_120，驱动 580 / CUDA 13.0）** | 32（共享） | 91G | 家目录 1.8T 余 ~849G；`/data` 3.6T 但 `pengyuzhong` 子目录 root 属主，写不进 |

### 出网（2026-11-18 实测）

- **mlab**：完整出网。`github.com` 200、`pypi.org` 200（约 3.6MB/s，慢）。
- **biotrainee**：白名单制。`github.com` **不可达**（curl 直接超时），
  `pypi.org` 能连但慢且会超时，**`mirrors.aliyun.com` 通**——pip 装包走阿里云
  镜像（`~/.config/pip/pip.conf` 已配好 index-url + trusted-host）。
- **dinglab**：完整出网（pypi、github 均 200，2026-11-19 实测）。
- **origin 对 biotrainee 不可达 → 它只能被 push，不能 pull。** mlab 虽能出网，
  也不在服务器上 pull，仍由 mac 统一推，保持三边同 HEAD。

### Python 环境

| 机器 | 解释器 | 版本 | 备注 |
|---|---|---|---|
| mlab | `~/miniforge3/bin/python` | 3.14.7 | base 即带 torch 2.14.1+cu130（CUDA 可用）。**别用 `/usr/bin/python3`**——裸系统 Python，无 pip 无 numpy。非交互 ssh 没有 `python`，脚本里写绝对路径或 `env PATH="$HOME/miniforge3/bin:$PATH"` |
| biotrainee | `~/miniconda3/envs/droma/bin/python` | 3.11.17 | conda env `droma`：torch 2.14.1+cu130（CUDA 可用）、pandas 2.3.3、numpy 2.4.6、sklearn 1.9.1。base `~/miniconda3/bin/python` 是 3.13.12 且**没有 torch**；系统 `/usr/bin/python3` 是 3.12.3、无 torch |
| dinglab | `~/dromas-venv/bin/python`（待建） | 3.12.3（系统） | **无 pip、无 conda、无 ensurepip**：`python3 -m venv --without-pip` + `get-pip.py` 引导（2026-11-19 已验证可行）。torch 装 cu128+ 才有 sm_120（5090 D Blackwell）内核 |
| mac | `/opt/miniconda3/bin/python3` | — | pandas 3.x 与服务器 2.3.3 的字符串 dtype 行为不同，跨机摘要对不上时先查这个 |

### 服务器仓库状态（2026-11-18）

- **旧仓 `mugpeng/droma_1014` 已冻结**，是本仓的前身。mlab 上 `~/droma` 仍是
  它的 checkout（HEAD `3647b56`，干净，135G，含 `v1/` 管线代码）；biotrainee
  上 `~/Project/yzpeng/droma` 只有 `Input/droma.sqlite`，无 git。**这两个路径
  不是本仓**，别往里推本仓的东西。
- 本仓在服务器上的路径是 `~/dromas`（mlab）与 `~/Project/yzpeng/dromas`
  （biotrainee），由 mac 直接 push 建立，不在服务器上 clone。
- 两台服务器都设了 `receive.denyCurrentBranch=updateInstead`：push 直接更新
  工作区，工作区脏时拒绝。这是安全阀，**不要关**。

## 目录

```
dromas/
├── AGENTS.md       本文件
├── Input/          原始数据 + 数据构建脚本（36G，数据主体不进 git）
│   ├── README.md   数据来源、下载记录、尺度口径、已知异常
│   ├── scripts/    数据管线脚本（python / R）
│   ├── others/     第三方数据 + 手工策展补丁
│   ├── raw/        原始下载（20G，不进 git）
│   └── processed/  可再生中间产物（1.2G，不进 git）
├── article/        论文素材（table/ 放 Table 1）
├── preprocess/     预处理与建模代码（管线主体，从旧仓 v1/ 迁入，进行中）
├── ref/            外部参考代码 clone（DROMA_R / DROMA_Set，不进 git）
└── scratch/        脏实验区（199M，不进 git）
```

**`preprocess/` 目前是空的**：管线代码（`v1/` 体系：methods / prepare / folds /
tests）还留在 mlab 的 `~/droma/v1/`，尚未迁进本仓。`Input/README.md` 里那些
`../v1/...` 的路径引用指的是旧仓结构，迁移时一并改掉。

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

- **数据以服务器为准**。mac 的 `Input/` 只读、不重建；要用数据从服务器 rsync
  回来。
- `Input/droma.sqlite` 三边**不一致**（2026-11-18 实测）：
  - mac 2.4G（101 表；`*_drug_auc` 全套 AUC 表 + `*_drug_ic50_log10` +
    `_zscore` 组学表；AUC 改造前的备份 `droma_bak_pre_auc.sqlite` 已删，
    其内容可由当前库无损重建：16 张 `new = 1 − old`、8 张值相同、3 张 log10）
  - mlab 1.9G（旧版，2026-10-16）
  - biotrainee 2.1G（2026-10-22，与 mac 同代）
  - 跨机比较前先核对文件大小与 `projects` 表行数，别默认三边一样。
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

## 体检（每次会话开局跑）

```bash
git log --oneline -1 && git status --porcelain | wc -l   # mac
ssh pengyz@10.112.31.28 \
  'cd ~/dromas && git log --oneline -1 && git status --porcelain | wc -l'
ssh -p 8051 t040734@biotrainee.cn \
  'cd ~/Project/yzpeng/dromas && git log --oneline -1 && git status --porcelain | wc -l'
```

三边 HEAD 相同、status 均为 0 → 对齐；否则先对齐再干活。

---

2026-11-18 制定：由 `droma` 改名 `dromas`，仓库重建，首推 GitHub。
改本协议走正常 commit + 三边推送。
