# ohoutrans

**[English](README_English.md)** | 中文

ohoutrans 是一个用 Rust 独立实现的 RNA-seq **从头（de novo）转录组组装器**。给它双端或单端短读长测序数据，它用一个程序跑完从 reads 归一化、组装到转录本输出的全部流程，并且默认多做一步去冗余，直接给你一份「每个基因家族一条代表」的序列集。

**主要特点**

- **一个二进制跑到底（默认 de novo 模式零外部依赖）**：默认 de novo 组装不需要 Perl、Java，也不需要 jellyfish、bowtie、salmon 等外部工具；新增的有参模式也只多依赖一个外部工具 `miniprot`（可关闭）。
- **默认多 k（multi-k）组装**：按你的读长自动挑选合适的 k-mer 组合，兼顾低表达区域和复杂可变剪接区域，通常不需要手动调 K。
- **组装 + 去冗余一次完成**：既输出包含所有 isoform 的完整转录本集，也输出去冗余后的代表转录本集，拿来就能做下游分析。
- **扛得住大规模数据**：千万级 reads 归一化不会因系统映射数（`vm.max_map_count`）耗尽而报 `ENOMEM` 崩溃，普通用户直接跑，**不需要 root 改内核参数**。
- **两种有参引导方式可选**：支持经典 de novo，也支持参考引导有参组装（`--ref` 基因组+GFF 或参考转录本/CDS）——不用 bowtie 比对基因组，而是靠锚点招募加位点局部组装。
- **支持断点续跑**：中断了重跑同一条命令，已经完成的阶段会自动跳过。

> 仓库地址：https://github.com/shengxinzhuan/ohoutrans

---

## 安装与编译

### 环境要求

- **操作系统**：Linux（x86_64 为主力平台）。运行阶段不需要 root 权限。
- **编译工具链**（仅从源码编译时需要）：
  - Rust **1.87 或更新**的稳定版工具链（含 cargo），建议直接用 [rustup](https://rustup.rs/) 装最新 stable；
  - 一个 C 编译器（`gcc` 或 `clang`）——内置的 mimalloc 内存分配器需要编译一小段自带的 C 代码；
  - 编译时能访问 crates.io 或已配置好的 cargo 镜像。
- **编译好的程序在运行时不依赖 Rust、gcc、Perl 或 Java**，拷到同架构 Linux 机器上即可运行。

### 方式一：用 Conda 一键部署（新手推荐）

ohoutrans **默认 de novo 模式编译完就是一个独立二进制，跑起来零外部依赖**（有参模式额外用到 `miniprot` 一个外部程序，本 Conda 环境也已包含）。这里的 [`environment.yml`](environment.yml) 作用是把「编译它需要的工具」（Rust ≥ 1.87、C 编译器、git）加上有参模式要用的 `miniprot` 一次装进一个干净的 Conda 环境里，编译脚本再把 `ohoutrans` 安装进这个环境的 `bin/`。以后每次开终端只要 `conda activate ohoutrans`，在任何目录都能直接敲 `ohoutrans`，不用记 `target/release/...` 路径，也不污染系统环境。

前提：机器上已经有 `conda` 或 `mamba`（比如装过 Miniconda / Anaconda / Miniforge 的都算）。如果敲 `conda` 提示 `command not found`，先用下面 3 行装个免交互的 Miniforge（装到 `$HOME/miniforge3`，不需要 root）：

```bash
# 只在机器上完全没有 conda 时才需要跑这三行：
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
```

装好后进入仓库目录，跑一条命令全自动搞定（自动建环境 + 编译 + 装进环境 `bin/`）：

```bash
git clone https://github.com/shengxinzhuan/ohoutrans.git
cd ohoutrans

# 海外 / 直连 conda-forge 快的网络用这条：
bash scripts/install_conda.sh

# 国内服务器 / 校园网直连官方源慢（几十 KB/s）时，强烈建议加 --cn-mirror：
# 临时改用中科大 USTC 镜像下载 conda 包，不会修改你的 ~/.condarc 全局配置
bash scripts/install_conda.sh --cn-mirror
```

脚本第二次重跑（比如 `git pull` 拉了新代码后想重装）时，如果检测到 `ohoutrans` 环境已存在且带 Rust，会**默认直接复用环境快速重编安装**（不刷网络、不删你装在环境里的其他工具）；想同时按 `environment.yml` 更新环境包时再加 `--update-env`。运行 `bash scripts/install_conda.sh --help` 可随时查看脚本全部参数。

装完后验证和使用：

```bash
conda activate ohoutrans
ohoutrans --version        # 能打印 ohoutrans 0.7.0 就说明安装成功了

# 跑组装跟平时一样，直接敲 ohoutrans：
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --CPU 16 --max_memory 32G --output /data/results/sample
```

**想自己分步手动执行（或者习惯自己敲 mamba）也可以**，效果完全一样：

```bash
# 建议直接用经典 conda（mamba 2 在部分版本上对 rust+c-compiler 组合求解器回溯很慢）
conda env create -f environment.yml --strict-channel-priority
conda activate ohoutrans
bash scripts/install_conda.sh --in-current-env
```

以后想卸载或删掉重来，执行 `conda env remove -n ohoutrans` 即可。

**Conda 部署最容易卡住的 4 个小问题：**

1. **手动敲 `conda activate` 报 `CommandNotFoundError: Your shell has not been properly configured`**：说明你的终端没做 conda 初始化。临时在当前终端解决：先运行 `source "$(conda info --base)/etc/profile.d/conda.sh"`，再 `conda activate ohoutrans`。永久解决：运行一次 `conda init bash`，然后关掉终端重开。（用上面的 `install_conda.sh` 全自动模式时脚本内部已经处理好了这一步，不会遇到这个问题。）
2. **建环境时卡在 `Solving environment` 很久不动（CPU 100%）**：两类常见原因——一是你的 `~/.condarc` 用了 `channel_priority: flexible`（conda 默认就是 flexible），`c-compiler` 的多版本 gcc 工具链和 `rust` 依赖组合会让求解器大规模回溯；二是部分 **mamba 2** 版本对这类 gcc 工具链 + `rust` 组合的求解本身就慢。解决办法：直接用经典 `conda` 加 `--strict-channel-priority` 建环境（上面手动示例就是这么写的）。我们的一键脚本默认就是用经典 `conda` + 强制 `CONDA_CHANNEL_PRIORITY=strict`，不受你本机 `.condarc` 影响（如果你确认自己的 mamba 很快，也可以 `OHOUTRANS_USE_MAMBA=1 bash scripts/install_conda.sh` 指定用 mamba）。
3. **拉 conda 包慢 / 超时**：`environment.yml` 固定只走 `conda-forge` 与 `bioconda`（`miniprot` 在 `bioconda`）并带 `nodefaults`（避免混入 Anaconda 商业默认源导致的机构授权问题）。国内直连官方源慢，直接用 `bash scripts/install_conda.sh --cn-mirror` 最省事（两个源都会临时映射到中科大镜像）；如果你坚持手动建环境也想走国内镜像，可在 `~/.condarc` 里配好 `conda-forge`、`bioconda` 对应镜像后再运行带 `--strict-channel-priority` 的 `conda env create`。
4. **conda 环境建好了，但卡在 cargo 拉 Rust 依赖（crates.io）**：conda 只装编译器，Rust 的第三方库（`rayon`、`flate2` 等，都是纯 Rust 包、无系统 C 库依赖）需要从 crates.io 下载。如果国内直连 crates.io 慢或超时，给 cargo 配个国内镜像即可——在 `~/.cargo/config.toml` 写入下面几行（没有该文件就新建），然后重跑 `bash scripts/install_conda.sh --in-current-env` 接着编译（已下载好的不会重下）：

   ```toml
   [source.crates-io]
   replace-with = 'rsproxy-sparse'
   [source.rsproxy-sparse]
   registry = "sparse+https://rsproxy.cn/index/"
   ```

`environment.yml` 里具体就 5 个包：`rust >=1.87`（自带 cargo）、`c-compiler`（conda-forge 的 gcc 及 sysroot，激活环境时自动设好 `CC`）、`git`、`ca-certificates`（防止集群节点 HTTPS 证书报错），以及来自 `bioconda` 的 **`miniprot =0.18`**（有参模式默认开启的第三通道工具，钉 0.18 是因为 `cs` 格式契约按它实测对齐；纯 de novo 模式不调用它）。脚本会编译并把 `ohoutrans` 和 4 个阶段工具（`ohoutrans-kmer`、`ohoutrans-inchworm`、`ohoutrans-chrysalis`、`ohoutrans-butterfly`）一起装进环境的 `bin/`；激活环境后 `miniprot` 也在这个 `bin/` 里，有参模式自动找到。

### 方式二：手动 cargo 编译（机器上已有 Rust ≥ 1.87）

```bash
git clone https://github.com/shengxinzhuan/ohoutrans.git
cd ohoutrans

# 只编译主程序 ohoutrans（最常用、最快）
cargo build --release --bin ohoutrans

# 编译产物在：target/release/ohoutrans
```

如果想一次性把主程序和 4 个分阶段工具都编出来，用 `cargo build --release`。正常组装只需要 `ohoutrans` 这一个二进制；另外 4 个 `ohoutrans-kmer` / `ohoutrans-inchworm` / `ohoutrans-chrysalis` / `ohoutrans-butterfly` 是分阶段独立工具，主要供测试和排查问题使用。

### 方式三：打包成压缩包，拷到别的机器用

```bash
bash scripts/release.sh
```

脚本会编译 release 版本并生成 `dist/ohoutrans-<版本号>-<提交哈希>-<平台>.tar.gz`（附带 sha256 校验文件）。把它拷到目标 Linux 机器上解压后直接运行包里的 `bin/ohoutrans` 即可。

### 确认安装与查看帮助

编译或安装后，先用这两条命令确认程序能跑、版本对得上（手动 cargo 编译用 `./target/release/ohoutrans`；Conda 安装的用户激活环境后直接写 `ohoutrans`）：

```bash
./target/release/ohoutrans --version   # Conda 用户换成：ohoutrans --version
./target/release/ohoutrans --help      # Conda 用户换成：ohoutrans --help
```

两条命令分别支持简写 `-V` 和 `-h`；`--version` 打印例如 `ohoutrans 0.7.0`，`--help` 在终端打印完整参数速查和产物说明（英文）。

`--help` 输出到标准输出（stdout），可以直接 `./target/release/ohoutrans --help | less` 或配合 `grep` 查参数。不带任何参数直接运行、或者参数写错/传了不认识的参数时，程序会报错退出（退出码 1），并在 stderr 提示你运行 `ohoutrans --help` 查看用法。每次正式运行启动时，程序还会在 stderr 打印实际生效的 k 序列和关键配置，留意开头几行就能确认设置是否符合预期。

发布包 `bin/` 里的另外 4 个阶段工具（`ohoutrans-kmer`、`ohoutrans-inchworm`、`ohoutrans-chrysalis`、`ohoutrans-butterfly`）也都支持 `--help` / `-h` 和 `--version`（例如 `ohoutrans-kmer --version` 打印 `ohoutrans-kmer 0.7.0`）。**唯一例外**：`ohoutrans-butterfly` 里 `-V` 已经被日志详细级别参数占用（如 `-V 10`），所以它看版本请用 `--version`；其余 4 个（含主程序）用 `-V` 或 `--version` 都可以。

---

## 快速上手

### 1. 双端测序数据（最常见）

```bash
./target/release/ohoutrans \
  --seqType fq \
  --left sample_R1.fq.gz \
  --right sample_R2.fq.gz \
  --CPU 16 \
  --max_memory 32G \
  --output /data/results/sample
```

### 2. 单端测序数据

```bash
./target/release/ohoutrans \
  --seqType fq \
  --single sample.fq.gz \
  --CPU 8 \
  --max_memory 16G \
  --output /data/results/sample_se
```

### 3. 同一文库分成多个文件 / 链特异性文库

如果同一个文库拆成了多个测序文件（例如分多个 lane 测序），直接拼在逗号后一起传；链特异性文库加上 `--SS_lib_type`：

```bash
# 多个双端文件合并：用英文逗号分隔，前后不要加空格；左右文件顺序要一一对应
./target/release/ohoutrans \
  --seqType fq \
  --left lane1_R1.fq.gz,lane2_R1.fq.gz \
  --right lane1_R2.fq.gz,lane2_R2.fq.gz \
  --SS_lib_type RF \
  --CPU 16 \
  --max_memory 64G \
  --output /data/results/merged
```

- **输入格式**：`--seqType fq`（FASTQ）或 `--seqType fa`（FASTA）。gzip 压缩与否会自动识别（按文件内容判断，不看后缀名），`.gz` 和普通文本都可以直接传。
- **链特异性 `--SS_lib_type`**：
  - 双端只能填 `FR` 或 `RF`；单端只能填 `F` 或 `R`；填错组合会直接报错。
  - 双端 `RF` 会把 R1 反向互补、`FR` 会把 R2 反向互补，统一到同一转录方向。
  - 不确定文库是不是链特异性的，**不要填**，默认按非链特异性处理。

### 从其他组装流程迁移过来的用户，请先避开这 4 个坑

1. **`--max_memory` 必须写，而且只接受「正整数 + G」**：例如 `32G`、`64G`（大小写 `g` 都行，按 1024³ 字节算）。写 `0G`、`1.5G`、`16000M` 都会报错，报错会给出合法示例并提示你看 `--help`。它是内存预算护栏，不是操作系统的硬性内存封顶（详见[常见问题](#常见问题与边界)）。
2. **不要顺手加 `--no_bowtie`、`--no_salmon`、`--JM` 这类参数**：ohoutrans 本来就不调用 bowtie 或 salmon，也不需要外部 k-mer 计数器的内存预分配参数。传了不认识的参数会直接报 `do not understand option: ...` 并退出（退出码 1），不会开始计算。
3. **指定单个 k 值用 `--KMER_SIZE`，不是 `-K`**：而且只给 `--KMER_SIZE` 会自动进入单 k 模式（带一条提示警告），具体规则见[k 值怎么选](#k-值怎么选)。
4. **看清输出文件的位置**：最终结果写在 `--output` 路径的**同级目录**、以 `--output` 全名为前缀，而不是全部塞进 `--output` 文件夹里。下面详细说明。

---

## 输出文件

假设你的命令里写的是 `--output /data/results/sample`，运行结束后会用到下面这些文件：

**注意路径**：`/data/results/sample/` 这个目录会被创建，但默认情况下主要产物不在它里面，而是在它旁边的 `/data/results/` 下，名字前面带着 `sample.`：

| 文件（都在 `--output` 同级目录） | 里面是什么 | 什么时候用它 |
|---|---|---|
| `sample.ohoutrans.principal.fa` | **去冗余代表集（默认推荐）**。把同一基因内高度相似的转录本归为一个家族（编号 `rg000001`、`rg000002`……），参考原始 reads 的支持度为每个家族挑出最可靠的一条代表序列，并且默认只保留**长度 ≥ 500 bp 且 read 得票数 ≥ 10** 的代表 | 做基因集统计、BUSCO 完整性评估、功能注释、基因家族分析、提交序列入库等「希望每个基因/家族一条代表」的场景 |
| `sample.ohoutrans.fasta` | **完整转录本全集（未去冗余）**。包含组装出的全部转录本，保留各种可变剪接 isoform 和旁系同源候选，不做家族合并和长度/票数过滤 | 建索引做表达定量、差异表达分析、可变剪接分析等**需要完整 isoform 集合**的场景 |
| `sample.ohoutrans.family_map` | 家族与成员的对照表（TSV 文本，两列用 Tab 分隔：第一列 `家族ID`，第二列 `转录本名`；例如第一列 `rg000001`、第二列 `c0_g1_i1`）。覆盖全集里的每一条转录本 | 想知道某个 `principal.fa` 里的代表序列对应全集里的哪些转录本时查它。代表序列名形如 `rg000001_c0_g1_i1`：前缀 `rg000001` 是家族 ID，下划线后面的部分就是 `family_map` 和全集里的转录本名 |
| `sample.ohoutrans.fasta.gene_trans_map` | 基因（组装组件）与转录本的对照表（TSV 文本，两列用 Tab 分隔：第一列 `基因ID`，第二列 `转录本名`；例如第一列 `c0_g1`、第二列 `c0_g1_i1`） | 按基因归类统计 isoform 数量、做基因层面的汇总 |

补充几点：

- **为什么 `ohoutrans.fasta` 不是去冗余后的结果？** 为了命名直观稳定：主文件 `*.ohoutrans.fasta` 固定装全量转录本，去冗余结果放在旁边的 `*.ohoutrans.principal.fa`。所以**想找「默认交付的去冗余代表集」，请认准 `principal.fa`**，别拿错主文件名。`principal.fa` 和 `family_map` 的回溯也依赖全集里的原始转录本名，建议两个文件都保留。
- **如果你要的是经典的不去冗余行为**：加 `--no-regroup` 重跑，只产出 `sample.ohoutrans.fasta` 和 `sample.ohoutrans.fasta.gene_trans_map` 两个文件。
- **加 `--no-regroup` 只组装、不去冗余**：只产出 `sample.ohoutrans.fasta` 和 `sample.ohoutrans.fasta.gene_trans_map` 两个文件。
- **主流程跑完后还会在控制台打印一行 regroup 统计**：包括总转录本数、拆出了多少个家族、多少条代表因长度/票数门槛没进 `principal.fa`。看到代表数比全集少很多，先想想是不是默认的 500 bp / 10 票门槛过滤掉了，而不是组装丢了。

---

## 去冗余（regroup）怎么调

去冗余在组装出全集之后自动进行，默认规则是「家族拆分 + 原始 reads 投票选代表 + 500 bp / 10 票门槛」。

常见调整场景：

| 你的需求 | 参数写法 |
|---|---|
| 完全关闭去冗余，只要经典组装结果 | `--no-regroup` |
| 觉得 `principal.fa` 里序列太少，想保留更多短代表/低支持代表 | 例如 `--principal-min-len 200 --principal-min-supp 2` |
| 每个家族都出一条代表，不设长度和票数门槛 | `--principal-min-len 0 --principal-min-supp 0`（**注意**：这样会把「reads 投票选代表」也一起关掉，退回「每个家族直接挑最长序列」） |
| 保留 500 bp 门槛，但不看票数 | `--principal-min-supp 0`（同理，不看票数就不扫原始 reads，代表改按最长序列选） |
| 保留 reads 投票，只改长度门槛 | 例如 `--principal-min-len 300`（票数门槛仍是默认 10） |
| 觉得家族分得太碎，想合并得宽松一点 | `--regroup-cov 0.6`（默认 `0.7`，范围 0~1；数值越低越容易合并进同一家族，家族总数越少） |

几点提醒：

- **默认的票数门槛 10 本身就会扫原始 reads 投票**；此外，当你显式给 `--principal-min-supp` 传一个大于 0 的值时，程序也会自动开启 reads 投票（控制台会打印一条 NOTE 说明）。开启投票意味着要多扫一遍原始 reads 做 k-mer 匹配，会多花一点时间和磁盘 I/O。
- `--regroup-cov`、`--principal-min-len` 等调档参数只在去冗余开启时有效；和 `--no-regroup` 一起给要么被忽略（打印警告），要么因语义矛盾直接报错（例如 `--no-regroup` 和 `--principal-min-supp 5` 一起给会报错）。最简单的原则：**要调去冗余参数，就不要加 `--no-regroup`**。

---

## k 值怎么选

ohoutrans 默认使用 **多 k 迭代组装**：先用较小的 k 把低覆盖、容易断的区域拼成线性片段，再把这些片段里的 k-mer 作为可信信息带进下一轮较大的 k 里组装。相比只用一个 k，长读长、复杂转录组下能明显找回更多低表达转录本。

**你不需要手动算公式**，程序会从每个输入文件的前 1000 条 reads 抽样估计读长，然后自动决定用哪组 k。启动时 stderr 会打印实际生效的 k 列表，例如：

- 读长 76 bp：`multi-k: auto → [29, 37]`
- 读长 150 bp：`multi-k: auto → [49, 63]`

相关参数就 4 个，规则如下：

| 参数 | 作用与规则 |
|---|---|
| （什么都不传）或 `--multi-k auto` | **默认行为**。按抽样读长自动算出一组奇数 k（一般 1~2 个，例如 `[29,37]`、`[49,63]`），自动模式下最高 k 封顶为 63 |
| `--multi-k 29,49,63` | **手动指定多 k 列表**。用英文逗号分隔，必须**严格从小到大**排列，每个值必须在 **15~127** 之间。建议给 2~3 个值就好。不能与 `--KMER_SIZE`、`--no-multi-k`、`--recursive` 同时使用 |
| `--no-multi-k` | **只用单个 k**。k 取 `--KMER_SIZE` 的值（没给 `--KMER_SIZE` 时就是默认 25） |
| `--KMER_SIZE 31`（别名 `__KMER_SIZE`） | 取值范围 **1~127**，默认 25。注意：**只写 `--KMER_SIZE` 而不写 `--no-multi-k` 或 `--multi-k` 时，程序会自动切到单 k 模式并打印一条 WARNING 提示**。所以想明确跑单 k，推荐写 `--no-multi-k --KMER_SIZE 31`，日志最干净 |

典型场景建议：

- **大多数常规转录组（50~150 bp 读长）**：什么都不用加，直接用默认 `auto`。
- **150 bp 真实数据，低表达转录本拼不全**：可以尝试显式 `--multi-k 29,49,63`（多带一个较小的 29 帮助补低覆盖尾巴）；显式列表不受 auto 的 63 上限限制，但过大的 k 不一定更好，建议用 BUSCO 或参考评估验证后再换。
- **很短读长（例如 50 bp 以下）或特殊建库**：可以用 `--no-multi-k --KMER_SIZE <k>` 手动试单 k。

---

## 有参组装模式

如果你手头有参考（参考基因组+GFF/GTF 注释，或者一套近缘物种的转录本/CDS 序列 FASTA），希望借助参考把 reads 和 contig 归到对应基因位点、找回更多低表达转录本，可以用 `--ref` 开启有参模式。**注意它不是 Trinity 的 `--genome_guided`**（不是 bowtie 先比对基因组再按覆盖度切区域），而是借鉴 `reseq2gene` 的锚点定位与局部位点组装思路、针对 RNA-seq 可变剪接重新设计的路线：

1. **先由 reads 拼出 de novo contig**：复用 ohoutrans 自己的归一化、多 k k-mer 计数与 inchworm 前端（也可以用 `--guided-contigs` 直接给定已有 contig，跳过这一步快速调试）。
2. **三通道把 contig 定位到基因位点**（全程纯进程内，除第三通道 miniprot 外无外部工具）：
   - **DNA 锚点通道**：参考外显子（以及注释跨外显子 junction 片段）里的 **locus 唯一 k-mer**（跨不同基因共享的 k-mer 不参与唯一投票，同一基因的 isoform 共享外显子则合法投票）。contig 按对角偏移聚类，要求最佳簇锚点数 `>= min_anchors`（默认 2）且 **不少于次佳簇的 2 倍**（`--guided-min-margin`）才接受，防止旁系同源串基因；随后按 k-mer offset 连续性切分成片段（跨相邻基因的 contig 会被切开归属各自基因）。
   - **纯 Rust 蛋白锚点通道**（补 DNA 未定位的 contig）：参考拼接 CDS **完整拼接后从 0 位整体翻译**成氨基酸建 5-mer AA 索引，contig 做 **6 帧翻译**匹配。同义突变不改氨基酸，跨物种分歧较大时也能定位到基因。**若 GFF/GTF 只有 exon 没有 `CDS` 行（如 StringTie GTF），会自动用基因外显子序列的最长 ORF 预测参考蛋白**，供蛋白锚点和 miniprot 使用。
   - **miniprot 第三通道（默认开启，唯一外部工具）**：把前两路都没定位到、长度达标的 contig 交给 `miniprot` 做参考蛋白到 contig 核酸的比对，解析 `cs:Z` 切出无缺口块映射回基因外显子坐标（同 contig 多基因比对按 `AS` 得分比例过滤防旁系假放）。输出序列仍取自 contig 本身。
3. **原始 reads 招募分箱 + 每个基因局部组装**：原始输入 reads 按 locus 唯一 k-mer 投票招募进对应基因（双端 R1/R2 合并投票；两端各自强指向不同基因时交叉双写进两个位点做桥接），然后**每个基因单独用 ohoutrans 自己的 IRKE 引擎把招募到的 reads 延伸成干净 contig，再做局部 unitig 图多异构体路径追踪**。
   - 输出的转录本碱基**全部来自样本 reads / contig**，不填参考碱基，不因异构体表达量低而按倍数删分支；
   - 同一基因的多条转录本命名为 `<基因ID>_i1`、`<基因ID>_i2`……；
   - **不照抄注释拼转录本**：注释里有但样本没表达的基因不会被强行拼出来，在清单里如实标 `missing`。
   - **样本 contig 中介投票招募（默认 `auto` 自适应，`--contig-recruit on|off` 手动控制）**：除了用参考基因唯一 DNA k-mer 投票招募 reads，还可以把**已定位到各位点的样本 contig 区间**建「位点唯一 contig k-mer 索引」——样本 read 与样本 contig 之间是**纯样本对样本精确匹配**，不受跨物种参考 DNA 分歧影响。一对 reads 的 contig 重叠票数达到 `--contig-recruit-min-anchors`（默认 8）且 margin 达标时优先归到 contig 所在位点，没强命中再回退参考 DNA 投票。实测本种/近缘种参考下纯 DNA 招募本来就准，加它收益微弱还多花时间；跨物种分歧较大时它能多把一批错配/未分的 reads 拉回正确编码区。**因此默认 `auto` 按 Stage 3「非 DNA 通道单独定位 contig 占比 >4%」自动判断**（实测本种/近缘种约 2%、跨属分歧参考约 10%）：本种自动关闭零额外开销，跨物种分歧大时自动开启。`recruit_mode.txt` 记录实际生效状态，判定变化时自动重算招募，不会误用旧分箱。
4. **未招募 reads 救援（默认开启，miniprot 可用时自动工作）**：DNA 锚点没招募进任何基因分箱的 reads（跨物种分歧大时这部分比例更高）**不会再被直接丢弃**——它们成对分片保留，分片并行用纯 Rust 紧凑 de Bruijn unitig **自行 de novo** 拼出干净样本 contig（只用样本 reads 碱基），随后做**双轨 `miniprot` 拆解**：① **严格参数轨**把参考蛋白比对上的 `cs` 密码子可信块沿参考蛋白 N→C 顺序拼成**剪接长路径候选**（`~` 内含子自动跳过、密码子框断裂块自动剔除、旁系得分竞争过滤），并入各基因候选统一去重、命名和统计；② **宽松次级输出轨**（`-p 0.2 -N 100 --outs=0.2 --outc=0.05`）额外找回被默认 `--outs=0.99` 压掉的局部编码片段，拆出的有向样本外显子块（≥局部 k 长度、按位点去重封顶）**直接喂进下一步局部位点 unitig 图**与局部 IRKE 干净 contig 一起拼接，并让只有救援块、没有分箱 reads 的位点也参与局部组装。所有输出序列碱基仍 100% 来自样本。断点为独立的 `04b_unrec_rescue.ok`（同时要求 `unrec_candidates.fa` 与 `unrec_pieces.fa` 都在；旧 scratch 缺新文件会自动重算救援与局组装，前置分箱直接复用）；关闭或没装 miniprot 时不写 `04b` 断点，后续开启会自动重算。实测默认参数下本种/近缘/跨属参考的表达蛋白恢复与结构指标全面净增（见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md) 第九节）。

### 两种参考模式的用法

**模式 A：参考基因组 + GFF3/GTF 注释**（`.gz` 自动解压）：

```bash
ohoutrans \
  --seqType fq --left sample_R1.fq.gz --right sample_R2.fq.gz \
  --ref ref_genome.fa.gz --gff ref_genes.gff3.gz \
  --CPU 16 --max_memory 32G \
  --output /data/results/sample_guided
```

**模式 B：参考转录本 / CDS 序列 FASTA（不需要基因组和 GFF）**：

```bash
ohoutrans \
  --seqType fq --left sample_R1.fq.gz --right sample_R2.fq.gz \
  --ref near_species_transcripts.fa \
  --CPU 16 --max_memory 32G \
  --output /data/results/sample_guided
```

单端数据改用 `--single sample.fq.gz`；链特异文库照常加 `--SS_lib_type RF`（双端）或 `F`/`R`（单端）。如果参考转录本 FASTA 里同一基因有多条转录本、希望归到同一个基因位点名下，给一个两列 TSV（`ref_seq_id<TAB>gene_id`）用 `--ref-gene-map genes.tsv` 指定；不映射时默认每条 FASTA 记录各自作为一个参考位点。

### 有参模式输出文件

位置规则与经典模式相同：产物在 `--output` 路径的**同级目录**、以 `--output` 全名为前缀。例如 `--output /data/results/sample_guided`：

| 文件 | 内容 |
|---|---|
| `sample_guided.ohoutrans.fasta` | **主转录本 FASTA**：按参考基因归属的转录本（含多条 isoform），序列名形如 `>基因ID_i1`、`>基因ID_i2`。加了 `--guided-include-novel` 还会包含 `novg` 开头的参考外 novel 转录本 |
| `sample_guided.ohoutrans.fasta.gene_trans_map` | 精确两列 TSV：`基因ID` + Tab + `转录本名`（直接按内部归属写出，与主 fasta 一一对应） |
| `sample_guided.ohoutrans.principal.fa` / `sample_guided.ohoutrans.family_map` | 去冗余交付侧车（默认 `regroup` 开启，规则同 de novo 模式；加 `--no-regroup` 不产这两个文件）。注意默认 `principal.fa` 仍卡 `len≥500 且 票数≥10` 门槛，要看每个基因完整归属结果请认准上面的主 `ohoutrans.fasta` 与清单 |
| `sample_guided.ohoutrans.gene_manifest.tsv` | **每个参考基因一行清单**（重点看！）：`status` 列直接告诉你 `full`（覆盖 ≥90%）、`partial`（有组装/覆盖证据但不足 90%）还是 `missing`（无转录本且无覆盖）；另有 `n_transcripts`（该基因转录本数）、`ref_exonic_len`、`covered_bp`、`covered_frac`、`identity`（锚定覆盖片段上碱基一致比例）、`sources`（用到的定位来源，如 `dna+protein`、`dna+miniprot`）、`reads_recruited`、`contigs_placed` |
| `sample_guided.ohoutrans.placements.tsv` | **逐 contig/片段定位明细**（可审计核查）：`contig_id`、`gene_id`、`strand`（相对基因转录方向）、`locus_start`/`locus_end`（在外显子轴上的位置，未知填 `-1`）、`contig_start`/`contig_end`、`len`、`anchors`、`source`（`dna` / `protein` / `miniprot`） |
| `sample_guided.ohoutrans.novel.fa` | 未被三个定位通道定位到参考、且长度达到 `--min_contig_length` 的 de novo contig（序列名 `novg000001` 等）。默认只放在这个侧车里、不进主 fasta |

### miniprot 怎么装、不在 PATH 会怎样？

- **用我们的 Conda 环境**：已经自动装进环境 `bin/`（版本 `0.18`），激活环境后零配置直接用。
- **不用 Conda**：自己装一下 miniprot 0.18 放进 PATH（`conda install -c bioconda miniprot=0.18`，或下载官方 `lh3/miniprot` 对应版本二进制），或者用 `--miniprot-bin /path/to/miniprot` 指定路径。
- **机器上找不到 miniprot 时**：默认不会因为缺它而让整个组装白跑——程序在**开始重活之前**就在 stderr 打印醒目 `WARNING` 告诉你本次将跳过第三通道（DNA 与蛋白通道照常运行）并完成组装。只有你显式写了 `--miniprot-bin` 但给的路径不存在时，才会立刻报错退出。想明确关掉这个通道加 `--no-miniprot`。

### 位点解图引擎：`--guided-engine bin|graph`

`graph` 引擎让参考**从建图到选支全程参与解图**，而不只是事后给 contig 贴标签。两种引擎并存可切，**当前默认仍是 `bin`**：

- **`--guided-engine bin`（默认）**：上面第 3 步的标准流程——原始 reads 招募分箱后，位点内用 IRKE 延伸干净 contig 并合并定位 contig 片段（含未招募救援外显子块）做局部 unitig 图路径搜索（静态真源点 best-first、参考外显子轴位置单调约束与覆盖进度加权、去内部冗余片段与微差变体；unitig 在参考外显子轴上的投影区间按首末切片局部对角线外推到序列首尾，避免跨物种分歧大、未锚定头尾长时相邻重叠 unitig 被单调约束误杀）；参考负责把 contig/reads 分到正确的基因、参与局部路径约束并在 manifest 里核对覆盖。
- **`--guided-engine graph`（参考骨架进图对照引擎）**：前置的 de novo contig 前端、三通道定位、原始 reads 招募分箱**与 `bin` 完全一样**，只有位点内部解图不同：
  1. **参考骨架直接建节点**：局部位点图的 k-mer 节点 = 「IRKE 局部干净 contig k-mer + 定位 contig 片段 k-mer」∪「参考外显子与注释跨外显子 junction 骨架 k-mer」。**未过滤的原始 read k-mer 只用来查深度，不作为节点来源**——随机测序错误 k-mer 成不了图节点。
  2. **参考先验给图边打分，但允许 novel**：边分 `w = ln(1 + 样本支持度) + β × 参考先验`（`β` 由 `--guided-ref-weight` 控制，默认 `1.0`）。注释相邻外显子连接给 `1.0`、同一外显子内给 `0.3`、向前的新外显子跳跃（novel）给 `0.2`、无精确外显子锚定的过渡骨架给 `0.05`，倒退跨外显子跳和「未锚定→未锚定」连续中转直接禁边。然后用带预算的 best-first 多路径搜索挑完整路径（`--guided-ref-weight 0` 就是纯样本不看参考先验的对照档）。
  3. **样本见证门控，绝不输出未见证的参考碱基**：参考骨架节点里只有「在 IRKE 干净 contig 里，或原始招募 reads 中出现次数 ≥ `--guided-witness-cov`」的 k-mer 才算被样本见证。搜索到路径后**逐 k-mer（逐碱基）切出连续被见证的片段**输出；没被样本覆盖的参考外显子只当桥、碱基一律不进输出。注释里有但样本没表达的基因照样输出 0 条、manifest 标 `missing`。

**切换引擎直接做 A/B 很方便**：两个引擎共用 `02_contigs`（前端 contig）、`03_placements`（定位）和 `04_recruit`（招募分箱）断点与 `bins/` 分箱文件，局组装缓存与断点分开存放——`bin` 用 `guided/locus_tx.fa` + `05_locus_asm.ok`，`graph` 用 `guided/locus_tx_graph.fa` + `05_locus_asm_graph.ok`，互不覆盖。跑完一个引擎后 `bins/` **不会马上删**（方便直接换 `--guided-engine` 秒级续跑另一臂），等两个引擎的局组装断点都生成后（且没加 `--no_cleanup`）才自动清理 `bins/`；如果你只跑一个引擎又不想再跑另一个，确认结果后可手动删掉 scratch 下 `guided/bins/` 释放磁盘。

以下测试物种统称「某植物」，跨物种对比来自「某植物及其近缘种」（物种名与样本名均已泛化）。某植物本种 EviAnn 注释下的全量转录组实测（以及早期 1M 子集 `--guided-engine` 对照）见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md)：该样本 BAM 真实表达的完整编码蛋白上，本种引导组装蛋白 `AA≥95% & 覆盖≥90%` 复现率达 **95.96%**（纯 de novo 92.53%），精确剪接链恢复率 **64.14%**（纯 de novo 29.50%，HISAT2+StringTie 66.69%）。早期 1M 子集 `--guided-engine` 对照显示：在该样本 1M 对抽样子集上，`graph` 的碱基比对比例（96.5% vs 95.7%）与 N50（1185 vs 935）略高，但单条参考转录本 ≥90% 覆盖恢复数明显低于 `bin`（2,667 vs 5,456），因此 **A/B 期间默认保持 `bin`，`graph` 作为实验对照引擎提供**。

### 常用参数与边界

通用 `--guided-*` 参数（所有 `--guided-*` 与 `--miniprot-*` 参数只在有参模式生效；在经典 de novo 模式下传了只会打印警告并忽略）：

| 参数 | 默认值 | 什么时候需要调 |
|---|---|---|
| `--guided-seed-k` | `21` | DNA 锚点 k-mer（`15..=31`）。参考分歧很小（近交系）保持默认；参考分歧偏大但还想靠 DNA 锚点可试降到 `19`；低复杂度误配多可升到 `23` |
| `--guided-min-anchors` | `2` | contig DNA 定位最少锚点数（`≥1`）。`--guided-contigs` 载入的 contig 很短碎片多导致误放多时调大 |
| `--guided-read-min-anchors` | `3` | reads 招募进基因位点的最少 k-mer 票数（`≥1`，步长 4 采样）。跨物种分歧大、reads 招募太少时可降到 `2` |
| `--guided-min-margin` | `2.0` | 最佳簇必须 ≥ 该倍数 × 次佳簇才接受（防旁系串基因）。旁系极近、发现跨基因污染时调大到 `3.0` |
| `--guided-cluster-tol` | `200` | contig 锚点对角聚类容差 bp |
| `--guided-protein-k` | `5` | 纯 Rust 蛋白锚点的氨基酸 k-mer 大小（`0` 关闭纯 Rust 蛋白通道，或 `2..=12`）。参考分歧很大导致蛋白锚点误放多时调大到 `6` |
| `--guided-local-k` | `31` | 位点局部 de Bruijn 图 k 值（`15..=31`）。一般不用动；读长特别短（如 50 bp）可试 `25` |
| `--guided-min-cov` | `2` | 局部位点 contig 图的 k-mer 最低覆盖剪枝阈值（`≥1`）。**极低表达/浅测序样本片段碎时降到 `1`**（定位 contig 片段有保底不被剪） |
| `--guided-max-isoforms` | `10` | 每个参考基因最多输出的候选转录本数（`≥1`） |
| `--guided-max-reads-per-locus` | `2000000` | 单位点招募序列条数上限护栏（超出确定性保留前 N 条，防极端高表达基因撑爆内存） |
| `--guided-engine <bin\|graph>` | `bin` | 位点内解图引擎：`bin` = 后置分箱 + 局部位点图（默认）；`graph` = 参考骨架进图 + 双证据加权路径搜索 + 样本见证切分（仅 `graph` 引擎下用下面两个参数） |
| `--guided-ref-weight <F>` | `1.0` | 仅 `graph` 引擎：参考先验权重 `β`（`≥0` 有限浮点数）。`0` = 完全不看参考先验的纯样本解图对照；越大越偏向注释外显子连接 |
| `--guided-witness-cov <N>` | `2` | 仅 `graph` 引擎：不在 IRKE 干净 contig 里的 k-mer 要被样本见证所需的最少原始 read 计数（`≥1`）。极低深度样本可设 `1`；高深度测序错误多时调大可减少参考骨架错误边 |
| `--guided-contigs <FASTA>` | 无 | **直接给定已有 contigs FASTA，跳过全局 de novo 前端**（调定位/验证重跑时快很多） |
| `--guided-include-novel` | 默认关 | 把未定位 novel contig 以 `novgXXXXXX_i1` 并入主 fasta 和 `gene_trans_map` |
| `--no-unrec-rescue` | 默认关（即救援默认开启） | 关闭「未招募 reads 自行 de novo + miniprot 拆解参考路径」救援通道（miniprot 关闭或不在 PATH 时自动不执行） |
| `--unrec-min-contig <bp>` | `120` | 未招募 reads 自 de novo unitig 送入 miniprot 的最短长度（`≥60` bp，低于此片段太短不给 miniprot 拆路径） |
| `--contig-recruit <auto\|on\|off>` | `auto` | 样本 contig 中介投票招募：`auto` = 非 DNA 单独定位 contig 占比 >4% 时自动开启（推荐默认）；`on` = 强制开启（跨物种参考时可指定）；`off` = 强制关闭 |
| `--no-contig-recruit` | — | `--contig-recruit off` 的快捷写法（与 `--contig-recruit` 同时传会报错） |
| `--contig-recruit-min-anchors <N>` | `8` | contig 中介投票优先归位所需的最低 k-mer 票数（`≥2`；步长 2 采样，默认 8 票对应约 40–50 bp 精确重叠） |

miniprot 微调参数：`--miniprot-bin`（路径）、`--miniprot-max-intron`（默认 `200000`，传给 `-G`）、`--miniprot-min-contig`（默认 `300` bp，低于此不送 miniprot）、`--miniprot-keep-frac`（默认 `0.5`，同 contig 比对得分竞争保留比）。

边界与互斥（用大白话记这几条就行）：
- 有参模式与 `--recursive` 互斥；与 `--path-engine gtasm` / `rnaspades` 互斥（位点内走自己的局部组装）。
- `--KMER_SIZE` / `--multi-k` / `--no-multi-k` 在有参模式下控制的是**前面的全局 de novo contig 前端**（默认仍 multi-k auto），给了 `--guided-contigs` 前端整个跳过。
- **断点续跑与换参考**：`.ok` 断点文件在 scratch 的 `guided/` 子目录下，续跑规则与经典模式相同（同一 `--output` + 同一 `--scratch`）。程序额外做了一个防呆保护：如果同一个 scratch 上一次的**参考基因列表**和这次不一致（比如你换了 `--ref`/`--gff`），会直接报错提醒你别混结果，换新 `--output` 即可。改 `--guided-*` 调档参数但参考没变时若想强制重算定位/组装，删掉 scratch 里 `guided/` 目录（或换 `--scratch`）再跑；只想切换位点解图引擎对比则不用删，直接改 `--guided-engine` 重跑即可复用前置断点。
- **基因组与 GFF 染色体名要配套**：如果 GFF 里部分基因的染色体名（`seqid`）在 `--ref` 基因组里找不到，程序会打印 `WARNING` 告诉你跳过了多少个基因（全找不到会直接报错）。换不同物种注释文件时尤其注意确认 `.genomic.fa` / `.renamed.fa` 与 GFF 染色体命名一致。

---

## 参数说明

终端里随时可以运行 `ohoutrans --help`（或 `-h`）查看参数速查，运行 `ohoutrans --version`（或 `-V`）查看版本号。常用参数按下表分组：

### 输入与输出

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--seqType` | **必填** | `fq`（FASTQ）或 `fa`（FASTA），gzip 自动识别 |
| `--left` / `--right` | 二选一（PE 时必填） | 双端 R1 / R2 文件路径；多文件用逗号分隔，顺序一一对应 |
| `--single` | 二选一（SE 时必填） | 单端 reads 文件路径，同样支持逗号分隔多个文件；不能与 `--left`/`--right` 混用 |
| `--SS_lib_type` | 不填（非链特异性） | `FR`、`RF`（仅双端）或 `F`、`R`（仅单端） |
| `--output` | **必填** | 输出路径前缀。最终产物写在它的同级目录、以它为文件名前缀；该目录本身也会被创建 |
| `--ref` | 不填（经典 de novo） | 填了即开启有参模式：配合 `--gff` 时为参考基因组 FASTA，否则为参考转录本/CDS FASTA（见[有参组装模式](#有参组装模式)） |
| `--gff` | 不填 | 参考 GFF3/GTF 注释（`.gz` 自动识别），只能与 `--ref` 一起给 |

### 计算资源与运行控制

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--CPU` | `2` | 使用的线程数。注意不是越大越好，线程越多内存占用通常也越高（见[性能参考](#性能参考)） |
| `--max_memory` | **必填** | 内存预算，格式为正整数加 `G`（如 `32G`）。在归一化和 k-mer 计数前会做下限检查，填太小会直接报错并提示建议值；后段预算偏紧只警告不中断 |
| `--scratch <目录>` | 自动放在 `${TMPDIR:-/tmp}` 下 | 中间文件存放位置，显式指定时不做空间检查。强烈建议生产环境指向大盘，详见[中间文件与断点续跑](#中间文件与断点续跑) |
| `--no_cleanup` | 默认关闭（会清理部分大临时文件） | 加上后保留全部中间大文件（`both.fa`、`left.fa`、`right.fa`、k-mer 计数缓存等；fq 输入时还会额外写出归一化后的 `.fq`） |
| `--inchworm_cpu` | `min(6, CPU)` | 线性片段延伸（inchworm）阶段线程数，一般不用改 |
| `--bfly_stack_mb` | `256` | 路径搜索工作线程的栈大小上限（MB），遇到特殊超大组件栈溢出时再考虑调大 |

### 组装与过滤常用项

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--min_contig_length` | `200` | 最终输出转录本的最短长度（bp）。最低允许设为 `100`，低于 100 会报错 |
| `--min_kmer_count`（别名 `--min_kmer_cov`） | `1` | k-mer 最低出现次数阈值。测序错误多时可设为 `2` 降噪；低深度数据不建议调高，否则容易断图 |
| `--no_normalize_reads` | 默认关闭（即默认做归一化） | 跳过 reads 归一化。归一化能压缩过高深度 reads、显著减少后续内存和时间消耗，**一般建议保持默认开启** |
| `--normalize_max_read_cov` | `200` | 归一化时保留的最大覆盖深度，超过的 reads 会被稀释丢弃 |
| `--group_pairs_distance` | `500` | read pair 分组距离参考值（bp），一般不用改 |
| `--max_reads_per_graph` | `200000` | 单个图组件最多分配的 reads 数上限，超大复杂组件异常膨胀时再调 |

---

## 中间文件与断点续跑

### 中间文件默认放在哪？

很多用户跑挂是因为 `/tmp` 不够大，所以这一点请务必看一眼：

- **不传 `--scratch` 时**：所有中间文件（归一化产物、k-mer 计数、图构建和路径搜索目录、`.ok` 断点标记）都会写到 **`${TMPDIR:-/tmp}/ohoutrans-<输出路径哈希>/`**。哈希由 `--output` 的绝对路径算出，所以**同一个 `--output` 重跑，永远找到同一个目录**。
- **启动时会做一次磁盘空间预检**：粗略估计需要「压缩输入文件总大小 × 6」，且至少 4 GB。如果默认临时目录不可写、或者所在磁盘可用空间不够，程序会打印一条 `WARNING`，然后**把中间文件改放到 `--output` 目录里继续跑**。
- **什么时候必须显式指定 `--scratch`**：
  - 集群的 `/tmp` 通常很小，或者是内存盘（tmpfs，写进去直接吃物理内存！）。
  - 如果你的 `/tmp` 是 tmpfs，中间文件几十 GB 写进去会直接引发内存耗尽（OOM），**哪怕你 `--max_memory` 填得再小也没用**。
  - 生产环境建议直接加：
    ```bash
    --scratch /data/bigdisk/ohoutrans_scratch
    ```
    这时中间文件会写到 `/data/bigdisk/ohoutrans_scratch/<output 最后一级名字>/` 下。显式指定 `--scratch` 时，程序相信你对磁盘有数，**不再做空间预检，失败也不会自动换目录**。

### 中断了怎么接着跑？

ohoutrans 在每个大阶段完成后会写一个 `.ok` 检查点文件（放在中间文件目录里）。

- **怎么续跑**：用**原来的 `--output`**（如果你之前加了 `--scratch`，这次也必须加**同一个** `--scratch`）重新执行同一条命令。已经有 `.ok` 标记的阶段会直接跳过。
- **改参数重跑要谨慎**：`.ok` 只是「这个阶段跑完了」的标记，**不会去核对这次参数和上次是否一致**。因此：
  - 如果换了输入 reads 文件、改了 `--seqType`、改了 `--SS_lib_type`，或者改变了去冗余之前的流程设置并想让改动生效，**请换一个新的 `--output`**，或者先手动删掉旧的中间文件目录（或里面的 `.ok` 文件）再跑。
  - 改 `--output` 路径（哪怕只是换了个目录名）会改变默认中间目录的哈希，相当于全新开跑。
- **跑完后 scratch 目录不会自动删**：里面还留着图构建/路径搜索的中间结果和 `.ok` 文件（占空间可能不小）。确认结果满意后，可以手动把整个 `ohoutrans-<哈希>` 目录删掉。
- **不要让两个任务同时用同一个 `--output` 跑**：它们会共用同一个中间目录和 `.ok` 文件，互相踩踏导致结果损坏。并行跑不同样本时给不同的 `--output` 即可。

---

## 常见问题与边界

### `--max_memory` 到底是怎么工作的？

很多用户以为 `--max_memory 32G` 会像作业系统的 cgroup 一样保证程序绝不超过 32 GB，**不是的**。它的真实作用有两层：

1. **启动前的预算下限检查（硬检查）**：在 reads 归一化和 k-mer 计数阶段，程序用保守公式估算「输入文件至少需要 1.2 倍大小的内存才能放下输入和哈希表」。如果你的 `--max_memory` 比这个估算值小，程序直接报错退出，并在报错里告诉你建议改成多少 `G`（比如 `Please increase --max_memory (e.g. --max_memory 32G)`）。归一化阶段按「原始输入文件总字节数」估算（`.gz` 文件按压缩后大小算），计数阶段按「合并后未压缩 FASTA 的字节数」估算。
2. **后段阶段的软提醒 + 哈希表预分配参考**：到了建图、定量、路径搜索阶段，预算偏小只会打印 `WARNING` 继续跑（因为这些阶段按组件逐个处理，峰值主要看最大那个组件有多大）。哈希表初始预留槽位数也会参考 `--max_memory`。
3. **它不会阻止操作系统 OOM**：实际运行峰值内存还和 `--CPU` 线程数、转录组复杂度、组件大小有关。如果机器内存小，建议**同时控制 `--CPU` 并给真实物理内存留余量**；被 OOM killer 杀掉后把 `--max_memory` 和机器可用内存对齐检查一遍，再重跑续跑即可。

### 被 OOM（内存不足）杀掉怎么办？

按优先级排查：

1. **先看 scratch 在哪**：`--scratch` 是不是落在了 `/tmp`？用 `df -T /tmp` 看一眼，如果类型是 `tmpfs`，中间文件写进去占的就是内存——立刻改用指向物理硬盘的 `--scratch` 重跑。
2. **降低 `--CPU`**：k-mer 计数的并发累加缓冲随线程数增多，线程砍半（例如 32 → 16）通常能省下一笔可观的峰值内存。
3. **别随便关掉归一化**：保留默认的 reads 归一化能大幅减少进入组装的冗余 reads；只有在你明确知道自己在做什么时才用 `--no_normalize_reads`。
4. **合理设置 `--max_memory`**：填机器或作业系统分配给你的真实可用内存预算（比如分到 64 GB 就填 `--max_memory 60G`），不要虚填 500G。

### 为什么同一个数据跑两次，结果文件不能逐字节 `diff` 对上？

这是并行组装的正常现象：

- 并行构建线性片段（contig）时，同分数种子的处理先后次序不固定，会让少量转录本在末端长短或包含关系上略有差异。
- 输出的 FASTA 记录遍历顺序也不保证每次一样。

所以比较两次结果或两个版本时，请按「序列集合 / 聚类相似性 / BUSCO / 定量指标」来比，不要用 `cmp` 或 `diff` 逐字节比。自己两次重复跑的结果整体高度一致，个别末端截断差异不影响下游统计口径。

### 支持什么、不支持什么？

**支持**：

- 双端（PE）和单端（SE）短读长 RNA-seq 数据（de novo 与参考引导 `--ref` 两种模式）；
- FASTQ / FASTA 输入，gzip 自动解压；
- 链特异性（`FR`、`RF`、`F`、`R`）与非链特异性文库；
- 多 k 迭代组装、家族拆分与去冗余交付、断点续跑；
- 可选的分区重组装（`--recursive`）与两种备选路径搜索引擎（见[高级选项](#高级选项)）。

**不支持（传对应参数会直接报错或提示不支持）**：

- 长读长数据（PacBio / ONT）以及长短读混合组装（`--long_read` 等参数不存在）；
- Trinity 式的 bowtie 基因组引导入口（`--genome_guided` 参数不接受——ohoutrans 自己的有参路线用 `--ref [--gff]`，见上文）和 DNA 基因组组装；
- 内部做 reads 比对或表达定量（没有 bowtie、salmon 步骤，`--no_bowtie`、`--no_salmon` 也不需要传）；
- Jaccard 剪枝读聚类模式；
- 把单端和双端 reads 混在一条命令里一起传（`--single` 和 `--left/--right` 互斥）。如果你的项目既有 SE 又有 PE，推荐先分别组装或用合规方式预处理合并，不要硬塞进同一个参数。

---

## 高级选项

下面这些参数当前版本都支持，但**默认配置已经是综合表现最好的组合**，除非你知道自己在解决什么具体问题，否则保持默认即可。

| 参数 | 默认 | 说明 |
|---|---|---|
| `--path-engine classic\|rnaspades\|gtasm` | `classic` | 组件内路径搜索引擎。`classic` 是主力引擎。`rnaspades` 是规则化路径延伸引擎（偏高精度、召回偏保守，可以直接配合默认多 k 使用）。`gtasm` 是实验性引擎：必须同时给 `--gt-weights <权重文件路径>`（缺了会报错）；它只在 k=25 的单 k 图上验证过，所以不显式传 `--multi-k` 时程序会强制退回单 k 并警告，显式传了 `--multi-k` 也会警告「组合未验证」。`gtasm` 和 `rnaspades` 都不能和 `--recursive` 一起用 |
| `--recursive` | 关闭 | 分区递归重组装：先对 reads 分区，每个分区独立跑一个迷你组装流程再汇总，高深度大数据集有时能拼得更全。注意：它目前**不支持多 k**——单独加 `--recursive` 会自动退回单 k（可用 `--KMER_SIZE` 指定 k，会打印警告）；如果同时显式写 `--multi-k ...` 会直接报错 |
| `--gap-close-spades` | 关闭 | 建图后对图上的末端缺口尝试利用双端 reads 证据做缺口缝合。只对双端数据生效（单端给了会警告并忽略）；`--recursive` 下不生效 |
| `--graph-clean-rnaspades` | 关闭 | 建图后额外做一轮相对覆盖度图清理（去除末端毛刺和低支持分支等），风格参考 rnaSPAdes；`--recursive` 下不生效 |
| `--stitch` | 关闭 | 输出层缝合：在汇总出转录本后扫描原始 reads，尝试把被同一条 read 同时覆盖到的断点两侧片段接起来，缓解转录本断成两截的问题；默认关闭，开启后会多花一轮扫描原始 reads 的时间 |
| `--weld-min-glue <整数>` | `auto`（不传即自动） | 控制拼接片段时要求的最少 read 支持数。默认按读长自动决定：读长 ≥ 150 bp 用 `1`，短于 150 bp 用 `2`；传具体整数可覆盖 |
| `--weld-glue-factor` | `0.05` | 拼接证据的宽松程度系数，调低会让跨组件拼接更容易发生 |
| `--cluster-max-size` | `25` | 聚类（BubbleUp）最大簇大小 |
| `--no-rtt-multi-kmer` | 默认开启多值索引 | 关闭 reads 归属阶段的「共享 k-mer 多组件索引」（默认开启能救回跨组件交界处的 reads 桥接），一般不需要关 |

此外，`--gtasm-bulge-dual`、`--gtasm-pair-support`、`--gtasm-frag-merge`、`--no-gtasm-visited-walk` 是只在 `--path-engine gtasm` 下起作用的实验开关；`--bfly-no-path-merging`、`--bfly-empty-retry` 是路径搜索去冗余和空组件重试的实验开关。它们默认全部关闭，正常跑流程不用理会。

---

## 性能参考

实际耗时和峰值内存受数据复杂度、CPU 型号、线程数、磁盘类型（本地 SSD/NVMe 与 NFS 差异很大）影响很大。下面给几组实测数据帮你估算量级，原始记录见 [`docs/benchmarks.md`](docs/benchmarks.md) 和 [`docs/opt-log.md`](docs/opt-log.md)。

- **大数据集端到端表现（150 bp 某植物转录组数据，约 2135 万对 PE，32 线程级别测试）**：
  - 在多 k 默认开启后的 v0.6.0 压测中，全程墙钟时间约 **25~28 分钟**，峰值常驻内存（RSS）约 **21.1 GB**（该配置刚引入多 k 时约为 34~35 分钟 / 峰值 83 GB）。
  - 当前默认链还包含最后的去冗余与 reads 投票步骤，会在组装完成后额外增加一段家族比对和扫 reads 的时间（数据越大越明显，规划作业时长时请预留余量）。
- **多 k 对低表达转录本的找回效果（同一某植物数据）**：以「参考转录本 ≥95% 长度被覆盖且序列一致性 ≥95%」为全长召回口径，单 k=25 约为 **31.5%**，默认多 k 链提升到约 **44%~45%**。
- **默认 `principal.fa` 去冗余效果（某植物数据，BUSCO eudicots_odb10 蛋白模式，`n=2326`，经 TransDecoder 翻译评估）**：

  | 结果文件 | 序列数 | 完整度 C | 单拷贝 S | 重复度 D |
  |---|---|---|---|---|
  | 全集 `ohoutrans.fasta` | 146,234 | 88.0% | 47.0% | 41.0% |
  | 默认交付集 `principal.fa`（len≥500 且 supp≥10） | 44,522 | 81.3% | 72.4% | 8.8% |

  可以看到：去冗余把 BUSCO 重复率从 41% 压到了 8.8%，单拷贝比例大幅上升，完整度从 88.0% 降到 81.3%——丢掉的那部分完整基因主要是「完整 ORF 恰好只存在于某个非代表 isoform 里」的情况。**这就是为什么做表达定量要用全集，做基因集质量评估和统计用 `principal.fa`。**
- **线程数与内存的关系（历史单 k 模式下 1000 万对 PE 实测，v0.4.0 数据供参考）**：

  | `--CPU` | 端到端耗时 | 峰值内存 RSS |
  |---|---|---|
  | 8 | 11 分 20 秒 | 22.7 GB |
  | 16 | 9 分 12 秒 | 28.5 GB |
  | 32 | 8 分 00 秒 | 33.7 GB |
  | 64 | 7 分 37 秒 | 37.2 GB |

  规律很直观：线程从 32 加到 64，只快了 23 秒（约 5%），内存却多占了 3.5 GB，CPU 计算总量还多花约 27%。**一般 8~32 线程的性价比最高**；内存吃紧时优先降线程，不要盲目堆核。

---

## 版本迭代记录

这里按时间倒序保留各主要版本的核心变化，方便老用户核对升级差异。**日常只看「当前主线」和最新正式 tag 即可**；历史版本条目里的产物名、参数范围是当时的状态，不一定适用于今天。

### 当前主线（main 分支，v0.7.0 之后，尚未打新 tag，2026-12-27）

- **项目正式更名为 `ohoutrans`**：仓库迁至 `shengxinzhuan/ohoutrans`，Rust crate 名、二进制名全部改为 `ohoutrans` / `ohoutrans-*`。
  - 主命令从旧的 `trinity` / `trinity-cli` 变为 **`ohoutrans`**。
  - 最终产物后缀从旧的 `*.Trinity.fasta` / `*.Trinity.principal.fa` / `*.Trinity.family_map` 改为 **`*.ohoutrans.fasta` / `*.ohoutrans.principal.fa` / `*.ohoutrans.family_map`**（gene_trans_map 相应变为 `*.ohoutrans.fasta.gene_trans_map`）。**旧脚本里写死后缀路径的地方需要同步改。**
- **修复大规模 reads 归一化时的 VMA 耗尽崩溃（重要稳定性修复）**：旧版把 FASTQ 转 FASTA 时对每条 read 单独分配一个小缓冲区，两千万级 reads 在 mimalloc 分配器下会产生数万个 64 KB 映射区（VMA），撞上 Linux 默认的 `vm.max_map_count`（65530）上限，导致明明还有 200 GB+ 空闲内存却报 `mmap ... ENOMEM`、无法分配数 GB 内存而退出。
  - 现在改为「先算总长度一次性分配一整块内存，再分块并行直接写入」，全程几乎零逐条小分配；同时把归一化统计、配对合并、抽读等路径里隐藏的逐任务/逐条小分配（包括 Rayon 非索引 `collect` 产生的链表节点分配）一并清掉。实测 200 万对（400 万条）reads 归一化峰值 VMA 只有 **816 个**（上限 65530），峰值内存约 1.79 GB，彻底摆脱对 root 调 `sysctl` 的依赖。
  - 新增了基于计数分配器的内存分配回归测试，防止这类问题悄悄回来。
- **全管线内存布局优化**：reads / contig 序列读取（FASTA arena）、非冗余 k-mer 模板表、图构建的交叉与事件缓冲、regroup 的转录本 k-mer 索引、去冗余统计行与名字集合等，全部改为连续内存块存储，消除百万级 `Vec<Vec<u8>>` / `String` 小对象开销，进一步压低峰值内存。
- **文档更新**：明确默认交付就是去冗余后的 `principal.fa` 与全量 `ohoutrans.fasta` 并存（以及当前这份重写的中英 README）。
- **新增有参（参考引导）组装模式（`--ref` / `--gff`，非 Trinity 路线）**：借鉴 reseq2gene 锚点定位与局部位点组装思想并按 RNA-seq 多 isoform 重新设计——支持参考基因组+GFF3/GTF 与参考转录本/CDS FASTA 两类参考；de novo contig 前端复用 ohoutrans 多 k inchworm（可用 `--guided-contigs` 跳过），三通道定位（DNA locus-unique k-mer + 2× margin 防旁系 + 分段投影、纯 Rust 拼接 CDS 6 帧蛋白锚点、miniprot 0.18 `cs` 无缺口块拼接收纳第三通道），原始 reads 锚点投票流式分箱，位点内用 ohoutrans IRKE 延伸干净局部 contig 再做 unitig 图流分解多异构体路径输出（序列全来自样本，不填参考碱基）。默认产出 `<gene>_i<N>` 命名的主转录本与精确两列 `gene_trans_map`（兼容 `regroup`），新增 `gene_manifest.tsv`（`full`/`partial`/`missing`）、`placements.tsv` 和 `novel.fa` 侧车；支持 `.ok` 断点续跑与换参考防串保护。Conda `environment.yml` 同步加入 `bioconda` 源和 `miniprot =0.18`，一键脚本 `--cn-mirror` 同步镜像两个源。
- **有参跨物种招募与局部候选选优优化**：位点候选排序改为按「净外显子有效碱基分」（投影匹配碱基数减内部非外显子插入惩罚），输出精确剪接链比例提升；新增样本 contig 中介投票招募（`--contig-recruit auto|on|off` 默认 `auto`），按非 DNA 单独定位 contig 占比自适应决定是否让已定位样本 contig 参与 reads 归位（样本对样本匹配抗跨物种 DNA 分歧），本种/近缘种自动走纯 DNA 招募零额外开销，跨物种分歧大的参考自动开启以提升蛋白与全长转录本恢复。
- **有参远缘参考优化：局部图投影首尾外推 + 双轨未招募救援**：① 修复局部位点 unitig 在参考外显子轴上的投影区间只取内部精确锚点、不外推到序列首尾的问题——跨物种分歧大、精确锚点稀疏时未锚定头尾导致相邻重叠 unitig 被单调邻接误杀，现按首末切片各自对角线外推（跨 junction 桥接 unitig 同样安全），跨属参考 N50 大幅提升；② 未招募救援改为「严格长路径候选 + 宽松 miniprot `cs` 外显子块回喂局部图」双轨，避免宽松长路径直接塞候选造成转录本虚胀。默认 `auto` 参数端到端实测：本种参考表达蛋白 `id95_cov90` +0.82pp（BAM 支撑蛋白 `id95` 达 96.52%），近缘种参考 A +0.96pp，跨属外类群参考 C +1.64pp（BAM 支撑 `id95` +1.71pp、R90 +1.90pp、内含子链恢复 +1.40pp、N50 +54%），三档 `full` 基因数均净增、`missing` 均净减。详见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md) 第九节。
- **新增未招募 reads 救援通道（默认开启，可 `--no-unrec-rescue` 关闭）**：完全未被 DNA 招募分箱的原始 reads 互补写入 64 个分片，分片并行纯 Rust unitig 自 de novo 拼成样本 contig，再由 `miniprot` 按参考蛋白 `cs` 密码子可信块拆解拼接出接近参考的剪接路径候选（碱基 100% 来自样本 contig，自动跳过 contig 内未剪接 intron、剔除移码块并做旁系 AS 过滤），并入各基因候选统一去重输出；配独立 `04b_unrec_rescue.ok` 断点与 `bins/` 严格互补无重复，`--unrec-min-contig` 控制进 miniprot 的 unitig 最短长度。
- **位点局部组装求解器重写与 seqid 防呆保护（有参模式）**：重写 `bin` 引擎位点内 unitig 路径求解，修复旧流分解共享边被清零与下标 fallback 造成的内部片段洪水，加入参考外显子轴单调约束与外显子覆盖进度加权，显著提高精确剪接链恢复与输出精度；GFF 基因染色体名在参考基因组中部分找不到时新增醒目 `WARNING`。某植物本种 EviAnn 注释下的实测复现数据见 `docs/guided-benchmark.md`。
- **有参新增 `--guided-engine bin|graph` 双解图引擎并存**：新增「参考骨架进图 + 双证据 best-first 多路径搜索 + 逐碱基样本见证门控」的 `graph` 引擎（`--guided-ref-weight` 控制参考先验权重 β、`--guided-witness-cov` 控制非干净 contig k-mer 的最低 read 见证深度），与默认 `bin` 引擎共享前端/定位/招募分箱断点，但各自使用独立的 `locus_tx*.fa` 缓存与 `05_locus_asm*.ok` 断点，方便在同一 scratch 上直接 A/B；真实数据对照记录见 `docs/guided-benchmark.md`。
- **新增 Conda 一键部署**：新增根目录 `environment.yml`（`conda-forge` + `bioconda` + `nodefaults`，装 `rust >=1.87`、`c-compiler`、`git`、`ca-certificates` 和 `miniprot =0.18`）与一键脚本 `scripts/install_conda.sh`——默认用经典 `conda` + 严格 channel 优先级建环境（避免 mamba 2 / flexible 优先级在该工具链组合上求解回溯卡死）、编译 5 个二进制并安装进环境 `bin/`；支持 `--cn-mirror`（临时用中科大 USTC 镜像拉 conda 包，不改用户 `~/.condarc`）、`--in-current-env`（在已手动激活的环境里直接编译安装）和 `--update-env`（环境已存在时默认直接复用重编，加此旗标才按 yml 更新包）。已在真实 Conda 环境全分支实测并跑通端到端组装。
- **命令行易用性补齐**：主程序新增 `--help` / `-h`（打印完整参数与产物说明）和 `--version` / `-V`；发布包内全部 5 个二进制（`ohoutrans` 与 `ohoutrans-kmer` / `ohoutrans-inchworm` / `ohoutrans-chrysalis` / `ohoutrans-butterfly`）统一支持 `--help` / `-h` 输出到 stdout 并以退出码 0 结束、`--version` 打印各自的「二进制名 + 版本号」（除 `ohoutrans-butterfly` 因 `-V` 保留作 verbosity 外，其余 4 个也支持 `-V` 查版本）。修正了阶段工具帮助文本里残留的 `inchworm` / `butterfly` 旧程序名；阶段工具在子命令后加 `--help`（如 `ohoutrans-kmer count --help`）也能正常显示帮助。同时修复了 `ohoutrans-chrysalis chrysalis-all` 因提前校验参数残留导致 `-multi_kmer` / `-glue_factor` / `-min_glue` / `-max_cluster_size` 被误报为未知参数的问题，并在其帮助文本中补全这 4 个参数说明。
- 主程序不带参数运行，或遇到未知参数、参数值格式错误时，在 stderr 追加 `Run 'ohoutrans --help' for usage.` 提示。`--max_memory` 非法报错改为直接说明「正整数 + G」格式、回显错误输入和示例 `32G`，并顺带拒绝 `0G` 和字节数溢出输入（去掉了旧报错里残留的 jellyfish 字样）；k-mer 计数阶段日志标签从 `Jellyfish count` 改为 `k-mer count`（内部 `.ok` 断点文件名保持不变，不影响已有任务续跑）。

### v0.7.0（2026-10-29）

- **去冗余交付链（regroup）转正为默认开启**：一次运行默认同时给出全量转录本和「每家族一条代表」的交付集。
  - 家族拆分用纯序列证据区分可变剪接 isoform 与旁系同源基因，避免把不同旁系硬并成一个家族。
  - 选代表时引入原始 reads k-mer 投票，抑制「序列看着长但其实没有 reads 支持」的脏延伸。
  - `principal.fa` 默认过滤门槛：代表长度 ≥500 bp 且 read 票数 ≥10；提供 `--no-regroup`、`--principal-min-len`、`--principal-min-supp`、`--regroup-cov` 用于回退和调档。
- 在某植物数据 BUSCO 对照中，家族拆分与代表选择大幅降低了重复序列比例，长度/票数过滤后序列数与参考注释的基因/转录本量级更接近。
- *注：v0.7.0 tag 当时的输出文件名后缀仍是 `.Trinity.*`（例如 `<out>.Trinity.fasta`），改用 `.ohoutrans.*` 是更名之后 main 分支的变化。*

### v0.6.0（2026-09-06）

- **默认组装链完善**：多 k `auto` 自动选 k 配合可信片段注入成为默认形态；reads 归属阶段的多值 k-mer 索引（救回跨组件交界处断开的 reads 桥）默认开启；拼接最小 read 支持数（`weld-min-glue`）按读长自适应（≥150 bp 取 1，短读取 2）。
- **k-mer 编码扩容与 auto 顶 k 调整**：内部 k-mer 键位宽扩到 256 bit，支持显式指定 k 最大到 **127**；但 `auto` 模式的最高 k 实测在 63 以上会损失低表达区召回，因此给 auto 的顶 k 加了 63 的钳制（显式 `--multi-k` 列表不受 63 限制）。
- **两轮内存与速度优化**：通过归一化计数分片共享表、窄键（u64/u128）计数直通、消除中间整表复制、图构建平铺内存、及时释放中间表等手段，某植物数据端到端时间从约 34:57 缩短到约 25~28 分钟，峰值 RSS 从 **83 GB 降到约 21.1 GB**；同时修复了 mimalloc 滞留页在大表翻倍时的 OOM 隐患（程序内默认 `PURGE_DELAY=0`）。
- **工程存储优化**：组件中间结果改为按分区打包存储（`graphs.pack`/`butterfly.pack` 等），不再为每个组件写几个碎文件（数万组件就是近十万个文件），大幅降低网络文件系统（NFS）上的元数据压力。

### v0.5.0（2026-09-01）

- **多 k 迭代组装默认开启**（当时为 `--multi-k auto`）：小 k 轮次先建线性片段，把其 k-mer 以「存在即可、不改动深度计数」的方式注入下一轮计数表，最后一轮跑完整流程。k-mer 键扩至 u128（当时支持 k ≤ 63）。
- **计算热点并行化与免拷贝**：图构建（GraphFromFasta）哈希化与并行、reads 归属（ReadsToTranscripts）查询结构提速、文件转库与归一化计数并行免拷贝等，使某植物数据（150 bp、2135 万对）全程从约 137 分钟降到约 31 分钟；全长召回率 R_full 从单 k=25 的 31.5% 提升到双 k 的 43.9%（三 k 约 45.3%）。

### v0.4.0（2026-08-27）

- **I/O 与系统开销专项优化**：组件小文件打包（消灭十几万小文件，butterfly 阶段耗时显著下降）；`--scratch` 参数引入并默认把中间文件放到本地临时目录（带磁盘空间检查和自动回落到 `--output` 的机制）；归一化便捷文件名改用硬链接消除双写；FASTQ 归一化直接输出 FASTA，跳过 `norm.fq` 全量落盘再转格式的往返；全局启用 mimalloc 分配器。
- 在当时默认的单 k 流程下，拟南芥真实数据（10M PE、8 线程）端到端从 v0.0.1 的约 54 分钟缩短到约 11.3 分钟；实测 16~32 线程是耗时与内存的性价比较好区间。

### v0.3.0（2026-08-26）

- **首轮端到端大幅提速**：通过去掉 k-mer 计数到组装之间的文本 dump 落盘（改二进制内存直传）、reads 归属查询结构优化（约 16×）、归一化提速（约 3.6×）、组件分区写出优化，拟南芥真实数据 8 线程端到端从约 54 分钟降到约 17 分钟（-69%），组装指标与基线一致。
- 加入 `--recursive` 分区递归组装模式与配套的基准评估/参数扫描工具链。

### v0.2.0（2026-08-22）

- 引入基于 POG（partial order graph）的流分解与 read 支持度加权路径过滤实验路径引擎，在当时的 dev1 测试集上 F1 首次小幅超过 classic（15.1% vs 14.9%）；同期也测试了纯流分解引擎。
- 初版 `--recursive` 分区重组装与参数扫描基准工具落地。
- *说明：`pogflow` / `flow` 这两个早期实验路径引擎后来已从主线退役，**当前版本 `--path-engine` 只接受 `classic`、`rnaspades`、`gtasm`**，请不要照老文档传 `pogflow`。*

### v0.0.1（2026-08-20，首个发布 tag）

- 首个完整跑通全流程的版本：包含自研的线性片段延伸（Inchworm 阶段）、图构建与聚类（Chrysalis 阶段）、路径搜索（Butterfly 阶段）以及 reads 归一化和 k-mer 计数，全部收进单一 Rust 二进制，摆脱 Perl / Java / 外部 k-mer 计数器的运行时依赖。
- 当时为单 k 模式（默认 k=25，k 上限 32），k-mer 键使用 u64。后续版本在此之上逐步发展出多 k、内存压缩、家族去冗余和如今的 ohoutrans 独立形态。

---

## 开发者信息

这部分只给想修改 ohoutrans 源码或跑交叉验证的贡献者看，普通用户可以直接跳过。

### 运行测试

```bash
cargo test --workspace
```

测试套件包含各 crate 单元测试、组件级等价测试，以及专门监控堆分配次数的内存分配回归测试（`crates/ohoutrans-kmer/tests/alloc_regression.rs` 和 `crates/ohoutrans-chrysalis/tests/alloc_regression.rs`，用于锁死「不能按 read 条数产生小堆分配」这类回归）。修改后请同时跑 debug 和 `--release` 确认通过。

### 代码结构一览

| Crate / 目录 | 负责什么 |
|---|---|
| `crates/ohoutrans` | 主二进制入口、命令行参数解析、全流程编排、断点检查点、多 k 轮次调度、去冗余（regroup）输出 |
| `crates/ohoutrans-kmer` | k-mer 计数（分层窄键 / 分片表）、reads 归一化（diginorm）、k-mer 覆盖统计、FASTQ→FASTA 转换 |
| `crates/ohoutrans-inchworm` | 从 k-mer 种子做线性片段（contig）延伸 |
| `crates/ohoutrans-chrysalis` | k-mer 图构建、序列聚类、reads 归属组件、组件图定量与分区写出 |
| `crates/ohoutrans-butterfly` | 组件级 de Bruijn 图路径搜索与转录本输出（classic / rnaspades / gtasm 引擎） |
| `crates/ohoutrans-common` | 公共基础模块：2-bit k-mer 编码、FASTA/FASTQ 读写（含 gzip）、哈希、计时、命令行解析器等 |
| `xtask` | 开发用辅助任务（基准测试、与外部参考实现的交叉验证脚本封装等） |

### 交叉验证与开发文档

`xtask` 里带有与外部参考工具链做交叉对比的开发命令（`cargo xtask xcheck-upstream`、`eval-upstream` 等）。这类命令**只用于开发验证**，需要你另外准备外部参考源码树（通过环境变量 `TRINITY_SRC` 指定）和参考运行环境（jellyfish、java 等），与 ohoutrans 本身的日常编译和运行完全无关。环境准备细节见 [`docs/setup.md`](docs/setup.md)。

深入设计、基准原始数据和各阶段差异记录：

- [`docs/benchmarks.md`](docs/benchmarks.md)：各阶段与线程扩展性基准原始记录
- [`docs/opt-log.md`](docs/opt-log.md)：多 k、内存与速度优化、去冗余调参的完整实验日志
- [`docs/implementation-map.md`](docs/implementation-map.md)：各模块实现细节与行为差异对照清单
- [`docs/guided-benchmark.md`](docs/guided-benchmark.md)：有参模式 `bin` / `graph` / 经典 de novo 三路实测对照与口径说明
