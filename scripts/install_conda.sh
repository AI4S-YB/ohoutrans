#!/usr/bin/env bash
# ohoutrans Conda 一键部署脚本（面向新手）
# 详见 print_help() 或执行 bash scripts/install_conda.sh --help

set -euo pipefail

print_help() {
    cat <<'EOF'
ohoutrans Conda 一键部署脚本（面向新手）

用法一（全自动，推荐）：自动创建 ohoutrans 环境，编译并安装进该环境的 bin/：
  bash scripts/install_conda.sh
  国内服务器官方源太慢可加 --cn-mirror（临时改用中科大镜像，不修改 ~/.condarc）：
  bash scripts/install_conda.sh --cn-mirror
  如果环境已存在，默认直接复用环境快速重编安装；加 --update-env 才会先按 yml 更新环境包：
  bash scripts/install_conda.sh --update-env

用法二（已手动建好环境）：先 conda env create -f environment.yml && conda activate ohoutrans，再执行：
  bash scripts/install_conda.sh --in-current-env

可选环境变量：
  OHOUTRANS_ENV_NAME   环境名（默认 ohoutrans，仅在自动建环境模式下生效）
  OHOUTRANS_USE_MAMBA=1 强制使用 mamba 建/更新环境（默认用经典 conda，求解更稳）
EOF
}

ENV_NAME="${OHOUTRANS_ENV_NAME:-ohoutrans}"
IN_CURRENT_ENV=0
CN_MIRROR=0
UPDATE_ENV=0

for arg in "$@"; do
    case "$arg" in
        --in-current-env)
            IN_CURRENT_ENV=1
            ;;
        --cn-mirror)
            CN_MIRROR=1
            ;;
        --update-env)
            UPDATE_ENV=1
            ;;
        -h|--help)
            print_help
            exit 0
            ;;
        *)
            echo "未知参数: $arg（可用 --in-current-env、--cn-mirror、--update-env 或 --help）" >&2
            exit 1
            ;;
    esac
done

cd "$(dirname "${BASH_SOURCE[0]}")/.."
PROJECT_ROOT="$(pwd)"

echo "=========================================="
echo " ohoutrans Conda 安装助手"
echo " 项目目录: ${PROJECT_ROOT}"
echo "=========================================="

# ---------- 模式二：用户已经自己激活好了环境 ----------
if [[ "$IN_CURRENT_ENV" -eq 1 ]]; then
    if [[ -z "${CONDA_PREFIX:-}" ]]; then
        echo "错误: 当前没有激活任何 Conda 环境（CONDA_PREFIX 为空）。" >&2
        echo "请先执行：conda activate ${ENV_NAME}" >&2
        echo "然后再运行：bash scripts/install_conda.sh --in-current-env" >&2
        exit 1
    fi
    echo "[1/2] 使用当前已激活的 Conda 环境: ${CONDA_DEFAULT_ENV:-${CONDA_PREFIX}} (${CONDA_PREFIX})"
else
    # ---------- 模式一：自动找 conda/mamba 并建环境 ----------
    CONDA_BIN="${CONDA_EXE:-}"
    if [[ -z "$CONDA_BIN" || ! -x "$CONDA_BIN" ]]; then
        CONDA_BIN="$(command -v conda 2>/dev/null || true)"
    fi
    if [[ -z "$CONDA_BIN" || ! -x "$CONDA_BIN" ]]; then
        for cand in \
            "$HOME/miniconda3/bin/conda" \
            "$HOME/miniforge3/bin/conda" \
            "$HOME/mambaforge/bin/conda" \
            "$HOME/anaconda3/bin/conda" \
            "/opt/conda/bin/conda"
        do
            if [[ -x "$cand" ]]; then
                CONDA_BIN="$cand"
                break
            fi
        done
    fi
    if [[ -z "$CONDA_BIN" || ! -x "$CONDA_BIN" ]]; then
        echo "错误: 没找到 conda。请先安装 Miniforge 或 Miniconda：" >&2
        echo "  https://github.com/conda-forge/miniforge" >&2
        exit 1
    fi

    # 严格 channel 优先级：避免用户 ~/.condarc 里 flexible 优先级导致
    # rust + c-compiler(gcc 交叉工具链) 在 libsolv 中出现大规模版本回溯空转。
    export CONDA_CHANNEL_PRIORITY=strict

    # 默认使用经典 conda：实测部分 mamba 2（libmamba）版本在 rust>=1.87 + c-compiler
    # 组合上求解器回溯极慢甚至卡死，经典 conda 约 25s CPU 即可出解且每台机器都有。
    # 如用户确认自己的 mamba 快，可设 OHOUTRANS_USE_MAMBA=1 显式指定。
    INSTALLER="$CONDA_BIN"
    if [[ "${OHOUTRANS_USE_MAMBA:-0}" == "1" ]]; then
        if [[ -n "${MAMBA_EXE:-}" && -x "${MAMBA_EXE:-}" ]]; then
            INSTALLER="$MAMBA_EXE"
        elif command -v mamba >/dev/null 2>&1; then
            INSTALLER="$(command -v mamba)"
        elif [[ -x "$(dirname "$CONDA_BIN")/mamba" ]]; then
            INSTALLER="$(dirname "$CONDA_BIN")/mamba"
        fi
    fi
    echo "使用安装器: $INSTALLER"

    # 准备 yml 路径：--cn-mirror 时生成一份临时的镜像版 yml，不动仓库文件和 ~/.condarc
    ENV_YML="$PROJECT_ROOT/environment.yml"
    TMP_DIR=""
    cleanup_tmp() {
        if [[ -n "$TMP_DIR" && -d "$TMP_DIR" ]]; then
            rm -rf "$TMP_DIR"
        fi
    }
    trap cleanup_tmp EXIT

    if [[ "$CN_MIRROR" -eq 1 ]]; then
        TMP_DIR="$(mktemp -d)"
        ENV_YML="$TMP_DIR/environment.cn.yml"
        sed -e 's|^\([[:space:]]*-[[:space:]]*\)conda-forge[[:space:]]*$|\1https://mirrors.ustc.edu.cn/anaconda/cloud/conda-forge|' \
            -e 's|^\([[:space:]]*-[[:space:]]*\)bioconda[[:space:]]*$|\1https://mirrors.ustc.edu.cn/anaconda/cloud/bioconda|' \
            "$PROJECT_ROOT/environment.yml" > "$ENV_YML"
        if ! grep -q "https://mirrors.ustc.edu.cn/anaconda/cloud/conda-forge" "$ENV_YML" \
            || ! grep -q "https://mirrors.ustc.edu.cn/anaconda/cloud/bioconda" "$ENV_YML"; then
            echo "错误: 生成镜像版 environment yml 失败（environment.yml 格式可能已变动）。" >&2
            exit 1
        fi
        echo "国内镜像模式: conda-forge / bioconda → 中科大 USTC 镜像（含 miniprot）"
    fi

    if "$CONDA_BIN" run -n "$ENV_NAME" rustc --version >/dev/null 2>&1; then
        if [[ "$UPDATE_ENV" -eq 1 ]]; then
            echo "[1/3] Conda 环境 '$ENV_NAME' 已存在，按 environment.yml 更新依赖（--update-env）..."
            # 注意：新版 conda env update 不接受 -y/--yes（它本身就不询问确认）
            "$INSTALLER" env update -n "$ENV_NAME" -f "$ENV_YML" --prune
        else
            echo "[1/3] Conda 环境 '$ENV_NAME' 已存在且含 Rust，直接复用快速编译安装（如需按 yml 更新包请加 --update-env）..."
        fi
    else
        echo "[1/3] 创建 Conda 环境 '$ENV_NAME'（安装 Rust + C 编译器）..."
        if ! "$INSTALLER" env create -n "$ENV_NAME" -f "$ENV_YML" -y; then
            echo "错误: 创建 Conda 环境失败。" >&2
            echo "如果提示同名目录已存在，可能是上次中断留下的空目录，确认里面没有重要数据后可删除再重试：" >&2
            echo "  $(dirname "$(dirname "$CONDA_BIN")")/envs/${ENV_NAME}" >&2
            exit 1
        fi
    fi

    # 在非交互式 bash 脚本里，必须先 source conda.sh 才能用 conda activate
    CONDA_BASE="$("$CONDA_BIN" info --base)"
    CONDA_SH="$CONDA_BASE/etc/profile.d/conda.sh"
    if [[ ! -f "$CONDA_SH" ]]; then
        echo "错误: 找不到 Conda 激活脚本 $CONDA_SH" >&2
        exit 1
    fi
    # shellcheck disable=SC1090
    source "$CONDA_SH"
    conda activate "$ENV_NAME"
    echo "[2/3] 已激活环境: ${CONDA_DEFAULT_ENV:-$ENV_NAME} (${CONDA_PREFIX})"
fi

# ---------- 检查编译工具链 ----------
if ! command -v rustc >/dev/null 2>&1 || ! command -v cargo >/dev/null 2>&1; then
    echo "错误: 当前环境里找不到 rustc / cargo。请用项目根目录的 environment.yml 创建环境。" >&2
    exit 1
fi

RUSTC_VER="$(rustc --version | awk '{print $2}')"
RUST_MAJOR="${RUSTC_VER%%.*}"
RUST_REST="${RUSTC_VER#*.}"
RUST_MINOR="${RUST_REST%%.*}"
if [[ "$RUST_MAJOR" -lt 1 || ( "$RUST_MAJOR" -eq 1 && "$RUST_MINOR" -lt 87 ) ]]; then
    echo "错误: 当前 rustc 版本为 ${RUSTC_VER}，ohoutrans 需要 Rust >= 1.87。" >&2
    echo "请使用 environment.yml 新建干净环境（conda-forge 的 rust 包版本足够新）。" >&2
    exit 1
fi
echo "Rust 工具链: rustc ${RUSTC_VER} / $(cargo --version)"

CC_BIN="${CC:-}"
if [[ -z "$CC_BIN" ]]; then
    CC_BIN="$(command -v cc || command -v gcc || true)"
fi
if [[ -z "$CC_BIN" ]]; then
    echo "错误: 找不到 C 编译器（CC 未设置且 PATH 中没有 cc/gcc）。" >&2
    exit 1
fi
echo "C 编译器: $CC_BIN"

# ---------- 编译 ----------
# 让 rustc 链接最终二进制时也走同一个 C 编译器（避免 build.rs 用 conda gcc 而 rustc 用系统 cc 不一致）
HOST_TRIPLE="$(rustc -vV | awk '/^host:/ {print $2}')"
LINKER_ENV="CARGO_TARGET_$(printf '%s' "$HOST_TRIPLE" | tr 'a-z-' 'A-Z_')_LINKER"
echo "[编译] cargo build --release --locked（首次编译约需几分钟，请稍候）..."

if [[ "$IN_CURRENT_ENV" -eq 0 ]]; then
    echo "[3/3] 编译并安装 5 个主程序到环境 bin/ ..."
fi

env "$LINKER_ENV=$CC_BIN" CC="$CC_BIN" cargo build --release --locked \
    --bin ohoutrans \
    --bin ohoutrans-kmer \
    --bin ohoutrans-inchworm \
    --bin ohoutrans-chrysalis \
    --bin ohoutrans-butterfly

# ---------- 安装进环境 bin/ ----------
BIN_DIR="$CONDA_PREFIX/bin"
mkdir -p "$BIN_DIR"
for b in ohoutrans ohoutrans-kmer ohoutrans-inchworm ohoutrans-chrysalis ohoutrans-butterfly; do
    cp -f "target/release/$b" "$BIN_DIR/$b"
    chmod 755 "$BIN_DIR/$b"
done

echo ""
echo "=========================================="
echo " 安装成功！"
echo " 安装位置: ${BIN_DIR}"
"$BIN_DIR/ohoutrans" --version | sed 's/^/ 验证输出: /'
echo "=========================================="
echo ""
if [[ "$IN_CURRENT_ENV" -eq 1 ]]; then
    echo "当前环境已可直接使用，试着运行：ohoutrans --help"
else
    echo "以后每次开新终端要用 ohoutrans，只需先激活环境："
    echo ""
    echo "    conda activate ${ENV_NAME}"
    echo "    ohoutrans --help"
    echo ""
    echo "跑组装的命令长这样："
    echo "    ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz --CPU 16 --max_memory 32G --output out"
fi
