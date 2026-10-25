#!/usr/bin/env bash
# run_taxB_all.sh — 用**规则 B 压缩库**把核心队列逐一跑完 (2026-10-24 起, 2026-10-25 改 3 队列)。
#
# === 2026-10-25 变更: 队列范围 4 -> 3, 并启用随机种子 ===
#
# (1) 队列范围改为 3 个 (PRJEB86129 / PRJNA1471705 / PRJNA1090543), **丢掉 PRJNA1028813**。
#     这是用户批准的方向决定, 且方法学上站得住 (不是"跑不动就丢"):
#       每样本 ASV 数 —— 本队列 877, 其余三个 38 / 145 / 247。差 4~23 倍。
#     ASV 数暴增而 reads 不变, 是去噪**未收敛**的典型特征 (本队列还是唯一恒定 Phred 质量的
#     队列, 见报告 §6.7), 说明它产出的是"错误谱"而非"真实低丰度物种"。留作可选补充分队列:
#     去噪结果已缓存, 以后要加只是再花 ~3 小时, 完全可逆。
#     -> 核心分析 = 3 队列 / 215 样本 (102 例 AD vs 101 例对照)。也免掉了分块逻辑。
#
# (2) 22 号脚本现在在 assignTaxonomy 前 `set.seed(42)`, 且**种子已进 fp_tax 指纹**,
#     所以本次 4 个队列的 taxa 缓存**全部失效、必然重算**(这是有意的, 见下)。
#
#     为什么值得为一个种子重跑一遍 (实测依据):
#       101 号开箱: assignTaxonomy 的 bootstrap 未固定种子 -> 两次同输入重跑有
#       475/27,062 格 (8.432% 查询) 变化, 以 minBoot=50 级联截断为主。
#       set.seed(42) 后降到 62 格 (~1/7)。**重跑的是"可辩护性", 不是"精度"** ——
#       用户要拿去答辩, "重跑一遍会不会得到同样结论"必须有答案。
#     现在重跑的成本最低: 一旦 23/24/25 跑过, 改注释就会让交付物作废。
#
# 为什么要有这个脚本 (而不是改 run_queue.sh 的 JOBS):
#   run_queue.sh 假定"每队列约 1.8 GB、可并发"; 而现在已知 assignTaxonomy 用规则 B
#   时**单进程峰值 6,911 MB**, 并发的后果是两边一起走页文件。故本脚本**硬串行**, 不做并发调度。
#   另外 run_queue.sh 用 results/asv/<ACC>.log 判"是否已完成"(看 EXIT= 行), 而这些日志里
#   已有旧一轮失败留下的 EXIT= -> 会被永久判成"跑过了"而静默跳过。故本脚本改用新日志名
#   taxB_<ACC>.log, 与旧日志彻底分开。
#
# 为什么顺序是"小队列在前": 用 ~15 分钟确认峰值没超预期, 超了只损失 15 分钟。
#
# 参考库身份: 换库会改动注释结果, 22 号脚本的 fp_tax 指纹已含
#   参考库 文件名:字节数:mtime + 算法身份 + 随机种子, 故**不会**静默复用旧注释。
#
# 纪律: 本脚本跑的时候不要再起别的 R 进程 —— 峰值 7 GB, 机器只有 15.2 GB。
#
# 用法: bash scripts/bash/run_taxB_all.sh [cohort1,cohort2,...]
#   不带参数 = 3 个核心队列。带参数可指定子集 (如只跑 PRJEB86129)。
set -u

ROOT="D:/AD_brain_gut_project"
cd "$ROOT" || exit 1

RSCRIPT="/c/Program Files/R/R-4.3.3/bin/Rscript.exe"
SCRIPT="scripts/R/22_dada2_denoise.R"
export REF_FA="$ROOT/data/public/ref/silva_138.1_dada2_train_compressB.fa.gz"
THREADS=6
# 入场门槛: 按**实测峰值**算, 不再拍数字。
#   实测: 探针与投产两次, 单进程峰值消耗 6,335~6,911 MB (工作集 6,753~6,906 MB)。
#   取上界 6,900 MB, 再留 1,900 MB 余量 -> 入场需 >= 8,800 MB 空闲。
#   **2026-10-25 的教训**: 102 号实验先用了 1,500 MB 的**看护**阈值, 而入场空闲只有 7,828 MB,
#   启动 22 秒后 (参考库加载顶点) 空闲掉到 1,493 MB, 作业被看护杀掉、白跑一次。
#   错在把阈值当成"看起来合理的小数字", 而没有拿"入场空闲 - 实测峰值"去验算。
MIN_FREE_MB=8800
GATE_WAIT_S=5400      # 等内存最多等 90 分钟, 到点带警告放行 (不带等 -> 会把整轮卡死)

QLOG="results/asv/queue_taxB.log"
mkdir -p results/asv

log() { printf '[taxB %s] %s\n' "$(date '+%F %T')" "$*" | tee -a "$QLOG"; }

free_mb() {
  python -I -X utf8 -c "
import ctypes
class M(ctypes.Structure):
    _fields_=[('l',ctypes.c_ulong),('load',ctypes.c_ulong),('tot',ctypes.c_ulonglong),
              ('av',ctypes.c_ulonglong),('tp',ctypes.c_ulonglong),('ap',ctypes.c_ulonglong),
              ('tv',ctypes.c_ulonglong),('av2',ctypes.c_ulonglong),('ae',ctypes.c_ulonglong)]
m=M(); m.l=ctypes.sizeof(M); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
print(int(m.av//1048576))
" 2>/dev/null | tr -d '\r'
}

# 清单: <ACC>|<新日志>|<参数>
# 顺序 = 按 ASV 数升序 (3,866 < 8,646 < 11,321), 理由见文件头。
# 可选: 命令行给 cohort1,cohort2 只跑子集。
WANT="${1:-PRJEB86129,PRJNA1471705,PRJNA1090543}"
ALL_JOBS=(
  "PRJEB86129|results/asv/taxB_PRJEB86129.log|PRJEB86129 --threads $THREADS --min-ram 6"
  "PRJNA1471705|results/asv/taxB_PRJNA1471705.log|PRJNA1471705 --threads $THREADS --min-ram 6"
  "PRJNA1090543|results/asv/taxB_PRJNA1090543.log|PRJNA1090543 --runs PRJNA1090543_16S_only.tsv --threads $THREADS --min-ram 6"
  "PRJNA1028813|results/asv/taxB_PRJNA1028813.log|PRJNA1028813 --threads $THREADS --min-ram 6"
)
JOBS=()
for j in "${ALL_JOBS[@]}"; do
  acc=${j%%|*}
  case ",$WANT," in *",$acc,"*) JOBS+=("$j");; esac
done
if [ ${#JOBS[@]} -eq 0 ]; then echo "没有任何队列匹配 '$WANT'"; exit 2; fi

log "启动: 参考库 = $(basename "$REF_FA") ($(stat -c %s "$REF_FA") 字节), 线程 $THREADS, 串行"
log "入场门槛: 空闲内存 >= ${MIN_FREE_MB} MB (最多等 $((GATE_WAIT_S/60)) 分钟)"

for j in "${JOBS[@]}"; do
  acc=${j%%|*}; rest=${j#*|}; lg=${rest%%|*}; ar=${rest#*|}

  # 旧日志已是失败留下的: 归档, 免得本次的判读被旧 EXIT 行污染。
  [ -f "$lg" ] && mv -f "$lg" "$lg.prev.$(date +%Y%m%d%H%M)"

  # ---- 内存闸门 ----
  t0=$(date +%s)
  while :; do
    fr=$(free_mb)
    if [ -n "$fr" ] && [ "$fr" -ge "$MIN_FREE_MB" ]; then
      log "$acc: 空闲 ${fr} MB, 放行"; break
    fi
    if [ $(( $(date +%s) - t0 )) -ge "$GATE_WAIT_S" ]; then
      log "$acc: ⚠ 空闲 ${fr:-未知} MB 已等满 $((GATE_WAIT_S/60)) 分钟, **带警告放行** (峰值阶段可能变慢)"; break
    fi
    log "$acc: 空闲 ${fr:-未知} MB 不足 ${MIN_FREE_MB} MB, 等待..."
    sleep 60
  done

  log "开始 $acc: $ar"
  t1=$(date +%s)
  "$RSCRIPT" "$SCRIPT" $ar > "$lg" 2>&1
  rc=$?
  el=$(( $(date +%s) - t1 ))
  echo "EXIT=$rc" >> "$lg"
  log "$acc: 结束 rc=$rc, 用时 $((el/60)) 分 $((el%60)) 秒"

  if [ "$rc" -ne 0 ]; then
    log "$acc: 尾部 —— $(grep -m1 -E '^Error' "$lg" || echo '(无 Error 行)')"
    log "$acc: **失败, 停止后续队列** (失败要人看, 不带自动重试撞同一堵墙)"
    break
  fi
  log "$acc: $(grep -m1 '注释成功 ASV:' "$lg" || echo '(无注释成功行)')"
done

log "=== 汇总 ==="
for j in "${JOBS[@]}"; do
  acc=${j%%|*}; rest=${j#*|}; lg=${rest%%|*}
  if [ -f "$lg" ]; then
    st=$(grep '^EXIT=' "$lg" | tail -1)
    an=$(grep -m1 '注释成功 ASV:' "$lg")
    log "  $acc: ${st:-无 EXIT 行} | ${an:-无注释行}"
  else
    log "  $acc: 未开始 (无日志)"
  fi
done
log "完成"