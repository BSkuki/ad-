#!/usr/bin/env bash
# run_queue.sh — DADA2 队列看门狗。
#
# 存在的理由: 22_dada2_denoise.R 一次只处理一个队列, 而本机内存只允许**同时跑 2 个**
# (见 docs/ANALYSIS_PLAN.md §4.1 的实测: 每个作业约 1.8 GB, 空闲内存长期只有 0.8-4 GB)。
# 于是"4 个队列依次上"本来要靠人在旁边盯着——一盯着就出错, 已经因为关机丢过整轮计算。
# 这个脚本让排队这件事自己进行, 不需要会话、不需要有人醒着。
#
# 规则:
#   1. 每个队列独占一条日志; 日志里出现 `EXIT=` 行即视为该队列已结束 (无论成败),
#      不再重跑 —— 失败要人看, 无限重试只会把同一堵墙撞很多遍。
#   2. 启动前若旧日志里已有 `EXIT=`, 先改名成 `.prev` 归档: 否则一次失败留下的 EXIT
#      会让这个队列被永久判定为"已完成", 静默跳过。
#   3. 并发上限 MAX_CONC; 已在跑的作业**只认进程, 不认日志** —— 日志是缓冲写的, 用日志
#      判断"在不在跑"会把刚启动、还没来得及输出的作业误判成没在跑, 于是重复启动同一个
#      队列, 两个进程写同一个 outdir。
#
# 用法: bash scripts/run_queue.sh
set -u

ROOT="D:/AD_brain_gut_project"
cd "$ROOT" || exit 1

RSCRIPT="/c/Program Files/R/R-4.3.3/bin/Rscript.exe"
SCRIPT="scripts/R/22_dada2_denoise.R"
# 并发上限。**2026-10-23 改为 1** —— 实测 `assignTaxonomy`(完整 SILVA NR99, 438185 条)
# 在本机**从未成功过**: PRJEB86129 与 PRJNA1471705 先后在一步上 `Error: Memory allocation
# failed.`, 且都是启动后 ~40 秒内即失败(那一刻另一个队列正在跑 dada, 占 2-3 GB)。
# 该步的内存需求由**参考库**决定(与查询表大小无关: 102 样本 x 3866 ASV 的小表照样失败),
# 故"表小就能过"不成立,**必须让它独占机器**。
# 代价是串行变慢, 但换来峰值步不再与另一个队列抢内存 —— 这是当前唯一确定的解法。
# 若串行后仍然失败, 则说明这份全量参考库根本放不下, 需改小参考库(另案, 见 ANALYSIS_PLAN §4.1)。
MAX_CONC=1
POLL=60
mkdir -p results/asv
QLOG="results/asv/queue.log"   # 看门狗自己的轨迹: 必须落盘, 不能只往 stdout 写。
                               # 原因: 它经常是被"脱离会话"启动的 (见文件末的启动方式),
                               # 那时 stdout 指向一个临时文件, 会话一结束就找不到记录了。

# 队列定义: <ACC>|<日志>|<参数>
# 注意哪些队列不带 --runs: 纯 16S 队列用全清单。带 --runs 的必须有对应的
# data/public/manifests/<ACC>_16S_only.tsv —— 且该文件只有**混合扩增子**队列才有,
# 纯 16S 队列若残留这样一个文件, 它一定是旧版分类器留下的过期产物, 用了会静默少 run。
#
# 顺序 = **按"离出结果还有多远"排**, 不是按 accession 排。缓存状态决定剩余工作量
# (results/asv/<ACC>/.cache_<tag>/ 下已有 .fp 的阶段会自动跳过):
#   PRJEB86129    ft+errF+seqtab+seqtab_nochim 已缓存 -> 只剩 assignTaxonomy, 最快
#   PRJNA1090543  ft+errF+errR+seqtab 已缓存         -> 去嵌合体之后全要跑
#   PRJNA1471705  ft+errF+errR+seqtab+seqtab_nochim  -> 只剩 assignTaxonomy
#   PRJNA1028813  仅 ft+errF 已缓存                  -> 全部要跑, 最慢
#
# --min-ram 是**峰值步**(removeBimeraDenovo / assignTaxonomy)前进场前要求的最低空闲内存。
# 2026-10-22 实测: 该值取 1 时, PRJEB86129 在 assignTaxonomy 上因内存失败退出。
# 2026-10-23 改为 6: 既然已串行, 峰值步就该等到真有 6 GB 才进; 内存不足时它最多等
# ram_wait_min=10 分钟便带警告放行, 所以调高它的最坏代价只是每次峰值步多等 10 分钟。
#
# **纪律: 队列在跑时不要再起任何额外 R 进程**(诊断/复现实验都不行)。要诊断就先停看门狗。
JOBS=(
  "PRJEB86129|results/asv/PRJEB86129.log|PRJEB86129 --threads 2 --min-ram 6"
  "PRJNA1471705|results/asv/PRJNA1471705.log|PRJNA1471705 --threads 2 --min-ram 6"
  "PRJNA1090543|results/asv/PRJNA1090543_16S.log|PRJNA1090543 --runs PRJNA1090543_16S_only.tsv --threads 2 --min-ram 6"
  "PRJNA1028813|results/asv/PRJNA1028813.log|PRJNA1028813 --threads 2 --min-ram 6"
)

log() { printf '[queue %s] %s\n' "$(date '+%F %T')" "$*" | tee -a "$QLOG"; }

# 当前在跑的 Rscript 命令行 (只用于认人; 失败时返回空)
# 必须去掉引号再匹配: R 会 fork 出真正的 worker, 它的命令行把每个参数都加了引号
# ("scripts/R/22_dada2_denoise.R" "PRJNA1471705" ...), 与父进程的写法不同。若按原样
# 匹配就只能匹配到父进程那一行 —— 一旦父进程先退 (比如它只是个 wrapper), 正在跑的
# worker 会被判成"没在跑", 于是重复启动同一个队列, 两个进程写同一个 outdir。
list_cmds() {
  powershell -NoProfile -Command \
    "Get-CimInstance Win32_Process -Filter \"Name='Rscript.exe'\" | ForEach-Object { \$_.CommandLine }" \
    2>/dev/null | tr -d '\r' | tr -d '"'
}

# 输出所有"正在跑本脚本定义队列"的 ACC, 每行一个
running_accs() {
  local cmds acc j
  cmds=$(list_cmds)
  [ -z "$cmds" ] && return 0
  for j in "${JOBS[@]}"; do
    acc=${j%%|*}
    printf '%s\n' "$cmds" | grep -qF "$SCRIPT $acc" && printf '%s\n' "$acc"
  done
  return 0
}

is_done() { [ -f "$1" ] && grep -q '^EXIT=' "$1"; }

# ---- 单实例锁 (2026-10-23 新增) -------------------------------------------
# 为什么需要: 停看门狗时**只杀最外层包装 shell 不会杀死本脚本**, 于是会残留下第二个
# 轮询循环; 旧的那个按**旧的 JOBS 顺序**把队列起了起来, 与新的并存 —— 实测发生过一次,
# 表现为 queue_status.sh 的"正在跑"与预期不符。人工核对进程又不可靠: 本脚本每轮都会
# fork 出若干瞬时的 bash 子 shell (命令行与本脚本一模一样), 用进程名去数会多数出来。
# 故改成**自证**: 持锁 + 每轮写心跳; 启动时若发现别人的心跳还很新, 就直接退出。
LOCKDIR="results/asv/.queue_watchdog.lock"
HB="$LOCKDIR/heartbeat"
if [ -d "$LOCKDIR" ] && [ -n "$(find "$LOCKDIR" -name heartbeat -mmin -3 2>/dev/null)" ]; then
  echo "[queue $(date '+%F %T')] 已有看门狗在跑 (心跳 <3 分钟), 本实例退出" >&2
  exit 0
fi
rm -rf "$LOCKDIR"; mkdir -p "$LOCKDIR"; touch "$HB"
echo "$$" > "$LOCKDIR/bash_pid"
# 存 **Windows** PID: msys 的 $$ 在 Windows 侧没有意义, 而停看门狗要靠 taskkill 精确点名。
# /proc/$$/winpid 是 Git Bash(MSYS2) 提供的映射。停的时候**不能带 /T** —— 看门狗起的
# R 作业是它的子进程, /T 会连正在跑的队列一起杀掉。
cat /proc/$$/winpid > "$LOCKDIR/winpid" 2>/dev/null || echo "0" > "$LOCKDIR/winpid"
trap 'rm -rf "$LOCKDIR"' EXIT INT TERM

log "启动看门狗: ${#JOBS[@]} 个队列, 并发上限 $MAX_CONC (锁 $(dirname "$HB")/)"

while :; do
  run_list=$(running_accs); n_run=$(printf '%s' "$run_list" | grep -c .)

  pending=()
  for j in "${JOBS[@]}"; do
    acc=${j%%|*}; rest=${j#*|}; lg=${rest%%|*}
    is_done "$lg" && continue
    printf '%s\n' "$run_list" | grep -qxF "$acc" && continue
    pending+=("$j")
  done

  if [ "${#pending[@]}" -eq 0 ] && [ "$n_run" -eq 0 ]; then
    log "全部队列已结束"
    break
  fi

  slots=$(( MAX_CONC - n_run )); i=0
  while [ "$slots" -gt 0 ] && [ "$i" -lt "${#pending[@]}" ]; do
    j=${pending[$i]}
    acc=${j%%|*}; rest=${j#*|}; lg=${rest%%|*}; ar=${rest#*|}
    if [ -f "$lg" ] && grep -q '^EXIT=' "$lg"; then
      mv -f "$lg" "$lg.prev"; log "$acc: 归档旧日志 -> $(basename "$lg").prev"
    fi
    log "启动 $acc (在跑 $n_run/$MAX_CONC): $ar"
    ( "$RSCRIPT" "$SCRIPT" $ar > "$lg" 2>&1; echo "EXIT=$?" >> "$lg" ) &
    n_run=$(( n_run + 1 )); slots=$(( slots - 1 )); i=$(( i + 1 ))
  done

  touch "$HB"        # 心跳: 证明本实例还活着 (供下一个实例判断"要不要接管")
  sleep "$POLL"
done

log "=== 最终状态 ==="
for j in "${JOBS[@]}"; do
  acc=${j%%|*}; rest=${j#*|}; lg=${rest%%|*}
  if [ -f "$lg" ]; then
    st=$(grep '^EXIT=' "$lg" | tail -1)
    log "  $acc: ${st:-无 EXIT 行}"
  else
    log "  $acc: 无日志"
  fi
done