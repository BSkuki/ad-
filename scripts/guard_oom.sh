#!/usr/bin/env bash
# guard_oom.sh — 跑**内存需求未知**的 R 作业时, 在空闲内存跌破阈值时把它杀掉, 避免整机换页。
#
# 为什么需要 (不是多此一举):
#   2026-10-24 实测 assignTaxonomy 的内存约 130~200 kB/参考序列。做规模阶梯时它在
#   n_ref=100,000 那档涨到 10.5 GB, 系统空闲内存只剩 343 MB —— 机器开始换页,
#   整机卡顿。这台是**用户的工作机**, 而且已经发生过一次"星穹铁道占 10 GB 把内存吃干"
#   (空闲 0.43 GB) 的事故。**作业挂了可以重跑, 把用户的机器拖垮不行。**
#   R 在 OOM 时未必及时报错(可能先疯狂换页), 所以需要一个外部看护。
#
# 判据只看**系统空闲物理内存**, 不看 R 自己的 WS —— 后者可能滞后, 而且没算页面文件。
#
# 用法: bash scripts/guard_oom.sh <命令行匹配串> [阈值MB=1200] [轮询秒=10]
#   <命令行匹配串> 用来在 Rscript.exe 里认出目标作业, 例如 93_idtaxa_probe
# 日志: results/asv/oom_guard.log
set -u
cd /d/AD_brain_gut_project 2>/dev/null || exit 1

PAT="${1:?用法: guard_oom.sh <命令行匹配串> [阈值MB] [轮询秒]}"
THRESH="${2:-1200}"
POLL="${3:-10}"
LOG="results/asv/oom_guard.log"

free_mb() {
  powershell -NoProfile -Command \
    "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)" 2>/dev/null | tr -d '\r'
}
# 只杀命令行匹配的 Rscript.exe。**按 Name 过滤后再匹配**, 避免匹配到本脚本自己
# (本脚本命令行里也含 PAT, 但它不是 Rscript.exe —— 这正是上一版踩过的"自匹配"陷阱)。
r_pids() {
  powershell -NoProfile -Command \
    "(Get-CimInstance Win32_Process -Filter \"Name='Rscript.exe'\" | Where-Object { \$_.CommandLine -like '*$PAT*' }).ProcessId" \
    2>/dev/null | tr -d '\r'
}

echo "[guard $(date '+%F %T')] 开始看护 '$PAT', 阈值 ${THRESH} MB, 每 ${POLL} 秒查一次" >> "$LOG"
low=999999
while :; do
  pids=$(r_pids)
  # 空串 = 目标作业已结束(或 PowerShell 偶发失败)。只有连续两次都取不到才退出,
  # 免得 PowerShell 抽风一次就让看护提前收工。
  if [ -z "$pids" ]; then
    sleep 3; pids=$(r_pids)
    if [ -z "$pids" ]; then
      echo "[guard $(date '+%F %T')] 目标作业已不在, 看护退出 (期间最低空闲 ${low} MB)" >> "$LOG"
      exit 0
    fi
  fi
  f=$(free_mb)
  if [ -n "$f" ]; then
    [ "$f" -lt "$low" ] && low=$f
    if [ "$f" -lt "$THRESH" ]; then
      echo "[guard $(date '+%F %T')] !! 空闲内存仅 ${f} MB (<${THRESH}) —— 杀掉作业 $PAT 以免整机换页" >> "$LOG"
      for p in $pids; do taskkill //F //PID "$p" >> "$LOG" 2>&1; done
      echo "[guard $(date '+%F %T')] 已杀。被杀作业的结果**不可用于判断内存可行性**(是我们主动中断的)" >> "$LOG"
      exit 0
    fi
  fi
  sleep "$POLL"
done