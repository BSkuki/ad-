#!/usr/bin/env bash
# watch_memory.sh — 记录"队列在跑期间本机空闲物理内存的最低值"。
#
# 为什么需要它（只有一个目的: 保住实验的可解释性）:
#   assignTaxonomy 已 4/4 失败, 而用户决定要验证的假设是"**独占机器**时它能不能过"。
#   若那一步再失败, 必须能答出"当时是不是被别的程序抢了内存" —— 否则分不清是
#   "参考库太大"还是"内存被抢", 而"要不要动参考库"这个决策全压在这个结论上。
#   10-23 23:05 就发生过一次: 星穹铁道占了 10 GB, 空闲内存掉到 0.43 GB。
#   那种情况下若 assignTaxonomy 失败, 结论是废的 —— 而事后再看是查不出来的。
#
# 纪律: 本脚本**只读** (每 5 分钟用 PowerShell 查一次内存), 不杀进程、不改任何东西、
#   不起 R 进程。写盘只有两个小文件。
#
# 产物:
#   results/asv/.mem_min      本次守候期间见到的最低空闲内存 (MB)
#   results/asv/memory.log    低于 3 GB 时的告警行 (半小时最多一条, 不刷屏)
#
# 用法: bash scripts/watch_memory.sh      # 会自动后台化 (nohup+disown), 不用 nohup
set -u
cd /d/AD_brain_gut_project || exit 1

OUT="results/asv/memory.log"
MINF="results/asv/.mem_min"
LOCKDIR="results/asv/.watch_memory.lock"
HB="$LOCKDIR/heartbeat"
THRESH=3072          # MB: 低于此值就记一笔 (机器 15.2 GB, 队列自己只要 2~3 GB)

# --- 未后台化时: 检查单实例, 然后 nohup 自启 ---
if [ "${WM_DETACHED:-0}" != "1" ]; then
  if [ -d "$LOCKDIR" ] && [ -n "$(find "$LOCKDIR" -name heartbeat -mmin -15 2>/dev/null)" ]; then
    echo "已有内存守候在跑 (心跳 <15 分钟), 本实例退出。"
    exit 0
  fi
  WM_DETACHED=1 nohup bash "$0" >> results/asv/.watch_memory.out 2>&1 < /dev/null &
  disown 2>/dev/null || true
  echo "已启动内存守候: 每 5 分钟记一次最低值 -> $MINF"
  exit 0
fi

# --- 后台分支 ---
rm -rf "$LOCKDIR"; mkdir -p "$LOCKDIR"; touch "$HB"
trap 'rm -rf "$LOCKDIR"' EXIT INT TERM
echo 999999 > "$MINF"
deadline=$(( $(date +%s) + 48 * 3600 ))   # 最多守 48 小时, 不永远挂着
last_alert=0

free_mb() {
  powershell -NoProfile -Command \
    "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)" 2>/dev/null | tr -d '\r'
}

while :; do
  touch "$HB"
  f=$(free_mb)
  # PowerShell 偶发失败会返回空串 —— 绝不能把空串当成"内存为 0"记进去
  case "$f" in
    ''|*[!0-9]*) : ;;
    *)
      m=$(cat "$MINF" 2>/dev/null || echo 999999)
      case "$m" in ''|*[!0-9]*) m=999999 ;; esac
      [ "$f" -lt "$m" ] && echo "$f" > "$MINF"
      if [ "$f" -lt "$THRESH" ]; then
        if [ "$last_alert" -eq 0 ] || [ $(( $(date +%s) - last_alert )) -ge 1800 ]; then
          printf '[mem %s] 空闲物理内存仅 %d MB (<%d MB) —— 队列若在此刻进 assignTaxonomy, 该结果不可用于判断"参考库是否可行"\n' \
            "$(date '+%F %T')" "$f" "$THRESH" >> "$OUT"
          last_alert=$(date +%s)
        fi
      fi
      ;;
  esac
  [ "$(date +%s)" -ge "$deadline" ] && break
  sleep 300
done