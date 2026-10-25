#!/usr/bin/env bash
# watch_first_taxonomy.sh — 守到 PRJNA1028813 的 assignTaxonomy 出结果就退出并汇报。
#
# 为什么要守这一步:
#   assignTaxonomy 已 4/4 失败(全部发生在另一个重进程同时占内存时)。用户已决定
#   "先等串行结果再定", 所以 **"独占机器时它能不能过"** 是当前唯一待验的假设。
#   PRJNA1028813 是唯一在跑的队列, MAX_CONC=1 保证它进入这一步时机器上没有别的作业 ——
#   于是它自己的 assignTaxonomy 就是这个假设的第一次正式检验。
#
# 三个判据 (任一命中即退出):
#   1. 日志出现 `注释成功 ASV:`            -> 成功, 假设成立
#   2. 出现 assignTaxonomy 横幅后有 Error  -> 失败
#   3. 匹配 PRJNA1028813 的 R 进程消失      -> 无论成败都已结束
#
# 为什么必须有判据 3:
#   **不能只靠 `EXIT=` 行判断结束**。PRJNA1028813 的作业宿主 subshell 已被误杀
#   (实测: R 进程 53584 的父进程 53428 已不存在), 所以那条 `echo "EXIT=$?" >> log`
#   **永远不会执行**, 日志里永远不会有 EXIT 行。只等 EXIT 会在失败时静默错过。
#   判据 3 直接看进程, 不依赖日志。
#
# 纪律: 本脚本**只读日志/只读进程表**, 不起任何 R 进程 —— 队列在跑时起重进程会抢内存。
#
# 单实例锁: 与看门狗同一套做法(锁目录 + 心跳), 避免重复启动产出重复通知。
#
# 用法: bash scripts/watch_first_taxonomy.sh
set -u
cd /d/AD_brain_gut_project || exit 1

LOG="results/asv/PRJNA1028813.log"
ACC="PRJNA1028813"
LOCKDIR="results/asv/.watch_taxonomy.lock"
HB="$LOCKDIR/heartbeat"

if [ -d "$LOCKDIR" ] && [ -n "$(find "$LOCKDIR" -name heartbeat -mmin -3 2>/dev/null)" ]; then
  echo "[watch] 已有守候进程在跑 (心跳 <3 分钟), 本实例退出"
  exit 0
fi
rm -rf "$LOCKDIR"; mkdir -p "$LOCKDIR"; touch "$HB"
cat /proc/$$/winpid > "$LOCKDIR/winpid" 2>/dev/null || echo 0 > "$LOCKDIR/winpid"
trap 'rm -rf "$LOCKDIR"' EXIT INT TERM

deadline=$(( $(date +%s) + 72 * 3600 ))   # 最长守 72 小时; 超时也退出, 不永远挂着。
# 为什么从 24 小时改成 72 小时 (2026-10-24 12:38 记录):
#   上一版设 24 小时, 结果**真的超时退出了** —— 伪池自洽那一步单独就跑了 24 小时以上,
#   比它前面所有阶段加起来(滤波 0.3h + learnErrors 3.8h + 83 样本 derep)还长。
#   守候进程超时退出 = 白守, 且是静默的(只有 background 任务的退出码能看出来)。
#   判据 3(进程消失) 才是真正可靠的收工信号; deadline 只该是防"永远挂着"的兜底。

r_alive() {
  powershell -NoProfile -Command \
    "(Get-CimInstance Win32_Process -Filter \"Name='Rscript.exe'\" | Where-Object { \$_.CommandLine -replace '\"','' -like '*denoise.R $ACC*' }).Count" \
    2>/dev/null | tr -d '\r'
}

report() {
  echo "--- 模式 / 样本数 ---"
  grep -m1 '清单' "$LOG" 2>/dev/null; grep -m1 '模式:' "$LOG" 2>/dev/null
  echo "--- 去嵌合体 ---"
  grep '去嵌合体' "$LOG" 2>/dev/null | tail -1 || echo "(尚未到该步)"
  echo "--- ASV 表 ---"
  grep 'ASV 表:' "$LOG" 2>/dev/null | tail -1 || echo "(尚未到该步)"
  echo "--- assignTaxonomy 相关行 ---"
  grep -n 'assignTaxonomy\|注释成功' "$LOG" 2>/dev/null | tail -3 || echo "(尚未到该步)"
  echo "--- 错误行 ---"
  grep -n '^Error' "$LOG" 2>/dev/null | tail -2 || true
  echo "--- EXIT 行 ---"
  grep '^EXIT=' "$LOG" 2>/dev/null | tail -1 || echo "(无 —— 作业宿主已被误杀, 这是预期的)"
  echo "--- 当时空闲内存 ---"
  powershell -NoProfile -Command \
    "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)" 2>/dev/null \
    | tr -d '\r' | sed 's/$/ MB/'
  # 归因用: 若 assignTaxonomy 失败, 必须能回答"当时内存有没有被别的程序抢"。
  # 只看"当时"不够 —— 内存可能在中途被抢过又还回来, 所以同时给最低值。
  echo "--- 守候期间最低空闲内存 (来自 watch_memory.sh) ---"
  cat results/asv/.mem_min 2>/dev/null | tr -d '\r' | sed 's/$/ MB/'
  echo "--- 内存告警 (低于 3 GB 时才有内容) ---"
  tail -3 results/asv/memory.log 2>/dev/null || echo "(无)"
}

while :; do
  if [ -f "$LOG" ]; then
    if grep -q '注释成功 ASV:' "$LOG"; then
      echo "=== assignTaxonomy **成功** —— 独占机器串行跑通过了, 假设成立 ==="
      grep '注释成功 ASV:' "$LOG" | tail -1
      report; exit 0
    fi
    if grep -q 'assignTaxonomy (SILVA' "$LOG" && grep -q '^Error' "$LOG"; then
      echo "=== assignTaxonomy **又失败了** —— 串行独占也不够, 需要改参考库 ==="
      report; exit 0
    fi
    # 只有拿到**明确的 0** 才判定"进程消失"。若 PowerShell 偶发失败返回空串,
    # 绝不能当成"已结束" —— 那会让守候进程在第一轮就假退出, 什么也没守到。
    n_run=$(r_alive)
    if [ "${n_run:-x}" = "0" ]; then
      echo "=== PRJNA1028813 的 R 进程已消失 (未见到成功标记) —— 队列已结束 ==="
      report; exit 0
    fi
  fi
  if [ "$(date +%s)" -ge "$deadline" ]; then
    echo "=== 守候超时 (24 小时), 仍未出结果。日志尾部: ==="
    tail -5 "$LOG" 2>/dev/null || echo "(无日志)"
    report; exit 2
  fi
  touch "$HB"
  sleep 120
done