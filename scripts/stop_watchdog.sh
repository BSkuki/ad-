#!/usr/bin/env bash
# stop_watchdog.sh — 停掉看门狗,**只停看门狗本身**。
#
# 为什么需要一个专门的脚本:
#   我(或在终端里) 用 TaskStop / Ctrl-C / 关窗口去停它时, 死的往往只是**最外层包装 shell**,
#   run_queue.sh 的轮询循环会活下来继续跑 —— 实测发生过两次。它按**旧的 JOBS 顺序**启动队列,
#   与后来新起的实例并存, 于是"谁在跑"变得不可解释。所以停要停得**精确**。
#
# 为什么用 taskkill 且**不带 /T**:
#   看门狗起的 R 作业是它的子进程。带 /T 会把正在跑的队列一起杀掉, 那等于白跑几小时。
#   不带 /T 时, R 子进程会被孤立但继续跑完 (孤立不等于被杀)。
#
# 为什么用锁里的 winpid 而不是靠进程名去数:
#   每次调用都会 fork 出若干命令行与 run_queue.sh 一模一样的瞬时子 shell,
#   按名字数会数出一堆假阳性 (实测数出过 8 个, 真身只有 1 个)。
#
# 用法: bash scripts/stop_watchdog.sh
set -u

cd /d/AD_brain_gut_project || exit 1
LOCKDIR="results/asv/.queue_watchdog.lock"

if [ ! -f "$LOCKDIR/winpid" ]; then
  echo "没有看门狗在跑 (找不到 $LOCKDIR/winpid)"
  exit 0
fi

winpid=$(cat "$LOCKDIR/winpid")
echo "停看门狗: Windows PID=$winpid"

if [ "$winpid" != "0" ]; then
  # 只杀这一个进程, 不带 /T
  MSYS_NO_PATHCONV=1 taskkill /PID "$winpid" /F 2>&1 | tr -d '\r' || true
fi

sleep 2
rm -rf "$LOCKDIR"
echo "锁已清除。注意: 正在跑的 R 作业没有被杀, 应当仍在继续。"

# 复核: 看门狗类的 bash 是否真的没了 (排除本命令自己的 shell)
n=$(powershell -NoProfile -Command \
  "(Get-CimInstance Win32_Process -Filter \"Name='bash.exe'\" | Where-Object { \$_.CommandLine -like '*run_queue.sh*' -and \$_.CommandLine -notlike '*-c source*' }).Count" \
  2>/dev/null | tr -d '\r')
echo "残留看门狗 bash 数: ${n:-未知}"
[ "${n:-0}" = "0" ] && echo "看门狗已彻底停止。"