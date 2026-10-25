#!/usr/bin/env bash
# start_watchdog.sh — 让 run_queue.sh **脱离当前会话**跑起来, 启动后立即返回。
#
# 为什么不直接 `bash scripts/run_queue.sh`:
#   那样启动的看门狗是当前 shell 的子进程, 会话一关 (VSCode 退出、任务被停) 它就跟着死。
#   而 run_queue.sh 存在的全部意义就是"不需要会话、不需要有人醒着"——它得活过这个会话。
#   做法: nohup + 重定向 stdin/stdout/stderr + disown, 让它成为孤儿进程被 init 收养。
#
# 与单实例锁的分工: 本脚本**不判断**是否已有看门狗。判断由 run_queue.sh 自己的锁做,
# 因为只有它知道自己的心跳新不新。重复调用本脚本是安全的 —— 第二个实例会被锁拒绝并退出。
#
# 用法: bash scripts/start_watchdog.sh
set -u

cd /d/AD_brain_gut_project || exit 1

if [ -f results/asv/.queue_watchdog.lock/heartbeat ] &&
   [ -n "$(find results/asv/.queue_watchdog.lock -name heartbeat -mmin -3 2>/dev/null)" ]; then
  echo "已有看门狗在跑 (心跳 <3 分钟), 不再启动。要重启请先 bash scripts/stop_watchdog.sh"
  exit 0
fi

nohup bash scripts/run_queue.sh >> results/asv/.queue_watchdog.out 2>&1 < /dev/null &
pid=$!
disown 2>/dev/null || true
echo "已启动看门狗 (bash PID=$pid)。日志: results/asv/queue.log"