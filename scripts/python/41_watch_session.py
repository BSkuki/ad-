#!/usr/bin/env python3
"""41_watch_session.py — 会话级内存看门人: 陪一串**串行**作业跑完, 而不是陪一个作业跑完。

为什么不用 39_watch_mem.py:
  39 的收工判据是"目标进程消失 -> 作业结束"。这在**单个**作业上是对的, 但 run_taxB_all.sh
  是 4 个队列串行: 队列之间必然有"上一个已退、下一个还没起"的空档, 39 会在第一个队列跑完时
  就自认为收工退出 —— 后面 3 个队列 (含 7.3 万 ASV 那个最大的) 全程无人看护。
  故本脚本的收工判据改成**空闲超时**: 连续 <idle_exit_min> 分钟没有目标进程才退出。
  内存压力判据 (低于阈值就杀) 与 39 完全一致, 这里是必须保留的部分。

为什么必须挂看门人:
  规则 B 的 assignTaxonomy 实测峰值 **6,911 MB** (44,041 条参考, 探针日志 memwatch_ruleB.txt:
  空闲由 9,873 MB 降到 2,925 MB, 未走页文件)。本机物理内存 15.2 GB、提交上限 28.2 GB,
  一旦别的程序同时占地, 这个进程会开始走页文件 —— 慢是小事, 把整台机器拖到无法使用才是大事。
  原则: 作业挂了可以重跑, 把用户的机器拖垮不行。

用法:
  python -I -X utf8 41_watch_session.py <看门人自己的日志> [阈值MB=1800] [轮询秒=3] [匹配串=Rscript]
                                      [空闲退出分钟=25] [最长小时=14] [kill=1]

  ⚠ 第 1 个参数是**看门人自己写状态的文件**, 不是它监视的文件。给错地方会覆盖别人的
    审计日志 (2026-10-25 踩过, 见 main() 里的注释)。**请给它一个独立文件名。**
    看门人看的是**进程**(按匹配串找 Rscript.exe), 不看任何日志文件。
"""
import sys, os, time, ctypes, datetime, subprocess

IDLE_EXIT_MIN = 25


class MEMORYSTATUSEX(ctypes.Structure):
    _fields_ = [("dwLength", ctypes.c_ulong),
                ("dwMemoryLoad", ctypes.c_ulong),
                ("ullTotalPhys", ctypes.c_ulonglong),
                ("ullAvailPhys", ctypes.c_ulonglong),
                ("ullTotalPageFile", ctypes.c_ulonglong),
                ("ullAvailPageFile", ctypes.c_ulonglong),
                ("ullTotalVirtual", ctypes.c_ulonglong),
                ("ullAvailVirtual", ctypes.c_ulonglong),
                ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]


def mem():
    m = MEMORYSTATUSEX(); m.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
    return m.ullAvailPhys / 1048576.0, m.ullTotalPhys / 1048576.0, m.dwMemoryLoad


def procs_matching(s):
    out = []
    try:
        r = subprocess.run(["tasklist", "/FO", "CSV", "/NH"],
                           capture_output=True, text=True)
        for line in r.stdout.splitlines():
            f = [x.strip('"') for x in line.split('","')]
            if len(f) >= 5 and s.lower() in f[0].lower():
                try:
                    mb = float(f[4].replace(",", "").replace(" K", "").replace("K", "")) / 1024.0
                except Exception:
                    mb = -1.0
                out.append((f[1], f[0], mb))
    except Exception:
        pass
    return out


def main():
    log = sys.argv[1]
    thresh = float(sys.argv[2]) if len(sys.argv) > 2 else 1800.0
    poll = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0
    pattern = sys.argv[4] if len(sys.argv) > 4 else "Rscript"
    idle_min = float(sys.argv[5]) if len(sys.argv) > 5 else IDLE_EXIT_MIN
    max_h = float(sys.argv[6]) if len(sys.argv) > 6 else 14.0
    kill = not (len(sys.argv) > 7 and sys.argv[7] == "0")

    t0 = time.time()
    min_free, min_at = 1e18, None
    peak_ws, peak_at = 0.0, None
    seen_any, last_seen = False, None
    breaches = []

    # ⚠ 这个 log 是**看门人自己拥有**的文件, 不是它"监视"的文件。
    #   **不要**把它指到别的东西正在写的日志上 —— 2026-10-25 真踩过一次: 指向
    #   run_taxB_all.sh 的 queue_taxB.log 后, 看门人启动时那一行就把驱动脚本刚写进去的
    #   4 行审计记录**整文件覆盖**了 (原实现是 mode="w")。后果是驱动的审计轨迹消失, 而
    #   "这轮用了什么门槛、什么时候放行"恰恰是事后判断的依据。现改为追加, 但仍应给它
    #   **一个独立文件**。
    with open(log, "a", encoding="utf-8", buffering=1) as f:
        f.write("会话看门人启动 %s | 阈值 %.0f MB | 轮询 %.1fs | 匹配 %s | 空闲退出 %.0f 分钟\n"
                % (datetime.datetime.now().isoformat(timespec="seconds"),
                   thresh, poll, pattern, idle_min))
        while True:
            free, total, load = mem()
            ps = procs_matching(pattern)
            now = datetime.datetime.now()
            if ps:
                seen_any, last_seen = True, now
            if free < min_free:
                min_free, min_at = free, now.isoformat(timespec="seconds")
            ws = max([p[2] for p in ps], default=0.0)
            if ws > peak_ws:
                peak_ws, peak_at = ws, now.isoformat(timespec="seconds")
            f.write("%s 空闲 %.0f MB / %.0f MB (占用 %d%%) | 目标进程 %d 个, 最大工作集 %.0f MB\n"
                    % (now.isoformat(timespec="seconds"), free, total, load, len(ps), ws))

            if free < thresh and ps:
                msg = "%s !! 空闲 %.0f MB 低于阈值 %.0f MB" % (
                    now.isoformat(timespec="seconds"), free, thresh)
                if kill:
                    msg += " -> 杀掉 %s\n" % ", ".join(p[0] + ":" + p[1] for p in ps)
                    f.write(msg)
                    breaches.append((now.isoformat(timespec="seconds"), free))
                    for pid, _n, _m in ps:
                        subprocess.run(["taskkill", "/F", "/PID", pid],
                                       capture_output=True)
                    time.sleep(5)
                else:
                    f.write(msg + " (只记录, 不杀)\n")

            # 收工判据: 曾经见过目标进程, 且已连续 idle_min 分钟没见到。
            if seen_any and last_seen and \
               (now - last_seen).total_seconds() > idle_min * 60:
                f.write("连续 %.0f 分钟无目标进程 -> 会话结束。\n" % idle_min)
                break
            if (time.time() - t0) > max_h * 3600:
                f.write("超过 %.0f 小时, 自行退出。\n" % max_h)
                break
            time.sleep(poll)

        f.write("\n===== 汇总 =====\n")
        f.write("最低空闲内存: %.0f MB (发生在 %s)\n" % (min_free, min_at))
        f.write("目标进程最大工作集: %.0f MB (发生在 %s)  <- 这就是作业自己的峰值\n"
                % (peak_ws, peak_at))
        f.write("内存越线次数: %d\n" % len(breaches))
        for t, fr in breaches:
            f.write("    %s 空闲 %.0f MB\n" % (t, fr))
    return 0


if __name__ == "__main__":
    sys.exit(main())