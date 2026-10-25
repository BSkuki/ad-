#!/usr/bin/env python3
"""39_watch_mem.py — 独立的内存看门人: 记录**空闲物理内存的最小值**, 并在低于阈值时杀掉目标进程。

为什么不用 guard_oom.sh:
  guard 只做"低于阈值就杀", 不记录过程中最紧张的那一刻。而这次要回答的是
  "assignTaxonomy 在 n 条参考下**峰值**吃掉多少内存", 需要最小值, 不是"有没有越线"。

用法:
  python -I -X utf8 39_watch_mem.py <日志路径> [阈值MB=2500] [轮询秒=2] [匹配串=Rscript]
  另开一个终端跑被测作业; 本脚本一直跑到匹配的进程消失为止。
  用 --kill-on-breach 0 可只记录不杀。
"""
import sys, os, time, ctypes, datetime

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
    """返回 (pid, 名字, 工作集MB) 列表 —— 用 tasklist 拿, 避免额外依赖。"""
    out = []
    try:
        import subprocess
        r = subprocess.run(["tasklist", "/FO", "CSV", "/NH"], capture_output=True, text=True)
        for line in r.stdout.splitlines():
            f = [x.strip('"') for x in line.split('","')]
            if len(f) >= 5 and s.lower() in f[0].lower():
                try:
                    mem_mb = float(f[4].replace(",", "").replace(" K", "").replace("K", "")) / 1024.0
                except Exception:
                    mem_mb = -1
                out.append((f[1], f[0], mem_mb))
    except Exception:
        pass
    return out


def main():
    log = sys.argv[1]
    thresh = float(sys.argv[2]) if len(sys.argv) > 2 else 2500.0
    poll = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
    pattern = sys.argv[4] if len(sys.argv) > 4 else "Rscript"
    kill_on_breach = not (len(sys.argv) > 5 and sys.argv[5] == "0")

    seen_job = False
    min_free = 1e18
    min_at = None
    t0 = time.time()
    with open(log, "w", encoding="utf-8", buffering=1) as f:
        f.write("看门人启动 %s | 阈值 %.0f MB | 轮询 %.1fs | 匹配 %s\n"
                % (datetime.datetime.now().isoformat(timespec="seconds"), thresh, poll, pattern))
        while True:
            free, total, load = mem()
            ps = procs_matching(pattern)
            if ps:
                seen_job = True
            if free < min_free:
                min_free, min_at = free, datetime.datetime.now().isoformat(timespec="seconds")
            f.write("%s 空闲 %.0f MB / %.0f MB (占用 %d%%) | 目标进程 %d 个, 最大工作集 %.0f MB\n"
                    % (datetime.datetime.now().isoformat(timespec="seconds"), free, total, load,
                       len(ps), max([p[2] for p in ps], default=0)))
            if seen_job and not ps:
                f.write("目标进程已消失 -> 作业结束。\n")
                break
            if seen_job and free < thresh:
                f.write("!! 空闲 %.0f MB 低于阈值 %.0f MB" % (free, thresh))
                if kill_on_breach and ps:
                    f.write(" -> 杀掉 %s\n" % ", ".join(p[0] + ":" + p[1] for p in ps))
                    for pid, _n, _m in ps:
                        os.system("taskkill /F /PID %s >NUL 2>&1" % pid)
                    time.sleep(3)
                else:
                    f.write(" (只记录, 不杀)\n")
            if time.time() - t0 > 6 * 3600:
                f.write("超过 6 小时, 自行退出。\n")
                break
            time.sleep(poll)
        f.write("\n===== 汇总 =====\n")
        f.write("最低空闲内存: %.0f MB (发生在 %s)\n" % (min_free, min_at))
        f.write("按总物理内存推算的**峰值占用**: 见上面每行, 取 (总 - 最低空闲)。\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())