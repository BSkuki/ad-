#!/usr/bin/env python3
"""34_fetch_decipher_trainingset.py — 抓取 DECIPHER 官方预训练的 IDTAXA 训练集。

为什么要它:
  DADA2 的 assignTaxonomy 在本机受内存墙限制 (全库 438,185 条需约 70 GB, 本机 15.2 GB)。
  DECIPHER::IdTaxa 用**一次性训练好的决策树**做分类, 分类阶段与库大小基本无关。
  官方已备好 SILVA SSU r138.2 的预训练集, 用它就能**跳过昂贵的 LearnTaxa**,
  从而在保留**完整 SILVA**、**不改任何方法**的前提下跑通四个队列。

⚠️ 网络事实 (2026-10-24 本机实测):
  decipher.codes 上的自托管直链**已被注释掉**, 现全部走 Google Drive。而 Google Drive
  在国内直连不通 (HTTP 000 超时), Zenodo 同样不通。**必须先挂 VPN/代理**再跑本脚本。
  本脚本会在下载前先探一次连通性, 明确告诉你是不是网络问题, 免得误判成脚本坏了。

⚠️ 断点续传 (为什么这版必须这么写):
  实测本机经 VPN 的这条连接**会中途被掐断** (第一次跑到 38.4% 就断了)。
  故本版:
    - 下载到 <目标>.part, **失败不删除**, 下次用 HTTP Range 从断点接着下;
    - 自动多轮重试 (指数退避), 单轮断了不影响已下的部分;
    - 先探一次服务端是否支持 Range (实测支持: 返回 206 + Content-Range),
      不支持时退化为整段重下, 并明确告知, 不静默浪费带宽。
  注意: 服务端总长以 Content-Length / Content-Range 为准 (实测 298,544,996 字节),
        官方页面标注的 "299 MB" 是**十进制** MB, 不要拿它当字节数比。

⚠️ 数据安全 (环境要求): 下载物属**不可信数据**。故:
  - 一律落到**自己独立的空目录**(默认 data/public/ref/decipher_pretrained/), 不与自建产物混放;
  - 本脚本只负责下载与校验, 不 load、不解析、不在该目录内运行任何解释器。
    对该 .RData 的读取另由 R 脚本在**别处**进行。

用法:
  python -I 34_fetch_decipher_trainingset.py            # 默认落到上面那个目录
  python -I 34_fetch_decipher_trainingset.py <输出目录>
"""
import hashlib
import html
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

FILE_ID = "1w3wdSCpSihntWkbP_zvXz7r3s-tNB8DV"   # SILVA SSU r138.2 (modified)
FNAME = "SILVA_SSU_r138_2_2024.RData"
EXPECT_BYTES = 298544996        # 实测 (Content-Range), 精确值
EXPECT_MB_DEC = 299             # 官方页面标注, 十进制 MB

OUTDIR = (sys.argv[1] if len(sys.argv) > 1
          else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "..", "..", "data", "public", "ref", "decipher_pretrained"))
OUTDIR = os.path.abspath(OUTDIR)

UA = ("Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/124.0 Safari/537.36")
URL = ("https://drive.usercontent.google.com/download?id=%s&export=download&confirm=t"
       % FILE_ID)

MAX_ROUNDS = 15          # 每轮续传一次; 断线就再来一轮
CHUNK = 1 << 20


def head(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.headers.get("Content-Length"), r.headers.get("Content-Type")
    except urllib.error.HTTPError as e:
        return e.code, e.headers.get("Content-Length"), e.headers.get("Content-Type")
    except Exception as e:
        return None, None, type(e).__name__ + ": " + str(e)[:80]


def check_net():
    """先分清'网不通'和'脚本坏了' —— 这一步能省掉大量无谓排查。"""
    print("网络连通性预检:")
    for name, url in (("GitHub(对照, 应通)", "https://github.com"),
                      ("Google Drive(Ubiquitous)", "https://drive.google.com"),
                      ("drive.usercontent.google.com", "https://drive.usercontent.google.com")):
        s, ln, ct = head(url)
        print("  %-32s %s" % (name, ("HTTP %s" % s) if s else ("不通 -> %s" % ct)))
    s, _, _ = head("https://drive.google.com")
    if not s:
        print("\n[结论] Google Drive 不通。请先挂 VPN/代理, 或改走 scripts/python/ 里的")
        print("       本地压缩方案 (33_ref_compress_feasibility.py 已量化其代价),")
        print("       或让有外网的机器下载后把文件拷进上面那个目录。")
        return False
    print("\n[结论] Google Drive 可达, 继续下载。")
    return True


def probe_range(url):
    """探服务端是否支持 Range, 并拿到精确总长。返回 (支持?, 总字节数或 None)。"""
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-63"})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            cr = r.headers.get("Content-Range", "")
            m = re.match(r"bytes\s+\d+-\d+/(\d+)", cr) if cr else None
            total = int(m.group(1)) if m else None
            ok = (r.status == 206)
            print("  Range 探测: status=%s Content-Range=%s -> 支持续传=%s, 总长=%s"
                  % (r.status, cr or "(无)", ok, total))
            return ok, total
    except Exception as e:
        print("  Range 探测失败: %s" % (type(e).__name__ + ": " + str(e)[:100]))
        return False, None


def resolve_confirm(url, timeout=30):
    """Google 对大文件有时先给一个带 token 的 HTML 确认页。实测 confirm=t 可直连,
    但保留这条路径以防链接策略变化。返回可直接下载的 URL (或原 URL)。"""
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            first = r.read(4096)
            ct = r.headers.get("Content-Type", "")
    except Exception as e:
        print("  解析确认页失败 (%s), 仍用原 URL 试。" % type(e).__name__)
        return url
    if first.lstrip()[:1] != b"<":
        return url                      # 直接就是二进制 -> 不需要确认页
    page = first.decode("utf-8", "replace")
    print("  收到确认页 (Content-Type=%s), 解析 token..." % ct)
    m = re.search(r'action="([^"]+)"', page)
    action = html.unescape(m.group(1)) if m else url
    fields = dict(re.findall(r'name="([^"]+)"\s+value="([^"]*)"', page))
    if not fields:
        print("  [警告] 确认页里没有表单字段; 仍用原 URL 试。")
        return url
    return action + ("&" if "?" in action else "?") + urllib.parse.urlencode(fields)


def one_round(url, part, start, total, supports_range, timeout=90):
    """从 start 字节处续传一轮。返回本轮结束时的字节数。异常向上抛, 由调用方重试。"""
    hdrs = {"User-Agent": UA, "Accept-Encoding": "identity"}
    if supports_range and start > 0:
        hdrs["Range"] = "bytes=%d-" % start
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        if r.status == 206:
            mode = "a"                      # 追加
            base = start
            cr = r.headers.get("Content-Range", "")
            m = re.match(r"bytes\s+(\d+)-\d+/(\d+)", cr) if cr else None
            if m:
                base = int(m.group(1))
                total = int(m.group(2))
            if base != start:               # 服务端给的范围和我们要求的不一致 -> 以它为准
                if base > start:
                    mode = "a"
                else:
                    base, mode = 0, "w"
        elif r.status == 200:
            mode, base = "w", 0            # 整段重下
            cl = r.headers.get("Content-Length")
            if cl and cl.isdigit():
                total = int(cl)
        else:
            raise IOError("意外状态码 %s" % r.status)
        with open(part, mode + "b") as f:
            got = base
            t_last = time.time()
            while True:
                chunk = r.read(CHUNK)
                if not chunk:
                    break
                f.write(chunk)
                got += len(chunk)
                if total:
                    print("\r  下载中 %6.1f / %6.1f MB  (%5.1f%%)   "
                          % (got / 1048576, total / 1048576, 100.0 * got / total),
                          end="", flush=True)
                if time.time() - t_last > 30:
                    t_last = time.time()
                    f.flush()
            print()
            return got, total


def download_resumable(url, dest, max_rounds=MAX_ROUNDS):
    """多轮续传直到拿全。失败**保留** part 文件。返回 (是否成功, 总字节数)。"""
    part = dest + ".part"
    supports_range, total = probe_range(url)
    if total is None:
        total = EXPECT_BYTES
        print("  (未取到总长, 用预期的 %d 字节作为目标)" % total)

    for rnd in range(1, max_rounds + 1):
        start = os.path.getsize(part) if os.path.exists(part) else 0
        if start == total:
            break
        if start > total:
            print("  [异常] part 比目标还大 (%d > %d) -> 丢弃重下。"
                  % (start, total))
            os.remove(part)
            start = 0
        print("--- 第 %d/%d 轮, 从 %d 字节 (%.1f%%) 续传 ---"
              % (rnd, max_rounds, start, 100.0 * start / total))
        try:
            got, total = one_round(url, part, start, total, supports_range)
            if got == total:
                break
            print("  本轮结束于 %d / %d 字节 (断了 %.1f MB), 稍后续传。"
                  % (got, total, (total - got) / 1048576))
        except Exception as e:
            have = os.path.getsize(part) if os.path.exists(part) else 0
            print("  本轮中断: %s (已有 %d 字节, 已保留)" % (type(e).__name__ + ": " + str(e)[:90], have))
        time.sleep(min(2 ** min(rnd, 5), 30))     # 指数退避, 上限 30 s

    if not os.path.exists(part):
        return False, 0
    size = os.path.getsize(part)
    if size != total:
        return False, size
    os.replace(part, dest)
    return True, size


def main():
    print("=== 34_fetch_decipher_trainingset ===")
    print("目标: %s" % FNAME)
    print("输出目录: %s" % OUTDIR)
    if not check_net():
        return 3

    os.makedirs(OUTDIR, exist_ok=True)
    dest = os.path.join(OUTDIR, FNAME)

    if os.path.exists(dest) and os.path.getsize(dest) == EXPECT_BYTES:
        print("[已存在且大小精确] %s, 跳过下载。" % dest)
    else:
        if os.path.exists(dest):
            print("[注意] 已存在 %s 但大小 %d != %d, 视为未完成, 重新下载。"
                  % (dest, os.path.getsize(dest), EXPECT_BYTES))
            os.remove(dest)
        url = resolve_confirm(URL)
        ok, size = download_resumable(url, dest)
        if not ok:
            print("\n[失败] 多轮续传后仍未拿全: %d / %d 字节。" % (size, EXPECT_BYTES))
            print("       断点已保留在 %s.part, 修好网络后**再跑一次本脚本即可接着下**。" % dest)
            return 6

    size = os.path.getsize(dest)
    print("\n已落盘: %s" % dest)
    print("字节数: %d  (%.1f MiB / %.1f MB十进制); 目标 %d"
          % (size, size / 1048576, size / 1e6, EXPECT_BYTES))
    with open(dest, "rb") as f:
        magic = f.read(6)
    print("魔数: %r  -> %s" % (magic,
          "XZ 压缩 (R 的 load() 可透明读取)" if magic.startswith(b"\xfd7zXZ")
          else "非 XZ, 请核对"))
    h = hashlib.md5()
    with open(dest, "rb") as f:
        for blk in iter(lambda: f.read(CHUNK), b""):
            h.update(blk)
    print("md5: %s" % h.hexdigest())
    print("\n下一步: 用 R 脚本在**本目录之外**load() 这个文件并跑 IdTaxa (见 95_idtaxa_smoke.R)。")
    return 0


if __name__ == "__main__":
    sys.exit(main())