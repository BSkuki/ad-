#!/usr/bin/env bash
# queue_status.sh — 一行命令看四个队列跑到哪了。给不想记命令的人用。
#
# 两件事必须分开看, 混起来就会得出错的结论:
#   1. **进程**决定"现在在不在跑"。不能用日志判断: 一次被中断的运行会留下一条没有
#      EXIT= 的日志, 看起来和"正在跑"一模一样。这个脚本初版就因此把 PRJEB86129 的
#      旧日志报成"跑着", 而它当时根本没在跑。
#   2. **产物文件**决定"做完没有"。results/asv/<ACC>/asv_table.tsv 与 taxonomy.tsv
#      同时存在才算真正做完 —— 日志末尾没有 EXIT= 也可能是进程刚被杀。
# 日志末尾的 EXIT= 是**退出码**, 0 才是成功; 非 0 说明失败了, 需要看日志正文。
#
# 用法: bash scripts/queue_status.sh
set -u
cd "D:/AD_brain_gut_project" || exit 1

SCRIPT="scripts/R/22_dada2_denoise.R"
RUNNING=$(powershell -NoProfile -Command \
  "Get-CimInstance Win32_Process -Filter \"Name='Rscript.exe'\" | ForEach-Object { \$_.CommandLine }" \
  2>/dev/null | tr -d '\r' | tr -d '"')
is_running() { [ -n "$RUNNING" ] && printf '%s\n' "$RUNNING" | grep -qF "$SCRIPT $1"; }

echo "现在时间: $(date '+%F %T')"
echo
printf '%-15s %-10s %-30s %s\n' "队列" "状态" "当前步骤" "产物"
printf -- '-------------------------------------------------------------------------------------\n'

for spec in \
  "PRJNA1471705|results/asv/PRJNA1471705.log|results/asv/PRJNA1471705" \
  "PRJNA1090543|results/asv/PRJNA1090543_16S.log|results/asv/PRJNA1090543" \
  "PRJEB86129|results/asv/PRJEB86129.log|results/asv/PRJEB86129" \
  "PRJNA1028813|results/asv/PRJNA1028813.log|results/asv/PRJNA1028813" \
; do
  acc=${spec%%|*}; rest=${spec#*|}; lg=${rest%%|*}; od=${rest#*|}

  if is_running "$acc"; then
    st="跑着"
    prog=$(grep -E 'selfConsist step|Sample [0-9]+ -|filtered (paired-)?sequences' "$lg" \
           2>/dev/null | tail -1 | sed 's/^[[:space:]]*//' | cut -c1-30)
  elif [ -f "$lg" ] && grep -q '^EXIT=' "$lg"; then
    code=$(grep '^EXIT=' "$lg" | tail -1 | cut -d= -f2)
    if [ "$code" = "0" ]; then st="已完成(退出码 0)"; else st="失败(退出码 $code)"; fi
    prog="—"
  elif [ -f "$lg" ]; then
    # 有日志但既不在跑、也没有 EXIT= —— 这是一次被中断的运行 (关机/被杀) 的残留
    st="未在跑(旧日志残留)"
    prog="—"
  else
    st="未开始"; prog="—"
  fi

  if [ -f "$od/asv_table.tsv" ] && [ -f "$od/taxonomy.tsv" ]; then
    prod="ASV 表 + 分类表 ← 已做完"
  elif [ -f "$od/asv_table.tsv" ]; then
    prod="有 ASV 表, 缺分类表"
  else
    prod="无"
  fi

  printf '%-15s %-10s %-30s %s\n' "$acc" "$st" "${prog:-—}" "$prod"
done

echo
free=$(powershell -NoProfile -Command \
  "\$os=Get-CimInstance Win32_OperatingSystem; '{0:N2}' -f (\$os.FreePhysicalMemory/1MB)" 2>/dev/null | tr -d '\r')
[ -n "$free" ] && echo "空闲内存: ${free} GB   (现在 MAX_CONC=1: 峰值步 assignTaxonomy 必须独占机器)"
echo
echo "看门狗日志 (谁在什么时候启动了哪个): results/asv/queue.log"
echo "实时盯某个队列:                      tail -f results/asv/PRJNA1471705.log"