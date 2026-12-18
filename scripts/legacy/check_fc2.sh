#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
P=$(pgrep -x featureCounts | head -1)
echo "pid=$P"
if [ -z "$P" ]; then echo "NOT RUNNING"; fi
ps -o pid,etime,time,%cpu,%mem,stat,cmd -p "$P" 2>/dev/null | cut -c1-160
echo "--- io ---"; grep -E 'rchar|read_bytes|wchar|write_bytes' /proc/$P/io 2>/dev/null
sleep 20
echo "--- after 20s ---"
ps -o pid,etime,time,%cpu,stat -p "$P"
grep -E 'rchar|read_bytes|wchar|write_bytes' /proc/$P/io 2>/dev/null
echo
echo "--- work dir temp files ---"
du -sh /home/adel/work/tmp 2>/dev/null; ls /home/adel/work/tmp 2>/dev/null | wc -l
ls -la /home/adel/work/counts/ 2>/dev/null
echo
echo "--- load ---"; uptime
