#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
echo "--- ext4 (/home/adel) write 2GB ---"
dd if=/dev/zero of=/home/adel/_speedtest bs=1M count=2000 conv=fdatasync 2>&1 | tail -1
echo "--- ext4 read (uncached-ish) ---"
sync; echo 3 > /proc/sys/vm/drop_caches 2>/dev/null || echo "(cannot drop caches)"
dd if=/home/adel/_speedtest of=/dev/null bs=1M 2>&1 | tail -1
rm -f /home/adel/_speedtest
echo "--- /mnt/d read 1GB (with other jobs running) ---"
dd if=reference/annotation/gencode.v50.annotation.gtf of=/dev/null bs=1M count=1024 2>&1 | tail -1
echo "--- free space ---"
df -h / /mnt/d | tail -2
