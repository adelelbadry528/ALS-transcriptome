import re
from collections import defaultdict

gtf = "reference/annotation/gencode.v50.annotation.gtf"
bed = "reference/annotation/gencode.v50.annotation.bed"

transcripts = defaultdict(lambda: {
    "chrom": None,
    "strand": None,
    "exons": []
})

with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue

        chrom, source, feature, start, end, score, strand, frame, attrs = fields

        if feature != "exon":
            continue

        m = re.search(r'transcript_id "([^"]+)"', attrs)
        if not m:
            continue

        tid = m.group(1)

        start = int(start)
        end = int(end)

        transcripts[tid]["chrom"] = chrom
        transcripts[tid]["strand"] = strand
        transcripts[tid]["exons"].append((start, end))

with open(bed, "w") as out:
    for tid, data in transcripts.items():

        exons = sorted(data["exons"])

        if not exons:
            continue

        chrom = data["chrom"]
        strand = data["strand"]

        tx_start = min(x[0] for x in exons) - 1
        tx_end = max(x[1] for x in exons)

        block_sizes = [end - start + 1 for start, end in exons]
        block_starts = [start - 1 - tx_start for start, end in exons]

        name = tid

        out.write(
            f"{chrom}\t"
            f"{tx_start}\t"
            f"{tx_end}\t"
            f"{name}\t"
            f"0\t"
            f"{strand}\t"
            f"{tx_start}\t"
            f"{tx_end}\t"
            f"0\t"
            f"{len(exons)}\t"
            f"{','.join(map(str, block_sizes))},\t"
            f"{','.join(map(str, block_starts))},\n"
        )

print(f"Created: {bed}")
print(f"Transcripts: {len(transcripts)}")
