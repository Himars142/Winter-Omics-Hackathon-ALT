"""Stand-ins for bwa/samtools so run.sh can be tested without them.

The synthetic reads carry their true alignment in the read name, so "bwa mem"
only has to turn it into SAM, and a "BAM" is just SAM text. Logic under test is
ours (run.sh + scripts/), not the aligner.
"""

import os
import sys


def opt(args, name):
    return args[args.index(name) + 1]


tool, args = sys.argv[1], sys.argv[2:]
sys.stdout.reconfigure(newline="\n")
if (tool, args[0]) == ("bwa", "index"):
    for suffix in ("amb", "ann", "bwt", "pac", "sa"):
        with open(opt(args, "-p") + "." + suffix, "w") as out:
            out.write("x")
elif (tool, args[0]) == ("bwa", "mem"):
    while True:
        name = sys.stdin.readline()
        if not name:
            break
        seq, _, qual = (sys.stdin.readline().strip() for _ in range(3))
        flag, chrom, pos, cigar = name[1:].strip().split("|")[1:]
        print(name[1:].strip(), flag, chrom, pos, 60, cigar, "*", 0, 0, seq, qual, sep="\t")
elif args[0] == "faidx":
    offset, rows = 0, []
    with open(args[1], "rb") as reference:
        for line in reference:
            offset += len(line)
            if line[:1] == b">":
                rows.append([line[1:].split()[0].decode(), 0, offset, 0, 0])
            else:
                rows[-1][1] += len(line.strip())
                if not rows[-1][3]:
                    rows[-1][3:] = [len(line.strip()), len(line)]
    with open(args[1] + ".fai", "w", newline="\n") as out:
        out.writelines("\t".join(map(str, r)) + "\n" for r in rows)
elif args[0] == "sort":
    with open(opt(args, "-o"), "w", newline="\n") as out:
        out.writelines(sys.stdin)
elif args[0] == "index":
    with open(args[1] + ".bai", "w") as out:
        out.write("x")
elif args[0] == "quickcheck":
    sys.exit(not os.path.getsize(args[1]))
elif args[0] == "view":
    with open(next(path for path in args if path.endswith(".bam"))) as bam:
        sys.stdout.writelines(bam)
