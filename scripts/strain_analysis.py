import os
from collections import defaultdict, Counter

OUT = os.path.expanduser("~/evo2-mag/results/D6331_label")
d = defaultdict(dict)
for line in open(os.path.join(OUT, "bin147_strain.paf")):
    c, s, nm, al = line.split()
    d[c][s] = d[c].get(s, 0) + int(nm)

strain_count = Counter()
amb = 0
header = "{:32s} {:7s} {:>9s} {:7s} {:>7s} {}".format("contig", "best", "nmatch", "2nd", "margin", "conf")
print(header)
for c in sorted(d):
    items = sorted(d[c].items(), key=lambda x: -x[1])
    best = items[0]
    second = items[1] if len(items) > 1 else ("-", 0)
    margin = (best[1] - second[1]) / best[1] * 100 if best[1] > 0 else 0
    conf = "CONF" if margin >= 0.5 else "amb"
    if conf == "amb":
        amb += 1
    strain_count[best[0]] += 1
    print("{:32s} {:7s} {:9d} {:7s} {:6.2f}% {}".format(c, best[0], best[1], str(second[0]), margin, conf))

print("")
print("best-strain distribution: " + str(dict(strain_count)))
print("ambiguous (margin<0.5%): {}/{}".format(amb, len(d)))
print("confident distinct strains: {} -> bin.1.47 strain-chimera = {} (ambiguous {} contigs caveat)".format(
    len(strain_count), len(strain_count) >= 2, amb))
