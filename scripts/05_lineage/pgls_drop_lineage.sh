#!/usr/bin/env bash
# pgls_drop_lineage.sh - does the core/outside difference rest on one outside lineage?
#
# Used for: Supplementary Table (lineage): without each outside-core lineage.
#
# Reruns the PGLS (pgls.py) with each outside-core lineage left out in turn, on all genes and the three shared gene
# sets, plus the full set for reference. Also reports the fusca-in-core assignment (Li et al. labels; 14
# writes it as model log10_w~deep_clade_li in every run).
#   lineages (edit below; check against the tree):
#     cladeVII  ioensis, coronaria, doumeri
#     cladeVI   ombrophila, yunnanensis, honanensis
#     fusca_kom fusca, komarovii
# No existing file is changed; everything goes to $OUT (default selection/v2/pgls_droplineage/):
#   <drop>/species_table.tsv, <drop>/<set>/pgls_results.tsv (+ pgls.py's plots), summary.tsv
# Run from the working directory (takes a minute or two):
#   bash scripts/05_lineage/pgls_drop_lineage.sh
set -uo pipefail

OUT="${OUT:-selection/v2/pgls_droplineage}"
P14="${P14:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/pgls.py}"
declare -A DROP=(
  [none]=""
  [cladeVII]="Malus_ioensis Malus_coronaria Malus_doumeri"
  [cladeVI]="Malus_ombrophila Malus_yunnanensis Malus_honanensis"
  [fusca_kom]="Malus_fusca Malus_komarovii"
)
SETS=(all og_shared og_shared_len busco_shared)

for f in species_table.tsv selection/v2/pinpis_all_species.tsv selection/v2/pinpis_busco_subsets.tsv "$P14"; do
  [ -e "$f" ] || { echo "ERROR: missing $f"; exit 1; }
done
mkdir -p "$OUT/data"

# one 02_run_pinpis_all.py-format table per shared gene set 
cp selection/v2/pinpis_all_species.tsv "$OUT/data/pinpis_all.tsv"
for s in og_shared og_shared_len busco_shared; do
  awk -F'\t' -v OFS='\t' -v s="$s" '{sub(/\r$/,"")}
    NR==1{for(i=1;i<=NF;i++)h[$i]=i; print "species","piS","piN_piS","ci_low","ci_high"; next}
    $h["gene_set"]==s{print $h["species"],$h["piS"],$h["piN_piS"],$h["ci_low"],$h["ci_high"]}' \
    selection/v2/pinpis_busco_subsets.tsv > "$OUT/data/pinpis_$s.tsv"
done

for d in none cladeVII cladeVI fusca_kom; do
  mkdir -p "$OUT/$d"
  awk -F'\t' -v OFS='\t' -v drop="${DROP[$d]}" '
    BEGIN{n=split(drop,a," "); for(i=1;i<=n;i++)D[a[i]]=1}
    {sub(/\r$/,"")}
    NR==1{for(i=1;i<=NF;i++){if($i=="species")s=i; if($i=="include")c=i}; print; next}
    {if($s in D)$c="no"; print}' species_table.tsv > "$OUT/$d/species_table.tsv"
  n=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="include")c=i;next} tolower($c)=="yes"&&$1~/^Malus_/' "$OUT/$d/species_table.tsv" | wc -l)
  echo "[$d] dropped: ${DROP[$d]:-nothing}; $n species included"
  for s in "${SETS[@]}"; do
    python3 "$P14" --data "$OUT/data/pinpis_$s.tsv" --outdir "$OUT/$d/$s" --table "$OUT/$d/species_table.tsv" \
      > "$OUT/$d/$s.log" 2>&1 || echo "   14 failed for $d/$s - see $OUT/$d/$s.log"
  done
done

python3 - "$OUT" <<'PY'
import csv, os, sys
out = sys.argv[1]
rows = []
hdr = ["drop", "gene_set", "n", "lineage x (p)", "lineage | piS x (p)", "fusca in core (Li) x (p)"]
def get(d, model, term):
    r = d.get((model, term))
    if not r:
        return "-"
    return f"x{10 ** float(r['estimate']):.3f} ({float(r['p']):.2g})"
for drop in ("none", "cladeVII", "cladeVI", "fusca_kom"):
    for s in ("all", "og_shared", "og_shared_len", "busco_shared"):
        f = os.path.join(out, drop, s, "pgls_results.tsv")
        if not os.path.exists(f):
            rows.append([drop, s, "-", "missing", "", ""]); continue
        d = {(r["model"], r["term"]): r for r in csv.DictReader(open(f), delimiter="\t")}
        n = next(iter(d.values())).get("n", "-")
        rows.append([drop, s, n, get(d, "log10_w~deep_clade", "lambda:deep"),
                     get(d, "log10_w~log10_piS+deep", "lambda:deep"),
                     get(d, "log10_w~deep_clade_li", "lambda:deep") if drop == "none" else ""])
with open(os.path.join(out, "summary.tsv"), "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
w = [10, 14, 4, 22, 22, 24]
print("\n" + "".join(h.ljust(x) for h, x in zip(hdr, w)))
for r in rows:
    print("".join(str(v).ljust(x) for v, x in zip(r, w)))
print(f"\n(Pagel's lambda; lineage = outside/core piN/piS ratio; 'fusca in core' = Li et al. labels, full set)\n-> {out}/summary.tsv")
PY
