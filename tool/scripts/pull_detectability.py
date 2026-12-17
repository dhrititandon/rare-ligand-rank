"""Training set for P(MS detects | peptide is presented).

Every peptide with a positive human class-I T cell assay is, by construction,
presented somewhere. Split that set by whether any human class-I ligand-elution
record has ever recovered it. Both classes are presented; only detection differs.
That is the right contrast for a detectability model, and it needs no new data.
"""
import json, urllib.request, urllib.parse, time, sys, csv

tc = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "data/tcell_classI_human.json"))
pos = {r["linear_sequence"] for r in tc
       if (r.get("qualitative_measure") or "").startswith("Positive")
       and r.get("linear_sequence") and r["linear_sequence"].isalpha()
       and 8 <= len(r["linear_sequence"]) <= 11}
seqs = sorted(pos)
print("presented (immunogenic) 8-11mers:", len(seqs), file=sys.stderr)

B = "https://query-api.iedb.org/mhc_search"
eluted = set()
for i in range(0, len(seqs), 120):
    batch = seqs[i:i + 120]
    p = {"select": "linear_sequence", "mhc_class": "eq.I",
         "assay_names": "like.*mass spectrometry*",
         "linear_sequence": "in.(" + ",".join(batch) + ")",
         "order": "elution_id", "limit": 20000}
    u = B + "?" + urllib.parse.urlencode(p, safe=".*{}|,()")
    for att in range(5):
        try:
            d = json.loads(urllib.request.urlopen(u, timeout=240).read()); break
        except Exception as e:
            if att == 4:
                print("FAIL", i, e, file=sys.stderr); d = []
            else:
                time.sleep(5)
    for r in d:
        if r.get("linear_sequence"):
            eluted.add(r["linear_sequence"])
    if (i // 120) % 5 == 0:
        print(f"  {i}/{len(seqs)} eluted so far {len(eluted)}", file=sys.stderr)

with open(sys.argv[2] if len(sys.argv) > 2 else "data/detectability_train.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["peptide", "length", "ms_detected"])
    for s in seqs:
        w.writerow([s, len(s), int(s in eluted)])
print("detected", len(eluted & pos), "of", len(seqs))
