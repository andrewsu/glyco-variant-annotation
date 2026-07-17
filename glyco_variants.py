#!/usr/bin/env python3
"""
glyco_variants.py — Interpret variants that gain or lose glycosylation sites.

Implements the Scripps AI-Enabler recipe
"Interpret variants that gain or lose glycosylation sites"
(recipes/items/interpret-glycosylation-altering-variants.md, pinned commit
4065cec5567366493b27271e7fd743ae4710f650).

Two-MCP toolbelt:
  * GlyGen  — glycosite ground truth (canonical Swiss-Prot sequence + curated
              N-/O-glycosylation sites). Queried here through the stable public
              REST surface that the GlyGen MCP wraps (api.glygen.org), with the
              release version pinned from the MCP `get_release_info` tool.
  * BioMCP  — ClinVar significance + AlphaMissense pathogenicity join, via the
              `biomcp` CLI (MyVariant.info federates both). AlphaMissense is not
              in the getter's default view, so we request the full section set
              (`biomcp get variant <id> all`), a superset that adds it.

Pipeline (per variant `UniProt, protein_change`, e.g. P01008,N167S):
  1. resolve canonical GlyGen protein (sequence + glycosites)
  2. harmonize numbering against the canonical frame (Asn135<->Asn167 trap);
     refuse + log `unmapped` if the reference residue cannot be reconciled
  3. classify LOG / GOG / none with the strict N-X-S/T sequon rule (X != Pro)
  4. join ClinVar significance + AlphaMissense via BioMCP
  5. expression sanity-check (GlyGen tissue expression), demote (never delete)
  6. rank and emit glyco_candidates.csv + provenance.json
"""
from __future__ import annotations
import csv, json, hashlib, subprocess, sys, os, re, datetime, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
IN_CSV        = os.path.join(HERE, "variants_in.csv")
OUT_CSV       = os.path.join(HERE, "glyco_candidates.csv")
UNMAPPED_LOG  = os.path.join(HERE, "unmapped.log")
PROVENANCE    = os.path.join(HERE, "provenance.json")
GLY_SNAP      = os.path.join(HERE, "glygen_snapshot")
BIO_SNAP      = os.path.join(HERE, "biomcp_snapshot")
os.makedirs(GLY_SNAP, exist_ok=True)
os.makedirs(BIO_SNAP, exist_ok=True)

GLYGEN_API      = "https://api.glygen.org"
GLYGEN_MCP      = "https://mcp.glygen.org/mcp"
GLYGEN_RELEASE  = "2.11.1"          # from GlyGen MCP get_release_info (data component)
MODEL_ID        = "claude-opus-4-8[1m]"

AA3 = {  # 1-letter -> 3-letter for HGVS p. queries to BioMCP
 "A":"Ala","R":"Arg","N":"Asn","D":"Asp","C":"Cys","Q":"Gln","E":"Glu",
 "G":"Gly","H":"His","I":"Ile","L":"Leu","K":"Lys","M":"Met","F":"Phe",
 "P":"Pro","S":"Ser","T":"Thr","W":"Trp","Y":"Tyr","V":"Val"}

# significance ranking (higher = more clinically severe) for secondary sort
SIG_RANK = {
 "pathogenic":6,"likely pathogenic":5,"pathogenic/likely pathogenic":5,
 "risk factor":4,"drug response":3,
 "uncertain significance":2,"conflicting interpretations of pathogenicity":2,
 "conflicting classifications of pathogenicity":2,
 "likely benign":1,"benign/likely benign":1,"benign":0}

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path,"rb") as fh:
        for chunk in iter(lambda: fh.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()

def http_json(url, payload=None, timeout=60):
    data = json.dumps(payload).encode() if payload is not None else None
    req = urllib.request.Request(
        url, data=data,
        headers={"Content-Type":"application/json","Accept":"application/json"},
        method="POST" if data is not None else "GET")
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode())

def uniprot_signal_len(ac):
    """Signal-peptide length from UniProt (mature<->canonical offset)."""
    try:
        d = http_json(f"https://rest.uniprot.org/uniprotkb/{ac}?fields=ft_signal&format=json")
        for f in d.get("features",[]):
            if f["type"]=="Signal":
                return int(f["location"]["end"]["value"])
    except Exception as e:
        print(f"  [warn] signal-peptide lookup failed for {ac}: {e}", file=sys.stderr)
    return 0

# ---------------------------------------------------------------------------
# GlyGen: canonical protein + glycosites (REST surface wrapped by GlyGen MCP)
# ---------------------------------------------------------------------------
def glygen_protein(ac):
    canonical = f"{ac}-1"
    snap = os.path.join(GLY_SNAP, f"{ac}.detail.json")
    detail = http_json(f"{GLYGEN_API}/protein/detail/{canonical}",
                       {"uniprot_canonical_ac": canonical})
    with open(snap,"w") as fh:
        json.dump(detail, fh, indent=2)

    seq = detail["sequence"]["sequence"]

    n_sites, o_sites, evidence = {}, {}, {}
    for rec in detail.get("glycosylation",[]):
        pos = rec.get("start_pos")
        if pos is None:
            continue
        typ = (rec.get("type") or "").lower()
        res = rec.get("residue") or rec.get("start_aa")
        glytoucan = rec.get("glytoucan_ac")
        ev = evidence.setdefault(pos, {"glycans":set(),"pmids":set(),"labels":set()})
        if glytoucan: ev["glycans"].add(glytoucan)
        ev["labels"].add(rec.get("site_lbl") or f"{res}{pos}")
        for e in rec.get("evidence",[]):
            if e.get("database")=="PubMed": ev["pmids"].add(e.get("id"))
        if "n-linked" in typ and res == "Asn":
            n_sites[pos] = res
        elif "o-linked" in typ and res in ("Ser","Thr"):
            o_sites[pos] = res

    # tissue-expression sanity-check source (GlyGen expression_tissue)
    tissues = []
    for t in detail.get("expression_tissue",[]):
        tis = t.get("tissue")
        name = tis.get("name") if isinstance(tis, dict) else tis
        present = t.get("present")
        # count only tissues with positive expression evidence
        if name and (present in (None,"") or str(present).upper() != "ABSENT"):
            tissues.append(name)

    return {
        "uniprot": ac, "canonical_ac": canonical, "sequence": seq,
        "length": len(seq), "n_sites": n_sites, "o_sites": o_sites,
        "evidence": evidence, "tissues": tissues,
        "protein_name": (detail.get("protein_names",[{}]) or [{}]),
    }

# ---------------------------------------------------------------------------
# numbering harmonization
# ---------------------------------------------------------------------------
def harmonize(seq, ref, pos, sig_len):
    """Reconcile input (ref, pos) against the canonical frame.

    Returns (mapped_pos, frame_note) or (None, reason) when it cannot be
    reconciled -> the caller logs `unmapped` and refuses to classify.
    """
    if 1 <= pos <= len(seq) and seq[pos-1] == ref:
        return pos, "canonical (direct match)"
    # attempt mature-frame -> canonical (+ signal-peptide length); the
    # antithrombin Asn135(mature) == Asn167(canonical) trap.
    if sig_len:
        mp = pos + sig_len
        if 1 <= mp <= len(seq) and seq[mp-1] == ref:
            return mp, f"mature->canonical (+{sig_len} signal peptide)"
    obs = seq[pos-1] if 1 <= pos <= len(seq) else "out-of-range"
    return None, (f"reference residue {ref}{pos} does not match canonical "
                  f"residue {obs}{pos}; no frame reconciles it")

# ---------------------------------------------------------------------------
# classification: strict N-X-S/T sequon rule, X != Pro
# ---------------------------------------------------------------------------
def sequon_at(seq, i):
    """Valid N-glycosylation sequon starting at Asn position i (1-indexed)?"""
    if i < 1 or i+2 > len(seq):
        return None
    if seq[i-1] == "N" and seq[i] != "P" and seq[i+1] in "ST":
        return f"N{i}-{seq[i]}{i+1}-{seq[i+1]}{i+2}"
    return None

def classify(prot, ref, pos, alt):
    seq   = prot["sequence"]
    nset  = prot["n_sites"]
    oset  = prot["o_sites"]
    mut   = seq[:pos-1] + alt + seq[pos:]

    # ---- LOG: mutation removes a residue in a KNOWN glycosite/sequon --------
    # (a) the Asn of a known N-glycosite is mutated away
    if pos in nset and alt != "N":
        return "LOG", (f"destroys known GlyGen N-glycosite Asn{pos} "
                       f"(sequon {sequon_at(seq,pos) or 'annotated'}); Asn{pos}->{alt}")
    # (b) the +2 Ser/Thr partner of a known N-glycosite Asn is removed
    if (pos-2) in nset and seq[pos-1] in "ST" and alt not in "ST":
        return "LOG", (f"removes S/T hydroxyl partner of known N-glycosite "
                       f"Asn{pos-2}; {seq[pos-1]}{pos}->{alt} breaks sequon")
    # (c) a proline is introduced at the +1 (X) of a known N-glycosite Asn
    if (pos-1) in nset and alt == "P":
        return "LOG", (f"introduces Pro at X of known N-glycosite Asn{pos-1}; "
                       f"proline abrogates the sequon")
    # (d) a known O-glycosite Ser/Thr is mutated away
    if pos in oset and alt not in "ST":
        return "LOG", (f"destroys known GlyGen O-glycosite {oset[pos]}{pos}; "
                       f"{oset[pos]}{pos}->{alt}")

    # ---- GOG: mutation CREATES a new N-X-S/T sequon (+-2 window) -------------
    # role Asn: new N is the sequon asparagine
    if alt == "N":
        s = sequon_at(mut, pos)
        if s and sequon_at(seq, pos) is None:
            new = pos not in nset
            if new:
                return "GOG", f"creates new N-X-S/T sequon {s} (was {ref}{pos})"
    # role S/T: new S/T completes a sequon whose Asn already sits at pos-2
    if alt in "ST":
        s = sequon_at(mut, pos-2)
        if s and sequon_at(seq, pos-2) is None and (pos-2) not in nset:
            return "GOG", f"creates new N-X-S/T sequon {s} (was {ref}{pos})"
    # role X: removing a Pro at X unmasks a latent sequon
    if seq[pos-1] == "P" and alt != "P":
        s = sequon_at(mut, pos-1)
        if s and sequon_at(seq, pos-1) is None and (pos-1) not in nset:
            return "GOG", f"creates new N-X-S/T sequon {s} (Pro{pos}->{alt} unmasks it)"

    return "none", "no known glycosite disrupted and no new N-X-S/T sequon created"

# ---------------------------------------------------------------------------
# BioMCP join: ClinVar significance + AlphaMissense pathogenicity
# ---------------------------------------------------------------------------
def biomcp_join(gene, ref, pos, alt):
    hgvs_p = f"p.{AA3[ref]}{pos}{AA3[alt]}"
    query  = f"{gene} {hgvs_p}"
    snap   = os.path.join(BIO_SNAP, f"{gene}_{ref}{pos}{alt}.json")
    out = {"query": query, "significance": None, "review_status": None,
           "review_stars": None, "conditions": None, "rsid": None,
           "clinvar_id": None, "alphamissense_pred": None,
           "alphamissense_score": None, "id": None}
    try:
        r = subprocess.run(["biomcp","get","variant",query,"all","--json"],
                           capture_output=True, text=True, timeout=120)
        raw = r.stdout.strip()
        with open(snap,"w") as fh: fh.write(raw)
        d = json.loads(raw)
        out["id"]            = d.get("id")
        out["rsid"]          = d.get("rsid")
        out["clinvar_id"]    = d.get("clinvar_id")
        out["significance"]  = d.get("significance")
        out["review_status"] = d.get("clinvar_review_status")
        out["review_stars"]  = d.get("clinvar_review_stars")
        out["conditions"]    = d.get("conditions")
        for p in d.get("expanded_predictions",[]):
            if p.get("tool") == "AlphaMissense":
                out["alphamissense_pred"]  = p.get("prediction")
                out["alphamissense_score"] = p.get("score")
    except Exception as e:
        print(f"  [warn] biomcp join failed for {query}: {e}", file=sys.stderr)
    return out

# ---------------------------------------------------------------------------
# expression sanity-check
# ---------------------------------------------------------------------------
# disease/tissue context of interest per protein (recipe step 3)
CONTEXT = {
 "P01008": {"context":"plasma / hepatocyte (secreted coagulation inhibitor)",
            "keywords":["liver","hepato","plasma","blood"]},
 "P38484": {"context":"immune cells / macrophage (MSMD, IFN-gamma signaling)",
            "keywords":["immune","blood","lymph","spleen","macrophage","bone marrow"]},
}
def expression_check(prot):
    ac = prot["uniprot"]
    ctx = CONTEXT.get(ac, {"context":"n/a","keywords":[]})
    tissues = [t.lower() for t in prot["tissues"]]
    expressed = bool(prot["tissues"])  # GlyGen lists tissue expression evidence
    in_context = any(any(k in t for t in tissues) for k in ctx["keywords"])
    return {"context": ctx["context"],
            "expressed_anywhere": expressed,
            "expressed_in_context": in_context,
            "n_tissue_records": len(prot["tissues"])}

# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def parse_change(pc):
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", pc.strip())
    if not m:
        raise ValueError(f"unparseable protein_change: {pc}")
    return m.group(1), int(m.group(2)), m.group(3)

def main():
    with open(IN_CSV, newline="") as fh:
        rows = list(csv.DictReader(fh))

    prot_cache = {}
    results, unmapped = [], []

    for row in rows:
        ac   = row["uniprot"].strip()
        gene = row["gene"].strip()
        pc   = row["protein_change"].strip()
        ref, pos, alt = parse_change(pc)

        if ac not in prot_cache:
            print(f"[GlyGen] resolving {ac} ...", file=sys.stderr)
            prot_cache[ac] = glygen_protein(ac)
            prot_cache[ac]["signal_len"] = uniprot_signal_len(ac)
        prot = prot_cache[ac]

        mapped_pos, frame = harmonize(prot["sequence"], ref, pos, prot["signal_len"])
        if mapped_pos is None:
            unmapped.append((ac, gene, pc, frame))
            results.append({
                "uniprot": ac, "gene": gene, "input_change": pc,
                "site": f"{pc} (unmapped)", "class": "unmapped",
                "glygen_evidence": f"UNMAPPED — {frame}",
                "clinvar_significance": "not_evaluated",
                "alphamissense": "not_evaluated",
                "harmonization": frame, "expression": "not_evaluated",
                "am_score": None, "sig_rank": -1})
            print(f"[unmapped] {ac} {pc}: {frame}", file=sys.stderr)
            continue

        site_ref = prot["sequence"][mapped_pos-1]
        cls, evid = classify(prot, site_ref, mapped_pos, alt)

        bio = biomcp_join(gene, site_ref, mapped_pos, alt)
        expr = expression_check(prot)

        sig = bio["significance"] or "not_in_ClinVar"
        am_pred  = bio["alphamissense_pred"]
        am_score = bio["alphamissense_score"]
        am = (f"{am_pred} ({am_score})" if am_pred is not None else "no_prediction")

        # glygen_evidence string with concrete site evidence
        ev = prot["evidence"].get(mapped_pos, {})
        pmids = sorted(ev.get("pmids",[]))[:3]
        gk = len(ev.get("glycans",[]))
        glygen_evidence = evid
        if cls == "LOG":
            glygen_evidence += (f"; GlyGen release {GLYGEN_RELEASE}"
                                f"{'; glycans='+str(gk) if gk else ''}"
                                f"{'; PMID '+','.join(pmids) if pmids else ''}")
        elif cls == "GOG":
            glygen_evidence += f"; not a known GlyGen glycosite (de-novo sequon)"

        results.append({
            "uniprot": ac, "gene": gene, "input_change": pc,
            "site": (f"{site_ref}{mapped_pos}{alt}"
                     + (f" [input {pc}]" if mapped_pos != pos else "")),
            "class": cls, "glygen_evidence": glygen_evidence,
            "clinvar_significance": sig,
            "alphamissense": am,
            "harmonization": frame,
            "expression": (f"{expr['context']}: "
                           f"{'expressed' if expr['expressed_anywhere'] else 'no evidence'}"
                           f"{' (in-context)' if expr['expressed_in_context'] else ''}"
                           f"; GlyGen tissue records={expr['n_tissue_records']}"),
            "am_score": am_score,
            "sig_rank": SIG_RANK.get((sig or "").lower(), -1),
            "expressed_in_context": expr["expressed_in_context"],
        })

    # -------- ranking ------------------------------------------------------
    CLASS_RANK = {"LOG":0,"GOG":0,"none":1,"unmapped":2}
    def sort_key(r):
        return (
            CLASS_RANK.get(r["class"],9),                       # GOG/LOG above none
            0 if r.get("expressed_in_context",True) else 1,     # demote out-of-context
            -(r["am_score"] if r["am_score"] is not None else -1.0),  # AlphaMissense desc
            -(r["sig_rank"]),                                   # ClinVar severity desc
        )
    ranked = sorted(results, key=sort_key)
    for i, r in enumerate(ranked, 1):
        r["rank"] = i if r["class"] != "unmapped" else ""

    # -------- write glyco_candidates.csv ----------------------------------
    cols = ["uniprot","site","class","glygen_evidence",
            "clinvar_significance","alphamissense","rank"]
    with open(OUT_CSV,"w",newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in ranked:
            w.writerow({k:r[k] for k in cols})

    with open(UNMAPPED_LOG,"w") as fh:
        fh.write("# variants refused (frame could not be reconciled)\n")
        for ac,gene,pc,reason in unmapped:
            fh.write(f"{ac}\t{gene}\t{pc}\t{reason}\n")

    # -------- provenance.json ---------------------------------------------
    prov = {
        "recipe": "interpret-glycosylation-altering-variants",
        "recipe_commit": "4065cec5567366493b27271e7fd743ae4710f650",
        "run_date": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "model_id": MODEL_ID,
        "input_file": os.path.basename(IN_CSV),
        "input_sha256": sha256(IN_CSV),
        "glygen": {"release_version": GLYGEN_RELEASE,
                   "mcp_endpoint": GLYGEN_MCP,
                   "rest_api": GLYGEN_API,
                   "release_source": "GlyGen MCP get_release_info (data component)"},
        "biomcp": {"version": subprocess.run(["biomcp","version"],
                    capture_output=True,text=True).stdout.strip(),
                   "join_command": "biomcp get variant \"<GENE> p.<change>\" all --json",
                   "federated_sources": ["MyVariant.info -> ClinVar", "AlphaMissense"]},
        "snapshots": {"clinvar_alphamissense_snapshot_date":
                        datetime.date.today().isoformat(),
                      "glygen_snapshot_dir": os.path.basename(GLY_SNAP),
                      "biomcp_snapshot_dir": os.path.basename(BIO_SNAP)},
        "proteins": {ac: {"canonical_ac": p["canonical_ac"],
                          "length": p["length"],
                          "signal_peptide_len": p["signal_len"],
                          "n_glycosites": sorted(p["n_sites"]),
                          "o_glycosites": sorted(p["o_sites"])}
                     for ac,p in prot_cache.items()},
        "classification_rule": ("N-X-S/T sequon, X != Pro; LOG = mutation removes "
            "a residue in a KNOWN GlyGen glycosite/sequon; GOG = mutation creates "
            "a new N-X-S/T sequon within the +-2 window; unmapped = reference "
            "residue cannot be reconciled to the canonical frame (refused)."),
        "output": os.path.basename(OUT_CSV),
    }
    with open(PROVENANCE,"w") as fh:
        json.dump(prov, fh, indent=2)

    # -------- console summary ---------------------------------------------
    print("\n=== glyco_candidates.csv ===")
    print(f"{'rank':>4}  {'site':<20} {'class':<8} {'clinvar':<22} {'alphamissense':<18} uniprot")
    for r in ranked:
        print(f"{str(r['rank']):>4}  {r['site']:<20} {r['class']:<8} "
              f"{r['clinvar_significance']:<22} {r['alphamissense']:<18} {r['uniprot']}")
    print(f"\nunmapped (refused): {len(unmapped)}  -> {UNMAPPED_LOG}")
    print(f"provenance -> {PROVENANCE}")

if __name__ == "__main__":
    main()
