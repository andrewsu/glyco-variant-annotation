#!/usr/bin/env python3
"""
emit_bco.py — serialize the glyco-variant run as an IEEE-2791 BioCompute Object
and validate it against the published IEEE-2791 JSON schema before relying on it.

Reads provenance.json + glyco_candidates.csv (produced by glyco_variants.py) and
writes glyco_variants.bco.json. GlyGen's own source datasets are cited as input
dataset provenance: germline GLY_001534 and somatic GLY_001537.
"""
from __future__ import annotations
import json, hashlib, os, csv, datetime, glob

HERE   = os.path.dirname(os.path.abspath(__file__))
PROV   = json.load(open(os.path.join(HERE,"provenance.json")))
SCHEMADIR = os.path.join(HERE,"ieee2791_schema")
BCO_OUT = os.path.join(HERE,"glyco_variants.bco.json")

def uri(u, **extra):
    d = {"uri": u}; d.update(extra); return d

# ---- pull a couple of summary numbers from the candidate table -------------
with open(os.path.join(HERE,"glyco_candidates.csv")) as fh:
    cand = list(csv.DictReader(fh))
n_total = len(cand)
n_gog = sum(1 for r in cand if r["class"]=="GOG")
n_log = sum(1 for r in cand if r["class"]=="LOG")
n_none = sum(1 for r in cand if r["class"]=="none")
n_unmapped = sum(1 for r in cand if r["class"]=="unmapped")
now = datetime.datetime.now(datetime.timezone.utc).isoformat()

bco = {
 "object_id": "https://glygen-mcp-test/bco/interpret-glyco-variants/1.0",
 "spec_version": "https://w3id.org/ieee/ieee-2791-schema/2791object.json",
 "etag": "0"*64,  # replaced below with sha256 of the object
 "provenance_domain": {
    "name": "Interpret glycosylation-altering variants (SERPINC1, IFNGR2)",
    "version": "1.0.0",
    "created": now, "modified": now,
    "license": "https://creativecommons.org/licenses/by/4.0/",
    "contributors": [
      {"name": "asu", "email": "asu@scripps.edu",
       "affiliation": "Scripps Research",
       "contribution": ["createdBy","authoredBy"]},
      {"name": "Claude Code (claude-opus-4-8)",
       "contribution": ["contributedBy"]},
      {"name": "GlyGen", "affiliation": "GlyGen consortium",
       "contribution": ["providedBy","sourceAccessedBy"]},
    ],
 },
 "usability_domain": [
    "Flags protein-coding missense variants that destroy an existing "
    "N-/O-glycosylation site (loss of glycosylation, LOG) or create a new "
    "N-X-S/T sequon (gain of glycosylation, GOG), using GlyGen curated "
    "glycosites as ground truth.",
    "Joins each variant to ClinVar clinical significance and AlphaMissense "
    "pathogenicity via BioMCP (MyVariant.info) and ranks candidates.",
    "Refuses to classify variants whose reference residue cannot be "
    "reconciled to the canonical Swiss-Prot frame (logged as unmapped).",
 ],
 "description_domain": {
    "keywords": ["glycosylation","N-glycosylation sequon","LOG","GOG",
                 "GlyGen","BioMCP","ClinVar","AlphaMissense","SERPINC1",
                 "antithrombin","IFNGR2","variant interpretation"],
    "pipeline_steps": [
      {"step_number":1,"name":"GlyGen glycosite lookup",
       "description":"Resolve canonical Swiss-Prot sequence and curated N-/O-"
         "glycosylation sites for each UniProt accession from GlyGen.",
       "input_list":[uri("https://api.glygen.org/protein/detail/")],
       "output_list":[uri("file://glygen_snapshot/")]},
      {"step_number":2,"name":"Numbering harmonization",
       "description":"Reconcile the input variant frame against the GlyGen "
         "canonical frame (mature<->canonical signal-peptide offset; the "
         "antithrombin Asn135<->Asn167 trap). Refuse + log unmapped when the "
         "reference residue cannot be reconciled.",
       "input_list":[uri("file://glygen_snapshot/"),
                     uri("https://rest.uniprot.org/uniprotkb/")],
       "output_list":[uri("file://variants_in.csv")]},
      {"step_number":3,"name":"LOG/GOG classification",
       "description":"Apply the strict N-X-S/T sequon rule (X != Pro): LOG if a "
         "known GlyGen glycosite/sequon is destroyed, GOG if a new sequon is "
         "created within the +-2 window, else none.",
       "input_list":[uri("file://glygen_snapshot/")],
       "output_list":[uri("file://glyco_candidates.csv")]},
      {"step_number":4,"name":"BioMCP annotation join",
       "description":"Join ClinVar significance and AlphaMissense pathogenicity "
         "per variant via the biomcp CLI (MyVariant.info federated).",
       "input_list":[uri("https://mcp.biomcp.org/")],
       "output_list":[uri("file://biomcp_snapshot/")]},
      {"step_number":5,"name":"Expression sanity-check + rank",
       "description":"Check GlyGen tissue expression in the disease context, "
         "demote (not delete) out-of-context candidates, and rank GOG/LOG "
         "above none, then by AlphaMissense and ClinVar significance.",
       "input_list":[uri("file://biomcp_snapshot/"),uri("file://glygen_snapshot/")],
       "output_list":[uri("file://glyco_candidates.csv"),
                      uri("file://provenance.json")]},
    ],
 },
 "execution_domain": {
    "script":[{"uri":uri("file://glyco_variants.py")},
              {"uri":uri("file://emit_bco.py")}],
    "script_driver":"python3",
    "software_prerequisites":[
      {"name":"Python","version":"3.12","uri":uri("https://www.python.org/")},
      {"name":"biomcp",
       "version":PROV["biomcp"]["version"],
       "uri":uri("https://github.com/genomoncology/biomcp")},
      {"name":"jsonschema","version":"4.10.3",
       "uri":uri("https://pypi.org/project/jsonschema/")},
    ],
    "external_data_endpoints":[
      {"name":"GlyGen MCP","url":PROV["glygen"]["mcp_endpoint"]},
      {"name":"GlyGen REST API","url":PROV["glygen"]["rest_api"]},
      {"name":"UniProt REST","url":"https://rest.uniprot.org"},
      {"name":"BioMCP / MyVariant.info (ClinVar + AlphaMissense)",
       "url":"https://myvariant.info"},
    ],
    "environment_variables":{
      "GLYGEN_RELEASE":PROV["glygen"]["release_version"],
      "MODEL_ID":PROV["model_id"]},
 },
 "parametric_domain":[
   {"param":"sequon_pattern","value":"N-X-S/T, X != Pro","step":"3"},
   {"param":"gog_window","value":"+-2 residues around the mutated position","step":"3"},
   {"param":"log_rule","value":"destroys a KNOWN GlyGen glycosite/sequon","step":"3"},
   {"param":"ranking","value":"GOG/LOG > none; then AlphaMissense desc, ClinVar significance desc","step":"5"},
   {"param":"unmapped_guard","value":"refuse if reference residue != canonical residue and no frame reconciles","step":"2"},
 ],
 "io_domain": {
    "input_subdomain":[
      {"uri":uri("https://data.glygen.org/GLY_001534",
                 filename="GlyGen germline variant dataset (BCO GLY_001534)")},
      {"uri":uri("https://data.glygen.org/GLY_001537",
                 filename="GlyGen somatic variant dataset (BCO GLY_001537)")},
      {"uri":uri("https://api.glygen.org/protein/detail/",
                 filename="GlyGen canonical protein + glycosites (release %s)"
                          % PROV["glygen"]["release_version"])},
      {"uri":uri("https://myvariant.info",
                 filename="ClinVar + AlphaMissense via BioMCP/MyVariant.info")},
      {"uri":uri("file://variants_in.csv",
                 filename="input variant list",
                 sha1_checksum=PROV["input_sha256"])},
    ],
    "output_subdomain":[
      {"mediatype":"text/csv","uri":uri("file://glyco_candidates.csv",
                 filename="ranked glycosylation-altering candidate table")},
      {"mediatype":"application/json","uri":uri("file://provenance.json",
                 filename="run provenance record")},
      {"mediatype":"text/plain","uri":uri("file://unmapped.log",
                 filename="variants refused (frame not reconciled)")},
    ],
 },
 "error_domain": {
    "empirical_error":{
      "clinvar_coverage":"Not every allele is in ClinVar; absent -> not_in_ClinVar.",
      "alphamissense_scope":"AlphaMissense scores general missense impact and can "
        "miss the glycosylation-creation mechanism (e.g., IFNGR2 T168N: ClinVar "
        "Pathogenic, AlphaMissense Benign).",
    },
    "algorithmic_error":{
      "missense_only":"Scope is single-residue missense substitutions; indels/"
        "splice/frameshift are out of scope.",
      "known_site_dependence":"LOG requires a GlyGen-annotated glycosite; an "
        "unannotated but real sequon is reported as none, not LOG.",
      "ranking_heuristic":"Ranking is rational from component capabilities, not "
        "independently validated (per recipe).",
      "unmapped_guard":"Variants whose reference residue cannot be reconciled to "
        "the canonical frame are refused (unmapped), never force-classified.",
    },
 },
}

# ---- summary stats into extension (optional) -------------------------------
bco["description_domain"]["keywords"].append(
    f"run:{n_total} variants ({n_gog} GOG, {n_log} LOG, {n_none} none, {n_unmapped} unmapped)")

# ---- compute etag = sha256 of the object with etag zeroed ------------------
tmp = dict(bco); tmp["etag"] = ""
etag = hashlib.sha256(json.dumps(tmp, sort_keys=True).encode()).hexdigest()
bco["etag"] = etag

# ---- validate against the IEEE-2791 schema (local store) -------------------
import jsonschema
from jsonschema import RefResolver, Draft7Validator

store = {}
for path in glob.glob(os.path.join(SCHEMADIR,"*.json")):
    sch = json.load(open(path))
    name = os.path.basename(path)
    full = f"https://w3id.org/ieee/ieee-2791-schema/{name}"
    store[full] = sch
    if "$id" in sch: store[sch["$id"]] = sch

base = json.load(open(os.path.join(SCHEMADIR,"2791object.json")))
resolver = RefResolver(base_uri="https://w3id.org/ieee/ieee-2791-schema/2791object.json",
                       referrer=base, store=store)
validator = Draft7Validator(base, resolver=resolver)
errors = sorted(validator.iter_errors(bco), key=lambda e: e.path)

if errors:
    print("BCO VALIDATION FAILED:")
    for e in errors[:20]:
        print("  -", list(e.path), "::", e.message[:160])
    with open(BCO_OUT,"w") as fh: json.dump(bco, fh, indent=2)
    raise SystemExit(1)

with open(BCO_OUT,"w") as fh:
    json.dump(bco, fh, indent=2)
print(f"BCO valid against IEEE-2791 schema. etag={etag[:16]}...")
print(f"wrote {os.path.basename(BCO_OUT)}  ({os.path.getsize(BCO_OUT)} bytes)")
print(f"pipeline_steps={len(bco['description_domain']['pipeline_steps'])}, "
      f"inputs={len(bco['io_domain']['input_subdomain'])}, "
      f"outputs={len(bco['io_domain']['output_subdomain'])}")
