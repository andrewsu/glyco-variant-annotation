# Interpret glycosylation-altering variants

Flags protein-coding missense variants that **destroy** an existing
N-/O-glycosylation site (loss of glycosylation, **LOG**) or **create** a new
N-X-S/T sequon (gain of glycosylation, **GOG**), joins each to ClinVar
significance and AlphaMissense pathogenicity, and emits a ranked,
provenance-tracked candidate table.

This is a run of the Scripps AI-Enablement recipe
[*Interpret variants that gain or lose glycosylation sites*](https://scripps-ai-enablement.github.io/sci-ai-enabler/recipes/items/interpret-glycosylation-altering-variants.html)
(pinned commit `4065cec`, mirrored in [`artifacts/recipe_pinned.md`](artifacts/recipe_pinned.md)).

## Toolbelt

Two MCP servers supply the ground truth; the driver calls the stable surfaces
they wrap so the pipeline is re-runnable:

| Source | Role | Interface used here |
|---|---|---|
| **GlyGen** (release 2.11.1) | canonical Swiss-Prot sequence + curated N-/O-glycosites | `api.glygen.org` REST (wrapped by the GlyGen MCP) |
| **BioMCP** (v0.8.25) | ClinVar significance + AlphaMissense pathogenicity | `biomcp` CLI (MyVariant.info federated) |
| UniProt | signal-peptide length (mature↔canonical offset) | `rest.uniprot.org` |

## Pipeline

1. **Resolve** canonical protein + glycosites from GlyGen.
2. **Harmonize numbering** against the canonical frame — the antithrombin
   Asn135 (mature) ↔ Asn167 (canonical) trap; refuse and log `unmapped` when the
   reference residue cannot be reconciled.
3. **Classify** LOG / GOG / none with the strict **N-X-S/T sequon rule (X ≠ Pro)**.
4. **Join** ClinVar + AlphaMissense via BioMCP.
5. **Expression sanity-check** (GlyGen tissue expression), then rank
   (GOG/LOG > none; then AlphaMissense desc, ClinVar significance desc).

## Results (`glyco_candidates.csv`)

| rank | site | class | ClinVar | AlphaMissense | mechanism |
|---|---|---|---|---|---|
| 1 | P01008 S114N | **GOG** | Pathogenic | Pathogenic (0.921) | new sequon N114-I115-S116 |
| 2 | P01008 N167S | **LOG** | not in ClinVar | Benign (0.117) | destroys known N-glycosite Asn167 (N167-K168-S169) |
| 3 | P38484 T70N | **GOG** | not in ClinVar | Benign (0.120) | new sequon N70-D71-S72 |
| 4 | P38484 T168N | **GOG** | Pathogenic | Benign (0.086) | new sequon N168-S169-T170 |
| 5 | P01008 R79C | none | Pathogenic | Pathogenic (0.910) | no glycosite affected |
| 6 | P01008 N219D | none | Pathogenic | Pathogenic (0.656) | 219 not a glycosite; no new sequon |
| — | P01008 R220C | **unmapped** | — | — | reference R220 ≠ canonical **K220** → refused |

All seven match the `expected_class` labels in the input. Notably **IFNGR2 T168N
is ClinVar Pathogenic yet AlphaMissense/PolyPhen/SIFT call it benign** — the
general missense predictors miss the glycan-creation mechanism that GlyGen makes
visible.

## Reproduce

```bash
pip install -r requirements.txt          # jsonschema for BCO validation
# GlyGen MCP + BioMCP (optional for interactive use):
#   claude mcp add --transport http glygen https://mcp.glygen.org/mcp
#   claude mcp add --transport stdio biomcp -- biomcp mcp
python3 glyco_variants.py                 # -> glyco_candidates.csv, provenance.json, unmapped.log
python3 emit_bco.py                       # -> glyco_variants.bco.json (IEEE-2791, schema-validated)
```

The driver is deterministic (byte-identical `glyco_candidates.csv` on re-run).

## Files

| File | What |
|---|---|
| `glyco_variants.py` | driver: resolve → harmonize → classify → join → rank |
| `emit_bco.py` | emits + validates the IEEE-2791 BioCompute Object |
| `variants_in.csv` | input variant list |
| `glyco_candidates.csv` | ranked output (the audit trail) |
| `provenance.json` | GlyGen release, BioMCP version, snapshot dates, input SHA256, model id |
| `glyco_variants.bco.json` | IEEE-2791 BioCompute Object (validated) |
| `unmapped.log` | variants refused (frame not reconciled) |
| `glygen_snapshot/`, `biomcp_snapshot/` | pinned source responses |
| `ieee2791_schema/` | local IEEE-2791 schema store used for validation |
| `artifacts/recipe_pinned.md` | the recipe at the pinned commit |

## Provenance & caveats

Input datasets are cited as GlyGen BioCompute Objects
[`GLY_001534`](https://data.glygen.org/GLY_001534) (germline) and
[`GLY_001537`](https://data.glygen.org/GLY_001537) (somatic) in the BCO
`io_domain`. Scope is single-residue missense only; LOG requires a
GlyGen-annotated glycosite (an unannotated real sequon is reported as `none`);
the ranking heuristic is rational from component capabilities, not independently
benchmarked. The GlyGen MCP endpoint is Beta — the release version is pinned.
