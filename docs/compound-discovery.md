# Compound discovery and source references (1.0.10)

JILFEMA remains an offline analysis app. Network calls occur only through explicitly
invoked lookups after Online look-ups is enabled. Sample files and results are not
sent to PubChem; only the entered identifiers, formula or neutral mass/tolerance are queried.

## Bundled coverage

The original primary list (26) and example suspects (36) are retained. A supplementary
list adds 68 named compounds, including 36 antibiotics from 12 classes: amphenicols,
carbapenems, cephalosporins, glycopeptides, lincosamides, macrolides, nitroimidazoles,
oxazolidinones, penicillins, quinolones, sulfonamides and tetracyclines. The new list
also covers analgesics/NSAIDs, beta blockers, antidepressants, anticonvulsants,
steroids and pesticides. There are 124 distinct name/structure records across the
three lists after removing shared primary/example entries. This is useful example
coverage, not a comprehensive contaminant, antibiotic or resistance database.

The bundled CSV is `jilfema/assets/offline_compounds.csv`. Each added identity was
queried from PubChem PUG REST on 2026-11-12. RDKit parses every SMILES and its
calculated formula must match the PubChem formula. Every record includes the CID,
compound-page URL, UTC access timestamp and a ready-to-copy reference. Categories
are editorial groupings; structures and formula validation do not validate biological
activity, toxicity predictions, analytical performance or regulatory suitability.

## Online workflow

Use Find compounds online in MS or ecotoxicology. Search 1–25 names/CAS/CID identifiers
(one per line), formula candidates or a neutral-mass range. Formula/mass candidates
are structural possibilities, not identification evidence. Random examples are sampled
from CID integers 1–1,000,000 with bounded retries and are not representative of any
population. Select entries, download CSV references or save to Online compounds.
The same list becomes available offline for property input, prediction, MS candidate
ranking, suspect annotation and TP-parent selection. Choose the saved database in MS
selectors; target quantitation needs a separate experimentally validated method.

Property and toxicity input also supports direct online selection, avoiding fuzzy
matching to a different local structure. Source metadata survive calculation and
exports alongside model citations. Access timestamps can refer to cached replies
(up to the existing 30-day cache lifetime), not newly collected experimental data.
User-imported names/metadata take precedence over bundled examples when resolving names.

## References

- [PubChem](https://pubchem.ncbi.nlm.nih.gov/)
- [PUG REST documentation](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest)
- [PubChem usage guidelines](https://pubchem.ncbi.nlm.nih.gov/docs/programmatic-access)
- Per-compound references are included in the bundled CSV and downloaded selections.

Online availability depends on the service, network and browser. No API key is
required for PubChem. Physical iPad operation and its online transport have not been
validated; RDKit availability is an additional requirement for structure prediction.
