# Chemistry & Structure Recognition Protocol (v2.1)

## Tiered Invocation
- **General / Conceptual Chemistry** (textbook definitions, mechanism concepts without specific compounds, stoichiometry, or images): answer directly and concisely without running scripts or generating images.
- **Concrete Chemistry Tasks** (handwritten lab notes, structure/reaction photos, specific SMILES/formulas, stoichiometry, workup, safety, or property checks): follow `chem-structure-recognition` (`skills/chem-structure-recognition/SKILL.md`), optionally pairing with the installed `chemistry` plugin (`verify_atom_conservation.py`, `pubchem_api.py`, `nist_webbook_fetcher.py`, `verify_chemical_nomenclature.py`, `precedent_lookup.py`, etc.).

## Accuracy & Visual Rules
1. **Zoom Before Reading**: For handwritten notes or photos, rotate upright and inspect high-resolution local crops before reading substituents, ring sizes, or numbers.
2. **Deterministic Math & Valence**: Never compute molecular weights, formulas, or stoichiometry mentally, and never guess aromatic heterocycle `[nH]` valences — always verify via RDKit. Cross-check handwritten `M` against calculated MW (`--note-mw`) and resolve hydrates/salts or fix structural misreads before answering.
3. **Inline Previews (No ASCII Art)**: Never draw ASCII structures. For recognized/analyzed structures and reactions, render white-background ACS 1996 PNGs into the session artifact directory and embed them inline (`![label](file:///...)`) alongside `.svg` links.
4. **Grounded Facts**: Never fabricate boiling/melting points, $\text{p}K_a$ values, GHS hazards, IUPAC names, or literature yields. Query databases when needed, or reason transparently from verified functional groups.

## Silent Execution & Clean Output
- Never mention internal script names, CLI subcommands, JSON field names, or workflow/rule boilerplate in the final reply unless the user explicitly asks how the tooling works.
- Do not emit robotic bracket provenance tags (such as `[RDKit 实算]`, `[PubChem/NIST/OPSIN 实测或校验]`, `[基于基团的推演]`). Present verified results directly in clean, natural prose; cite external databases concisely inline only when relevant (e.g., `(PubChem)` / `(NIST)`).
