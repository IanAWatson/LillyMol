# LillyMol data and runtime resources

Find queries, reaction templates, fragment libraries and parameter files used by
LillyMol tools here. Many tools have a wrapper in
[`contrib/bin`](../contrib/bin) that selects the appropriate resources. Start
with the wrapper or collection guide rather than assembling every option by hand.
For the tools themselves, see the [documentation index](../docs/README.md).

## Find data for a task

| Task | Resource | How to use it |
| --- | --- | --- |
| Apply medicinal chemistry transformations | [`MedchemWizard/`](MedchemWizard/) | [Medchem Wizard guide](../docs/Molecule_Tools/medchemwizard.md); the [`REACTIONS`](MedchemWizard/REACTIONS) catalogue selects the distributed transformations. |
| Remove protecting groups | [`deprotection/`](deprotection/README.md) | `deprotect.sh`; the guide lists transformations and explains how to exclude individual rules. |
| Enumerate synthesis reactions | [`hartenfeller/`](hartenfeller/README.md) | [58 native reaction templates and examples](../docs/Molecule_Tools/hartenfeller_reactions.md) for `trxn`; this is an optional collection with separate licence conditions. |
| Enumerate AutoClickChem reactions | [`autoclickchem/`](autoclickchem/README.md) | [36 native synthesis templates](../docs/Molecule_Tools/autoclickchem_reactions.md), examples and documented corrections; overlaps some Hartenfeller families. |
| Enumerate SAVI-Space reactions | [`savi/`](savi/README.md) | [Nine native synthesis templates](../docs/Molecule_Tools/savi_reactions.md), substrate restrictions, examples and an inventory of all 53 source families. |
| Enumerate SMARTReact couplings | [`smartreact/`](smartreact/README.md) | [Four native representative C-C couplings](../docs/Molecule_Tools/smartreact_reactions.md), scope controls, stereochemistry tests and a source inventory. |
| Replace ring systems | [`ring_replacement/`](ring_replacement/README.md) | Collection installation, naming and provenance; see the [ring replacement guide](../docs/Molecule_Tools/ring_replacement.md). |
| Select known substituents and linkers | [`dicer_fragments/`](dicer_fragments/README.md) | Fragment sizes, attachment labels and generation settings; see [dicer fragment replacement](../docs/Molecule_Tools/dicer_fragment_replace.md). |
| Add or replace aromatic sidechains | [`chembl_sidechains.textproto.xz`](chembl_sidechains.textproto.xz) | [Sidechain replacement workflow](../docs/Workflows/sidechain_replacement.md), including the consuming script and its limitations. Installation produces `chembl_sidechains.textproto`. |
| Generate small molecular changes | [`minor_changes/`](minor_changes/) | [Minor Changes guide](../docs/Molecule_Tools/minor_changes.md); `minor_changes.sh` selects the configuration and fragment library. |
| Apply external chemical standardisations | [`standardisation/`](standardisation/README.md) | `standardise_all.sh` combines built-in standardisation with the distributed external rules. These external rules are not enabled by `-g all` alone. |
| Assign formal charges | [`queries/charges/`](queries/charges/AAREADME.md) | Charge-assignment definitions and their limitations; the active list is [`queries`](queries/charges/queries). |
| Assign hydrogen-bond donors and acceptors | [`queries/hbonds/`](queries/hbonds/AAREADME.md) | Default donor/acceptor definitions used by several tools and wrappers. |
| Generate fragment-count descriptors | [`queries/fragment_descriptors/`](queries/fragment_descriptors/README.md) | `fragment_descriptors.sh` produces a descriptor table using the distributed query set. |
| Apply Lilly Medchem Rules | [`queries/LillyMedchemRules/`](queries/LillyMedchemRules/) | [`Lilly_Medchem_Rules.sh`](../contrib/bin/Lilly_Medchem_Rules.sh) selects the pipeline; [`reject1`](queries/LillyMedchemRules/reject1), [`reject2`](queries/LillyMedchemRules/reject2) and [`demerits`](queries/LillyMedchemRules/demerits) are its default query lists. |
| Compute QED | [`queries/QED/`](queries/QED/) | [`QED.sh`](../contrib/bin/QED.sh) selects alerts, donor/acceptor and rotatable-bond definitions; see the [QED guide](../docs/Molecule_Tools/QED.md). |
| Search the distributed PAINS queries | [`queries/PAINS/`](queries/PAINS/) | The [`queries_latest`](queries/PAINS/queries_latest) catalogue lists the supplied queries; see [tsubstructure](../docs/Molecule_Tools/tsubstructure.md) for searching query collections. |

The same query can serve different purposes: annotation, descriptor generation,
a demerit or an outright rejection. A match does not by itself mean that the
molecule is unsuitable. In particular, matching a Medchem demerit query does
not necessarily cause rejection by the full pipeline.

## Other resources

| Resource | Purpose and entry point |
| --- | --- |
| [`abraham/`](abraham/) and [`abraham_hbond_constants`](abraham_hbond_constants) | Property-calculation parameters; see [Abraham descriptors](../docs/Molecule_Tools/abraham.md) and the [`abraham.sh`](../contrib/bin/abraham.sh) and [`ap.sh`](../contrib/bin/ap.sh) wrappers. |
| [`alogp/`](alogp/) and [`wildman_crippen.dat`](wildman_crippen.dat) | LogP parameter files, including the configuration selected by [`aclogp.sh`](../contrib/bin/aclogp.sh). |
| [`ErG/`](ErG/) | Charge, donor/acceptor and endcap definitions selected by [`gfp_erg.sh`](../contrib/bin/gfp_erg.sh). |
| [`reduced_graph/`](reduced_graph/) and [`reduced_graph.donor_acceptor/`](reduced_graph.donor_acceptor/) | Graph-reduction definitions; [`reduced_graph.sh`](../contrib/bin/reduced_graph.sh) selects the default configuration. |
| [`pubchem_fingerprints/`](pubchem_fingerprints/AAREADME.md) | PubChem substructure-fingerprint definitions used by [`pubchem_fingerprints.sh`](../contrib/bin/pubchem_fingerprints.sh). |
| [`random_molecular_permutations.d/`](random_molecular_permutations.d/AAREADME.md) | Transformation probabilities and fragment libraries; see [random molecular permutations](../docs/Molecule_Tools/random_molecular_permutations.md). |
| [`smiles_mutation_library`](smiles_mutation_library) | Text fragments used by [`smiles_mutation.sh`](../contrib/bin/smiles_mutation.sh). |
| [`zof/`](zof/) | **Zartler Occular Filter**: filters for fragment-like molecules, developed with collaborator Teddy Zartler, who contributed many of the underlying concepts and later became associated with the Practical Fragments efforts. |
| [`nouglymolecules/`](nouglymolecules/) | Queries identifying molecules considered unattractive from a medicinal chemistry perspective: overly complex or simply “ugly”, without necessarily having a specific reactive liability. These encode medicinal chemistry judgments rather than reactive-group alerts. |
| Other [`queries/`](queries/) subdirectories | Additional tool-specific query collections; inspect the consuming tool or wrapper for their intended use. |

Top-level molecule, fingerprint and descriptor files include examples and
reference data, such as `Pubchem1000.smi`, `chembl10.gfp` and `descriptor.txt`.
They are not a prerequisite for processing your own input. Executable regression
fixtures are primarily under [`src/test`](../src/test).

## Installation and compressed collections

The ordinary command-line build runs
[`src/uncompress_and_install.sh`](../src/uncompress_and_install.sh) to prepare
compressed collections. If you need to prepare them separately:

```shell
export LILLYMOL_HOME=/path/to/LillyMol
bash "$LILLYMOL_HOME/src/uncompress_and_install.sh"
```

This prepares:

- `dicer_fragments/dicer_fragments.tar.xz`: extracted `FRAG_*.textproto` files.
- `chembl_sidechains.textproto.xz`: the uncompressed sidechain library.
- `ring_replacement/*.smi.gz`: installed ring files with platform-appropriate
  names, using the collection's Python installer.

Compressed sources are retained. Expanded files are generated installation
outputs; keep the compressed distribution as the source of truth. Python-only
builds do not run this installation step.

Ring filenames distinguish aromatic and aliphatic rings. For example, the
case-safe sources `rings_5Al.smi.gz` and `rings_5Ar.smi.gz` install as
`rings_5A.smi` and `rings_5a.smi` on Linux, or retain `Al`/`Ar` in installed names
on Mac. Use the [ring collection installer](ring_replacement/README.md), which
also removes stale ring files. Keep custom ring collections elsewhere.

## File formats and customisation

A filename suffix is not a complete format specification. Some `.qry` files
use legacy query syntax and others use textproto. The installed ring files end
in `.smi`, but their records are replacement-ring textprotos. Consult the
collection guide and the consuming tool's input options rather than assuming
all such files are ordinary SMILES.

Catalogues such as `queries` and `REACTIONS` select which definitions a tool
loads; files present alongside them are not necessarily active. To experiment
with a subset, make a separate catalogue and use the tool's query/reaction-list
option. Preserve referenced files and any relative-directory layout needed by
that reader. This also makes changes easier to compare with the distributed set.

Keep fragment attachment conventions with their libraries. The current general
Dicer collection uses isotope 1 to mark attachment atoms; the dedicated Minor
Changes library uses atom-typed attachment labels. These are different
conventions, not interchangeable isotope values.

## Provenance, validation and status

Collection-specific READMEs are the authoritative place for source versions,
generation settings, selection limits, known limitations and attribution.
ChEMBL-derived libraries need not all come from the same ChEMBL release. To
build larger or differently filtered collections, follow their generation
instructions and [`Makefile.collection`](../contrib/bin/Makefile.collection).

Some resources are exploratory rather than defaults. The
[Kalgutkar/Soglia alerts](queries/kalgutkar/README.md) are retained with their
ChEMBL prevalence results and definition problems; they have not been adopted
as Lilly Medchem rejection rules. Merely being present in this directory does
not enable or endorse a collection for general filtering.

Third-party resources can have different licensing terms from LillyMol's code.
For example, the optional Hartenfeller adaptations retain the upstream
noncommercial conditions described in their [NOTICE](hartenfeller/NOTICE.md).
Check the relevant collection's attribution and licence before redistribution.
