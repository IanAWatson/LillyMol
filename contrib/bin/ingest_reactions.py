#!/usr/bin/env python3
"""Prepare forward reaction SMILES for retrosynthesis template building.

Input: one forward reaction per line, reactants>>products or
reactants>agents>products, then an optional name (the reaction id). The second
whitespace token of the line is the reaction id; if there is none the id is
line<N>. Any further tokens are ignored.

Output: a reversed reaction file, products>>reactants name, with a '#'
provenance header line that retrosynthesis skips. Each output name is the
representative reaction's id, or id1:id2:... when duplicates were found.

Steps, per reaction:

  1. Discard any reaction with an isotope label on either side (regex on the
     text, so [2H] and [13C] are caught before parsing).
  2. Discard reactions with a dative bond ("->"); LillyMol does not support them.
  3. Parse the reactants and products. Each side is split on '.' into
     components, and each component is parsed separately.
  4. Atom map rules, on the forward reaction:
       - the reactants must carry at least one atom map number;
       - no map number may appear twice on one side;
       - every map number on the product side must also appear on the
         reactant side. A reaction that breaks this is rejected.
     Unmapped reactant components (reagents) are allowed, and so are unmapped
     product atoms. Maps that appear only on the reactant side are leaving atoms.
  5. Deprotect the product side with contrib/bin/deprotect.sh, in one batch.
     deprotect.sh may return several products for one input; each is kept, and
     the extra ones are named id.2, id.3, ...
  6. Apply the atom map rules again to each deprotected product, since
     deprotection can remove mapped atoms. A product with no mapped atoms is
     unanchored: it is written to the unanchored file, not the output.
  7. Keep the single product component that carries atom maps. Two or more
     such components is a rejection, because keeping one would silently drop the
     other. Unmapped product components are dropped.
  8. Run Standardise on the kept product component and on every reactant
     component. The atom map numbers must not change.
  9. Product checks: valence, organic elements only, and the atom count limits.
     Reactant components are not checked for organic elements, since
     reagents may be salts.
 10. Stereo. Tetrahedral centres are kept, unless --remove-chirality is given,
     which removes all chiral information. Cis-trans (E/Z) bond stereo is
     discarded, unless --keep-cis-trans is given.
 11. Duplicate detection. Reactions are duplicates when the largest mapped
     reactant component and the product have the same unique SMILES. Unique SMILES
     carry no atom map numbers, so the key ignores them. The first reaction in
     input order is the representative. Duplicates go to the duplicates file.

Rejected reactions go to the rejects file with a reason. Unanchored reactions
go to the unanchored file.

Run through LillyMol's wrapper so the bindings and shared libraries are found:

    $LILLYMOL_HOME/run_python.sh $LILLYMOL_HOME/contrib/bin/ingest_reactions.py [options] [input.smi]

Options:
    -o, --output PATH          reversed reactions (default: <stem>.reversed.smi)
    -r, --rejects PATH         rejected reactions and reasons (default: <stem>.rejects.tsv)
    -u, --unanchored PATH      reactions with no mapped product atoms (default: <stem>.unanchored.tsv)
    -d, --duplicates PATH      duplicate reactions, one per line (default: <stem>.duplicates.tsv)
    -n, --min-atoms N          minimum heavy atoms in the product (default: 1)
    -x, --max-atoms N          maximum heavy atoms in the product (default: no limit)
        --remove-chirality     discard all stereo, tetrahedral and cis-trans
        --keep-cis-trans       keep cis-trans (E/Z) stereo
    -v, --verbose              show LillyMol SMILES messages on stderr

Defaults: input = a.smi. Default outputs are named from the input's base name
and written to the current directory.
"""

import argparse
import datetime
import os
import re
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass

import lillymol

ISOTOPE_RE = re.compile(r"\[(\d+)(?=[A-Za-z*])")
DEPROTECT_SCRIPT = "contrib/bin/deprotect.sh"

R_NO_SPLIT = "no '>>' or empty product"
R_DATIVE = "dative bond (->) not supported by LillyMol"
R_ISOTOPE = "isotope label"
R_PARSE_REACTANTS = "reactants do not parse"
R_PARSE_PRODUCT = "product does not parse"
R_NO_REACTANT_MAPS = "no atom maps on reactant side"
R_DUP_MAP = "duplicate atom map number on one side"
R_PRODUCT_MAP_NOT_REACTANT = "product atom map absent from reactants"
R_DEPROTECT_DROPPED = "deprotect.sh returned no product"
R_UNPARSABLE_DEPROTECTED = "deprotected product does not parse"
R_MULTI_MAPPED_FRAGMENTS = "more than one mapped product fragment"
R_STD_MAPS = "standardisation changed atom maps"
R_VALENCE = "invalid valence"
R_NON_ORGANIC = "non-organic atom in product"
R_TOO_SMALL = "product below --min-atoms"
R_TOO_LARGE = "product above --max-atoms"
R_NO_PRODUCT_MAPS = "no mapped atoms on product side"
R_NO_CHANGE = "product identical to a reactant after deprotection"
R_STEREO_ONLY = "no connectivity change; stereo only"

UNANCHORED = "unanchored"


@dataclass
class Record:
    rid: str          # reaction id
    raw: str          # the input line
    reactants: str    # forward reactants text (isotope-free)
    product: str      # forward product text (isotope-free)


@dataclass
class Candidate:
    rid: str          # reaction id, possibly with a .k suffix
    product: str      # reversed record: product text
    reactants: str    # reversed record: reactant text
    key: tuple        # duplicate key


class Options:
    def __init__(self, args):
        self.min_atoms = args.min_atoms
        self.max_atoms = args.max_atoms
        self.remove_chirality = args.remove_chirality
        self.keep_cis_trans = args.keep_cis_trans


def split_forward(line):
    """(reactants, product, id) from a forward line, or None.

    The line is reactants>>products or reactants>agents>products, followed by
    the reaction id. Agents are treated as reactants: they are joined to the
    reactant side, and nothing else is done with them.
    """
    tokens = line.split()
    if not tokens:
        return None
    parts = tokens[0].split(">")
    if len(parts) == 2:
        reactants, product = parts
    elif len(parts) == 3:
        reactants, agents, product = parts
        if agents:
            reactants = f"{reactants}.{agents}" if reactants else agents
    else:
        return None
    return reactants, product, tokens[1] if len(tokens) > 1 else None


def parse_components(text):
    """Parse each '.'-separated component. A list of Molecules, or None."""
    mols = []
    for smi in text.split("."):
        if not smi:
            return None
        m = lillymol.MolFromSmiles(smi)
        if m is None:
            return None
        mols.append(m)
    return mols


def component_maps(mol):
    """Atom map numbers in a molecule, in atom order."""
    maps = []
    for i in range(mol.natoms()):
        n = mol.atom_map_number(i)
        if n > 0:
            maps.append(n)
    return maps


def check_map_rules(product_comps, reactant_maps):
    """Reason string if the product map rules fail, else None."""
    product_maps = [n for m in product_comps for n in component_maps(m)]
    if len(set(product_maps)) != len(product_maps):
        return R_DUP_MAP
    if not set(product_maps) <= reactant_maps:
        return R_PRODUCT_MAP_NOT_REACTANT
    return None


def _mapped_atom_signatures(mol):
    """{map number: signature} for the mapped atoms of mol. Stereo is not included.

    The signature is the element, formal charge, implicit hydrogen count, and the
    sorted (neighbour map number, bond type) pairs. An unmapped neighbour has
    map number 0.
    """
    neighbours = [[] for _ in range(mol.natoms())]
    for b in mol.bonds():
        a1 = b.a1()
        a2 = b.a2()
        btype = str(b.btype())
        neighbours[a1].append((mol.atom_map_number(a2), btype))
        neighbours[a2].append((mol.atom_map_number(a1), btype))
    signatures = {}
    for i in range(mol.natoms()):
        n = mol.atom_map_number(i)
        if n > 0:
            atom = mol.atom(i)
            signatures[n] = (atom.atomic_number(), atom.formal_charge(),
                             atom.implicit_hydrogens(), tuple(sorted(neighbours[i])))
    return signatures


def connectivity_changed(product, reactants):
    """True if any mapped product atom differs from its reactant atom, apart from stereo.

    A reactant atom that has been lost from the product, or a bond that has been
    broken or made, is a change. The check is conservative: a difference that
    comes from standardisation also counts as a change, so the reaction is kept.
    """
    reactant_signatures = {}
    for m in reactants:
        reactant_signatures.update(_mapped_atom_signatures(m))
    for n, signature in _mapped_atom_signatures(product).items():
        if reactant_signatures.get(n) != signature:
            return True
    return False


def strip_stereo(mol, opts):
    """Mapped SMILES of mol with the requested stereo removed."""
    if opts.remove_chirality:
        mol.remove_all_chiral_centres()
    text = mol.smiles()
    if not opts.keep_cis_trans:
        text = text.replace("/", "").replace("\\", "")
    return text


def process_deprotected(record, product_text, reactant_text, std, opts):
    """Checks and standardisation for one deprotected product.

    Returns (status, value): ("candidate", Candidate), ("unanchored", reason),
    or ("reject", reason).
    """
    product_comps = parse_components(product_text)
    if product_comps is None:
        return "reject", R_UNPARSABLE_DEPROTECTED

    reactant_comps = parse_components(reactant_text)
    if reactant_comps is None:
        return "reject", R_PARSE_REACTANTS
    reactant_maps = {n for m in reactant_comps for n in component_maps(m)}

    reason = check_map_rules(product_comps, reactant_maps)
    if reason is not None:
        return "reject", reason

    mapped = [m for m in product_comps if component_maps(m)]
    if not mapped:
        return "unanchored", R_NO_PRODUCT_MAPS
    if len(mapped) > 1:
        return "reject", R_MULTI_MAPPED_FRAGMENTS

    product = mapped[0]
    product.remove_explicit_hydrogens()
    before = sorted(component_maps(product))
    std.process(product)
    if sorted(component_maps(product)) != before:
        return "reject", R_STD_MAPS
    if not product.valence_ok():
        return "reject", R_VALENCE
    if not product.organic_only():
        return "reject", R_NON_ORGANIC
    n = product.natoms()
    if n < opts.min_atoms:
        return "reject", R_TOO_SMALL
    if opts.max_atoms is not None and n > opts.max_atoms:
        return "reject", R_TOO_LARGE

    for m in reactant_comps:
        before = sorted(component_maps(m))
        std.process(m)
        if sorted(component_maps(m)) != before:
            return "reject", R_STD_MAPS
    # Standardisation removes fragments that have no atoms left, such as [H][H].
    # Those leave an empty component behind, which would print as an extra '.'.
    reactant_comps = [m for m in reactant_comps if m.natoms() > 0]

    if not connectivity_changed(product, reactant_comps):
        return "reject", R_STEREO_ONLY

    product_text = strip_stereo(product, opts)
    reactant_texts = [strip_stereo(m, opts) for m in reactant_comps]

    # Duplicate key: the largest mapped reactant component and the product.
    largest = None
    for m, text in zip(reactant_comps, reactant_texts):
        if component_maps(m):
            if largest is None or m.natoms() > largest[0]:
                largest = (m.natoms(), text)
    product_unique = lillymol.MolFromSmiles(product_text).unique_smiles()
    if product_unique in {lillymol.MolFromSmiles(t).unique_smiles() for t in reactant_texts}:
        return "reject", R_NO_CHANGE
    key = (lillymol.MolFromSmiles(largest[1]).unique_smiles(), product_unique)

    return "candidate", Candidate(rid=record.rid, product=product_text,
                                  reactants=".".join(reactant_texts), key=key)


def deprotect_script():
    home = os.environ.get("LILLYMOL_HOME")
    if not home:
        raise SystemExit("LILLYMOL_HOME is not set; run this through run_python.sh")
    path = os.path.join(home, DEPROTECT_SCRIPT)
    if not os.path.isfile(path):
        raise SystemExit(f"deprotect script not found: {path}")
    return path


def run_deprotect(products, tmp_path):
    """Deprotect a list of product SMILES. Returns {index: [products]}."""
    with open(tmp_path, "w") as f:
        for i, smi in enumerate(products):
            f.write(f"{smi} rec{i}\n")
    try:
        proc = subprocess.run([deprotect_script(), tmp_path],
                              stdout=subprocess.PIPE, text=True)
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
    if proc.returncode != 0:
        raise SystemExit(f"deprotect.sh failed with exit code {proc.returncode}")
    outputs = {}
    for line in proc.stdout.splitlines():
        tokens = line.split()
        if len(tokens) < 2 or not re.fullmatch(r"rec\d+", tokens[-1]):
            continue
        outputs.setdefault(int(tokens[-1][3:]), []).append(tokens[0])
    return outputs


def main(argv):
    parser = argparse.ArgumentParser(
        description="Prepare forward reactions for retrosynthesis template building.")
    parser.add_argument("input", nargs="?", default="a.smi",
                        help="forward reaction SMILES file (default: a.smi)")
    parser.add_argument("-o", "--output", default=None,
                        help="reversed reactions (default: <stem>.reversed.smi)")
    parser.add_argument("-r", "--rejects", default=None,
                        help="rejected reactions and reasons (default: <stem>.rejects.tsv)")
    parser.add_argument("-u", "--unanchored", default=None,
                        help="reactions with no mapped product atoms "
                        "(default: <stem>.unanchored.tsv)")
    parser.add_argument("-d", "--duplicates", default=None,
                        help="duplicate reactions (default: <stem>.duplicates.tsv)")
    parser.add_argument("-n", "--min-atoms", type=int, default=1,
                        help="minimum heavy atoms in the product (default: 1)")
    parser.add_argument("-x", "--max-atoms", type=int, default=None,
                        help="maximum heavy atoms in the product (default: no limit)")
    parser.add_argument("--remove-chirality", action="store_true",
                        help="discard all stereo information")
    parser.add_argument("--keep-cis-trans", action="store_true",
                        help="keep cis-trans (E/Z) stereo")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="show LillyMol SMILES messages on stderr")
    args = parser.parse_args(argv[1:])

    if args.min_atoms < 0:
        parser.error("--min-atoms must be zero or more")
    if args.max_atoms is not None and args.max_atoms < args.min_atoms:
        parser.error("--max-atoms must be at least --min-atoms")

    in_path = args.input
    # Default outputs are named from the input's base name and written to the
    # current directory, so the input folder is never written to.
    stem, _ = os.path.splitext(os.path.basename(in_path))
    out_path = args.output or stem + ".reversed.smi"
    rej_path = args.rejects or stem + ".rejects.tsv"
    una_path = args.unanchored or stem + ".unanchored.tsv"
    dup_path = args.duplicates or stem + ".duplicates.tsv"

    lillymol.set_display_smiles_interpretation_error_messages(1 if args.verbose else 0)
    opts = Options(args)
    std = lillymol.Standardise()
    std.activate_all()

    rejects = []          # (reason, raw line)
    unanchored = []       # (reason, id, product>>reactants)
    records = []
    n_in = 0

    with open(in_path) as f:
        for lineno, raw in enumerate(f, 1):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            n_in += 1
            parts = split_forward(line)
            if parts is None:
                rejects.append((R_NO_SPLIT, line))
                continue
            reactants, product, name = parts
            rid = name if name else f"line{lineno}"
            if "->" in reactants or "->" in product:
                rejects.append((R_DATIVE, line))
                continue
            if ISOTOPE_RE.search(reactants) or ISOTOPE_RE.search(product):
                rejects.append((R_ISOTOPE, line))
                continue
            reactant_comps = parse_components(reactants)
            if reactant_comps is None:
                rejects.append((R_PARSE_REACTANTS, line))
                continue
            reactant_maps = [n for m in reactant_comps for n in component_maps(m)]
            if not reactant_maps:
                rejects.append((R_NO_REACTANT_MAPS, line))
                continue
            if len(set(reactant_maps)) != len(reactant_maps):
                rejects.append((R_DUP_MAP, line))
                continue
            product_comps = parse_components(product)
            if product_comps is None:
                rejects.append((R_PARSE_PRODUCT, line))
                continue
            reason = check_map_rules(product_comps, set(reactant_maps))
            if reason is not None:
                rejects.append((reason, line))
                continue
            records.append(Record(rid=rid, raw=line, reactants=reactants, product=product))

    tmp_path = stem + ".ingest_deprotect_input.tmp.smi"
    deprotected = run_deprotect([r.product for r in records], tmp_path)

    candidates = []
    for i, record in enumerate(records):
        products = deprotected.get(i)
        if not products:
            rejects.append((R_DEPROTECT_DROPPED, record.raw))
            continue
        for k, product_text in enumerate(products):
            rid = record.rid if k == 0 else f"{record.rid}.{k + 1}"
            status, value = process_deprotected(
                Record(rid, record.raw, record.reactants, record.product),
                product_text, record.reactants, std, opts)
            if status == "candidate":
                value.rid = rid
                candidates.append(value)
            elif status == "unanchored":
                unanchored.append((value, rid, f"{product_text}>>{record.reactants}"))
            else:
                rejects.append((value, record.raw))

    # Group duplicates. Candidates are in input order, so the first in a group is
    # the representative.
    groups = {}
    order = []
    for c in candidates:
        if c.key not in groups:
            groups[c.key] = []
            order.append(c)
        groups[c.key].append(c)

    created = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    n_dups = 0
    with open(out_path, "w") as of, open(dup_path, "w") as df, \
            open(rej_path, "w") as rf, open(una_path, "w") as uf:
        of.write(f"# ingest_reactions.py input={in_path} created={created} "
                 f"min_atoms={opts.min_atoms} max_atoms={opts.max_atoms} "
                 f"remove_chirality={int(opts.remove_chirality)} "
                 f"keep_cis_trans={int(opts.keep_cis_trans)} "
                 f"reactions_in={n_in} reactions_out={len(order)}\n")
        for rep in order:
            members = groups[rep.key]
            name = ":".join(c.rid for c in members)
            of.write(f"{rep.product}>>{rep.reactants} {name}\n")
            for dup in members[1:]:
                n_dups += 1
                df.write(f"{rep.rid}\t{dup.rid}\t{dup.product}>>{dup.reactants}\n")
        for reason, line in rejects:
            rf.write(f"{reason}\t{line}\n")
        for reason, rid, record in unanchored:
            uf.write(f"{reason}\t{rid}\t{record}\n")

    reasons = Counter(reason for reason, _ in rejects)
    print(f"Read {n_in} reactions from {in_path}", file=sys.stderr)
    print(f"Rejected {len(rejects)}; unanchored {len(unanchored)}", file=sys.stderr)
    for reason, count in reasons.most_common():
        print(f"  {count:8d}  {reason}", file=sys.stderr)
    print(f"Wrote {len(order)} representative reactions to {out_path}", file=sys.stderr)
    print(f"Duplicates: {n_dups} in {dup_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
