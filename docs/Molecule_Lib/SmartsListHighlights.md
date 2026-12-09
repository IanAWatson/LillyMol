# New in LillyMol: Reusable SMARTS Lists for Query Environments

A `substructure.proto` query's `environment` (and `environment_no_match`) can
now pull its list of alternative SMARTS from an external file instead of
having every alternative typed out inline at every attachment point. The new
field is `smarts_file`, repeated, on `SubstructureEnvironment`. Each file it
names is a small `SmartsList` textproto:

```textproto
message SmartsList {
  repeated string smarts = 1;
}
```

When the query is constructed, every `smarts` entry in the referenced file is
appended to that environment's own `smarts` list — file-backed and inline
alternatives are equivalent once loaded, and you can mix both. `${VAR}`
references are expanded first; a relative path resolves against the directory
containing the query file (including when that query was itself pulled in via
`query_file`). Missing files, undefined variables, empty lists, and malformed
entries all fail construction rather than silently matching nothing.

## The motivating case: para-substituted electron-donating groups

The trigger for this was a query for an isolated benzene ring carrying
electron-donating substituents at two para positions. The ring query is

```
[/IWfss1c]1ccccc1
```

(`/IWfss1c` restricts the ring atom to an isolated six-membered aromatic
system). Atoms 0 and 3 in that SMARTS are para to each other, so the
substituents are expressed as two `environment` blocks, attached at
`attachment_point: 0` and `attachment_point: 3` respectively.

### Before `smarts_file`: the same list, duplicated

```textproto
query {
  smarts: "[/IWfss1c]1ccccc1"
  environment {
    attachment { attachment_point: 0 btype: SS_SINGLE_BOND }
    smarts: "O[CH3]"
    smarts: "O[H]"
    smarts: "N([H])[H]"
    smarts: "N(C)C"
  }
  environment {
    attachment { attachment_point: 3 btype: SS_SINGLE_BOND }
    smarts: "O[CH3]"
    smarts: "O[H]"
    smarts: "N([H])[H]"
    smarts: "N(C)C"
  }
}
```

Both lists must be kept identical by hand. Add a group, and it's easy to
update one site and forget the other.

### After: one list, referenced twice

`electron_donating.textproto`:

```textproto
# Electron-donating groups, attached via their first atom.
smarts: "O[CH3]"
smarts: "O[H]"
smarts: "N([H])[H]"
smarts: "N(C)C"
```

`para_edg_benzene.textproto`:

```textproto
query {
  smarts: "[/IWfss1c]1ccccc1"
  environment {
    attachment { attachment_point: 0 btype: SS_SINGLE_BOND }
    smarts_file: "electron_donating.textproto"
  }
  environment {
    attachment { attachment_point: 3 btype: SS_SINGLE_BOND }
    smarts_file: "electron_donating.textproto"
  }
}
```

The list now lives in one place. Updating it once updates both attachment
points, and the same file can be reused from any other query that needs the
same set of groups — the attachment itself stays with the environment, not
with the list.

---

See `docs/Molecule_Lib/substructure_proto.md` ("Reusable Environment SMARTS")
for the full reference, including behavior for `environment_no_match` and the
rules for nested/undefined-variable error handling.

## Appendix: considered and set aside — direct ortho/meta/para notation

While developing the example above, we looked at whether the textproto could
express "ortho/meta/para to each other" directly, instead of via attachment
point numbering. Nobody is blocked today — people write these queries
correctly now — the question was purely whether a more convenient notation
was feasible.

The nearest existing primitive, `SeparatedAtoms` (`a1`, `a2`,
`bonds_between`), already encodes the right idea numerically: on a
monocyclic ring, ortho/meta/para are just bond-path distances of 1/2/3. But
it operates on *matched query atoms*, not environment atoms. Environment
atoms are deliberately not part of the reported embedding today — that's
why they're a separate, simpler code path — so wiring a distance check
between two environments would mean tracking and reporting environment atom
identity for the first time, through a type that currently isn't designed to
expose it, for every query whether it uses the feature or not.

A named `ortho`/`meta`/`para` directive doesn't avoid that cost, and adds one
of its own: "para" isn't defined outside 6-membered rings, so the directive
would either special-case ring size or quietly mean something vaguer on
5-membered, fused, or bridged systems — a trap for the person filling in the
textproto, which is exactly the opposite of what a convenience feature should
do.

Verdict: o/m/p are easy, well-understood chemical notations, but we don't see
a way to support them as a textproto convenience without disturbing the
environment-matching architecture and adding runtime cost to every query.
Given that today's attachment-point-numbering approach already works, we're
not pursuing this further unless a concrete case shows it's more than an
inconvenience.
